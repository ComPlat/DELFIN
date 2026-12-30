"""Bounded local admission for native DELFIN trial applications.

This runs a finite batch inside an existing allocation. Cluster dispatch stays
with platform.submit_application; there is no separate scheduler or daemon.
"""

import os
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from pathlib import Path

from .artifacts import write_report
from .schema import digest, integer, read_json
from .trials import implementation_digest, validate_request


def run_batch(requests, output_dir, *, cores, memory_mb, max_parallel=4):
    from delfin.tools.platform import run_application

    for name, value in (
        ("cores", cores),
        ("memory_mb", memory_mb),
        ("max_parallel", max_parallel),
    ):
        integer(value, name, 1)
    if (
        max_parallel > 64
        or not isinstance(requests, list)
        or not 1 <= len(requests) <= 100
    ):
        raise ValueError(
            "Batch requires 1..100 requests and at most 64 parallel trials"
        )
    available = (
        sorted(os.sched_getaffinity(0))
        if hasattr(os, "sched_getaffinity")
        else list(range(os.cpu_count() or 1))
    )
    if cores > len(available):
        raise ValueError("Batch cores exceed CPU affinity")
    available = available[:cores]
    current = implementation_digest()
    items = []
    seen = set()
    for path in requests:
        request = validate_request(read_json(path))
        if request["implementation_sha256"] != current:
            raise ValueError("Evaluator changed; prepare new requests")
        settings = request["settings"]
        cpu = settings["workers"] * settings["threads"]
        ram = settings["memory_mb"]
        gpu = settings["gpu_device"] if settings["backend"] == "gpu" else None
        if cpu > cores or ram > memory_mb:
            raise ValueError("A trial exceeds the batch allocation")
        key = digest(request)
        if key in seen:
            raise ValueError("Duplicate trial request")
        seen.add(key)
        items.append(
            {
                "request": request,
                "cores": cpu,
                "memory_mb": ram,
                "gpu": gpu,
                "trial_id": key,
            }
        )
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=False)
    for index, item in enumerate(items):
        item["index"] = index
        item["path"] = output / f"request-{index:03d}.json"
        write_report(item["path"], item["request"])
    progress = output / "progress"
    progress.mkdir()
    sequence = 0

    def record_progress(event, item=None):
        nonlocal sequence
        record = {"schema_version": 1, "sequence": sequence, "event": event}
        if item is None:
            record["trials"] = [
                {"trial_id": row["trial_id"], "index": row["index"]}
                for row in items
            ]
        else:
            record.update(trial_id=item["trial_id"], index=item["index"])
            if event == "started":
                record.update(
                    cpu_ids=item["cpu_ids"], memory_mb=item["memory_mb"],
                    gpu_device=item["gpu"],
                )
        write_report(progress / f"{sequence:06d}.json", record)
        sequence += 1

    record_progress("queued")
    pending, running, results = list(items), {}, {}
    with ThreadPoolExecutor(max_workers=max_parallel) as pool:
        while pending or running:
            used_cpu = sum(item["cores"] for item in running.values())
            used_ram = sum(item["memory_mb"] for item in running.values())
            used_ids = {cpu for item in running.values() for cpu in item["cpu_ids"]}
            used_gpu = {
                item["gpu"] for item in running.values() if item["gpu"] is not None
            }
            for item in list(pending):
                if len(running) >= max_parallel:
                    break
                if (
                    used_cpu + item["cores"] > cores
                    or used_ram + item["memory_mb"] > memory_mb
                ):
                    continue
                if item["gpu"] is not None and item["gpu"] in used_gpu:
                    continue
                item["cpu_ids"] = [cpu for cpu in available if cpu not in used_ids][
                    : item["cores"]
                ]
                used_ids.update(item["cpu_ids"])
                record_progress("started", item)
                future = pool.submit(
                    run_application,
                    "xc_development_trial",
                    request=str(item["path"].resolve()),
                    cores=item["cores"],
                    cpu_ids=item["cpu_ids"],
                    work_dir=output / f"trial-{item['index']:03d}",
                )
                running[future] = item
                pending.remove(item)
                used_cpu += item["cores"]
                used_ram += item["memory_mb"]
                if item["gpu"] is not None:
                    used_gpu.add(item["gpu"])
            done, _ = wait(running, return_when=FIRST_COMPLETED)
            for future in done:
                item = running.pop(future)
                try:
                    result = future.result()
                    record = {
                        "trial_id": item["trial_id"],
                        "ok": result.ok,
                        "outputs": result.outputs,
                        "error": result.error,
                        "work_dir": str(output / f"trial-{item['index']:03d}"),
                        "step_errors": [
                            r.error
                            for r in result.pipeline_result.all_results
                            if not r.ok
                        ]
                        if getattr(result, "pipeline_result", None) is not None
                        else [],
                    }
                except Exception as exc:
                    record = {
                        "trial_id": item["trial_id"],
                        "ok": False,
                        "error": str(exc),
                    }
                results[item["index"]] = record
                write_report(output / f"result-{item['index']:03d}.json", record)
                record_progress("succeeded" if record["ok"] else "failed", item)
    report = {
        "schema_version": 1,
        "status": "complete" if all(r["ok"] for r in results.values()) else "failed",
        "allocation": {
            "cores": cores,
            "memory_mb": memory_mb,
            "max_parallel": max_parallel,
        },
        "results": [results[i] for i in sorted(results)],
    }
    write_report(output / "batch.json", report)
    return report
