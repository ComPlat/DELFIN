"""A member's real runs: its change used the way a person would use it.

A member cannot make a real run itself: its cage strips every provider
key from the environment, and that is right. So it writes what it wants
run into ``scratch/realrun.json``, and the stage (``swarm/stages.py``)
runs it here, outside the cage, twice -- on the member's base and on its
branch HEAD -- with the same prompt and model, each in a fresh HOME and
workspace that are removed afterwards, a stop included. A test passing is
not a run: until 2026-11-22 members reported green suites for changes
whose behaviour nobody had seen.

``scratch/realrun.json``::

    {"probes": [{"name": "inline-xyz", "prompt": "...", "workspace": "empty" | "repo",
                 "turns": 20}],
     "provider": "kit", "model": "..."}      # default: the member's own

At most three probes; a name is ``[a-z0-9-]{1,40}``; a prompt at most 2000
characters; at most 40 turns. Output: ``scratch/realrun/<probe>-<side>.jsonl``
(redacted: secrets, and home paths as ``<home>``) and
``scratch/realrun/summary.md``, a table of stop reason, tool calls,
tokens, seconds and error per probe and side, then each final answer.

The side's code is the member's, so each run starts in the branch cage
(``branch_cage.run``): the run's HOME and workspace are its only writable
trees, the code copy is read-only, the person's home and its secrets are
absent, and the environment holds the provider key and nothing else of
the harness's. The network is the cage's own: the run reaches the
provider's endpoint (``provider_endpoint``) through the cage's forwarder
and nothing else -- not a service on the host's loopback, not another
host. A provider whose endpoint is not known here gets no run. The key
is in the run's environment because the run's own client sends it; what
the key can reach is the endpoint alone.

Each run is ``python -P -m delfin.agent.cli chat`` with ``PYTHONPATH`` on
the side's code copy, checked to import from there: ``-P`` because a
``repo`` workspace is itself a copy of the repository, which ``python
-m`` would otherwise put first on the path (all six runs of one member
were refused by that check, 2026-11-24). The key is read with DELFIN's
own loader in this process and given to the child in its environment
only; DELFIN copies it into the child's HOME, which is why that HOME is
always removed.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from . import wave

MAX_PROBES = 3
_NAME = re.compile(r"^[a-z0-9-]{1,40}$")
#: The key each provider's client reads (``api_client.create_client``,
#: pinned by tests/test_a_wave_is_run_through_delfin.py).
PROVIDER_KEYS = {"kit": "KIT_TOOLBOX_API_KEY", "blablador": "BLABLADOR_API_KEY",
                 "openai": "OPENAI_API_KEY", "anthropic": "ANTHROPIC_API_KEY"}
#: The endpoints of the providers whose clients read a fixed URL
#: (``api_client.create_client``); the two hosted ones are the client's.
_FIXED_ENDPOINTS = {"openai": "https://api.openai.com/v1",
                    "anthropic": "https://api.anthropic.com/v1"}


def provider_endpoint(provider: str) -> str:
    """The URL a run with ``provider`` must reach, or "" for a provider
    whose endpoint is not known here: the cage then has nowhere to forward
    to and the run is not started. KIT and Blablador come from
    ``model_capabilities``, the same constants the client uses."""
    p = str(provider or "").strip().lower()
    try:
        from delfin.agent import model_capabilities as _mc
        if p == "kit":
            return str(_mc._KIT_BASE_URL)
        if p == "blablador":
            return str(_mc._BLABLADOR_BASE_URL)
    except Exception:
        return ""
    return _FIXED_ENDPOINTS.get(p, "")


def read_request(worktree: Path) -> dict:
    """The member's ``scratch/realrun.json``, checked; WaveError names what
    is wrong."""
    from . import member_files
    try:
        req = json.loads(member_files.read_text(worktree, "scratch/realrun.json", limit=1 << 20))
    except (OSError, ValueError) as exc:
        raise wave.WaveError(f"scratch/realrun.json is missing or not JSON ({exc})")
    probes = req.get("probes") if isinstance(req, dict) else None
    if not isinstance(probes, list) or not 1 <= len(probes) <= MAX_PROBES:
        raise wave.WaveError(f"realrun.json needs 1 to {MAX_PROBES} probes")
    for p in probes:
        if not isinstance(p, dict) or not _NAME.match(str(p.get("name") or "")):
            raise wave.WaveError("a probe's name is [a-z0-9-]{1,40}")
        if not str(p.get("prompt") or "").strip() or len(p["prompt"]) > 2000:
            raise wave.WaveError(f"probe {p['name']}: the prompt is empty or over 2000 characters")
        if p.get("workspace", "") not in ("", "empty", "repo"):
            raise wave.WaveError(f"probe {p['name']}: workspace is 'empty' or 'repo'")
        p["turns"] = min(int(p.get("turns") or 30), 40)
    return req

#: The forms machinery lives in :mod:`delfin.agent.output_guard` now: the
#: transcript scrub (``_redact_tool_result``) needs it for a HELD value, not
#: only for a granted run key. Re-exported here because the land gate
#: (:mod:`delfin.agent.swarm.land`) and the tests that pin the land gate's
#: behaviour name these functions in this module, and those callers are
#: unchanged by the move.
from delfin.agent.output_guard import (  # noqa: E402,F401  (re-export)
    _MIN_SECRET,
    _SEPARATORS,
    _tolerant,
    credential_forms,
    _TOKEN,
    _ESCAPED,
    _MAX_INFLATED,
    _MAX_TOKENS,
    _decodes,
    _decoded_form,
    secret_in,
    redact_secret,
)




def _redact(text: str, secrets=()) -> str:
    """*text* with every form of every granted key (:func:`secret_in`), every
    credential DELFIN holds, every credential shape and every home path
    removed. *secrets* are the keys this run was granted; the plain value of
    a held credential is removed either way."""
    for secret in sorted(set(s for s in secrets if s), key=len, reverse=True):
        text = redact_secret(text, secret)
    try:
        from delfin.agent.bug_report import redact_for_report
        text = redact_for_report(text)[0]
    except Exception:
        text = re.sub(r"[A-Za-z0-9_\-]{32,}", "<long>", text)
    return re.sub(r"/home/[^/\s\"'`]*", "<home>", text)


def _archive(repo: Path, ref: str, dest: Path) -> None:
    dest.mkdir(parents=True)
    from delfin.agent import safe_git
    r = safe_git.run(["archive", ref], str(repo), text=False, timeout=300)
    if r.returncode != 0:
        raise wave.WaveError(f"git archive {ref} failed: {r.stderr[-300:]!r}")
    tar = r.stdout
    subprocess.run(["tar", "-x", "-C", str(dest)], input=tar, check=True)


def _reassemble(text: str) -> str:
    """*text* with each run of ``{"type": "text"}`` events joined into one.

    ``cli._on_token`` emits one event per TOKEN (cli.py:595-604), so a key the
    model prints arrives in the log split over as many events as the model
    took to write it -- measured in review of the first version of this
    redaction (2026-11-30): ~13 fragments, no one of which holds the key, and
    a redaction per line therefore removed nothing. Joined first, the text is
    the model's actual answer and is redacted as one string.

    Only text events are joined: a ``tool_use``, a ``notice`` or the closing
    ``result`` line ends a run, because their order is the record of what
    happened. A line that is not JSON is kept as its own line, so a traceback
    in the log stays readable and its line breaks stay line breaks.
    """
    if '"type": "text"' not in text:
        return text
    out: list[str] = []
    run: list[str] = []
    def flush() -> None:
        if not run:
            return
        out.append(json.dumps({"type": "text", "text": "".join(run)},
                              ensure_ascii=False))
        run.clear()
    for line in text.splitlines():
        if line.startswith('{"type": "text"'):
            try:
                ev = json.loads(line)
            except ValueError:
                ev = None
            if isinstance(ev, dict) and isinstance(ev.get("text"), str):
                run.append(ev["text"])
                continue
        flush()
        out.append(line)
    flush()
    return "\n".join(out) + ("\n" if text.endswith("\n") else "")


def _summary(log) -> dict:
    """The row of one run from its log: the path of a log, or its text."""
    text = log if isinstance(log, str) else Path(log).read_text(errors="replace")
    tools, result = 0, {}
    for line in text.splitlines():
        if line.startswith('{"type": "tool_use"'):
            tools += 1
        elif line.startswith('{"type": "result"'):
            try:
                result = json.loads(line)
            except ValueError:
                pass
    return {"stop": result.get("stop_reason"), "tools": tools,
            "in": result.get("input_tokens"), "out": result.get("output_tokens"),
            "answer": (result.get("text") or "")[-1200:], "error": (result.get("error") or "")[:300]}


def _one(probe: dict, side: str, code: Path, provider: str, model: str, key: str,
         out: Path, *, worktree: Path | None = None) -> dict:
    """One probe on one side; the row ``_summary`` makes of its log. The log
    is written below ``worktree`` (``scratch/realrun/<probe>-<side>.jsonl``)
    through ``member_files``; without a worktree, below ``out`` itself."""
    from .branch_cage import remove_tree
    # Not TemporaryDirectory: its cleanup recurses, and the run writes here.
    tmp = Path(tempfile.mkdtemp(prefix="delfin-realrun-"))
    try:
        home, ws = tmp / "home", tmp / "ws"
        home.mkdir()
        if probe.get("workspace") == "repo":
            subprocess.run(["cp", "-a", f"{code}/.", str(ws)], check=True)
        else:
            ws.mkdir()
        # The side's code is the member's (on the branch side) and runs in
        # the branch cage: its HOME and workspace the only writable trees,
        # the code read-only, the person's home and its secrets absent. The
        # network is the cage's own, with a forwarder to the provider's
        # endpoint and to nothing else; the provider key is the one
        # variable handed in on purpose.
        endpoint = provider_endpoint(provider)
        if not endpoint:
            return {"error": f"the run was not started: no endpoint is known for the "
                             f"provider {provider!r}, so the cage has nowhere to forward to"}
        base_env = {"PATH": os.environ.get("PATH", "/usr/bin:/bin"),
                    "LANG": "C.UTF-8", "PYTHONPATH": str(code)}
        grant = ({PROVIDER_KEYS[provider]: key}
                 if key and provider in PROVIDER_KEYS else None)
        # systemd-run (wave._scoped) reaches the user manager through these;
        # the cage removes them before the run starts.
        outer = {name: os.environ[name] for name in ("XDG_RUNTIME_DIR",
                                                     "DBUS_SESSION_BUS_ADDRESS")
                 if os.environ.get(name)}

        def caged(cmd, *, timeout, wrap=None):
            from . import branch_cage
            return branch_cage.run(cmd, worktree=ws, read=[code], home=home,
                                   base_env=base_env, env={"DELFIN_NO_BROWSER": "1"},
                                   grant=grant, endpoint=endpoint, cwd=ws,
                                   timeout=timeout, wrap=wrap, outer_env=outer)

        from .branch_cage import CageUnavailable
        try:
            where = caged([sys.executable, "-P", "-c",
                           "import delfin, os; print(os.path.realpath(delfin.__file__))"],
                          timeout=300)
        except CageUnavailable as exc:
            return {"error": f"the run was not started: {exc}"}
        if not where.stdout.strip().startswith(os.path.realpath(code)):
            return {"error": "the run imported DELFIN from elsewhere: "
                             + _redact(where.stdout.strip() or where.stderr[-200:],
                                       secrets=(key,))}
        cmd = [sys.executable, "-P", "-m", "delfin.agent.cli", "chat", "-p", probe["prompt"],
               "--cwd", str(ws), "--provider", provider, "--model", model,
               "--permission-mode", "default", "--unattended", "--isolate",
               "--max-run-seconds", "1200", "--max-run-turns", str(probe["turns"]),
               "--output-format", "stream-json"]
        log = out / f"{probe['name']}-{side}.jsonl"
        t0 = time.time()
        try:
            proc = caged(cmd, timeout=1500,
                         wrap=lambda argv: wave._scoped(argv, wave.settings()))
            text = proc.stdout + ("\n" + proc.stderr[-4000:] if proc.stderr else "")
        except CageUnavailable as exc:
            return {"error": f"the run was not started: {exc}"}
        except subprocess.TimeoutExpired as exc:
            text = (exc.stdout or "") if isinstance(exc.stdout, str) else ""
            text += "\n(timed out after 1500 s)"
        # Every form of the granted key goes before anything reaches the
        # member's tree: the run's output is the model's and the member's to
        # read, commit and quote, so a key that survives here in any
        # spelling leaves the host with the branch. Reassembled FIRST: a
        # key the model printed arrives one token per event, and a redaction
        # of each event on its own sees no key at all.
        text = _redact(_reassemble(text), secrets=(key,))
        # Into the member's worktree through member_files: a link planted at
        # the log's name would otherwise take the write wherever it points.
        from . import member_files
        root, rel = ((worktree, f"scratch/realrun/{log.name}") if worktree is not None
                     else (out, log.name))
        try:
            member_files.write_text(root, rel, text)
        except OSError as exc:
            return {"error": f"the run's log could not be written: {exc}"}
        row = _summary(text)
        row["s"] = round(time.time() - t0)
        return row
    finally:
        remove_tree(tmp)


def run(run_name: str, tid: str) -> dict:
    """The member's real runs, base and branch; returns the rows and writes
    ``scratch/realrun/summary.md``."""
    st = wave.load_state(run_name)
    a = st["agents"].get(tid)
    if a is None:
        raise wave.WaveError(f"{run_name}/{tid} was never started")
    wt = Path(a["worktree"])
    req = read_request(wt)
    task = a.get("task") or {}
    provider = str(req.get("provider") or task.get("provider") or "kit")
    model = str(req.get("model") or task.get("model") or "")
    if not model:
        raise wave.WaveError("no model: name one in realrun.json or in the task")
    key = ""
    if provider in PROVIDER_KEYS:
        from delfin.agent.credentials import load_credential
        key = load_credential(PROVIDER_KEYS[provider]) or ""
    repo = Path(st.get("repo") or ".")
    from . import member_files
    out = wt / "scratch" / "realrun"
    member_files.mkdir(wt, "scratch/realrun")      # never over a link of the member's
    rows = []
    from .branch_cage import remove_tree
    # The archives hold whatever the branch committed, a tree nested beyond
    # recursion included: removed without recursion, never raising.
    codes = tempfile.mkdtemp(prefix="delfin-realrun-code-")
    try:
        sides = {"base": str(task.get("base") or "origin/main"), "branch": "HEAD"}
        for side, ref in sides.items():
            _archive(wt if side == "branch" else repo, ref, Path(codes) / side)
        for probe in req["probes"]:
            for side in sides:
                row = _one(probe, side, Path(codes) / side, provider, model, key, out,
                           worktree=wt)
                rows.append({"probe": probe["name"], "side": side, **row})
    finally:
        remove_tree(codes)
    granted = (key,)
    key = ""
    lines = [f"# Real runs for {run_name}/{tid}", "",
             f"{provider} / {model}; each probe on the base ({sides['base']}) and on the "
             "branch HEAD, fresh HOME and workspace each.", "",
             "| probe | side | stop | tool calls | in tok | out tok | s | error |",
             "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['probe']} | {r['side']} | {r.get('stop')} | {r.get('tools')} | "
                     f"{r.get('in')} | {r.get('out')} | {r.get('s')} | "
                     f"{(r.get('error') or '').replace('|', '/')[:120]} |")
    for r in rows:
        lines += ["", f"## {r['probe']} / {r['side']}: final answer (last 1200 characters)", "",
                  "```", r.get("answer") or "(none)", "```"]
    member_files.write_text(wt, "scratch/realrun/summary.md",
                            _redact("\n".join(lines) + "\n", secrets=granted))
    wave.record(run_name, "realrun", tid, rows=[{k: r.get(k) for k in ("probe", "side", "stop", "tools", "error")}
                                                for r in rows])
    return {"run": run_name, "id": tid, "rows": rows, "summary": str(out / "summary.md")}
