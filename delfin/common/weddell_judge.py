"""The WEDDELL structure judge for the dashboard and the agent.

One entry, :func:`judge_xyz`, used by the dashboard's WEDDELL check and by
the agent's ``weddell_judge`` tool: xyz text (one frame or a multi-frame
ensemble) and an optional SMILES in, a compact JSON-ready record out.

The judge itself is :mod:`delfin.weddell.eye` -- ``full`` (the whole
calibrated battery on one structure) and ``coverage`` (isomers built vs. the
Polya count over an ensemble) -- and nothing here changes how it judges. It
runs in a child process, the way the dashboard runs MANTA: a slow judge can
be stopped at its time limit, the judge configuration reaches the child only
and never the calling process, and the memory of the detector battery goes
back to the system when the child exits.

Each frame is written to a temporary file of its own whose name carries no
reference id, so a run never picks a SMILES out of a configured pool by file
name: the SMILES is the one given, or none.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

__all__ = [
    "MODES",
    "CONFIGS",
    "best_config",
    "resolve_config",
    "config_env",
    "xyz_frames",
    "judge_xyz",
    "compact_record",
]

#: What the judge can be asked: the whole battery on each frame, or the
#: isomer count over the ensemble.
MODES: Tuple[str, ...] = ("full", "coverage")
#: ``default`` is the judge as installed -- the same as ``delfin weddell`` on
#: the command line in this environment. ``paper_2026`` adds the judge
#: switches of the MANTA/WEDDELL paper (delfin/weddell/configs/paper_2026.env).
#: ``best_2026_12`` is ``paper_2026`` plus the checks after the paper measured
#: better than it (delfin/weddell/configs/best_2026_12.env).
#: ``best`` is whichever of them :func:`best_config` names.
CONFIGS: Tuple[str, ...] = ("best", "default", "paper_2026", "best_2026_12")
#: Seconds one child run may take before it is stopped.
DEFAULT_TIMEOUT = 600

_MARKER = "__WEDDELL_RESULT__"
#: The id under which the given SMILES reaches the judge. The eye reads a
#: token without any of ``=#()[]`` as a reference id, so a plain SMILES such
#: as ``CCO`` handed over literally would be looked up and lost; handed over
#: as this id in a one-line pool of the child's own, every SMILES arrives.
_INPUT_ID = "weddelljudgeinput"
#: Crystal folders are never read here: these readings are reference-free.
_CRYSTAL_ENV = ("WEDDELL_CRYSTAL_DIR", "EYE_CCDC_DIR")
_NO_SMILES_FULL = ("no SMILES given: the checks that need the molecular graph "
                   "(SMILES topology and SMILES-exact geometry, stereo, "
                   "metal-donor bond loss, ...) were skipped")
_NO_SMILES_COVERAGE = ("no SMILES given: without the SMILES there is no "
                       "theoretical (Polya) isomer count, only the built "
                       "isomers are counted")


def _config_env_file(name: str) -> Path:
    """The shipped ``configs/<name>.env`` of a named judge configuration."""
    import delfin.weddell as _weddell
    return Path(_weddell.__file__).resolve().parent / "configs" / f"{name}.env"


def best_config() -> str:
    """The best judge configuration DELFIN ships -- the ONE place that names it.

    Every entry point that promises "the best WEDDELL" reads it here: the
    dashboard's WEDDELL CHECK and SORT FRAMES, and the agent's ``weddell_judge``
    tool by default (``config="best"``). ``delfin weddell`` on the command line
    keeps the judge as installed.

    Today it is ``best_2026_12``: the judge the MANTA/WEDDELL paper validated
    (``paper_2026``) plus the two checks after the paper that were measured
    better than it on crystal structures and built frames -- the polyhedron of a
    four-coordinate d8/d10 centre against its d-electron count
    (``WEDDELL2_DCOUNT_POLY``) and methyl groups read from the SMILES graph
    (``WEDDELL_METHYL_BY_GRAPH``) -- and two switches that leave every crystal
    finding as it is: one bond graph per frame shared by the checks
    (``WEDDELL2_FAST_PREFILTER``, same verdicts, faster) and plane fits that do
    not depend on the frame's orientation (``WEDDELL2_ORIENT_INVARIANT``).
    ``default`` leaves most of its checks off,
    only so that an unconfigured run stays byte-identical to the historical
    defaults; on the shipped examples ``paper_2026`` finds defects ``default``
    misses (a thiolate linear at the metal, H atoms 1.97 A from a non-bonded Se).

    RULE: a configuration -- including an optional check added after the paper
    (``WEDDELL2_*``, off by default) -- enters here only after it has been
    MEASURED better than the one it replaces (no more false alarms on the crystal
    structures, more real defects found), and then by changing this definition
    alone: no widget, no tool default and no test of an entry point has to
    follow. tests/test_weddell_judges_any_structure.py pins that.
    """
    return "best_2026_12"


def resolve_config(config: Optional[str] = "default") -> str:
    """The configuration *config* names: ``best`` is :func:`best_config`'s.

    An unknown name raises ``ValueError``.
    """
    name = str(config or "default").strip()
    if name not in CONFIGS:
        raise ValueError(f"unknown judge configuration {config!r}; "
                         f"choose one of {', '.join(CONFIGS)}")
    return best_config() if name == "best" else name


def config_env(config: str = "default") -> Dict[str, str]:
    """The environment a judge configuration adds to the child, as a dict.

    ``default`` adds nothing. Every other name reads the shipped
    ``configs/<name>.env`` (``NAME=VALUE`` lines; comments and empty
    values are skipped). ``best`` is the one :func:`best_config` names. An
    unknown name raises ``ValueError``.
    """
    name = resolve_config(config)
    if name == "default":
        return {}
    out: Dict[str, str] = {}
    for raw in _config_env_file(name).read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        if key.strip() and value.strip():
            out[key.strip()] = value.strip()
    return out


def _is_atom_row(parts: Sequence[str]) -> bool:
    if len(parts) < 4 or not parts[0][:1].isalpha():
        return False
    try:
        float(parts[1]), float(parts[2]), float(parts[3])
    except ValueError:
        return False
    return True


def xyz_frames(text: str) -> List[Tuple[str, List[str]]]:
    """The frames of an xyz text as ``[(comment, atom_rows), ...]``.

    A text that starts with an atom count is read block by block (count,
    comment, that many rows). A text of bare atom rows -- what the dashboard's
    box holds after an edit -- is one frame with an empty comment. Each row is
    ``"<symbol> <x> <y> <z>"``; anything else on a row is dropped.
    """
    lines = str(text or "").strip().splitlines()
    head = lines[0].split() if lines else []
    if not (len(head) == 1 and head[0].isdigit()):
        rows = [" ".join(p[:4]) for p in (ln.split() for ln in lines) if _is_atom_row(p)]
        return [("", rows)] if rows else []
    frames: List[Tuple[str, List[str]]] = []
    i = 0
    while i < len(lines):
        head = lines[i].split()
        if not (len(head) == 1 and head[0].isdigit()):
            i += 1
            continue
        n = int(head[0])
        comment = lines[i + 1].strip() if i + 1 < len(lines) else ""
        block = [ln.split() for ln in lines[i + 2:i + 2 + n]]
        rows = [" ".join(p[:4]) for p in block if _is_atom_row(p)]
        if n and len(rows) == n:
            frames.append((comment, rows))
        i += 2 + n
    return frames


def _xyz_block_text(comment: str, rows: Sequence[str]) -> str:
    return f"{len(rows)}\n{comment}\n" + "\n".join(rows) + "\n"


def _write_frames(folder: Path, frames: Sequence[Tuple[str, List[str]]], *,
                  one_file: bool) -> List[Path]:
    """The frames as xyz files in *folder*: one file per frame, or one ensemble file."""
    if one_file:
        target = folder / "ensemble.xyz"
        target.write_text("".join(_xyz_block_text(c, r) for c, r in frames),
                          encoding="utf-8")
        return [target]
    paths = []
    for k, (comment, rows) in enumerate(frames):
        target = folder / f"frame{k:05d}.xyz"
        target.write_text(_xyz_block_text(comment, rows), encoding="utf-8")
        paths.append(target)
    return paths


def _isomer_axis(gt: Any) -> Dict[str, Any]:
    if not isinstance(gt, dict):
        return {}
    keys = ("verdict", "n_frames", "n_built_distinct", "n_theory", "gap",
            "dedup_method", "metal", "cn", "donor_multiset", "geoms_considered",
            "n_theory_per_geom", "multi_metal", "error")
    return {k: gt[k] for k in keys if k in gt}


def compact_record(raw: Dict[str, Any], mode: str, symbols: Sequence[str] = (),
                   max_findings: Optional[int] = None) -> Dict[str, Any]:
    """The record a person or a model reads, from one raw judge answer.

    ``full``: realism_score, gate_score, n_findings, n_hard and the findings
    (type, where, detail, severity, hard, atoms and the atoms named as
    ``<symbol><zero-based index>``, the convention of ``where``), hard
    findings first, then by severity; ``max_findings`` keeps that many and
    says how many were left out. ``coverage``: the built isomers against the
    Polya count. Both carry the group-theoretic axis as ``isomers``.
    """
    if "error" in raw and len(raw) == 1:
        return {"error": raw["error"]}
    if mode == "coverage":
        return {"n_frames": raw.get("n_frames"),
                "n_distinct_coord_isomers": raw.get("n_distinct_coord_isomers"),
                "isomers": _isomer_axis(raw.get("group_theoretic"))}
    names = list(symbols)
    findings = []
    for f in raw.get("findings") or []:
        atoms = [int(a) for a in (f.get("atoms") or []) if isinstance(a, int)]
        findings.append({
            "type": f.get("type"), "where": f.get("where"),
            "detail": f.get("detail"), "severity": f.get("severity"),
            "hard": bool(f.get("hard")), "atoms": atoms,
            "atom_names": [f"{names[a]}{a}" if 0 <= a < len(names) else str(a)
                           for a in atoms],
        })
    findings.sort(key=lambda f: (not f["hard"], -float(f["severity"] or 0.0)))
    out: Dict[str, Any] = {
        "realism_score": raw.get("realism_score"),
        "gate_score": raw.get("gate_score"),
        "n_findings": raw.get("n_findings", len(findings)),
        "n_hard": raw.get("n_hard"),
        "n_atoms": raw.get("n_atoms"),
        "findings": findings,
        "isomers": _isomer_axis(raw.get("group_theoretic")),
    }
    if max_findings is not None and len(findings) > max_findings:
        out["findings"] = findings[:max(0, int(max_findings))]
        out["findings_not_shown"] = len(findings) - len(out["findings"])
    return out


#: What the judge child inherits: the system basics by name and the judge's
#: own knobs by prefix. Nothing else -- no API key or token reaches it.
_CHILD_ENV_NAMES = frozenset((
    "PATH", "HOME", "USER", "LOGNAME", "LANG", "LANGUAGE", "TZ", "TMPDIR", "TMP", "TEMP",
    "SYSTEMROOT", "COMSPEC", "LD_LIBRARY_PATH", "DYLD_LIBRARY_PATH", "CONDA_PREFIX",
    "OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "XTBPATH", "XTBHOME",
))
_CHILD_ENV_PREFIXES = ("LC_", "DELFIN_", "WEDDELL_", "WEDDELL2_", "EYE_", "XTB_", "CONF_", "COD_")
#: Crystal-reference knobs stay out (these readings are reference-free), and
#: so does any name shaped like a credential, even under a judge prefix.
_CHILD_ENV_DROP_PREFIXES = ("CSD_", "CCDC_", "CRYSTAL_")
_CREDENTIAL_PARTS = ("KEY", "TOKEN", "SECRET", "PASSWORD", "PASSWD", "CREDENTIAL", "AUTH")


def _child_may_inherit(name: str) -> bool:
    upper = name.upper()
    if name in _CRYSTAL_ENV or upper.startswith(_CHILD_ENV_DROP_PREFIXES):
        return False
    if any(part in upper for part in _CREDENTIAL_PARTS):
        return False
    return upper in _CHILD_ENV_NAMES or upper.startswith(_CHILD_ENV_PREFIXES)


def _judge_child_env(config: str) -> Dict[str, str]:
    from delfin.common.manta_build import HASH_SEED
    import delfin
    env = {k: v for k, v in os.environ.items() if _child_may_inherit(k)}
    env.update(config_env(config))
    env["PYTHONHASHSEED"] = HASH_SEED
    # The child judges with the same DELFIN as this process, not whichever
    # one the interpreter would find first.
    root = str(Path(delfin.__file__).resolve().parent.parent)
    env["PYTHONPATH"] = os.pathsep.join(
        [root] + [p for p in env.get("PYTHONPATH", "").split(os.pathsep) if p])
    return env


def _crystal_tables_used(env: Dict[str, str]) -> Dict[str, Any]:
    """The crystal-derived tables the judge child reads (its environment ``env``):
    shipped COD, the crystal-tables folder or a variable (docs/crystal_tables.md)."""
    try:
        from delfin.crystaltables import tables_provenance
        return tables_provenance(dict(env))
    except Exception as exc:  # noqa: BLE001 - the record never stops a reading
        return {"error": f"{type(exc).__name__}: {exc}"}


def _run_judge_child(request: Dict[str, Any], env: Dict[str, str],
                     timeout: Optional[float]) -> Tuple[List[Dict[str, Any]], Optional[str]]:
    """Run :func:`_child_main` in a fresh process group; ``(answers, error)``."""
    from delfin.common.manta_build import kill_process_group
    proc = subprocess.Popen(
        [sys.executable, "-m", "delfin.common.weddell_judge"],
        stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        text=True, env=env, start_new_session=True)
    try:
        out, err = proc.communicate(input=json.dumps(request), timeout=timeout)
    except subprocess.TimeoutExpired:
        kill_process_group(proc)
        return [], f"the judge was stopped after {timeout:g} s"
    for line in (out or "").splitlines():
        idx = line.find(_MARKER)
        if idx >= 0:
            return json.loads(line[idx + len(_MARKER):]), None
    tail = " | ".join((err or "").strip().splitlines()[-5:])
    return [], f"the judge ended without an answer (exit {proc.returncode}): {tail}"


def judge_xyz(xyz_text: str, smiles: Optional[str] = None, *, mode: str = "full",
              config: str = "default", frames: str = "first",
              timeout: Optional[float] = DEFAULT_TIMEOUT,
              max_findings: Optional[int] = None) -> Dict[str, Any]:
    """Judge xyz text with WEDDELL in a child process; a JSON-ready record.

    *mode* ``full`` judges each selected frame with the whole battery
    (*frames* ``first``: the first frame of the text; ``all``: every frame);
    ``coverage`` judges the whole text as one ensemble. *smiles* may be empty:
    then the checks that need the molecular graph are skipped and ``notes``
    says so. Never raises for bad input or a failing judge: the record then
    has ``error``.

    Record: ``{mode, config, smiles_given, n_frames, frames: [{index, label,
    ...compact full record}]}`` for ``full``, ``{mode, config, smiles_given,
    n_frames, coverage: {...}}`` for ``coverage``, plus ``notes``.
    """
    smiles = (smiles or "").strip() or None
    record: Dict[str, Any] = {"mode": mode, "config": config,
                              "smiles_given": smiles is not None, "notes": []}
    if mode not in MODES:
        record["error"] = f"unknown mode {mode!r}; choose one of {', '.join(MODES)}"
        return record
    try:
        # The record names the configuration that ran, not "best".
        record["config"] = config = resolve_config(config)
        env = _judge_child_env(config)
    except (ValueError, OSError) as exc:
        record["error"] = str(exc)
        return record
    record["crystal_tables"] = _crystal_tables_used(env)
    parsed = xyz_frames(xyz_text)
    record["n_frames"] = len(parsed)
    if not parsed:
        record["error"] = "no structure: the text holds no xyz frame"
        return record
    if smiles is None:
        record["notes"].append(_NO_SMILES_COVERAGE if mode == "coverage"
                               else _NO_SMILES_FULL)
    chosen = parsed if (mode == "coverage" or frames == "all") else parsed[:1]
    with tempfile.TemporaryDirectory(prefix="weddell_judge_") as tmp:
        paths = _write_frames(Path(tmp), chosen, one_file=(mode == "coverage"))
        token = None
        if smiles is not None:
            pool = Path(tmp) / "smiles_pool.txt"
            pool.write_text(f"{_INPUT_ID}|{smiles}\n", encoding="utf-8")
            env["EYE_SMILES_POOL"] = str(pool)
            token = _INPUT_ID
        request = {"mode": mode, "smiles": token, "files": [str(p) for p in paths]}
        try:
            answers, error = _run_judge_child(request, env, timeout)
        except Exception as exc:                       # noqa: BLE001 - reported
            answers, error = [], f"{type(exc).__name__}: {exc}"
    if error:
        record["error"] = error
        return record
    if mode == "coverage":
        record["coverage"] = compact_record(answers[0], "coverage")
        return record
    record["frames"] = [
        dict({"index": k, "label": comment},
             **compact_record(raw, "full", [r.split()[0] for r in rows], max_findings))
        for k, ((comment, rows), raw) in enumerate(zip(chosen, answers))]
    return record


def _child_main() -> int:
    """The child side: a JSON request on stdin, one marked JSON line out."""
    request = json.loads(sys.stdin.read())
    from delfin.weddell import eye
    judge_one = eye.coverage if request["mode"] == "coverage" else eye.full
    answers = []
    for path in request["files"]:
        try:
            answers.append(judge_one(path, request.get("smiles")))
        except Exception as exc:                       # noqa: BLE001 - reported
            answers.append({"error": f"{type(exc).__name__}: {exc}"})
    sys.stdout.write("\n" + _MARKER + json.dumps(answers, default=str) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(_child_main())
