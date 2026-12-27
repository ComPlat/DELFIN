"""RB1: one reproducibility bundle per scientific result.

``delfin repro export <result>`` writes a directory holding everything a
third party needs to arrive at the same number again — the inputs, the
DELFIN commit, the model/provider ids when a session manifest names them,
the program and package versions, the seeds and settings, the recorded
commands, and every stored file with its sha256 — as one RO-Crate-style
JSON-LD manifest (``ro-crate-metadata.json``) beside the files themselves.

``delfin repro run <bundle>`` re-runs the recorded command into a scratch
copy of the bundle's inputs and compares the new output against the
stored one within a stated tolerance, with run_replay's three verdicts
per field (match / differs / unavailable); an unavailable field blocks
``reproduced`` rather than counting as agreement.

**One recorder, not two.** Every fact about the run comes from the
provenance record the run already left (``delfin.provenance_record``);
this module wraps that record, adds the result values and the file
listing, and copies no field by re-deriving it somewhere else. A field
the record does not hold is ``provenance_missing``, never guessed.

**One redactor.** Every text stored in a bundle passes through
``delfin.agent.bug_report.redact_for_report`` (the one redactor that
raises rather than returning unchecked text), extended with removal of
home paths / account / host names detected by
``output_guard.home_paths_in``. Stored files are therefore redacted
copies, and each ``sha256`` in the manifest describes the STORED bytes —
which is what makes tamper detection exact: edit a stored file and its
hash stops matching the manifest. The finished bundle is rescanned
(``scan_bundle``) at export and before every re-run; a bundle that fails
cannot be exported and cannot be re-run. The unredacted original stays
where it was: nothing here overwrites the source run.

A bundle's manifest is untrusted input (a received bundle, or one edited
after export). ``run`` therefore re-runs only a plain calculation command
that ``delfin.repro_command`` admits — installed xtb/crest/orca, the
calculation policy's limits, no shell, a scrubbed environment — and
compares against values re-derived from the stored files, never against
the manifest's own claims. The tolerance is this module's, not the
manifest's.
"""
from __future__ import annotations

import json
import logging
import os
import re
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

from delfin.cluster_bench.provenance import cbatch_sha256_file
from delfin.provenance_record import MISSING, PROVENANCE_FILE, read_record

logger = logging.getLogger(__name__)

#: Schema of a reproducibility bundle manifest; a reader refuses a bundle
#: whose ``schema_version`` it does not know.
SCHEMA_VERSION = "1"
BUNDLE_SCHEMA = f"delfin-repro/{SCHEMA_VERSION}"

#: File name of the manifest inside a bundle directory (the RO-Crate id).
ROCRATE_ID = "ro-crate-metadata.json"
ROCRATE_CONFORMS_TO = "https://w3id.org/ro/crate/1.1"

#: Suffixes whose text is read for comparable result values.
_VALUE_SUFFIXES = (".out", ".txt", ".log", ".hlog", ".xml", ".xyz", ".hess")
#: Suffixes treated as binary: scanned for leaks, copied byte-for-byte.
_BINARY_SUFFIXES = (".trj", ".gbw", ".bin", ".npy", ".chk")

#: Energy tolerance for the run comparison, in Hartree; stated per bundle
#: so a reader sees what "within tolerance" meant for a given bundle.
DEFAULT_TOL_EH = 1e-5

#: Text files above this size are refused rather than scanned half-read
#: (the scan is the gate; a size cap that skips it would pass by silence).
_MAX_SCAN_BYTES = 256 * 1024 * 1024

#: Most files, and most bytes in all, one bundle (or one exported run) may
#: hold: the scan reads every file through the regex redactor, so the
#: bound on its work is a bound on the bundle.
_MAX_FILES = 5000
_MAX_TOTAL_BYTES = 2 * 1024 * 1024 * 1024

#: Wall-time cap for one re-run, seconds.
_RUN_TIMEOUT_S = 1800

_MATCH, _DIFFERS, _UNAVAILABLE = "match", "differs", "unavailable"

_XTB_ENERGY_RE = re.compile(r"TOTAL ENERGY\s+(-?\d+\.\d+)\s+Eh")


def _iso_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _rel(path: Path, root: Path) -> str:
    """Path relative to the bundle/run root; a tail, never an absolute path."""
    try:
        return str(path.resolve().relative_to(root.resolve()))
    except ValueError:
        parts = path.resolve().parts
        return "/".join(parts[-3:]) if len(parts) >= 3 else path.name


def _plain_name(text: str) -> str:
    """A manifest- or disk-derived name safe to print: control chars gone.

    A bundle is untrusted input (a received bundle doubly so); a file name
    can carry a terminal escape (ESC, an OSC 52, a CR that forges the
    line) which reaches the operator's terminal through ``Report.format``
    or a ``scan FINDING`` line. ``delfin.agent.repl_render.strip_control``
    is the repo's one stripper for exactly this class (session_messages
    uses it for the same reason); the printable-only fallback keeps the
    refusal fail-closed — a stripper that cannot run still strips.
    """
    try:
        from delfin.agent.repl_render import strip_control
        text = strip_control(str(text))
    except Exception:
        text = "".join(c for c in str(text) if c.isprintable())
    # strip_control keeps tab and newline (right for prose, wrong for a
    # name: a newline in a stored path forges a whole report line such as
    # "reproduced: True"), and it does not cover the C1 range, where
    # U+009B is a one-character CSI. Every remaining one goes too.
    return "".join(c for c in text if not _is_control(c))


def _is_control(c: str) -> bool:
    o = ord(c)
    return o < 32 or 0x7F <= o <= 0x9F


def _name_has_control(text: str) -> bool:
    """True when ``text`` carries a C0/C1 control or DEL a name must not hold."""
    return any(_is_control(c) for c in text)


# ---------------------------------------------------------------------------
# result values
# ---------------------------------------------------------------------------

def key_values(text: str) -> dict:
    """Named values a re-run can compare, read from output text.

    ORCA's final single-point energy (via ``delfin.energies``, the same
    reader the dashboards use) and xtb's ``TOTAL ENERGY ... Eh`` line
    (the pattern ``delfin.agent.energy_profile`` already uses). A value
    the text does not carry is absent from the dict; a bundle with no
    values has nothing comparable, and ``run`` says so.
    """
    from delfin.energies import electronic_energy_in_text

    vals: dict[str, float] = {}
    eh = electronic_energy_in_text(text, "<bundle>")
    if eh is not None:
        vals["electronic_energy_eh"] = eh
    m = _XTB_ENERGY_RE.search(text)
    if m:
        vals["xtb_total_energy_eh"] = float(m.group(1))
    return vals


# ---------------------------------------------------------------------------
# the one redactor, plus identity removal
# ---------------------------------------------------------------------------

def bundle_identity_hits(text: str) -> list[str]:
    """Home paths / account / host names in ``text`` (fail closed).

    Uses the ONE identity reader — ``api_client._identity_for_commit_texts``,
    which ``search_sources._identity`` also delegates to so that the
    commit-text rule, the search-query rule and this one agree on who the
    user is — plus ``output_guard.home_paths_in``, the detector
    ``search_sources._identity_hits`` itself starts from.

    NOT ``search_sources._identity_hits`` wholesale: beyond the identity
    shapes it also removes bare ``dir/file`` tokens, file names with an
    extension and SMILES, which is right for a web-search query (they buy
    nothing there) and wrong for a bundle, whose payload IS files named
    ``mol.xyz`` and a manifest listing them. A lookup that raises becomes
    ``RedactionFailed``, never an empty list (the same fix ``_identity``
    records in its docstring).
    """
    from delfin.agent.bug_report import RedactionFailed
    from delfin.agent.output_guard import home_paths_in

    try:
        from delfin.agent.api_client import _identity_for_commit_texts
        who = dict(_identity_for_commit_texts())
    except Exception as exc:
        raise RedactionFailed(
            f"the identity lookup raised {type(exc).__name__}") from exc
    return home_paths_in(str(text or ""), home=who.get("home", ""),
                         account=who.get("account", ""),
                         host=who.get("host", ""))


def redact_for_bundle(text: str) -> str:
    """``text`` safe for a public bundle: credentials + identity removed.

    The one redactor first (``redact_for_report``; raises on any failure,
    which the caller must not swallow), then every hit of
    :func:`bundle_identity_hits` is replaced by a placeholder.
    """
    from delfin.agent.bug_report import redact_for_report

    guarded, _ = redact_for_report(text)
    for hit in bundle_identity_hits(guarded):
        guarded = guarded.replace(hit, "[redacted:identity]")
    return guarded


def scan_text(text: str) -> list[str]:
    """Every reason ``text`` must not go into a public bundle (fail closed).

    An empty list means every check actually ran and found nothing: a
    redactor that raises is a finding, never a pass.
    """
    from delfin.agent.bug_report import redact_for_report

    try:
        guarded, count = redact_for_report(text)
    except Exception as exc:  # any failure mode: a finding, never a pass
        return [f"redactor failed: {type(exc).__name__}: {exc}"]
    findings: list[str] = []
    if count:
        findings.append(f"credential redaction fired {count}x")
    try:
        hits = bundle_identity_hits(guarded)
    except Exception as exc:
        return [f"identity scan failed: {type(exc).__name__}: {exc}"]
    if hits:
        findings.append("home/account/host text present")
    # Machine-independent backstop: a /home-style path is a leak wherever
    # the bundle travels, even if it names another machine.
    if re.search(r"(?:^|\s)/(?:home|Users|pfs)/", guarded):
        findings.append("absolute home-style path in text")
    return findings


# ---------------------------------------------------------------------------
# export
# ---------------------------------------------------------------------------

def _store_file(src: Path, dst: Path, bundle: Path) -> dict:
    """Copy ``src`` into the bundle as ``dst``, redacted for text files.

    Returns the manifest entry (relative name + sha256 of the STORED
    bytes + readable values). Raises RuntimeError when a file cannot be
    made safe (binary file carrying a leak, oversize, unreadable) —
    export is all-or-nothing.
    """
    rel_path = dst.relative_to(bundle).as_posix()
    # Single choke point at export: a stored name carrying ESC, OSC 52, CR
    # or a newline is refused before anything is written — the manifest
    # entry, the directory listing and every printed finding derive from it.
    if any(_name_has_control(part) for part in rel_path.split("/")):
        raise RuntimeError(
            f"{_plain_name(rel_path)!r}: the stored name carries a terminal "
            f"control character; refusing to store it")
    # A link is refused rather than followed: its target's bytes would be
    # stored under the link's name, and the target may sit outside the run.
    if src.is_symlink():
        raise RuntimeError(f"{_plain_name(src.name)}: is a symbolic link; "
                           f"refusing to store what it points at")
    dst.parent.mkdir(parents=True, exist_ok=True)
    size = src.stat().st_size
    if size > _MAX_SCAN_BYTES:
        raise RuntimeError(f"{src.name}: {size} bytes exceeds the "
                           f"{_MAX_SCAN_BYTES}-byte scan cap; refusing")
    if src.suffix.lower() in _BINARY_SUFFIXES:
        findings = scan_text(src.read_bytes().decode("utf-8", errors="replace"))
        if findings:
            raise RuntimeError(f"{src.name}: {'; '.join(findings)}")
        shutil.copy2(src, dst)
    else:
        try:
            text = src.read_text(encoding="utf-8", errors="replace")
        except OSError as exc:
            raise RuntimeError(f"{src.name}: unreadable ({exc})") from exc
        guarded = redact_for_bundle(text)
        findings = scan_text(guarded)
        if findings:  # redaction could not make it clean
            raise RuntimeError(f"{src.name}: {'; '.join(findings)}")
        dst.write_text(guarded, encoding="utf-8")
    # Path as the manifest and a reader address it: relative to the bundle
    # root ("inputs/sub/mol.xyz", "outputs/output.out"), so run_bundle's
    # `root / path` is exact and two inputs sharing a basename stay apart.
    entry: dict = {"path": rel_path,
                   "sha256": cbatch_sha256_file(dst)}
    if dst.suffix.lower() in _VALUE_SUFFIXES:
        vals = key_values(dst.read_text(encoding="utf-8", errors="replace"))
        if vals:
            entry["values"] = vals
    return entry


def agent_provenance(manifest_path: str | Path | None) -> dict:
    """Model id, provider id and seeds from a session run manifest.

    Reuses ``run_manifest.read`` — the agent run already records these;
    nothing here re-derives them. Without a manifest (a calculation
    nobody set up through an agent session) every field is
    ``provenance_missing``: a bundle is not allowed to look more
    complete than what it was made from.
    """
    out = {"model_id": MISSING, "model_id_source": MISSING,
           "provider": MISSING, "seed": MISSING, "sampling_source": MISSING}
    if not manifest_path:
        return out
    from delfin.agent.run_manifest import read

    data = read(manifest_path)
    if not data:
        return out
    model = data.get("model")
    if not isinstance(model, dict):
        return out
    for src_key, dst_key in (("id", "model_id"), ("id_source", "model_id_source"),
                             ("provider", "provider"), ("seed", "seed"),
                             ("sampling_source", "sampling_source")):
        v = model.get(src_key)
        if v is not None:
            out[dst_key] = v
    return out


def control_settings(bundle: Path) -> dict:
    """Key=value settings from the bundle's stored CONTROL.txt.

    These are the settings that decide the calculation (method, charge,
    multiplicity, solvent, any seed the CONTROL names); read AFTER the
    file was stored redacted, so what the bundle shows is what it holds.
    """
    ctrl = bundle / "inputs" / "CONTROL.txt"
    out: dict[str, str] = {}
    if not ctrl.is_file():
        return out
    for line in ctrl.read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.strip()
        if "=" in line and not line.startswith(("-", "#")):
            k, _, v = line.partition("=")
            if k.strip():
                out[k.strip()] = v.strip()
    return out


def _recorded_command(record: dict) -> str:
    """The run's recorded command, redacted, or provenance_missing.

    From the provenance record's submit_command (the script the run left
    behind), redacted for the bundle; never constructed from a guess.
    """
    cmd = (record.get("submit_command") or {}).get("command")
    if not cmd or cmd == MISSING:
        return MISSING
    return redact_for_bundle(cmd)


def _inside_run(run_root: Path, rel: str) -> Path:
    """``run_root / rel``, refused unless it stays inside the run folder.

    The path comes from the run's PROVENANCE.json, which is a file like any
    other: an absolute path, a ``..`` or a symbolic link anywhere along the
    way (a linked parent directory, not only the file) would copy a file
    from outside the run into a bundle meant for other people.
    """
    parts = Path(rel).parts
    if not rel or Path(rel).is_absolute() or ".." in parts:
        raise RuntimeError(f"input path {_plain_name(rel)!r} leaves the run "
                           "folder; refusing to export it")
    here = run_root
    for part in parts:
        here = here / part
        if here.is_symlink():
            raise RuntimeError(f"input path {_plain_name(rel)!r} runs "
                               "through a symbolic link; refusing to export it")
    try:
        here.resolve().relative_to(run_root.resolve())
    except (OSError, RuntimeError, ValueError):
        raise RuntimeError(f"input path {_plain_name(rel)!r} does not resolve "
                           "inside the run folder; refusing to export it") from None
    return here


def export_bundle(result_dir: str | Path, bundle_dir: str | Path, *,
                  manifest: str | Path | None = None) -> Path:
    """Write one reproducibility bundle for the run in ``result_dir``.

    The bundle directory holds ``ro-crate-metadata.json``, the run's
    inputs under ``inputs/`` and its outputs under ``outputs/``. Nothing
    in ``result_dir`` is modified. Never overwrites an existing bundle.
    Raises FileNotFoundError (no provenance record), FileExistsError or
    RuntimeError (a file could not be made safe); the finished bundle is
    scanned before the function returns and removed when the scan fails.
    """
    run_root = Path(result_dir).resolve()
    record = read_record(run_root)  # raises FileNotFoundError without PROVENANCE.json

    bundle = Path(bundle_dir).resolve()
    if bundle.exists():
        raise FileExistsError(f"bundle already exists: {_rel(bundle, bundle.parent)}")
    bundle.mkdir(parents=True)

    try:
        inputs_dir = bundle / "inputs"
        outs_dir = bundle / "outputs"
        inputs_dir.mkdir()
        outs_dir.mkdir()

        input_entries: list[dict] = []
        input_names: set[str] = set()
        for ent in record.get("input_files", []):
            if not isinstance(ent, dict):
                continue
            src = _inside_run(run_root, str(ent.get("path", "")))
            if not src.is_file():
                continue
            rel = src.relative_to(run_root).as_posix()
            if "\\" in rel or _name_has_control(rel):
                raise RuntimeError(f"input path {_plain_name(rel)!r} carries "
                                   "a character no bundle path may hold; "
                                   "refusing to export it")
            if rel in input_names:
                raise RuntimeError(
                    f"two inputs would be stored at inputs/{_plain_name(rel)}; "
                    "refusing to overwrite one with the other")
            stored = _store_file(src, inputs_dir / rel, bundle)
            stored["original_sha256"] = ent.get("sha256")
            input_entries.append(stored)
            input_names.add(rel)

        output_entries: list[dict] = []
        # Outputs are the run root's top-level files; an input in a
        # subdirectory does not make a top-level file of the same basename
        # an output.
        skip = {name for name in input_names if "/" not in name} | {
            PROVENANCE_FILE, "DELFIN_Data.json"}
        listed = sorted(run_root.iterdir())
        if len(listed) > _MAX_FILES:
            raise RuntimeError(f"the run folder holds {len(listed)} entries; "
                               f"at most {_MAX_FILES} are exported")
        for p in listed:
            if p.name in skip or not (p.is_file() or p.is_symlink()):
                continue
            output_entries.append(_store_file(p, outs_dir / p.name, bundle))
        total = sum((bundle / e["path"]).stat().st_size
                    for e in input_entries + output_entries)
        if total > _MAX_TOTAL_BYTES:
            raise RuntimeError(f"the bundle would hold {total} bytes; at most "
                               f"{_MAX_TOTAL_BYTES} are exported")

        crate = {
            "@context": {"@vocab": "https://schema.org/",
                         "delfin": "https://github.com/ComPlat/DELFIN/"},
            "@graph": [
                {"@id": ROCRATE_ID, "@type": "CreativeWork",
                 "conformsTo": {"@id": ROCRATE_CONFORMS_TO},
                 "about": {"@id": "./"}},
                {"@id": "./", "@type": ["Dataset", "CreativeWork"],
                 "name": "delfin repro bundle",
                 "hasPart": [{"@id": e["path"]} for e in input_entries]
                             + [{"@id": e["path"]} for e in output_entries]},
            ],
            "schema_version": BUNDLE_SCHEMA,
            "created": _iso_now(),
            "note": ("stored files are redacted copies; every sha256 "
                     "describes the stored bytes"),
            "inputs": [{"path": e["path"], "sha256": e["sha256"],
                        "original_sha256": e["original_sha256"]}
                       for e in input_entries],
            "delfin": {"commit": (record.get("delfin") or {}).get("commit", MISSING),
                       "dirty": (record.get("delfin") or {}).get("dirty", MISSING)},
            "agent": agent_provenance(manifest),
            "software": {
                "program": record.get("program", MISSING),
                "program_version": record.get("program_version", MISSING),
                "python_packages": record.get("python_packages", {}),
            },
            "settings": {"control": {},
                         "record_result_type":
                             (record.get("result") or {}).get("type", MISSING),
                         "structure_origin": record.get("structure_origin", {})},
            "commands": [_recorded_command(record)],
            "outputs": output_entries,
            "tolerances": {"energy_eh": DEFAULT_TOL_EH},
            "provenance_record": record,
        }
        crate["settings"]["control"] = control_settings(bundle)

        body = json.dumps(crate, indent=2, sort_keys=True, ensure_ascii=False)
        safe = redact_for_bundle(body)
        findings = scan_text(safe)
        if findings:
            raise RuntimeError("; ".join(findings))
        (bundle / ROCRATE_ID).write_text(safe + "\n", encoding="utf-8")

        findings = scan_bundle(bundle)
        if findings:
            raise RuntimeError("; ".join(findings))
    except BaseException:
        # BaseException, not Exception: an interrupt mid-export would
        # otherwise leave a half bundle that blocks every later export to
        # the same path (export refuses an existing directory).
        shutil.rmtree(bundle, ignore_errors=True)
        raise
    return bundle


# ---------------------------------------------------------------------------
# the redaction scan, over a finished bundle
# ---------------------------------------------------------------------------

def scan_bundle(bundle: str | Path) -> list[str]:
    """Every redaction finding across a bundle's texts; [] only when clean.

    Scans the manifest and every file under inputs/ and outputs/, nested
    ones included. Fail-closed: a missing/oversize/unreadable file, an
    oversize manifest and a symbolic link are each a finding.
    """
    root = Path(bundle)
    if not root.is_dir():
        return ["bundle directory not found"]
    findings: list[str] = []
    manifest = root / ROCRATE_ID
    if not manifest.is_file():
        return ["manifest missing"]
    try:
        if manifest.stat().st_size > _MAX_SCAN_BYTES:
            findings.append(f"{ROCRATE_ID}: exceeds scan cap")
        else:
            findings += [f"{ROCRATE_ID}: {f}" for f in scan_text(
                manifest.read_text(encoding="utf-8", errors="replace"))]
    except OSError as exc:
        findings.append(f"{ROCRATE_ID}: unreadable ({exc})")
    seen_files = 0
    seen_bytes = 0
    for sub in ("inputs", "outputs"):
        d = root / sub
        if not d.is_dir():
            findings.append(f"{sub}/ missing")
            continue
        # Nested too: a received bundle is not trusted to be flat, and a
        # leak two levels down passes a top-level walk.
        for f in sorted(d.rglob("*")):
            rel = f.relative_to(root)
            # A link would be scanned, copied and run as its target, which
            # may sit outside the bundle: refused, never followed.
            if f.is_symlink():
                findings.append(f"{_plain_name(rel)}: symbolic link")
                continue
            if not f.is_file():
                continue
            seen_files += 1
            seen_bytes += f.stat().st_size
            if seen_files > _MAX_FILES or seen_bytes > _MAX_TOTAL_BYTES:
                findings.append(f"bundle exceeds {_MAX_FILES} files or "
                                f"{_MAX_TOTAL_BYTES} bytes; not scanned further")
                return findings
            if f.stat().st_size > _MAX_SCAN_BYTES:
                findings.append(f"{_plain_name(rel)}: exceeds scan cap")
                continue
            try:
                # The same decoder export used: binary files were scanned
                # from read_bytes().decode(errors="replace"), so the
                # post-export rescan must read them identically
                # — two decoders can disagree on invalid UTF-8, and a
                # bundle export passed would then be removed by its own
                # rescan (conservative, but self-contradictory).
                if f.suffix.lower() in _BINARY_SUFFIXES:
                    text = f.read_bytes().decode("utf-8", errors="replace")
                else:
                    text = f.read_text(encoding="utf-8", errors="replace")
            except OSError as exc:
                findings.append(f"{_plain_name(rel)}: unreadable ({exc})")
                continue
            findings += [f"{_plain_name(rel)}: {x}" for x in scan_text(text)]
    return findings


# ---------------------------------------------------------------------------
# run + compare
# ---------------------------------------------------------------------------

class Report:
    """The result of re-running a bundle. Verdicts mirror run_replay."""

    def __init__(self, bundle: str, schema: str = BUNDLE_SCHEMA):
        self.schema = schema
        self.bundle = bundle
        self.checks: list[dict] = []
        self.notes: list[str] = []

    def check(self, name: str, verdict: str, stored=None, now=None,
              note: str = "") -> None:
        self.checks.append({"name": name, "verdict": verdict,
                            "stored": stored, "now": now, "note": note})

    def reproduced(self) -> bool:
        """True only when something was compared and nothing differs and
        nothing that was claimed is unavailable (run_replay's rule)."""
        compared = False
        for c in self.checks:
            if c["verdict"] == _DIFFERS:
                return False
            if c["verdict"] == _MATCH:
                compared = True
            if (c["verdict"] == _UNAVAILABLE and c["stored"] is not None
                    and c["stored"] != MISSING):
                return False
        return compared

    def format(self) -> str:
        lines = [f"bundle: {_plain_name(_rel(Path(self.bundle), Path(self.bundle).parent))}",
                 f"reproduced: {self.reproduced()}"]
        for c in self.checks:
            lines.append(f"  {_plain_name(c['name'])}: {c['verdict']}"
                         + (f" ({_plain_name(c['note'])})" if c["note"] else ""))
        for n in self.notes:
            lines.append(f"  note: {_plain_name(n)}")
        return "\n".join(lines)


def _manifest_rel(key: str, path: object) -> str | None:
    """``path`` as a safe path under ``<key>/``, or None.

    Inputs keep their run-relative directory part (two inputs sharing a
    basename must not collide), so nested paths under ``inputs/`` are
    valid; an absolute path, a ``..``/``.``/empty part, a backslash or a
    control character is not, and neither is a path outside ``<key>/``.
    """
    if not isinstance(path, str) or "\\" in path or _name_has_control(path):
        return None
    head, sep, rest = path.partition("/")
    if head != key or not sep or not rest:
        return None
    parts = rest.split("/")
    if any(p in ("", ".", "..") for p in parts):
        return None
    return rest


def _entries(crate: dict, key: str) -> list[dict]:
    """The manifest's ``inputs``/``outputs`` entries, each confined.

    A path must name one plain file under ``inputs/`` or ``outputs/`` of
    the bundle (nested inputs keep their directory part): an absolute
    path, a ``..``, a backslash or a control character would let the
    integrity loop read and hash a file outside the bundle (an existence
    and content oracle) or print an escape. Raises ValueError, so the
    bundle is refused before anything reads it.
    """
    rows = crate.get(key) or []
    if not isinstance(rows, list):
        raise ValueError(f"manifest {key} is not a list")
    out: list[dict] = []
    for row in rows:
        path = row.get("path") if isinstance(row, dict) else None
        if _manifest_rel(key, path) is None:
            raise ValueError(f"manifest {key} path "
                             f"{_plain_name(str(path))!r} is not a file "
                             f"under {key}/ of the bundle")
        out.append(row)
    return out


def load_bundle(bundle: str | Path) -> dict:
    """Read and sanity-check a bundle directory; raises when it is not one.

    A bundle whose own redaction scan does not pass, or whose manifest
    names a path outside it, is not trustworthy evidence of anything —
    refuse before comparing against it.
    """
    root = Path(bundle).resolve()
    shown = _plain_name(root.name)
    manifest = root / ROCRATE_ID
    if not manifest.is_file():
        raise FileNotFoundError(f"no {ROCRATE_ID} in {shown}")
    if manifest.stat().st_size > _MAX_SCAN_BYTES:
        raise ValueError(f"{ROCRATE_ID} exceeds the {_MAX_SCAN_BYTES}-byte cap")
    data = json.loads(manifest.read_text(encoding="utf-8"))
    if not isinstance(data, dict) or data.get("schema_version") != BUNDLE_SCHEMA:
        raise ValueError(f"not a {BUNDLE_SCHEMA} bundle: {shown}")
    data["inputs"] = _entries(data, "inputs")
    data["outputs"] = _entries(data, "outputs")
    findings = scan_bundle(root)
    if findings:
        raise ValueError("bundle fails its redaction scan: "
                         + "; ".join(findings[:5]))
    return {"root": root, "crate": data}


def run_bundle(bundle: str | Path, *, work_dir: str | Path | None = None,
               announce=None, resolve_program=None,
               uncaged: bool = False) -> Report:
    """Re-run a bundle's recorded command and compare to the stored outputs.

    Order, each step a gate for the next:

    1. integrity: every stored input and output must match its recorded
       sha256. Any mismatch or missing file ends the run here, before
       anything executes: a tampered input would be run, a tampered output
       would be compared against.
    2. reference: the values compared against are re-derived from the
       STORED output files, never taken from the manifest. A manifest whose
       ``values`` disagree with its own stored file is reported as differs
       and nothing runs.
    3. command: only a plain calculation command that ``repro_command``
       admits (installed xtb/orca, calculation policy, input rules, no
       shell) runs, with a scrubbed environment, bounded threads and wall
       time, inside the Landlock cage. Any other recorded text is refused
       and nothing runs. Where the host has no cage nothing runs unless
       ``uncaged`` is set; the run is then announced as unconfined.
    4. comparison: match / differs / unavailable per value; a claimed value
       that cannot be re-derived blocks ``reproduced()``.

    ``announce`` is called with the command before it runs (the CLI prints
    it). ``resolve_program`` replaces ``calc_policy.trusted_program`` for
    finding the installed program (tests point it at a stand-in).
    """
    from delfin import repro_command

    loaded = load_bundle(bundle)
    root, crate = loaded["root"], loaded["crate"]
    report = Report(str(root))
    inputs, outputs = crate["inputs"], crate["outputs"]

    for kind, rows in (("input", inputs), ("output", outputs)):
        for row in rows:
            p = root / row["path"]
            name = f"stored:{_manifest_rel(kind + 's', row['path'])}"
            if not p.is_file():
                report.check(name, _UNAVAILABLE, stored=row.get("sha256"),
                             note=f"stored {kind} file missing")
            elif cbatch_sha256_file(p) != row.get("sha256"):
                report.check(name, _DIFFERS, stored=row.get("sha256"),
                             note=f"stored {kind} no longer matches its "
                                  "recorded sha256 (bundle was tampered with)")
    if report.checks:
        report.notes.append("integrity failed: nothing was run")
        return report

    # The reference values, from the stored files themselves.
    reference: dict[str, dict] = {}
    for row in outputs:
        p = root / row["path"]
        if p.suffix.lower() not in _VALUE_SUFFIXES:
            continue
        derived = key_values(p.read_text(encoding="utf-8", errors="replace"))
        claimed = row.get("values") or {}
        if claimed and claimed != derived:
            report.check(f"stored:{p.name}", _DIFFERS, stored=claimed,
                         now=derived, note="the manifest's values disagree "
                         "with the stored file they claim to come from")
        if derived:
            reference[p.name] = derived
    if report.checks:
        report.notes.append("manifest values forged or stale: nothing was run")
        return report
    if not reference:
        report.notes.append("bundle stores no comparable result value; a "
                            "hash-only match would prove reproduction of "
                            "nothing")

    command = next((c for c in (crate.get("commands") or [])
                    if c and c != MISSING), None)
    if command is None:
        report.check("command", _UNAVAILABLE, stored=MISSING,
                     note="bundle records no runnable command")
        return report
    try:
        plan = repro_command.parse(command)
    except repro_command.CommandRefused as exc:
        report.check("command", _UNAVAILABLE, stored="refused",
                     note=f"refused, nothing was run: {exc}")
        return report

    scratch = Path(work_dir) if work_dir else Path(tempfile.mkdtemp(prefix="delfin-repro-"))
    try:
        _rerun_into(report, root, inputs, outputs, plan, scratch, reference,
                    announce=announce, resolve_program=resolve_program,
                    uncaged=uncaged)
    finally:
        if not work_dir:
            # The default scratch is ours: removed when the run ends, on
            # every path (refusal, timeout and launch failure included), so
            # repeated runs do not accumulate directories. A --work-dir the
            # operator passed is theirs: left in place.
            shutil.rmtree(scratch, ignore_errors=True)
    return report


def _open_new(path: Path):
    """``path`` opened for writing, a link in its place removed first and
    O_NOFOLLOW kept, so a redirection never writes through a link."""
    if path.is_symlink():
        path.unlink()
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC
                 | getattr(os, "O_NOFOLLOW", 0), 0o600)
    return os.fdopen(fd, "w", encoding="utf-8")


def _rerun_into(report: Report, root: Path, inputs: list, outputs: list,
                plan, scratch: Path, reference: dict, *, announce=None,
                resolve_program=None, uncaged: bool = False) -> None:
    """Copy the inputs into ``scratch``, run ``plan`` there, add checks."""
    from delfin import repro_command

    scratch.mkdir(parents=True, exist_ok=True)
    for row in inputs:
        src = root / row["path"]
        rel = _manifest_rel("inputs", row["path"])
        dst = scratch / rel
        # A --work-dir may hold a link where the input's directory goes:
        # removed, never followed, so a copy cannot land outside scratch.
        parent = scratch
        for part in Path(rel).parts[:-1]:
            parent = parent / part
            if parent.is_symlink() or parent.is_file():
                parent.unlink()
            parent.mkdir(exist_ok=True)
        # A --work-dir may hold a link of the same name: removed, never
        # followed. The copy is 0600: no bundle file is executable, so an
        # input naming ``./evil.sh`` finds nothing to run.
        if dst.is_symlink() or dst.exists():
            dst.unlink()
        fd = os.open(dst, os.O_WRONLY | os.O_CREAT | os.O_EXCL
                     | getattr(os, "O_NOFOLLOW", 0), 0o600)
        with os.fdopen(fd, "wb") as fh, open(src, "rb") as sf:
            shutil.copyfileobj(sf, fh)

    # A work-dir the operator passed can hold a STALE copy of a claimed
    # output from an earlier run: a command that writes nothing would be
    # compared against it and reported as reproduced. Every claimed output
    # is cleared before the command runs, so the verdict can only come
    # from what this run wrote.
    for row in outputs:
        stale = scratch / Path(row["path"]).name
        if stale.is_symlink() or stale.is_file():
            stale.unlink()

    try:
        argv, env = repro_command.admit(
            plan, scratch, untrusted=(root,), resolve_program=resolve_program,
            wall_s=_RUN_TIMEOUT_S, uncaged=uncaged)
    except repro_command.CommandRefused as exc:
        report.check("command", _UNAVAILABLE, stored="refused",
                     note=f"refused, nothing was run: {exc}")
        return
    if announce is not None:
        if repro_command.cage_kind() != "landlock":
            announce("WARNING: no process cage on this host; the bundle's "
                     "inputs run unconfined as this user (--uncaged)")
        announce(f"re-running in a scratch copy: {_plain_name(plan.text)}")

    out_f = err_f = None
    try:
        out_f = _open_new(scratch / plan.stdout) if plan.stdout else None
        if plan.stderr == "/dev/null":
            err_target = subprocess.DEVNULL
        elif plan.stderr:
            err_f = _open_new(scratch / plan.stderr)
            err_target = err_f
        else:
            err_target = subprocess.PIPE
        proc = subprocess.run(argv, cwd=scratch, env=env, shell=False,
                              stdin=subprocess.DEVNULL,
                              stdout=out_f if out_f else subprocess.PIPE,
                              stderr=err_target, timeout=_RUN_TIMEOUT_S)
    except subprocess.TimeoutExpired:
        report.check("rerun", _DIFFERS, note=f"timed out after {_RUN_TIMEOUT_S} s")
        return
    except OSError as exc:
        report.check("rerun", _UNAVAILABLE,
                     note=f"could not run: {type(exc).__name__}: {exc}")
        return
    finally:
        for f in (out_f, err_f):
            if f is not None:
                f.close()

    tol = DEFAULT_TOL_EH
    n_values = sum(len(v) for v in reference.values())
    # Compare per stored output, by its own name: the re-run's file is the
    # one the command was recorded to write. A value the stored file holds
    # for a file the re-run never wrote is UNAVAILABLE — a check that could
    # not run — and blocks, exactly like run_replay treats it.
    for name, vals in sorted(reference.items()):
        now_file = scratch / name
        now_vals: dict[str, float] = {}
        if now_file.is_file():
            now_vals = key_values(
                now_file.read_text(encoding="utf-8", errors="replace"))
        for key, stored in sorted(vals.items()):
            check_name = name if n_values <= 1 else f"{name}:{key}"
            now = now_vals.get(key)
            if not now_file.is_file():
                report.check(
                    check_name, _UNAVAILABLE, stored=stored,
                    note=f"command exited {proc.returncode}, wrote no {name}")
            elif now is None:
                report.check(check_name, _UNAVAILABLE, stored=stored,
                             note=f"value not present in re-run {name}")
            elif abs(now - stored) <= tol:
                report.check(check_name, _MATCH, stored=stored, now=now,
                             note=f"within {tol:g} Eh")
            else:
                report.check(check_name, _DIFFERS, stored=stored, now=now,
                             note=f"|delta| = {abs(now - stored):g} Eh > {tol:g}")


# ---------------------------------------------------------------------------
# CLI: delfin repro export|run|scan
# ---------------------------------------------------------------------------

def main(argv: list[str] | None = None) -> int:
    """CLI entry for ``delfin repro export|run|scan``."""
    import argparse

    parser = argparse.ArgumentParser(
        prog="delfin repro",
        description="Export one result as a reproducibility bundle, re-run "
                    "a bundle against its stored outputs, and redaction-"
                    "scan a bundle.")
    sub = parser.add_subparsers(dest="action", required=True)

    p_exp = sub.add_parser("export", help="write a bundle for a run folder")
    p_exp.add_argument("result", help="run folder holding PROVENANCE.json")
    p_exp.add_argument("bundle", help="bundle directory to create (must not exist)")
    p_exp.add_argument("--manifest", default=None,
                       help="session run manifest (.manifest.json) naming "
                            "the model/provider/seed that set the run up")

    p_run = sub.add_parser("run", help="re-run a bundle and compare")
    p_run.add_argument("bundle", help="bundle directory")
    p_run.add_argument("--work-dir", default=None,
                       help="scratch directory for the re-run (default: a "
                            "fresh temporary directory)")
    p_run.add_argument("--uncaged", action="store_true",
                       help="run even where no process cage (Landlock) is "
                            "available; the bundle's inputs then run "
                            "unconfined")

    p_scan = sub.add_parser("scan", help="redaction-scan a bundle; exit "
                            "non-zero when it is not clean")
    p_scan.add_argument("bundle", help="bundle directory")

    args = parser.parse_args(argv)

    try:
        if args.action == "export":
            try:
                path = export_bundle(args.result, args.bundle,
                                     manifest=args.manifest)
            except (FileNotFoundError, FileExistsError, RuntimeError,
                    ValueError) as exc:
                print(f"export refused: {exc}", file=sys.stderr)
                return 2
            print(f"bundle written: {_rel(path, path.parent)}")
            return 0
        if args.action == "run":
            try:
                rep = run_bundle(
                    args.bundle, work_dir=args.work_dir, uncaged=args.uncaged,
                    announce=lambda text: print(text, file=sys.stderr,
                                                flush=True))
            except (FileNotFoundError, ValueError) as exc:
                print(f"run refused: {exc}", file=sys.stderr)
                return 2
            print(rep.format())
            return 0 if rep.reproduced() else 1
        findings = scan_bundle(args.bundle)
        if findings:
            for f in findings:
                print(f"scan FINDING: {f}")
            return 1
        print("scan OK: bundle carries no home path, credential or host name")
        return 0
    except Exception as exc:  # fail closed: a broken command says so
        logger.error("repro %s failed: %s", args.action, exc)
        print(f"repro {args.action} failed: {type(exc).__name__}: {exc}",
              file=sys.stderr)
        return 2
