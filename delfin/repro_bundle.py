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

Reading a bundle's manifest is untrusted input: ``run`` executes the
recorded command in a scratch directory, so a hand-edited bundle runs
what it says, exactly like ReproZip-style re-execution — the operator
invokes it, not the reader.
"""
from __future__ import annotations

import json
import logging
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

def _store_file(src: Path, dst: Path) -> dict:
    """Copy ``src`` into the bundle as ``dst``, redacted for text files.

    Returns the manifest entry (relative name + sha256 of the STORED
    bytes + readable values). Raises RuntimeError when a file cannot be
    made safe (binary file carrying a leak, oversize, unreadable) —
    export is all-or-nothing.
    """
    # Single choke point at export: a stored name carrying ESC, OSC 52, CR
    # or a newline is refused before anything is written — the manifest
    # entry, the directory listing and every printed finding derive from it.
    if _name_has_control(dst.name):
        raise RuntimeError(
            f"{_plain_name(dst.name)!r}: the file name carries a terminal "
            f"control character; refusing to store it")
    # A link is refused rather than followed: its target's bytes would be
    # stored under the link's name, and the target may sit outside the run.
    if src.is_symlink():
        raise RuntimeError(f"{_plain_name(src.name)}: is a symbolic link; "
                           f"refusing to store what it points at")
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
    # root ("outputs/output.out"), so run_bundle's `root / path` is exact.
    entry: dict = {"path": f"{dst.parent.name}/{dst.name}",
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
            src = run_root / str(ent.get("path", ""))
            if not src.is_file():
                continue
            stored = _store_file(src, inputs_dir / src.name)
            stored["original_sha256"] = ent.get("sha256")
            input_entries.append(stored)
            input_names.add(src.name)

        output_entries: list[dict] = []
        skip = input_names | {PROVENANCE_FILE, "DELFIN_Data.json"}
        for p in sorted(run_root.iterdir()):
            if not p.is_file() or p.name in skip:
                continue
            output_entries.append(_store_file(p, outs_dir / p.name))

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
        lines = [f"bundle: {_rel(Path(self.bundle), Path(self.bundle).parent)}",
                 f"reproduced: {self.reproduced()}"]
        for c in self.checks:
            lines.append(f"  {_plain_name(c['name'])}: {c['verdict']}"
                         + (f" ({_plain_name(c['note'])})" if c["note"] else ""))
        for n in self.notes:
            lines.append(f"  note: {_plain_name(n)}")
        return "\n".join(lines)


def load_bundle(bundle: str | Path) -> dict:
    """Read and sanity-check a bundle directory; raises when it is not one.

    A bundle whose own redaction scan does not pass is not trustworthy
    evidence of anything — refuse before comparing against it.
    """
    root = Path(bundle).resolve()
    manifest = root / ROCRATE_ID
    if not manifest.is_file():
        raise FileNotFoundError(f"no {ROCRATE_ID} in {root.name}")
    if manifest.stat().st_size > _MAX_SCAN_BYTES:
        raise ValueError(f"{ROCRATE_ID} exceeds the {_MAX_SCAN_BYTES}-byte cap")
    data = json.loads(manifest.read_text(encoding="utf-8"))
    if not isinstance(data, dict) or data.get("schema_version") != BUNDLE_SCHEMA:
        raise ValueError(f"not a {BUNDLE_SCHEMA} bundle: {root.name}")
    findings = scan_bundle(root)
    if findings:
        raise ValueError("bundle fails its redaction scan: "
                         + "; ".join(findings[:5]))
    return {"root": root, "crate": data}


def run_bundle(bundle: str | Path, *, work_dir: str | Path | None = None) -> Report:
    """Re-run a bundle's recorded command and compare to the stored outputs.

    The command is executed in a scratch copy of the bundle's inputs
    (never in the bundle, never in the user's calc folder), under
    ``_RUN_TIMEOUT_S``. Comparison has three verdicts per field — match /
    differs / unavailable — and a claimed field that cannot be re-derived
    blocks ``reproduced()`` rather than counting as agreement. A stored
    file whose bytes no longer match the manifest's sha256 is reported as
    tampering: the comparison would otherwise run against evidence that
    changed after the fact.
    """
    loaded = load_bundle(bundle)
    root, crate = loaded["root"], loaded["crate"]
    report = Report(str(root))

    command = next((c for c in (crate.get("commands") or [])
                    if c and c != MISSING), None)

    stored_vals: dict[str, float] = {}
    for out in crate.get("outputs", []):
        for k, v in (out.get("values") or {}).items():
            stored_vals.setdefault(k, v)
    stored_sha: dict[str, str] = {}
    input_paths: set[str] = set()
    for out in crate.get("outputs", []):
        stored_sha[out["path"]] = out.get("sha256")
    for ins in crate.get("inputs", []):
        if isinstance(ins, dict) and ins.get("path") and ins.get("sha256"):
            stored_sha[ins["path"]] = ins["sha256"]
            input_paths.add(ins["path"])

    if not stored_vals:
        report.notes.append("bundle stores no comparable result value; a "
                            "hash-only match would prove reproduction of "
                            "nothing")

    # Integrity FIRST: a tampered stored output invalidates the reference,
    # and so does a tampered stored input — the manifest records a sha256
    # for every input, and an edit after export invalidates the evidence
    # the comparison runs against (the docstring promises this generally;
    # only outputs were enforced before).
    for path, sha in sorted(stored_sha.items()):
        p = root / path
        kind = "input" if path in input_paths else "output"
        if not p.is_file():
            report.check(f"stored:{Path(path).name}", _UNAVAILABLE,
                         stored=sha, note=f"stored {kind} file missing")
        elif cbatch_sha256_file(p) != sha:
            report.check(f"stored:{Path(path).name}", _DIFFERS, stored=sha,
                         note=f"stored {kind} no longer matches its recorded "
                              "sha256 (bundle was tampered with)")

    if command is None:
        report.check("command", _UNAVAILABLE, stored=MISSING,
                     note="bundle records no runnable command")
        return report

    scratch = Path(work_dir) if work_dir else Path(tempfile.mkdtemp(prefix="delfin-repro-"))
    try:
        _rerun_into(report, root, crate, command, scratch, stored_vals)
    finally:
        if not work_dir:
            # The default scratch is ours: removed when the run ends, on
            # every path (timeout and launch failure included), so repeated
            # runs do not accumulate directories. A --work-dir the operator
            # passed is theirs: left in place.
            shutil.rmtree(scratch, ignore_errors=True)
    return report


def _rerun_into(report: Report, root: Path, crate: dict, command: str,
                scratch: Path, stored_vals: dict) -> None:
    """Copy the inputs into ``scratch``, run ``command`` there, add checks."""
    scratch.mkdir(parents=True, exist_ok=True)
    for f in sorted((root / "inputs").iterdir()):
        shutil.copy2(f, scratch / f.name)

    # A work-dir the operator passed can hold a STALE copy of a claimed
    # output from an earlier run: a command that writes nothing would be
    # compared against it and reported as reproduced (reproduced True,
    # exit 0, before this clearing existed).
    # The bundle clears every claimed output file it compares before the
    # command runs, so the verdict can only come from what this run wrote.
    for out in crate.get("outputs", []):
        stale = scratch / Path(out["path"]).name
        if stale.is_file():
            stale.unlink()

    try:
        proc = subprocess.run(command, shell=True, cwd=scratch,
                              capture_output=True, text=True,
                              timeout=_RUN_TIMEOUT_S)
    except subprocess.TimeoutExpired:
        report.check("rerun", _DIFFERS, note=f"timed out after {_RUN_TIMEOUT_S} s")
        return
    except OSError as exc:
        report.check("rerun", _UNAVAILABLE,
                     note=f"could not run: {type(exc).__name__}: {exc}")
        return

    tol = float((crate.get("tolerances") or {}).get("energy_eh", DEFAULT_TOL_EH))
    # Compare per stored output, by its own name: the re-run's file is the
    # one the command was recorded to write (ORCA's output.out, xtb's
    # .hlog, whatever CONTROL names). A value claimed for a file the
    # re-run never wrote is UNAVAILABLE — a check that could not run —
    # and blocks, exactly like run_replay treats an unavailable field.
    for out in crate.get("outputs", []):
        vals = out.get("values") or {}
        if not vals:
            continue
        name = Path(out["path"]).name
        now_file = scratch / name
        now_vals: dict[str, float] = {}
        if now_file.is_file():
            now_vals = key_values(
                now_file.read_text(encoding="utf-8", errors="replace"))
        for key, stored in sorted(vals.items()):
            check_name = name if len(stored_vals) <= 1 else f"{name}:{key}"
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
                rep = run_bundle(args.bundle, work_dir=args.work_dir)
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
