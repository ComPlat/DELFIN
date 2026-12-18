"""Optional trial of the pinned storytold office engines behind the views.

WHAT THIS IS. The file browser's office views (``pdf_view``,
``spreadsheet_view``, ``docx_view``) are DELFIN's own and stay the default.
This module is a measured trial of three external pure-Rust engines —
PdfCraft, GridCraft, WordCraft (github.com/storytold, Apache-2.0) — driven
headlessly through their CLIs. Every call answers ``None`` unless ALL of
these hold, and in that case the callers keep running the old path
byte-for-byte:

* the setting is on: ``DELFIN_OFFICE_ENGINES=1`` in the kernel's
  environment (off by default; read at call time, so no restart is needed
  to turn the trial on or off);
* the operator placed a binary in ``DELFIN_OFFICE_ENGINE_DIR`` whose
  reported version equals the PINNED version in
  ``tests/fixtures/office_engine_pins.json`` — an unpinned binary is
  refused, because a moving engine makes every measured comparison mean
  nothing (the pin row records tag, commit, asset and SHA-256);
* the bubblewrap cage can be built on this host (the same tool the agent's
  shell sandbox uses). No bwrap, no engine run.

THE CAGE (this is the security-relevant part). The engines read untrusted
files — a PDF or workbook in a shared calc folder is user input, and a
parser bug is an attacker's read primitive. So the engine never sees the
user's files in place: the one input file is copied into a private scratch
directory, and bwrap mounts ONLY the system trees, the engine binary
read-only, ``scratch/in`` read-only and ``scratch/out`` writable — every
other path is absent from the namespace, not merely disallowed. The agent
shell sandbox's process-cage options (``delfin.agent.shell_sandbox``)
mask the session's SSH-agent, tmux and service doors; the engine's HOME is
an empty tmpfs. Inside the wrap a shell sets CPU and address-space limits
with ``ulimit`` before ``exec``, so the limits are in force before the
first byte of a hostile file is parsed — the race-free shape already used
by ``delfin/agent/page_text.py`` for untrusted PDFs. A wall-clock timeout
ends the process GROUP, so a fork or a hang dies too. Network: the wrap
unshares the network namespace wherever the host can create one (probed,
not assumed); on a host that lacks the capability the cage string says
``fs`` only rather than pretending, and the trial relies on the engines
being offline by design upstream ("no telemetry, no cloud").

WHAT THIS MODULE IS NOT. Not a dependency: nothing is downloaded or added
to PATH — detection looks inside the one directory the operator named and
never at ``PATH`` or ``qm_runtime`` (contrast ``delfin/agent/optional_tools``
``_find_binary``, which resolves DELFIN's own QM tools through that shared
machinery; these engines must not join it). Not an editor: engines run
read-only here; every write path stays in DELFIN's own view modules.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

__all__ = [
    "ENABLE_ENV", "ENGINE_DIR_ENV", "PINS_FILE",
    "EngineRefused", "pins", "enabled", "engine_dir", "detect",
    "render_pdf_page", "recalculate", "describe_run", "wrap_pdf_panel",
]

#: The setting. On only when exactly ``1`` — a typo must not enable an
#: external engine the operator meant to keep switched off.
ENABLE_ENV = "DELFIN_OFFICE_ENGINES"
ENGINE_DIR_ENV = "DELFIN_OFFICE_ENGINE_DIR"

#: The pins record shipped in the test fixtures: tag, commit, asset,
#: sha256 and licence per engine, reviewed in THIRD_PARTY_NOTICES.md.
PINS_FILE = (Path(__file__).resolve().parents[2]
             / "tests" / "fixtures" / "office_engine_pins.json")

#: A file this big is not rendered by an external engine: the copy into the
#: cage would cost more than the page is worth. Matches pdf_view's own cap.
MAX_INPUT_BYTES = 400 * 1024 * 1024

#: Wall-clock seconds for one engine call, and CPU seconds before the
#: kernel stops it. The wall limit ends the process group (the backstop).
WALL_LIMIT_S = 60.0
CPU_LIMIT_S = 45
#: Address space for the child, in MiB. Renders and recalcs peak far below
#: it (measured); a runaway allocator stops at a clean engine exit.
MEM_LIMIT_MIB = 6000

# GridCraft's JSON writer groups rows into bands of this many; row keys
# inside a band are GLOBAL zero-based indices (verified on a 260-row
# workbook, re-checked by a test). Named: a band change is a visible match.
_BAND_ROWS = 64

# Excel error names as GridCraft's JSON types them -> as a sheet shows them.
_ERROR_TEXT = {
    "Div0": "#DIV/0!", "NA": "#N/A", "Ref": "#REF!", "Name": "#NAME?",
    "Value": "#VALUE!", "Num": "#NUM!", "Null": "#NULL!", "Spill": "#SPILL!",
    "Calc": "#CALC!", "Circ": "#CIRC!",
}


class EngineRefused(Exception):
    """The engine could not be used, with the reason a person can read."""


@dataclass
class Run:
    """One finished engine call: what ran, what it wrote, what it cost."""
    engine: str
    version: str
    argv: List[str] = field(default_factory=list)
    seconds: float = 0.0
    cage: str = ""                  # e.g. "bwrap:fs+net,cpu45,mem6000"
    output: bytes = b""
    stdout: str = ""
    stderr_tail: str = ""
    binary: str = ""

    def describe(self) -> str:
        return (f"{self.engine} {self.version} via {self.cage} in "
                f"{self.seconds:.2f}s ({len(self.output)} bytes out)")


# The last refusal per call site, so a status line can say WHY the old view
# answered. Bounded: call sites are a handful, not per-file.
_last_refusal: Dict[str, str] = {}
_probe_cache: Dict[str, Any] = {}


def describe_run(call_site: str = "render_pdf_page") -> str:
    """Why the external engine did or did not answer the last call.

    Empty string when nothing was attempted yet — absence is said as
    absence, never as a silent pass.
    """
    return _last_refusal.get(call_site, "")


def _refuse(call_site: str, reason: str) -> None:
    _last_refusal[call_site] = reason


def pins() -> dict:
    """The pinned engine records, keyed by engine name. Fails closed: an
    engine run that cannot check its own pin is an unpinned engine run.
    """
    cached = _probe_cache.get("pins")
    if cached is not None:
        return cached
    try:
        data = json.loads(PINS_FILE.read_text(encoding="utf-8"))
    except Exception as exc:                       # noqa: BLE001 - fail closed
        raise EngineRefused(f"the engine pins file could not be read: {exc}") \
            from exc
    engines = data.get("engines")
    if not isinstance(engines, dict) or not engines:
        raise EngineRefused("the engine pins file holds no engines")
    _probe_cache["pins"] = engines
    return engines


def enabled() -> bool:
    """The setting, read at call time so a kernel restart is not needed."""
    return os.environ.get(ENABLE_ENV, "").strip() == "1"


def engine_dir() -> Optional[Path]:
    raw = os.environ.get(ENGINE_DIR_ENV, "").strip()
    return Path(raw).expanduser() if raw else None


def _probe_bwrap() -> Tuple[str, str]:
    """Which cage this host can actually build: ``("fs+net"|"fs"|"")`` + why.

    Probed with the option shape the module itself uses (the lesson
    ``mcp_isolation.bwrap_functional`` records: a minimal probe passes on
    hosts where the real wrap fails). Result cached per process.
    """
    cached = _probe_cache.get("bwrap")
    if cached is not None:
        return cached
    if not shutil.which("bwrap"):
        _probe_cache["bwrap"] = ("", "bwrap is not installed")
        return _probe_cache["bwrap"]
    base = ["bwrap", "--dev", "/dev", "--proc", "/proc", "--tmpfs", "/tmp"]
    for root in _system_roots():
        base += ["--ro-bind", root, root]
    true_bin = shutil.which("true") or "/bin/true"
    try:
        p = subprocess.run([*base, "--unshare-pid", "--die-with-parent",
                            "--unshare-net", true_bin],
                           capture_output=True, timeout=10)
        if p.returncode == 0:
            found = ("fs+net", "")
        else:
            # A host already inside a namespace without the network
            # capability cannot build the net fence (measured: RTM_NEWADDR
            # denied). The filesystem cage alone still works there.
            p2 = subprocess.run([*base, "--unshare-pid", "--die-with-parent",
                                 true_bin],
                                capture_output=True, timeout=10)
            found = (("fs", "the host refuses a network namespace")
                     if p2.returncode == 0
                     else ("", (p.stderr or b"").decode("utf-8", "replace")
                           [:200]))
    except Exception as exc:                       # noqa: BLE001
        found = ("", f"the cage probe failed: {exc}")
    _probe_cache["bwrap"] = found
    return found


def _system_roots() -> list:
    """The read-only system trees the engine needs to run at all.

    Reuses the reviewed list of ``delfin.agent.mcp_isolation`` — the same
    set the agent's MCP containment ships with.
    """
    try:
        from delfin.agent.mcp_isolation import _SYSTEM_ROOTS
        return [r for r in _SYSTEM_ROOTS if Path(r).exists()]
    except Exception:                              # noqa: BLE001
        return [r for r in ("/usr", "/bin", "/lib", "/lib64", "/etc")
                if Path(r).exists()]


def _scratch() -> Path:
    """A private working directory for one engine call, mode 700."""
    root = Path(os.environ.get("DELFIN_SCRATCH_DIR")
                or os.environ.get("TMPDIR", "/tmp"))
    root = root / "delfin-office-engines"
    root.mkdir(parents=True, exist_ok=True, mode=0o700)
    os.chmod(root, 0o700)          # a shared /tmp: nobody else may peer in
    step = root / f"call-{os.getpid()}-{time.time_ns():x}"
    (step / "in").mkdir(parents=True, mode=0o700)
    (step / "out").mkdir(mode=0o700)
    return step


def _cage_argv(binary: Path, args: list, step: Path, net: str) -> list:
    """bwrap argv: only the system trees, the binary and this scratch exist.

    Mount ORDER is load-bearing, and DELFIN's own ``mcp_isolation`` and
    ``sandbox.run_agent_command`` both record the lesson: a bind target
    under a tree that is not mounted cannot be created — bwrap would fail
    with "Read-only file system" before the engine starts. So every parent
    of a leaf we mount is first covered by its own tmpfs (an empty
    directory inside the namespace), and only then is the leaf bound into
    it. This works no matter where the operator or the scratch lives —
    under /tmp, under a project, under the home the cage blanks.

    ``in`` is read-only (a parser cannot "repair" the user's file), ``out``
    is the one writable place, the engine directory is tmpfs'd so a
    sibling data file cannot be read through the bind, HOME is an empty
    tmpfs, and the session doors (ssh agent, tmux, service sockets) are
    masked with the agent shell sandbox's own options where importable.
    """
    # MOUNT ORDER: every blanking comes before the binds it must not
    # cover — a tmpfs mounted on an ANCESTOR of an earlier bind hides it
    # again (measured: $HOME last blanked the engine and the scratch right
    # after they were bound, and the version call answered nothing).
    argv = ["bwrap", "--dev", "/dev", "--proc", "/proc", "--tmpfs", "/tmp"]
    for root in _system_roots():
        argv += ["--ro-bind", root, root]
    # Blank every home (all users', and the resolved one if it differs:
    # on a host where /home links to another filesystem, both names exist
    # and only blanking the named one leaves the target readable).
    home = Path.home()
    for blank in {str(home), str(home.resolve()), str(home.parent),
                  os.environ.get("HOME", "")}:
        if blank and blank != "/":
            argv += ["--tmpfs", blank]
    # The scratch: step's parent and the step itself blanked to empty
    # directories, then in (ro) and out (rw) bound into the empty step.
    argv += ["--tmpfs", str(step.parent)]
    argv += ["--tmpfs", str(step)]
    argv += ["--ro-bind", str(step / "in"), str(step / "in")]
    argv += ["--bind", str(step / "out"), str(step / "out")]
    # The engine: its directory blanked to an empty tmpfs, the binary
    # itself bound read-only into it (only the executable survives; a
    # caged render proved byte-size equality with the uncaged one, so the
    # binary carries its own fonts -- no sibling files needed).
    argv += ["--tmpfs", str(binary.parent)]
    argv += ["--ro-bind", str(binary), str(binary)]
    try:
        from delfin.agent.shell_sandbox import _process_cage_options
        argv += _process_cage_options()
    except Exception:                              # noqa: BLE001
        argv += ["--die-with-parent"]
    if net == "fs+net":
        argv += ["--unshare-net"]
    # Limits BEFORE the first byte: a shell sets rlimits, then execs.
    # ulimit -v is KiB, ulimit -t CPU seconds. ``exec`` means the engine,
    # not the shell, is what the timeout and the killpg below reach. The
    # engine's own argv passes through "$@" as separate words: no argument
    # can re-enter the shell.
    inner = (f"ulimit -v {MEM_LIMIT_MIB * 1024} && ulimit -t {CPU_LIMIT_S} "
             f"&& exec \"$@\"")
    argv += ["--chdir", str(step / "out"),
             "/bin/sh", "-c", inner, "office-engine", str(binary),
             *[str(a) for a in args]]
    return argv


def _caged_exec(binary: Path, args: list, step: Path, shape: str) -> Run:
    """Run the pinned binary inside the cage; never raises on a bad exit.

    The wall timeout kills the whole process GROUP (``start_new_session``),
    so an engine that forks or hangs cannot outlive the call. The caller
    cleans up *step*.
    """
    argv = _cage_argv(binary, args, step, shape)
    started = time.monotonic()
    proc = subprocess.Popen(argv, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True,
                            start_new_session=True)
    timed_out = False
    try:
        out, err = proc.communicate(timeout=WALL_LIMIT_S)
    except subprocess.TimeoutExpired:
        timed_out = True
        try:
            os.killpg(os.getpgid(proc.pid), 9)     # the whole session dies
        except OSError:
            proc.kill()
        out, err = proc.communicate(timeout=10)
    seconds = time.monotonic() - started
    tail = ((err or "").strip().splitlines() or [""])[-1][:200]
    return Run(engine="", version="", argv=argv, seconds=seconds,
               cage=(f"bwrap:{shape},cpu{CPU_LIMIT_S},mem{MEM_LIMIT_MIB}"
                     + (",wall-killed" if timed_out else "")),
               stdout=out or "", stderr_tail=tail,
               binary=str(binary))


def _find_in_dir(directory: Path, name: str) -> Optional[Path]:
    """The engine binary inside the named directory only — never PATH.

    Layouts the release tarballs actually use: ``bin/<name>`` (GridCraft),
    ``<name>`` at the top (the pdfcraft-cli tarball), or those under any
    one-level unpacked directory. DELFIN's own environment and ``qm_runtime``
    are deliberately not consulted: the package's rule is that these
    engines live in a cage, not on the shared server's PATH.
    """
    try:
        if not directory.is_dir():
            return None
    except OSError:
        return None
    for candidate in (directory / name, directory / "bin" / name):
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return candidate
    try:
        for sub in sorted(directory.iterdir()):
            if not sub.is_dir():
                continue
            for candidate in (sub / name, sub / "bin" / name):
                if candidate.is_file() and os.access(candidate, os.X_OK):
                    return candidate
    except OSError:
        return None
    return None


def _check_version(binary: Path, engine: str, want: str, shape: str) -> str:
    """The binary's own version line, caged, compared against the pin.

    Even ``--version`` execs the untrusted binary, so it runs under the
    same wrap and limits as every other call.
    """
    last = ""
    for flag in ("--version", "version"):
        step = _scratch()
        try:
            run = _caged_exec(binary, [flag], step, shape)
        except Exception as exc:                   # noqa: BLE001
            last = f"{flag}: {exc}"
            continue
        finally:
            shutil.rmtree(step, ignore_errors=True)
        text = (run.stdout or "").strip()
        if want and want in text and run.cage:
            return text.splitlines()[0][:80]
        last = f"{flag} answered {text[:80]!r} (rc via {run.cage}), pin is {want}"
    raise EngineRefused(f"{engine} version does not match the pin: {last}")


def detect(engine: str) -> Optional[Run]:
    """The detected engine as a tiny ``Run`` (engine, version, binary), or ``None``.

    ``None`` answers when: the setting is off, no engine directory was
    named, no binary is there, the cage cannot be built, or the binary's
    version is not the pinned one. The reason lands in ``describe_run``
    under ``"detect"``.
    """
    if not enabled():
        return None
    try:
        pinned = pins().get(engine)
    except EngineRefused as exc:
        _refuse("detect", str(exc))
        return None
    if not pinned:
        _refuse("detect", f"{engine} is not in the pins file")
        return None
    directory = engine_dir()
    if directory is None:
        _refuse("detect", f"{ENGINE_DIR_ENV} is not set")
        return None
    binary = _find_in_dir(directory, str(pinned.get("binary") or engine))
    if binary is None:
        _refuse("detect", f"no {pinned.get('binary')} inside {directory}")
        return None
    shape, why = _probe_bwrap()
    if not shape:
        _refuse("detect", f"the cage is not available here: {why}")
        return None
    want = str(pinned.get("tag", "")).lstrip("v")
    hit = _probe_cache.get(("version", str(binary), want))
    if hit is not None:
        return Run(engine=engine, version=hit, cage=shape, binary=str(binary))
    try:
        version = _check_version(binary, engine, want, shape)
    except EngineRefused as exc:
        _refuse("detect", str(exc))
        return None
    _probe_cache[("version", str(binary), want)] = version
    return Run(engine=engine, version=version, cage=shape, binary=str(binary))


def _run(engine: str, args: list, input_path: Path, out_name: str,
         *, call_site: str) -> Optional[Run]:
    """One caged engine call; ``None`` with the reason recorded.

    Shape, in order: setting, pin, binary, cage, size guard, copy the input
    in, run with limits, read the one output file back. Every early exit
    records its reason in ``describe_run`` and leaves the caller's old path
    untouched — that is the fallback contract the views rely on.

    ``@IN@`` in *args* names the staged input path inside the cage; a bare
    relative output name lands in the scratch ``out`` directory (the one
    place the engine may write).
    """
    det = detect(engine)
    if det is None:
        reason = describe_run("detect") or (
            f"{ENABLE_ENV} is not 1 (off by default)" if not enabled()
            else f"{engine} is not detected")
        _refuse(call_site, reason)
        return None
    try:
        size = input_path.stat().st_size
    except OSError as exc:
        _refuse(call_site, f"the file could not be read: {exc}")
        return None
    if size > MAX_INPUT_BYTES:
        _refuse(call_site, f"the file is {size / 2**20:.0f} MiB, over the cap")
        return None
    step = _scratch()
    try:
        name = (input_path.name.replace("/", "_") or "input")
        staged = step / "in" / name
        shutil.copy2(input_path, staged)
        inside = [a.replace("@IN@", str(staged)) for a in args]
        run = _caged_exec(Path(det.binary), inside, step, det.cage)
        run.engine, run.version = engine, det.version
        produced = step / "out" / out_name
        if ",wall-killed" in run.cage:
            _refuse(call_site, f"{engine} was killed after {WALL_LIMIT_S:.0f}s")
            return None
        if not produced.is_file():
            _refuse(call_site, f"{engine} exited nonzero or wrote nothing: "
                               f"{run.stderr_tail}")
            return None
        try:
            data = produced.read_bytes()
        except OSError as exc:
            _refuse(call_site, f"the engine output could not be read: {exc}")
            return None
        if not data:
            _refuse(call_site, f"{engine} wrote an empty file")
            return None
        run.output = data
        _last_refusal[call_site] = "ok: " + run.describe()
        return run
    finally:
        shutil.rmtree(step, ignore_errors=True)


def render_pdf_page(path: Path, page_index: int, dpi: int) -> Optional[bytes]:
    """Rasterise one PDF page with the pinned PdfCraft CLI, or ``None``.

    ``None`` answers for every reason the old renderer should keep running
    (setting off, no engine, cage missing, engine failed) — the caller
    falls through to PyMuPDF unchanged.
    """
    run = _run("pdfcraft",
               ["render", "@IN@", "--page", str(int(page_index) + 1),
                "--dpi", str(int(dpi)), "--out", "page.png"],
               Path(path), "page.png", call_site="render_pdf_page")
    return None if run is None else run.output


# ---------------------------------------------------------------------------
# Workbook recalculation (GridCraft)
# ---------------------------------------------------------------------------

def recalculate(path: Path) -> Optional[Dict[str, Dict[Tuple[int, int], Any]]]:
    """Recalculate every formula with the pinned GridCraft CLI.

    Returns ``{SHEET: {(row, col): value}}`` with 1-based indices and the
    sheet name upper-cased — the same shape the in-house ``formulas``
    engine's results carry — or ``None`` to mean "use the old path".
    Error cells come back as their display text (``#DIV/0!``), matching how
    the views already show errors. A file whose conversion fails or whose
    JSON does not parse refuses with a reason, never partially.
    """
    run = _run("gridcraft", ["convert", "@IN@", "recalc.json"],
               Path(path), "recalc.json", call_site="recalculate")
    if run is None:
        return None
    try:
        doc = json.loads(run.output.decode("utf-8"))
        return _cells_from_gridcraft_json(doc)
    except Exception as exc:                       # noqa: BLE001
        _refuse("recalculate", f"GridCraft's JSON could not be read: {exc}")
        return None


def wrap_pdf_panel(panel) -> None:
    """Engine-first page raster for one PDF panel; unchanged without the trial.

    Called by the file browser wherever a PDF panel is created. The panel's
    own ``_fill_page`` stays the whole story unless ``enabled()``: the
    wrapper asks PdfCraft for a PLAIN page and falls through to the
    original for everything the engine cannot give — search highlights, a
    clicked-field marker, a form-field overlay (those pixels are MuPDF's),
    and every ``None``. Setting off: one boolean and the original call.
    """
    if getattr(panel, "_engine_fill", False):
        return                                  # already wrapped (a reopen)
    panel._engine_fill = True
    original = panel._fill_page

    def _fill(index: int) -> None:
        if not enabled():
            return original(index)
        path = getattr(panel, "_path", None)
        if path is None or getattr(panel, "_fields", False):
            return original(index)
        result = getattr(panel, "_result", None)
        highlighted = bool(result is not None and len(result.hits or ()))
        if highlighted or getattr(panel, "_focus_rect", None) is not None:
            return original(index)
        png = None
        try:
            png = render_pdf_page(Path(path), int(index), int(panel.dpi()))
        except Exception as exc:                # noqa: BLE001 - the view must
            # never break over a trial renderer: leave a trace describe_run()
            _refuse("wrap_pdf_panel", f"engine path raised {type(exc).__name__}")
        if png is None:
            return original(index)
        image = panel.page_image(index)
        if image is None:
            return original(index)
        image.value = png
        panel._filled.add(index)

    panel._fill_page = _fill


def _cells_from_gridcraft_json(doc: dict) -> Dict[str, Dict[Tuple[int, int], Any]]:
    """Formula cells (and only they) from the convert-JSON layout.

    Verified against the pinned build: sheets -> cells -> bands -> rows ->
    columns, each cell ``{"value": {"t": ..., "v": ...}, "formula": ...}``;
    row keys are global zero-based indices. Only cells that carry a formula
    are kept — the view already shows everything else from the file.
    """
    out: Dict[str, Dict[Tuple[int, int], Any]] = {}
    for sheet in doc.get("sheets") or ():
        name = str(sheet.get("name") or "").upper()
        if not name:
            continue
        cells = out.setdefault(name, {})
        bands = ((sheet.get("cells") or {}).get("bands")) or {}
        for band in bands.values():
            for row_key, row in (band.get("rows") or {}).items():
                row_no = int(row_key) + 1
                for col_key, cell in (row or {}).items():
                    if not isinstance(cell, dict) or not cell.get("formula"):
                        continue
                    value = (cell.get("value") or {})
                    kind, raw = value.get("t"), value.get("v")
                    if kind == "Error" and isinstance(raw, str):
                        cells[(row_no, int(col_key) + 1)] = \
                            _ERROR_TEXT.get(raw, f"#{raw}")
                    elif kind in ("Number", "Bool", "Text"):
                        cells[(row_no, int(col_key) + 1)] = raw
                    # Anything else (unknown type) is left OUT: the in-house
                    # path answers those cells, which beats a wrong overlay.
    return out
