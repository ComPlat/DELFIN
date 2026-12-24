"""ChemDarwin's oracle seam: one property, or a reason, or a clean skip.

ChemDarwin's loop is *enumerate -> measure -> select*.  The select step is
worthless unless the measure step has a defined answer for every way it can
end, and this module is that definition for the expensive rung of DELFIN's
ladder (xTB).  It is a SEAM, not an implementation: the colleague's swarm
brings its own search loop, and what it needs from DELFIN is a stable
function that never raises, never returns a bare ``None``, and never
confuses "the answer is bad" with "there is no answer".

WHY THIS IS A THIN WRAPPER AND NOT A RUNNER
-------------------------------------------
The native xTB single point already exists as the registered building block
``xtb_sp`` (``delfin/tools/adapters/xtb_native.py``), and that adapter already
owns the things that are easy to get wrong: it copies the geometry into the
run directory, runs the binary with ``cwd=work_dir`` so it is thread-safe with
no ``os.chdir``, applies the 3600 s timeout, strips the environment to the
thread counts, and parses the gap.  A second subprocess call here would be a
second place for those to drift, so there is none: :class:`XtbOracle` calls the
registered adapter through the same registry the pipeline uses.

The runner is a CONSTRUCTOR ARGUMENT.  That is the extension point the
conformance suite needs -- it substitutes a fake runner and exercises every
branch of this module without a binary, so the suite says the same thing on a
laptop, on CI and on a cluster (a test that asks the host what it installed
measures the host, not the code).

THREE OUTCOMES, NEVER TWO
-------------------------
``StepStatus`` already carries the three words this needs, and reusing them is
deliberate -- a caller that already understands a :class:`StepResult` from any
other building block understands this one unmodified:

    SUCCESS   ``data[property]`` holds a float in the property's own unit.
    FAILED    there was a measurement to make and it did not produce a value;
              ``error`` says why in one line.
    SKIPPED   there was NOTHING to measure with -- xtb is not installed.  This
              is not a failure of the candidate and must not be scored as one:
              folding it into FAILED is how a search loop silently starts
              penalising every molecule on a machine that has no binary.

    HOW THE MISSING BINARY ACTUALLY ARRIVES
    ---------------------------------------
    Measured against the shipped ``xtb_sp`` adapter, not assumed.  Its guard is
    ``shutil.which("xtb") is None`` and it then returns
    ``StepResult(StepStatus.FAILED, error="xtb binary not found on PATH")`` -- it
    does NOT raise ``FileNotFoundError`` and it does NOT return SKIPPED.  So the
    seam recognises the absence in three places, because all three are real: no
    runner resolves at all, ``shutil.which("xtb")`` answers nothing, or the runner
    answered FAILED with the adapter's own "not found on PATH" wording.  Handling
    only the FileNotFoundError case -- what this module did first -- left the one
    path the product actually takes mapped to FAILED.

A FAILED result still carries ``error`` rather than a sentinel number.  A loop
that cannot tell 0.0 eV from "did not run" will select on the sentinel.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Optional, Protocol

from delfin.tool_registry import find_tool
from delfin.tools._registry import get as get_adapter
from delfin.tools._types import StepResult, StepStatus

__all__ = [
    "DEFAULT_PROPERTY",
    "KNOWN_PROPERTIES",
    "OracleResult",
    "OracleRunner",
    "XtbOracle",
]

#: The property this seam answers by default.  eV, as xTB prints it.
DEFAULT_PROPERTY = "homo_lumo_gap_eV"

#: The wall-time bound, in seconds, a measurement is told to the calculation
#: policy with and killed at (the adapter's ``subprocess.run(timeout=)``).
XTB_WALL_LIMIT_S = 900

#: The properties the underlying ``xtb_sp`` building block actually produces
#: and declares in its ``data_keys``.  This is a whitelist ON PURPOSE: the
#: adapter's ``data`` is a dict, so an unknown key would otherwise come back as
#: ``SUCCESS`` with ``value=None`` -- a fourth outcome wearing the first one's
#: name, and exactly the confusion this module exists to prevent.
KNOWN_PROPERTIES: tuple[str, ...] = ("homo_lumo_gap_eV", "energy_Eh")

#: The name of the registered building block that does the measuring.
_ADAPTER_NAME = "xtb_sp"

#: The words the ``xtb_sp`` adapter uses when the binary is not on PATH
#: (``delfin/tools/adapters/xtb_native.py:218``).  Matched case-insensitively
#: against a FAILED result's error, because that adapter reports a missing
#: binary as a FAILED StepResult rather than by raising.
_NOT_ON_PATH_MARKERS: tuple[str, ...] = (
    "not found on path",
    "command not found",
)


def _says_binary_is_missing(error: Optional[str]) -> bool:
    """Whether *error* is a runner reporting that the binary is not installed."""
    text = (error or "").lower()
    if "xtb" not in text:
        return False
    return any(marker in text for marker in _NOT_ON_PATH_MARKERS)


class OracleResult:
    """What one measurement attempt returned.

    A tiny value object rather than a tuple, because a caller reading
    ``result.value`` cannot silently swap the value and the status (a 2-tuple
    of ``(float, bool)`` invites exactly that).

    ``status`` is one of the three meanings documented in the module
    docstring, and it is the ONLY thing a caller must branch on.
    """

    __slots__ = ("status", "value", "error", "property_name")

    def __init__(
        self,
        status: StepStatus,
        *,
        value: Optional[float] = None,
        error: Optional[str] = None,
        property_name: str = DEFAULT_PROPERTY,
    ) -> None:
        self.status = status
        self.value = value
        self.error = error
        self.property_name = property_name

    # -- the questions a caller actually asks ------------------------------
    @property
    def ok(self) -> bool:
        """True only when a real number came back."""
        return self.status is StepStatus.SUCCESS

    @property
    def skipped(self) -> bool:
        """True when there was nothing to measure with.

        Kept separate from ``not ok`` on purpose: a caller deciding whether to
        continue a run asks THIS, and a caller deciding whether a candidate
        scored badly asks ``ok``.
        """
        return self.status is StepStatus.SKIPPED

    def as_dict(self) -> dict[str, Any]:
        """Plain data, for a record or a JSON report."""
        return {
            "status": self.status.value,
            "property": self.property_name,
            "value": self.value,
            "error": self.error,
        }

    def __repr__(self) -> str:  # pragma: no cover - debugging aid
        return (
            f"OracleResult(status={self.status.value!r}, "
            f"property={self.property_name!r}, value={self.value!r}, "
            f"error={self.error!r})"
        )


class OracleRunner(Protocol):
    """The callable shape a fake runner has to satisfy.

    Named as a Protocol so the conformance suite's fake is checked against the
    same shape the real adapter has, structurally, with no inheritance and no
    import of this module in the fake.
    """

    def __call__(
        self,
        work_dir: Path,
        *,
        geometry: Optional[Path] = None,
        cores: int = 1,
        **kwargs: Any,
    ) -> StepResult: ...


def _default_runner() -> OracleRunner:
    """The real measurement: DELFIN's registered ``xtb_sp`` building block.

    Resolved lazily, at call time, so an import of this module costs nothing
    and the registry's own lazy discovery is the one that runs.
    """
    adapter = get_adapter(_ADAPTER_NAME)
    if adapter is None:
        raise LookupError(
            f"building block {_ADAPTER_NAME!r} is not registered; "
            "delfin.tools.adapters.xtb_native did not load"
        )
    return adapter.execute


class XtbOracle:
    """Measure one candidate with xTB and answer with a defined outcome.

    Args:
        runner: the measurement callable.  Defaults to the registered
            ``xtb_sp`` adapter.  The conformance suite passes a fake here.
        charge: molecular charge.
        mult: spin multiplicity (2S+1); translated to ``--uhf`` downstream.
        method: xTB level -- ``gfn0`` / ``gfn1`` / ``gfn2`` / ``gfnff``.
        property_name: which declared property to answer; must be in
            :data:`KNOWN_PROPERTIES`.
        cores: width handed to the runner.

    The class holds no state that a run mutates, so one instance can serve
    every candidate in a search loop.
    """

    def __init__(
        self,
        *,
        runner: Optional[OracleRunner] = None,
        charge: int = 0,
        mult: int = 1,
        method: str = "gfn2",
        property_name: str = DEFAULT_PROPERTY,
        cores: int = 1,
        timeout_s: Optional[int] = None,
    ) -> None:
        if property_name not in KNOWN_PROPERTIES:
            raise ValueError(
                f"unknown property {property_name!r}; "
                f"choose from {list(KNOWN_PROPERTIES)}"
            )
        self._runner = runner
        self.charge = int(charge)
        self.mult = int(mult)
        self.method = str(method)
        self.property_name = property_name
        self.cores = int(cores)
        # Handed to the runner as ``timeout=``: the shipped adapter passes it
        # to ``subprocess.run``, which KILLS xtb at the bound. Abandoning a
        # waiting thread instead left the process running (measured: a 2 s
        # limit returned after 2.2 s and the child was still alive).
        self.timeout_s = int(timeout_s) if timeout_s is not None else None

    def unavailable(self) -> str:
        """Why this machine cannot measure at all, or "" when it can.

        Asked BEFORE anything is written for a candidate, so a node without
        the chemistry stack leaves no geometry behind for a run that never
        happened."""
        if self._resolve_runner() is None:
            return ("no xTB measurement available: the xtb_sp building block "
                    "is not registered on this installation")
        if self._runner is None and find_tool("xtb", scope="path") is None:
            return "xTB is not installed: xtb is not on PATH"
        return ""

    def _resolve_runner(self) -> Optional[OracleRunner]:
        """The runner to use, or ``None`` when there is nothing to measure with.

        A missing building block is reported the same way a missing binary is:
        SKIPPED, not FAILED.  Both mean the same thing to a caller -- this
        machine cannot measure -- and a swarm running on a node without the
        chemistry stack must not read it as every candidate being bad.
        """
        if self._runner is not None:
            return self._runner
        try:
            return _default_runner()
        except LookupError:
            return None

    def measure(self, work_dir: str | Path, *, geometry: str | Path) -> OracleResult:
        """Measure one geometry.  Never raises; always answers one of three.

        Args:
            work_dir: directory the run happens in (created by the runner's
                own adapter conventions; this method only ensures it exists).
            geometry: the candidate's xyz file.

        Returns:
            :class:`OracleResult` -- SUCCESS with a float, FAILED with a
            reason, or SKIPPED when there is nothing to measure with.
        """
        work = Path(work_dir)
        geom = Path(geometry)

        runner = self._resolve_runner()
        if runner is None:
            return OracleResult(
                StepStatus.SKIPPED,
                error=(
                    "no xTB measurement available: the xtb_sp building block "
                    "is not registered on this installation"
                ),
                property_name=self.property_name,
            )

        # The candidate's own defect first: a missing geometry is FAILED with
        # its reason on every machine, with or without xTB installed.
        if not geom.is_file():
            return OracleResult(
                StepStatus.FAILED,
                error=f"geometry not found: {geom}",
                property_name=self.property_name,
            )

        if self._runner is None and find_tool("xtb", scope="path") is None:
            # The real adapter would answer FAILED here (its own guard is this
            # same check).  Asking first keeps the seam's promise without
            # depending on how the runner words it -- and costs nothing, since
            # ``which`` is a PATH lookup.
            return OracleResult(
                StepStatus.SKIPPED,
                error="xTB is not installed: xtb is not on PATH",
                property_name=self.property_name,
            )

        work.mkdir(parents=True, exist_ok=True)

        bound = {} if self.timeout_s is None else {"timeout": self.timeout_s}
        try:
            result = runner(
                work,
                geometry=geom,
                cores=self.cores,
                charge=self.charge,
                mult=self.mult,
                method=self.method,
                **bound,
            )
        except FileNotFoundError as exc:
            # ``run_tool`` raises this when the binary itself is absent.  That
            # is the third outcome, not a failed candidate.
            return OracleResult(
                StepStatus.SKIPPED,
                error=f"xTB is not installed: {exc}",
                property_name=self.property_name,
            )
        except Exception as exc:  # noqa: BLE001 - a seam must not raise
            return OracleResult(
                StepStatus.FAILED,
                error=f"{type(exc).__name__}: {exc}",
                property_name=self.property_name,
            )

        return self._interpret(result)

    def _interpret(self, result: StepResult) -> OracleResult:
        """Turn a StepResult into the seam's three-outcome answer."""
        status = getattr(result, "status", None)

        if status is StepStatus.SKIPPED:
            return OracleResult(
                StepStatus.SKIPPED,
                error=str(getattr(result, "error", "") or "measurement skipped"),
                property_name=self.property_name,
            )

        if status is not StepStatus.SUCCESS:
            error = str(getattr(result, "error", "") or "xTB measurement failed")
            if _says_binary_is_missing(error):
                # The shipped adapter's own wording for "there is nothing to
                # measure with".  Its FAILED word is a runner detail; the
                # seam's three-outcome contract outranks it.
                return OracleResult(
                    StepStatus.SKIPPED,
                    error=f"xTB is not installed: {error}",
                    property_name=self.property_name,
                )
            return OracleResult(
                StepStatus.FAILED,
                error=error,
                property_name=self.property_name,
            )

        data = getattr(result, "data", None) or {}
        value = data.get(self.property_name)
        if value is None:
            # The run succeeded but did not print the property.  That is a
            # failure to answer, not a zero: a loop reading 0.0 here would
            # select the candidate that produced no output.
            return OracleResult(
                StepStatus.FAILED,
                error=(
                    f"xTB run produced no {self.property_name} "
                    f"(parsed keys: {sorted(data)})"
                ),
                property_name=self.property_name,
            )

        return OracleResult(
            StepStatus.SUCCESS,
            value=float(value),
            property_name=self.property_name,
        )
