"""xTB optimization adapters (via ORCA's built-in xTB methods)."""

from __future__ import annotations

import shutil
import time
from pathlib import Path
from typing import Any, Optional

from delfin.tools._base import StepAdapter
from delfin.tools._types import StepResult, StepStatus
from delfin.tools._registry import register
from delfin.tools._spec import DataKeySpec, ParamSpec


def _mpi_note(out_path: Path) -> Optional[str]:
    """delfin.orca.mpi_cannot_start_note, imported late like run_orca."""
    from delfin.orca import mpi_cannot_start_note
    return mpi_cannot_start_note(out_path)

_XTB_PARAMS = (
    ParamSpec("charge", "int", required=True, description="Molecular charge"),
    ParamSpec("mult", "int", default=1, description="Spin multiplicity (2S+1)"),
    ParamSpec("method", "str", default="XTB2", enum=("XTB1", "XTB2"),
              description="GFN-xTB method"),
    ParamSpec("maxcore", "int", default=1000, unit="MB", description="Memory per core"),
)


def _read_xyz_coords(xyz_path: Path) -> str:
    """Read an XYZ file and return only the coordinate lines (no header)."""
    lines = xyz_path.read_text().strip().splitlines()
    if len(lines) < 3:
        return "\n".join(lines)
    # Standard XYZ: line 0 = atom count, line 1 = comment, rest = coords
    try:
        int(lines[0].strip())
        return "\n".join(lines[2:])
    except ValueError:
        # Already raw coords (no header)
        return "\n".join(lines)


def _build_orca_xtb_input(
    method: str,
    keyword: str,
    charge: int,
    mult: int,
    cores: int,
    maxcore: int,
    coords: str,
) -> str:
    """Build an ORCA input file for xTB calculations."""
    if method not in ("XTB1", "XTB2"):
        raise ValueError(
            f"method must be one of ('XTB1', 'XTB2'), got {method!r}. "
            "ORCA's built-in xTB methods are XTB1 and XTB2; "
            "GFN0/GFNFF native-xTB workflows live in delfin/tools/adapters/xtb_native.py."
        )
    return (
        f"!{method} {keyword}\n"
        f"%maxcore {maxcore}\n"
        f"%pal nprocs {cores} end\n"
        f"*xyz {charge} {mult}\n"
        f"{coords}\n"
        f"*\n"
    )


def _run_xtb_job(
    adapter: StepAdapter,
    work_dir: Path,
    geometry: Optional[Path],
    cores: int,
    *,
    keyword: str,
    stem: str,
    result_xyz: str,
    failure_note: str,
    **kwargs: Any,
) -> StepResult:
    """One ORCA-driven xTB job: build the input, write it, launch it, read the
    result geometry back.

    ``xtb_opt`` and ``xtb_goat`` were the same run path written twice. The
    census row that recorded the clone is ``clone-size 151`` anchored at
    ``delfin/tools/adapters/xtb.py::XtbGoatAdapter.execute`` and
    ``::XtbOptAdapter.execute``; that row is removed on this tree, and 151 is
    not an identifier on its own (four clusters shared that size at the base
    commit). They differ only in the ORCA task keyword,
    the stem of the three run files, the name of the file the result geometry
    arrives in, and the failure note — all passed in as data here. The
    generated input text, the run_orca argv and the StepResult fields are
    byte-identical to what each adapter's own body produced; frozen in
    ``tests/fixtures/xtb_execute_golden.json`` and re-checked by
    ``tests/test_xtb_execute_paths_share_one_run_path.py``.
    """
    start = time.monotonic()
    charge = kwargs["charge"]
    mult = kwargs.get("mult", 1)
    method = kwargs.get("method", "XTB2")
    maxcore = kwargs.get("maxcore", 1000)

    if geometry is None:
        return adapter._make_result(
            adapter.name, StepStatus.FAILED, work_dir, start,
            error="geometry is required")

    coords = _read_xyz_coords(geometry)
    inp_content = _build_orca_xtb_input(
        method, keyword, charge, mult, cores, maxcore, coords)

    inp_path = work_dir / f"{stem}.inp"
    out_path = work_dir / f"{stem}.out"
    xyz_path = work_dir / result_xyz
    inp_path.write_text(inp_content)

    from delfin.orca import run_orca
    success = run_orca(str(inp_path), str(out_path), working_dir=work_dir)

    if success and xyz_path.is_file():
        return adapter._make_result(
            adapter.name, StepStatus.SUCCESS, work_dir, start,
            geometry=xyz_path,
            output_file=out_path,
            data={"method": method},
        )
    return adapter._make_result(
        adapter.name, StepStatus.FAILED, work_dir, start,
        output_file=out_path if out_path.is_file() else None,
        error=_mpi_note(out_path) or failure_note,
    )


class XtbOptAdapter(StepAdapter):
    name = "xtb_opt"
    description = "GFN2-xTB geometry optimization via ORCA"
    produces_geometry = True
    category = "semiempirical"
    params = _XTB_PARAMS
    consumes = ("geometry",)
    data_keys = (DataKeySpec("method", "str", "", "xTB method used"),)
    requires_binaries = ("orca",)   # runs via ORCA's built-in xTB

    def validate_params(self, **kwargs: Any) -> None:
        if "charge" not in kwargs:
            raise ValueError("'charge' parameter is required")

    def execute(self, work_dir: Path, *, geometry: Optional[Path] = None, cores: int = 1, **kwargs: Any) -> StepResult:
        return _run_xtb_job(
            self, work_dir, geometry, cores,
            keyword="OPT", stem="xtb_opt", result_xyz="xtb_opt.xyz",
            failure_note="xTB optimization failed or output XYZ not produced",
            **kwargs)


class XtbGoatAdapter(StepAdapter):
    name = "xtb_goat"
    description = "GOAT conformer search via ORCA's built-in xTB"
    produces_geometry = True
    category = "semiempirical"
    params = _XTB_PARAMS
    consumes = ("geometry",)
    data_keys = (DataKeySpec("method", "str", "", "xTB method used"),)
    requires_binaries = ("orca",)

    def validate_params(self, **kwargs: Any) -> None:
        if "charge" not in kwargs:
            raise ValueError("'charge' parameter is required")

    def execute(self, work_dir: Path, *, geometry: Optional[Path] = None, cores: int = 1, **kwargs: Any) -> StepResult:
        return _run_xtb_job(
            self, work_dir, geometry, cores,
            keyword="GOAT", stem="xtb_goat",
            result_xyz="xtb_goat.globalminimum.xyz",
            failure_note="GOAT search failed or global minimum XYZ not produced",
            **kwargs)


register(XtbOptAdapter())
register(XtbGoatAdapter())
