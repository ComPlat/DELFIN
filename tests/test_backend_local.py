import importlib.util
import sys
import types
from pathlib import Path


_ROOT = Path(__file__).resolve().parents[1] / "delfin"
_MODULE_PATH = _ROOT / "dashboard" / "backend_local.py"

# The real packages first: a bare package stub in sys.modules has no
# __init__ attributes and answers for every later test in the process.
try:
    import delfin.dashboard  # noqa: F401
except Exception:
    pass

if "delfin" not in sys.modules:
    _PKG = types.ModuleType("delfin")
    _PKG.__path__ = [str(_ROOT)]
    _PKG.__version__ = "test"
    sys.modules["delfin"] = _PKG

if "delfin.dashboard" not in sys.modules:
    _DASHBOARD_PKG = types.ModuleType("delfin.dashboard")
    _DASHBOARD_PKG.__path__ = [str(_ROOT / "dashboard")]
    sys.modules["delfin.dashboard"] = _DASHBOARD_PKG

# Use the REAL module wherever it can be imported, and only fill in what
# is missing. A bare ModuleType put into sys.modules has no __file__ and
# outlives this file — pytest imports every test module into one process,
# so the stub then answers for the rest of the run. Any later module doing
# "from .helpers import disable_spellcheck" gets
# "cannot import name ... (unknown location)", pointing at a file that is
# perfectly fine. That is how it reached CI: the browser tests began
# importing the dashboard, and this file sorts before them.
try:
    import delfin.dashboard.helpers as _HELPERS
except Exception:
    _HELPERS = types.ModuleType("delfin.dashboard.helpers")
    sys.modules["delfin.dashboard.helpers"] = _HELPERS

if not hasattr(_HELPERS, "parse_time_to_seconds"):
    def _parse_time_to_seconds(value):
        parts = str(value).split(":")
        if len(parts) != 3:
            raise ValueError(f"Unsupported time format: {value}")
        hours, minutes, seconds = (int(part) for part in parts)
        return hours * 3600 + minutes * 60 + seconds

    _HELPERS.parse_time_to_seconds = _parse_time_to_seconds

# The same rule for the module under test. Executing a second copy from
# the file and putting it into sys.modules leaves the package attribute
# delfin.dashboard.backend_local on the first copy: a later test that
# patches ``from delfin.dashboard import backend_local`` then patches the
# copy no caller uses, while ``from delfin.dashboard.backend_local import
# LocalJobBackend`` reaches the other one.
try:
    import delfin.dashboard.backend_local as _MODULE
except Exception:
    _SPEC = importlib.util.spec_from_file_location(
        "delfin.dashboard.backend_local", _MODULE_PATH)
    if _SPEC is None or _SPEC.loader is None:
        raise RuntimeError(f"Could not load backend_local module from {_MODULE_PATH}")
    _MODULE = importlib.util.module_from_spec(_SPEC)
    sys.modules[_SPEC.name] = _MODULE
    _SPEC.loader.exec_module(_MODULE)


def test_local_backend_always_uses_python_runner(monkeypatch, tmp_path):
    monkeypatch.setattr(_MODULE.threading.Thread, "start", lambda self: None)

    backend = _MODULE.LocalJobBackend()

    assert backend._has_launch_target() is True
    assert backend._build_launch_command(3600) == [
        "timeout",
        "3600",
        sys.executable,
        "-m",
        "delfin.dashboard.local_runner",
    ]


def test_local_backend_can_oversubscribe_cores_when_enabled(monkeypatch, tmp_path):
    monkeypatch.setattr(_MODULE.threading.Thread, "start", lambda self: None)
    backend = _MODULE.LocalJobBackend(
        max_cores=12,
        max_ram_mb=1_400_000,
        allow_oversubscribe=True,
        oversubscribe_factor=2.0,
    )

    jobs_data = {
        "jobs": [
            {"job_id": 1, "status": "RUNNING", "pal": 8, "maxcore": 1000},
            {"job_id": 2, "status": "PENDING", "pal": 8, "maxcore": 1000, "job_dir": str(tmp_path)},
        ]
    }

    monkeypatch.setattr(backend, "_load_jobs", lambda: jobs_data)
    monkeypatch.setattr(backend, "_save_jobs", lambda data: None)
    monkeypatch.setattr(backend, "_update_job_status", lambda job, **_kwargs: job)
    started = []
    monkeypatch.setattr(backend, "_start_job", lambda job, data: started.append(job["job_id"]) or True)

    changed = backend._try_start_pending_jobs()

    assert changed is True
    assert started == [2]


def test_local_backend_can_oversubscribe_ram_when_enabled(monkeypatch, tmp_path):
    monkeypatch.setattr(_MODULE.threading.Thread, "start", lambda self: None)
    backend = _MODULE.LocalJobBackend(
        max_cores=384,
        max_ram_mb=1_000,
        allow_oversubscribe=True,
        oversubscribe_factor=1.5,
    )

    jobs_data = {
        "jobs": [
            {"job_id": 1, "status": "RUNNING", "pal": 1, "maxcore": 900},
            {"job_id": 2, "status": "PENDING", "pal": 1, "maxcore": 500, "job_dir": str(tmp_path)},
        ]
    }

    monkeypatch.setattr(backend, "_load_jobs", lambda: jobs_data)
    monkeypatch.setattr(backend, "_save_jobs", lambda data: None)
    monkeypatch.setattr(backend, "_update_job_status", lambda job, **_kwargs: job)
    started = []
    monkeypatch.setattr(backend, "_start_job", lambda job, data: started.append(job["job_id"]) or True)

    changed = backend._try_start_pending_jobs()

    assert changed is True
    assert started == [2]


def test_local_backend_oversubscribe_budget_is_integer(monkeypatch, tmp_path):
    monkeypatch.setattr(_MODULE.threading.Thread, "start", lambda self: None)
    backend = _MODULE.LocalJobBackend(
        max_cores=12,
        max_ram_mb=1_400_000,
        allow_oversubscribe=True,
        oversubscribe_factor=1.1,
    )

    assert backend._core_budget() == 13
    assert backend._ram_budget() == 1_540_000


def test_local_backend_keeps_running_when_wrapper_pid_is_gone_but_children_are_active(monkeypatch, tmp_path):
    monkeypatch.setattr(_MODULE.threading.Thread, "start", lambda self: None)
    backend = _MODULE.LocalJobBackend()

    job = {
        "job_id": 42,
        "status": "RUNNING",
        "pid": 1234,
        "pgid": 1234,
        "job_dir": str(tmp_path),
    }

    def _raise_child_process_error(pid, flags):
        raise ChildProcessError

    def _raise_process_lookup_error(pid, sig):
        raise ProcessLookupError

    monkeypatch.setattr(_MODULE.os, "waitpid", _raise_child_process_error)
    monkeypatch.setattr(_MODULE.os, "kill", _raise_process_lookup_error)
    monkeypatch.setattr(backend, "_job_has_active_processes", lambda *_args, **_kwargs: True)

    updated = backend._update_job_status(job)

    assert updated["status"] == "RUNNING"


def test_local_backend_marks_wrapperless_job_failed_when_no_active_process_or_exit_code(monkeypatch, tmp_path):
    monkeypatch.setattr(_MODULE.threading.Thread, "start", lambda self: None)
    backend = _MODULE.LocalJobBackend()

    job = {
        "job_id": 43,
        "status": "RUNNING",
        "pid": 5678,
        "pgid": 5678,
        "job_dir": str(tmp_path),
    }

    def _raise_child_process_error(pid, flags):
        raise ChildProcessError

    def _raise_process_lookup_error(pid, sig):
        raise ProcessLookupError

    monkeypatch.setattr(_MODULE.os, "waitpid", _raise_child_process_error)
    monkeypatch.setattr(_MODULE.os, "kill", _raise_process_lookup_error)
    monkeypatch.setattr(backend, "_job_has_active_processes", lambda *_args, **_kwargs: False)

    updated = backend._update_job_status(job)

    assert updated["status"] == "FAILED"


def test_local_backend_detects_active_job_processes_from_process_table(monkeypatch, tmp_path):
    monkeypatch.setattr(_MODULE.threading.Thread, "start", lambda self: None)
    backend = _MODULE.LocalJobBackend()

    job = {
        "job_id": 44,
        "status": "RUNNING",
        "pid": 1111,
        "pgid": 2222,
        "job_dir": str(tmp_path / "calc_job"),
    }

    process_table = [
        (3333, 9999, "/opt/orca_6_1_1/orca /elsewhere/input.inp", "/elsewhere"),
        (4444, 2222, "/opt/orca_6_1_1/orca /elsewhere/other.inp", "/elsewhere"),
        (5555, 7777, f"/opt/orca_6_1_1/orca {job['job_dir']}/input.inp", "/elsewhere"),
    ]

    assert backend._job_has_active_processes(job, process_table=process_table) is True


def test_local_backend_detects_active_job_processes_from_cwd(monkeypatch, tmp_path):
    monkeypatch.setattr(_MODULE.threading.Thread, "start", lambda self: None)
    backend = _MODULE.LocalJobBackend()

    job_dir = tmp_path / "calc_job"
    job = {
        "job_id": 45,
        "status": "RUNNING",
        "pid": 1111,
        "pgid": 2222,
        "job_dir": str(job_dir),
    }

    process_table = [
        (3333, 9999, "/opt/orca_6_1_1/orca /elsewhere/input.inp", "/elsewhere"),
        (4444, 7777, "/opt/orca_6_1_1/orca /elsewhere/other.inp", str(job_dir / "tmp")),
    ]

    assert backend._job_has_active_processes(job, process_table=process_table) is True


def test_local_backend_live_load_bypass_can_start_one_extra_job(monkeypatch, tmp_path):
    monkeypatch.setattr(_MODULE.threading.Thread, "start", lambda self: None)
    backend = _MODULE.LocalJobBackend(
        max_cores=16,
        max_ram_mb=1_000,
        allow_live_load_bypass=True,
        live_cpu_target_factor=0.95,
        live_min_free_ram_mb=128,
    )

    jobs_data = {
        "jobs": [
            {"job_id": 1, "status": "RUNNING", "pal": 8, "maxcore": 100},
            {"job_id": 2, "status": "RUNNING", "pal": 8, "maxcore": 100},
            {"job_id": 3, "status": "PENDING", "pal": 4, "maxcore": 100, "job_dir": str(tmp_path / "job3")},
            {"job_id": 4, "status": "PENDING", "pal": 4, "maxcore": 100, "job_dir": str(tmp_path / "job4")},
        ]
    }

    monkeypatch.setattr(backend, "_load_jobs", lambda: jobs_data)
    monkeypatch.setattr(backend, "_save_jobs", lambda data: None)
    monkeypatch.setattr(backend, "_update_job_status", lambda job, **_kwargs: job)
    monkeypatch.setattr(backend, "_list_processes", lambda: [])
    monkeypatch.setattr(backend, "_current_cpu_load", lambda: 8.0)
    monkeypatch.setattr(backend, "_current_available_ram_mb", lambda: 512)
    started = []
    monkeypatch.setattr(backend, "_start_job", lambda job, data: started.append(job["job_id"]) or True)

    changed = backend._try_start_pending_jobs()

    assert changed is True
    assert started == [3]


def test_local_backend_live_load_bypass_respects_cpu_and_ram_guards(monkeypatch, tmp_path):
    monkeypatch.setattr(_MODULE.threading.Thread, "start", lambda self: None)
    backend = _MODULE.LocalJobBackend(
        max_cores=16,
        max_ram_mb=1_000,
        allow_live_load_bypass=True,
        live_cpu_target_factor=0.95,
        live_min_free_ram_mb=256,
    )

    jobs_data = {
        "jobs": [
            {"job_id": 1, "status": "RUNNING", "pal": 8, "maxcore": 100},
            {"job_id": 2, "status": "RUNNING", "pal": 8, "maxcore": 100},
            {"job_id": 3, "status": "PENDING", "pal": 4, "maxcore": 100, "job_dir": str(tmp_path / "job3")},
        ]
    }

    monkeypatch.setattr(backend, "_load_jobs", lambda: jobs_data)
    monkeypatch.setattr(backend, "_save_jobs", lambda data: None)
    monkeypatch.setattr(backend, "_update_job_status", lambda job, **_kwargs: job)
    monkeypatch.setattr(backend, "_list_processes", lambda: [])
    monkeypatch.setattr(backend, "_current_cpu_load", lambda: 13.0)
    monkeypatch.setattr(backend, "_current_available_ram_mb", lambda: 128)
    started = []
    monkeypatch.setattr(backend, "_start_job", lambda job, data: started.append(job["job_id"]) or True)

    changed = backend._try_start_pending_jobs()

    assert changed is False
    assert started == []


def test_local_backend_does_not_enqueue_duplicate_active_submission(monkeypatch, tmp_path):
    monkeypatch.setattr(_MODULE.threading.Thread, "start", lambda self: None)
    backend = _MODULE.LocalJobBackend()

    job_dir = tmp_path / "calc_job"
    jobs_data = {
        "_next_job_id": 1002,
        "jobs": [
            {
                "job_id": 1001,
                "name": "recalc_calc_job",
                "mode": "delfin-recalc",
                "status": "RUNNING",
                "pid": 1234,
                "pgid": 1234,
                "job_dir": str(job_dir),
                "inp_file": None,
                "override": None,
                "xyz_file": None,
                "workflow_label": None,
                "pal": 40,
                "maxcore": 6000,
            }
        ],
    }

    monkeypatch.setattr(backend, "_load_jobs", lambda: jobs_data)
    saves = []
    monkeypatch.setattr(backend, "_save_jobs", lambda data: saves.append(data.copy()))
    monkeypatch.setattr(backend, "_list_processes", lambda: [])
    monkeypatch.setattr(backend, "_update_job_status", lambda job, **_kwargs: job)
    start_calls = []
    monkeypatch.setattr(backend, "_try_start_pending_jobs", lambda: start_calls.append(True))

    result = backend.submit_delfin(job_dir, "recalc_calc_job", mode="delfin-recalc")

    assert result.returncode == 0
    assert "already active as 1001" in result.stdout
    assert len(jobs_data["jobs"]) == 1
    assert start_calls == []
