"""Abstract base classes for the DELFIN Dashboard job backend."""

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from typing import Any, List, Optional, Tuple


@dataclass
class SubmitResult:
    """Result of a job submission (mirrors subprocess.CompletedProcess API)."""
    returncode: int
    stdout: str = ''
    stderr: str = ''


@dataclass
class JobInfo:
    """Information about a single job (backend-agnostic)."""
    job_id: Any
    name: str = ''
    mode: str = ''
    status: str = ''
    submit_time: str = ''
    start_time: str = ''
    pal: int = 0
    maxcore: int = 0
    time_limit: str = ''
    job_dir: str = ''
    extra: dict = field(default_factory=dict)


class JobBackend(ABC):
    """Abstract interface for job submission/management backends."""

    #: Set by the dashboard (DashboardContext): a callable that answers True
    #: while a view that shows jobs is on screen.  Backends that query a
    #: shared cluster service use it to keep periodic refreshes off that
    #: service while nobody is looking.  None: no dashboard, always "visible".
    jobs_view_visible = None

    @abstractmethod
    def submit_delfin(self, job_dir, job_name, mode='delfin',
                      time_limit='48:00:00', pal=40, maxcore=6000,
                      override=None, build_mult=None,
                      co2_species_delta=None, extra_env=None) -> SubmitResult:
        """Submit a DELFIN calculation job."""

    @abstractmethod
    def submit_orca(self, job_dir, job_name, inp_file,
                    time_limit='48:00:00', pal=40, maxcore=6000,
                    pre_inp_file=None) -> SubmitResult:
        """Submit a standalone ORCA job.

        ``pre_inp_file`` names a second ORCA input to run first, in the same
        job and directory: an MLIP pre-optimisation that writes the geometry
        ``inp_file`` reads.  The main input starts only if the pre-run
        succeeds.  Resource parsing stays on the main input.
        """

    def submit_hyperpol_xtb(self, job_dir, job_name, xyz_file, label,
                            time_limit='48:00:00', pal=4, maxcore=1000,
                            use_bfw: bool = False) -> SubmitResult:
        """Submit a single-file hyperpol_xtb job."""
        return SubmitResult(1, stderr='hyperpol_xtb not supported on this backend')

    def submit_tadf_xtb(self, job_dir, job_name, xyz_file, label,
                        time_limit='48:00:00', pal=4, maxcore=1000,
                        use_bfw: bool = False) -> SubmitResult:
        """Submit a single-file tadf_xtb job."""
        return SubmitResult(1, stderr='tadf_xtb not supported on this backend')

    def submit_turbomole(self, job_dir, job_name, module='ridft',
                         time_limit='48:00:00', nprocs=40, mem_per_cpu=6000,
                         para_arch='SMP') -> SubmitResult:
        """Submit a TURBOMOLE job (only supported on SLURM)."""
        return SubmitResult(1, stderr='TURBOMOLE not supported on this backend')

    @abstractmethod
    def list_jobs(self, force: bool = False) -> List[JobInfo]:
        """Return list of active jobs.

        Backends that query a shared cluster service may rate-limit this and
        serve a cached answer; ``force=True`` requests fresh data and is
        reserved for explicit user actions, never for periodic refreshes.
        """

    @abstractmethod
    def cancel_job(self, job_id) -> Tuple[bool, str]:
        """Cancel a job. Returns (success, message)."""

    def get_pending_start_times(self) -> list:
        """Return estimated start times for pending jobs (SLURM only)."""
        return []

    def account_standing(self) -> Optional[dict]:
        """Fairshare and account limits (SLURM only); None when there are none."""
        return None

    @property
    def supports_turbomole(self) -> bool:
        return False

    @property
    def backend_name(self) -> str:
        return self.__class__.__name__
