"""Local job backend: JSON-based queue with a background worker thread."""

import importlib.util
import json
import os
import signal
import subprocess
import sys
import threading
import time as _time
from datetime import datetime
from pathlib import Path
from typing import List, Tuple

from delfin.qm_runtime import binary_env_var_name, canonical_tool_name

from .backend_base import JobBackend, JobInfo, SubmitResult
from .helpers import parse_time_to_seconds


class LocalJobBackend(JobBackend):
    """Local server backend using a JSON job queue and subprocess execution."""

    def __init__(self, orca_base=None,
                 jobs_file=None, tool_binaries=None,
                 max_cores=384, max_ram_mb=1_400_000,
                 allow_oversubscribe=False, oversubscribe_factor=1.0,
                 allow_live_load_bypass=False, live_cpu_target_factor=0.95,
                 live_min_free_ram_mb=64_000):
        self.orca_base = orca_base
        self.jobs_file = Path(jobs_file) if jobs_file else Path.home() / '.delfin_jobs.json'
        self.tool_binaries = {
            canonical_tool_name(name): str(value).strip()
            for name, value in (tool_binaries or {}).items()
            if str(value or '').strip()
        }
        self.max_cores = max_cores
        self.max_ram_mb = max_ram_mb
        self.allow_oversubscribe = bool(allow_oversubscribe)
        try:
            factor = float(oversubscribe_factor)
        except (TypeError, ValueError):
            factor = 1.0
        self.oversubscribe_factor = max(1.0, factor)
        self.allow_live_load_bypass = bool(allow_live_load_bypass)
        try:
            live_factor = float(live_cpu_target_factor)
        except (TypeError, ValueError):
            live_factor = 0.95
        self.live_cpu_target_factor = max(0.1, live_factor)
        try:
            live_min_ram = int(live_min_free_ram_mb)
        except (TypeError, ValueError):
            live_min_ram = 64_000
        self.live_min_free_ram_mb = max(1, live_min_ram)
        self._next_job_id_key = '_next_job_id'
        self._lock = threading.Lock()
        self._worker_running = True
        self._worker_thread = threading.Thread(
            target=self._queue_worker, daemon=True, name='delfin-queue'
        )
        self._worker_thread.start()

    def _core_budget(self) -> int:
        budget = int(self.max_cores)
        if not self.allow_oversubscribe:
            return budget
        boosted = int(round(float(self.max_cores) * float(self.oversubscribe_factor)))
        return max(budget, boosted)

    def _ram_budget(self) -> int:
        budget = int(self.max_ram_mb)
        if not self.allow_oversubscribe:
            return budget
        boosted = int(round(float(self.max_ram_mb) * float(self.oversubscribe_factor)))
        return max(budget, boosted)

    def _live_cpu_target(self) -> float:
        return max(1.0, float(self.max_cores) * float(self.live_cpu_target_factor))

    def _has_launch_target(self):
        return importlib.util.find_spec('delfin.dashboard.local_runner') is not None

    def _build_launch_command(self, timeout_secs):
        return [
            'timeout',
            str(timeout_secs),
            sys.executable,
            '-m',
            'delfin.dashboard.local_runner',
        ]

    # ------------------------------------------------------------------
    # Persistence
    # ------------------------------------------------------------------
    def _load_jobs(self):
        if self.jobs_file.exists():
            try:
                return json.loads(self.jobs_file.read_text())
            except (json.JSONDecodeError, IOError):
                return {self._next_job_id_key: 1001, 'jobs': []}
        return {self._next_job_id_key: 1001, 'jobs': []}

    def _save_jobs(self, data):
        self.jobs_file.write_text(json.dumps(data, indent=2, default=str))

    # ------------------------------------------------------------------
    # Status helpers
    # ------------------------------------------------------------------
    def _list_processes(self):
        """A snapshot of the running processes.

        It costs a whole ``ps`` -- which reads all of /proc whatever filter it
        is given -- plus a readlink per process. Cheap on a workstation and
        not on a shared login node: measured on a 384-core host with 6465
        processes, 0.67 s a reading.

        Building the dashboard took nine of them, once per tab that lists
        jobs, and every one was asked only so that RUNNING jobs could be
        checked. With no job running there was nothing to check and the
        reading was thrown away, which is why the callers ask first now.
        """
        try:
            result = subprocess.run(
                ['ps', '-eo', 'pid=,pgid=,args='],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                check=False,
            )
        except Exception:
            return []
        if result.returncode != 0:
            return []

        processes = []
        for line in result.stdout.splitlines():
            parts = line.strip().split(None, 2)
            if len(parts) < 3:
                continue
            try:
                proc_pid = int(parts[0])
                proc_pgid = int(parts[1])
            except ValueError:
                continue
            try:
                cwd = os.readlink(Path('/proc') / str(proc_pid) / 'cwd')
            except Exception:
                cwd = None
            processes.append((proc_pid, proc_pgid, parts[2], cwd))
        return processes

    @staticmethod
    def _any_running(jobs):
        """Whether any of *jobs* still claims to be running.

        Only a RUNNING job is ever checked against the process table, so with
        none of them running there is nothing the reading could answer.
        """
        return any(job.get('status') == 'RUNNING' for job in (jobs or ()))

    def _job_has_active_processes(self, job, process_table=None,
                                  trust_stored_numbers=True):
        """Detect live descendants or subprocesses that still belong to a job.

        Two witnesses: the stored pid/pgid still holding a process, or the
        directory evidence (:meth:`_job_process_evidence`), which does not
        depend on a stored number. ``trust_stored_numbers=False`` drops the
        first witness — the caller's identity check found the number
        doubtful, and a stranger holding it is not the job.
        """
        if not str(job.get('job_dir') or '').strip():
            return False

        try:
            wrapper_pid = int(job.get('pid')) if job.get('pid') is not None else None
        except (TypeError, ValueError):
            wrapper_pid = None
        try:
            wrapper_pgid = int(job.get('pgid')) if job.get('pgid') is not None else None
        except (TypeError, ValueError):
            wrapper_pgid = None
        if not trust_stored_numbers:
            wrapper_pid = wrapper_pgid = None

        current_pid = os.getpid()
        if process_table is None:
            process_table = self._list_processes()
        for proc_pid, proc_pgid, args, cwd in process_table:
            if proc_pid == current_pid:
                continue
            if wrapper_pid is not None and proc_pid == wrapper_pid:
                return True
            if wrapper_pgid is not None and proc_pgid == wrapper_pgid:
                return True
        return bool(self._job_process_evidence(job, process_table=process_table))

    def _job_process_evidence(self, job, process_table=None):
        """Processes whose link to *job* is the job directory itself: a cwd
        inside it, or its name in the command line. Returns (pid, pgid)
        pairs. This witness does not depend on a stored number, so it is
        what remains after a restart handed the job's number to a stranger.
        """
        job_dir = str(job.get('job_dir') or '').strip()
        if not job_dir:
            return []
        job_dir_prefix = job_dir.rstrip(os.sep) + os.sep

        current_pid = os.getpid()
        if process_table is None:
            process_table = self._list_processes()
        found = []
        for proc_pid, _proc_pgid, args, cwd in process_table:
            if proc_pid == current_pid:
                continue
            if job_dir in args:
                found.append((proc_pid, _proc_pgid))
            elif cwd and (cwd == job_dir or cwd.startswith(job_dir_prefix)):
                found.append((proc_pid, _proc_pgid))
        return found

    @staticmethod
    def _record_epoch(job):
        """The record's launch moment as seconds since the epoch, or None.

        ``start_time`` is written with ``datetime.now().isoformat()`` at
        launch. ``proc_identity.not_the_process`` compares a wall-clock
        launch with the process's own start when no fingerprint was
        recorded — which is every record written before this existed.
        """
        raw = str(job.get('start_time') or '')
        if not raw:
            return None
        try:
            return datetime.fromisoformat(raw).timestamp()
        except ValueError:
            return None

    @staticmethod
    def _carries_job_id(pid, job_id) -> bool:
        """Whether process *pid* runs with ``DELFIN_JOB_ID=<job_id>`` in its
        environment. False when that cannot be read."""
        try:
            env = Path(f'/proc/{int(pid)}/environ').read_bytes()
        except (OSError, ValueError):
            return False
        return f'DELFIN_JOB_ID={job_id}'.encode() in env.split(b'\0')

    def _update_job_status(self, job, process_table=None):
        if job['status'] not in ('RUNNING',):
            return job
        pid = job.get('pid')
        doubt = ""
        if pid is not None:
            try:
                wpid, _ = os.waitpid(pid, os.WNOHANG)
                if wpid == 0:
                    return job
            except ChildProcessError:
                # The dashboard is not this job's parent any more (after a
                # restart it never was): ask the ONE reader of a process's
                # identity whether the number still names the job, with the
                # fingerprint recorded beside it at launch. A plain
                # kill(pid, 0) says only that the number is taken — after a
                # reboot it may be taken by a stranger. Doubt here does not
                # end the job: the directory evidence below still gets to
                # keep it RUNNING on a witness that is not the number.
                from delfin.agent import proc_identity
                doubt = proc_identity.not_the_process(
                    pid, str(job.get('proc_start') or ''),
                    started=self._record_epoch(job))
                if not doubt:
                    return job

        if self._job_has_active_processes(
                job, process_table=process_table,
                trust_stored_numbers=not doubt):
            return job

        job_dir = job.get('job_dir', '')
        job_id = job.get('job_id', 0)
        exit_code_file = Path(job_dir) / f'.exit_code_{job_id}'
        if exit_code_file.exists():
            try:
                code = int(exit_code_file.read_text().strip())
                if code == 0:
                    job['status'] = 'COMPLETED'
                elif code == 124:
                    job['status'] = 'TIMEOUT'
                else:
                    job['status'] = 'FAILED'
            except (ValueError, IOError):
                job['status'] = 'FAILED'
        else:
            job['status'] = 'FAILED'
        return job

    def _same_submission_target(self, existing_job, *, job_dir, mode, inp_file=None,
                                override=None, xyz_file=None, workflow_label=None):
        """Return True when an enqueue request targets the same logical local job."""
        if existing_job.get('mode') != mode:
            return False
        if str(existing_job.get('job_dir') or '') != str(job_dir):
            return False

        def _norm(value):
            text = str(value).strip()
            return text if text else None

        return (
            _norm(existing_job.get('inp_file')) == _norm(inp_file) and
            _norm(existing_job.get('override')) == _norm(override) and
            _norm(existing_job.get('xyz_file')) == _norm(xyz_file) and
            _norm(existing_job.get('workflow_label')) == _norm(workflow_label)
        )

    def _get_running_resources(self):
        data = self._load_jobs()
        total_cores = 0
        total_ram_mb = 0
        for job in data.get('jobs', []):
            if job['status'] == 'RUNNING':
                total_cores += job.get('pal', 0)
                total_ram_mb += job.get('pal', 0) * job.get('maxcore', 0)
        return total_cores, total_ram_mb

    def _current_cpu_load(self):
        try:
            return max(0.0, float(os.getloadavg()[0]))
        except (AttributeError, OSError, ValueError):
            return None

    def _current_available_ram_mb(self):
        meminfo = Path('/proc/meminfo')
        try:
            for line in meminfo.read_text().splitlines():
                if not line.startswith('MemAvailable:'):
                    continue
                parts = line.split()
                if len(parts) < 2:
                    break
                return max(0, int(parts[1]) // 1024)
        except Exception:
            return None
        return None

    def _can_start_with_live_headroom(self, job, current_cpu_load=None, available_ram_mb=None):
        if not self.allow_live_load_bypass:
            return False
        if current_cpu_load is None:
            current_cpu_load = self._current_cpu_load()
        if available_ram_mb is None:
            available_ram_mb = self._current_available_ram_mb()
        if current_cpu_load is None or available_ram_mb is None:
            return False

        needed_cores = max(1, int(job.get('pal', 40) or 40))
        if current_cpu_load + needed_cores > self._live_cpu_target():
            return False
        if available_ram_mb < self.live_min_free_ram_mb:
            return False
        return True

    # ------------------------------------------------------------------
    # Job start / queue management
    # ------------------------------------------------------------------
    def _start_job(self, job, data):
        timeout_secs = parse_time_to_seconds(job.get('time_limit', '48:00:00'))
        env = os.environ.copy()
        env['DELFIN_MODE'] = job['mode']
        env['DELFIN_JOB_NAME'] = job['name']
        env['DELFIN_JOB_ID'] = str(job['job_id'])
        if self.orca_base:
            env['DELFIN_ORCA_BASE'] = self.orca_base
        if job.get('inp_file'):
            env['DELFIN_INP_FILE'] = job['inp_file']
        if job.get('override'):
            env['DELFIN_OVERRIDE'] = job['override']
        if job.get('build_mult') is not None:
            env['BUILD_MULTIPLICITY'] = str(job['build_mult'])
        if job.get('co2_species_delta') is not None:
            env['DELFIN_CO2_SPECIES_DELTA'] = str(job['co2_species_delta'])
        if job.get('pal') is not None:
            env['DELFIN_PAL'] = str(job['pal'])
        if job.get('maxcore') is not None:
            env['DELFIN_MAXCORE'] = str(job['maxcore'])
        if job.get('xyz_file'):
            env['DELFIN_XYZ_FILE'] = str(job['xyz_file'])
        if job.get('workflow_label'):
            env['DELFIN_WORKFLOW_LABEL'] = str(job['workflow_label'])
        for key, value in (job.get('extra_env') or {}).items():
            if value is None:
                continue
            env[str(key)] = str(value)
        job_tool_binaries = job.get('tool_binaries', {}) or self.tool_binaries
        for tool_name, binary_path in job_tool_binaries.items():
            env[binary_env_var_name(tool_name)] = str(binary_path)

        try:
            log_file = Path(job['job_dir']) / f'delfin_{job["job_id"]}.out'
            log_fd = open(log_file, 'w')
            proc = subprocess.Popen(
                self._build_launch_command(timeout_secs),
                cwd=str(job['job_dir']),
                env=env,
                stdout=log_fd,
                stderr=subprocess.STDOUT,
                start_new_session=True,
            )
            job['pid'] = proc.pid
            job['pgid'] = os.getpgid(proc.pid)
            # The fingerprint of THIS life of the number, read from the owner
            # beside the launch: a later status check or cancel asks it before
            # believing the number (or signalling it) is still the job.
            from delfin.agent import proc_identity
            job['proc_start'] = proc_identity.process_start(proc.pid)
            job['status'] = 'RUNNING'
            job['start_time'] = datetime.now().isoformat()
            job['log_file'] = str(log_file)
            return True
        except Exception as e:
            job['status'] = 'FAILED'
            job['error'] = str(e)
            return False

    def _try_start_pending_jobs(self):
        with self._lock:
            data = self._load_jobs()
            jobs = data.get('jobs', [])
            process_table = (
                self._list_processes() if self._any_running(jobs) else [])

            changed = False
            for job in jobs:
                if job['status'] == 'RUNNING':
                    old_status = job['status']
                    self._update_job_status(job, process_table=process_table)
                    if job['status'] != old_status:
                        changed = True

            used_cores = sum(j.get('pal', 0) for j in jobs if j['status'] == 'RUNNING')
            used_ram = sum(j.get('pal', 0) * j.get('maxcore', 0)
                          for j in jobs if j['status'] == 'RUNNING')
            core_budget = self._core_budget()
            ram_budget = self._ram_budget()
            live_cpu_load = self._current_cpu_load() if self.allow_live_load_bypass else None
            available_ram_mb = (
                self._current_available_ram_mb() if self.allow_live_load_bypass else None
            )
            live_bypass_used = False

            for job in jobs:
                if job['status'] != 'PENDING':
                    continue
                needed_cores = job.get('pal', 40)
                needed_ram = job.get('pal', 40) * job.get('maxcore', 6000)
                fits_static_budget = (
                    used_cores + needed_cores <= core_budget and
                    used_ram + needed_ram <= ram_budget
                )
                fits_live_headroom = (
                    not fits_static_budget and
                    not live_bypass_used and
                    self._can_start_with_live_headroom(
                        job,
                        current_cpu_load=live_cpu_load,
                        available_ram_mb=available_ram_mb,
                    )
                )
                if fits_static_budget or fits_live_headroom:
                    if self._start_job(job, data):
                        used_cores += needed_cores
                        used_ram += needed_ram
                        if fits_live_headroom:
                            live_bypass_used = True
                            if live_cpu_load is not None:
                                live_cpu_load += max(1, int(needed_cores or 0))
                        changed = True
            if changed:
                self._save_jobs(data)
            return changed

    def _queue_worker(self):
        while self._worker_running:
            try:
                self._try_start_pending_jobs()
            except Exception:
                pass
            _time.sleep(30)

    # ------------------------------------------------------------------
    # Internal submit (enqueue)
    # ------------------------------------------------------------------
    def _enqueue(self, job_dir, mode, job_name, inp_file=None,
                 time_limit='48:00:00', override=None, build_mult=None,
                 pal=40, maxcore=6000, co2_species_delta=None,
                 xyz_file=None, workflow_label=None, extra_env=None):
        if not self._has_launch_target():
            return SubmitResult(
                1,
                stderr=(
                    'Neither the local run script nor the bundled Python '
                    'runner is available.'
                ),
            )

        with self._lock:
            data = self._load_jobs()
            process_table = (
                self._list_processes()
                if self._any_running(data.get('jobs', [])) else [])
            changed = False
            for job in data.get('jobs', []):
                if job.get('status') == 'RUNNING':
                    old_status = job['status']
                    self._update_job_status(job, process_table=process_table)
                    if job['status'] != old_status:
                        changed = True

            for job in data.get('jobs', []):
                if job.get('status') not in {'PENDING', 'RUNNING'}:
                    continue
                if self._same_submission_target(
                    job,
                    job_dir=job_dir,
                    mode=mode,
                    inp_file=inp_file,
                    override=override,
                    xyz_file=xyz_file,
                    workflow_label=workflow_label,
                ):
                    if changed:
                        self._save_jobs(data)
                    return SubmitResult(
                        0,
                        stdout=f'Local job already active as {job["job_id"]} ({job["status"]})',
                    )

            job_id = data.get(self._next_job_id_key, 1001)
            data[self._next_job_id_key] = job_id + 1

            job_entry = {
                'job_id': job_id,
                'name': job_name,
                'mode': mode,
                'pid': None,
                'pgid': None,
                'status': 'PENDING',
                'submit_time': datetime.now().isoformat(),
                'start_time': None,
                'job_dir': str(job_dir),
                'time_limit': time_limit,
                'pal': pal,
                'maxcore': maxcore,
                'inp_file': inp_file,
                'override': override,
                'build_mult': build_mult,
                'co2_species_delta': co2_species_delta,
                'xyz_file': xyz_file,
                'workflow_label': workflow_label,
                'extra_env': dict(extra_env or {}),
                'tool_binaries': dict(self.tool_binaries),
                'log_file': None,
            }
            data['jobs'].append(job_entry)
            self._save_jobs(data)

        self._try_start_pending_jobs()
        return SubmitResult(0, stdout=f'Submitted local job {job_id}')

    # ------------------------------------------------------------------
    # Public JobBackend interface
    # ------------------------------------------------------------------
    def submit_delfin(self, job_dir, job_name, mode='delfin',
                      time_limit='48:00:00', pal=40, maxcore=6000,
                      override=None, build_mult=None,
                      co2_species_delta=None, extra_env=None) -> SubmitResult:
        return self._enqueue(
            job_dir, mode, job_name,
            time_limit=time_limit, override=override,
            build_mult=build_mult, pal=pal, maxcore=maxcore,
            co2_species_delta=co2_species_delta, extra_env=extra_env,
        )

    def submit_orca(self, job_dir, job_name, inp_file,
                    time_limit='48:00:00', pal=40, maxcore=6000,
                    pre_inp_file=None) -> SubmitResult:
        # The runner does the pre-run itself, before the main input, and
        # stops the job if it fails -- the same order submit_delfin.sh
        # keeps for the cluster.  Passing it as an env var rather than
        # queueing two jobs keeps the pair in one directory and one log.
        extra_env = {'DELFIN_PRE_INP_FILE': pre_inp_file} if pre_inp_file else None
        return self._enqueue(
            job_dir, 'orca', job_name, inp_file=inp_file,
            time_limit=time_limit, pal=pal, maxcore=maxcore,
            extra_env=extra_env,
        )

    def submit_hyperpol_xtb(self, job_dir, job_name, xyz_file, label,
                            time_limit='48:00:00', pal=4, maxcore=1000,
                            use_bfw: bool = False) -> SubmitResult:
        return self._enqueue(
            job_dir, 'hyperpol_xtb', job_name,
            time_limit=time_limit, pal=pal, maxcore=maxcore,
            xyz_file=xyz_file, workflow_label=label,
            extra_env={
                'DELFIN_HYPERPOL_XTB_BFW': '1' if use_bfw else '0',
            },
        )

    def submit_tadf_xtb(self, job_dir, job_name, xyz_file, label,
                        time_limit='48:00:00', pal=4, maxcore=1000,
                        use_bfw: bool = False) -> SubmitResult:
        return self._enqueue(
            job_dir, 'tadf_xtb', job_name,
            time_limit=time_limit, pal=pal, maxcore=maxcore,
            xyz_file=xyz_file, workflow_label=label,
            extra_env={
                'DELFIN_TADF_XTB_PREOPT': 'xtb',
                'DELFIN_TADF_XTB_T1_OPT': 'yes',
                'DELFIN_TADF_XTB_BFW': '1' if use_bfw else '0',
            },
        )

    def list_jobs(self, force: bool = False) -> List[JobInfo]:
        # Local state lives in a JSON file and the process table; there is no
        # shared service to protect, so `force` is accepted and ignored.
        with self._lock:
            data = self._load_jobs()
            jobs = data.get('jobs', [])
            process_table = (
                self._list_processes() if self._any_running(jobs) else [])
            for job in jobs:
                if job['status'] == 'RUNNING':
                    self._update_job_status(job, process_table=process_table)
            self._save_jobs(data)

        result = []
        for job in jobs:
            if job['status'] in ('RUNNING', 'PENDING'):
                result.append(JobInfo(
                    job_id=job.get('job_id'),
                    name=job.get('name', ''),
                    mode=job.get('mode', ''),
                    status=job.get('status', ''),
                    submit_time=job.get('submit_time', ''),
                    start_time=job.get('start_time', ''),
                    pal=job.get('pal', 0),
                    maxcore=job.get('maxcore', 0),
                    time_limit=job.get('time_limit', ''),
                    job_dir=job.get('job_dir', ''),
                ))
        return result

    def cancel_job(self, job_id) -> Tuple[bool, str]:
        with self._lock:
            data = self._load_jobs()
            for job in data['jobs']:
                if job['job_id'] == job_id:
                    if job['status'] == 'PENDING':
                        job['status'] = 'CANCELLED'
                        self._save_jobs(data)
                        return True, f'Pending job {job_id} cancelled'
                    elif job['status'] != 'RUNNING':
                        return False, f'Job {job_id} is not running (status: {job["status"]})'
                    pgid = job.get('pgid')
                    pid = job.get('pid')
                    # A signal cannot be taken back. The stored number gets
                    # one only when the ONE reader of a process's identity
                    # can vouch that it is still the job the record names
                    # (same fingerprint, or a start time the record
                    # encloses) — the same guard swarm/wave.py runs before
                    # stopping a member. After a dashboard restart the
                    # number may belong to an unrelated process of this
                    # user, and killpg would end its work instead.
                    from delfin.agent import proc_identity
                    doubt = proc_identity.not_the_process(
                        pid, str(job.get('proc_start') or ''),
                        started=self._record_epoch(job))
                    try:
                        own_pgid = int(pgid) if pgid else 0
                    except (TypeError, ValueError):
                        own_pgid = 0
                    if own_pgid == os.getpgrp():
                        own_pgid = 0              # never the dashboard's own group
                    if not doubt:
                        # SIGTERM only, as before: the wrapper's local_runner
                        # forwards it to the job's own session and escalates
                        # to SIGKILL after its own grace. A KILL here would
                        # end the runner mid-handler and orphan that child.
                        try:
                            if own_pgid > 1:
                                os.killpg(own_pgid, signal.SIGTERM)
                            elif pid:
                                os.kill(pid, signal.SIGTERM)
                            job['status'] = 'CANCELLED'
                            self._save_jobs(data)
                            return True, f'Job {job_id} cancelled'
                        except ProcessLookupError:
                            job['status'] = 'CANCELLED'
                            self._save_jobs(data)
                            return True, f'Job {job_id} already finished, marked cancelled'
                        except Exception as e:
                            return False, f'Error cancelling job {job_id}: {e}'
                    # The number is doubtful. Its group still gets the
                    # SIGTERM when a process inside that very group runs
                    # under the job directory AND carries this job's
                    # DELFIN_JOB_ID (set by _start_job, inherited by the
                    # whole job) -- witnesses a reused number does not
                    # bring. Nothing else is signalled: a process whose
                    # only link is the directory (a person's shell or
                    # editor in the calc folder) is not the job's to end.
                    if own_pgid > 1 and any(
                            holder_pgid == own_pgid
                            and self._carries_job_id(holder, job_id)
                            for holder, holder_pgid
                            in self._job_process_evidence(job)):
                        try:
                            os.killpg(own_pgid, signal.SIGTERM)
                        except ProcessLookupError:
                            pass
                        job['status'] = 'CANCELLED'
                        self._save_jobs(data)
                        return True, f'Job {job_id} cancelled'
                    job['status'] = 'CANCELLED'
                    self._save_jobs(data)
                    return True, (
                        f'Job {job_id} ended without a signal: '
                        f'its record was stale ({doubt})')
            return False, f'Job {job_id} not found'

    def get_pending_start_times(self):
        """Return pending jobs with their queue position."""
        jobs = self.list_jobs()
        pending = [j for j in jobs if j.status == 'PENDING']
        return [{'id': j.job_id, 'name': j.name, 'position': i + 1}
                for i, j in enumerate(pending)]
