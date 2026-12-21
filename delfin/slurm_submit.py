"""Which SLURM partitions a job may start in, and time limits sbatch accepts.

Kept free of the dashboard on purpose: ``delfin-step --slurm``,
``delfin-pipeline --slurm`` and the tools runtime submit jobs as well, and
importing the dashboard backend just to ask costs four seconds and loads
ipywidgets. The dashboard's backend calls these same functions, so a job
submitted from a terminal and one submitted from the dashboard are placed
alike.
"""

from __future__ import annotations

import os
import re
import socket
import subprocess
from pathlib import Path
from typing import Mapping, Optional, Sequence

from delfin.common.logging import get_logger

#: Partitions a site's CPU jobs may start in. SLURM starts a job listed for
#: several partitions in whichever can run it first, "with no regard given to
#: the partition name ordering" (sbatch(1)), so a second partition of suitable
#: nodes is a second queue at no cost to the request. Measured on bwUniCluster
#: 3.0 with sbatch --test-only for 40 cores, 240 GB, 2 days: cpu (80 nodes)
#: expected a start twelve days after cpu_il (264 nodes).
PROFILE_PARTITIONS: dict[str, tuple[str, ...]] = {
    'bwunicluster3': ('cpu', 'cpu_il'),
    # HAICORE@KIT has no default partition and no CPU-only one: every job
    # names `normal` (1 node, 3 days; advanced needs a ticket). Its job_submit
    # filter asks for a GPU only in partitions named *accelerated*, so a CPU
    # job without --gres is accepted there (checked 2026-12-08 on haicn1992).
    'haicore': ('normal',),
}


#: GPU partitions a site's GPU jobs may start in. Named where the site is
#: known: bwUniCluster 3.0 also has gpu_mi300, whose GPUs a CUDA build of
#: PyTorch cannot use, and dev_ partitions meant for testing. Measured with
#: sbatch --test-only --gres=gpu:1: the *_short partitions take up to 30 min,
#: so --test-only drops them for longer jobs by itself.
PROFILE_GPU_PARTITIONS: dict[str, tuple[str, ...]] = {
    'bwunicluster3': ('gpu_h100', 'gpu_a100_il', 'gpu_h100_il', 'gpu_h100_short', 'gpu_a100_short'),
    'haicore': ('normal',),
}


def scontrol_uneliner() -> str:
    """``scontrol show partition --oneliner`` as text ('' when unreachable).

    The one sanctioned place a module asks scontrol for the site's real
    partition list.  Returns '' on any failure rather than raising, so
    callers treat "unreachable" the same way ``discover_gpu_partitions``
    does (no partitions to choose from).
    """
    try:
        done = subprocess.run(['scontrol', 'show', 'partition', '--oneliner'],
                              capture_output=True, text=True, timeout=20)
    except Exception:
        return ''
    if done.returncode != 0:
        return ''
    return done.stdout or ''


def discover_gpu_partitions(scontrol_output: Optional[str] = None) -> tuple:
    """Partitions that are up and have GPUs, from ``scontrol show partition``.

    Not from sinfo: bwUniCluster refuses it ("slurm_load_node: Access/permission
    denied") while scontrol answers, and a partition with GPUs says so in its
    TRES (``gres/gpu=48``). Partitions named dev_* are for testing and left out.
    """
    if scontrol_output is None:
        scontrol_output = scontrol_uneliner()
    found: list[str] = []
    for line in scontrol_output.splitlines():
        fields = dict(part.split('=', 1) for part in line.split() if '=' in part)
        name = fields.get('PartitionName', '')
        if not name or name.startswith('dev_') or name in found:
            continue
        if fields.get('State', 'UP') != 'UP' or 'gres/gpu' not in fields.get('TRES', ''):
            continue
        found.append(name)
    return tuple(found)


def detect_site_profile() -> str:
    """The site profile of this machine from its host name, or ''."""
    try:
        fqdn = socket.getfqdn().lower()
    except Exception:
        fqdn = ''
    hostname = os.environ.get('HOSTNAME', '').lower() or fqdn.split('.')[0]
    # HAICORE's login and compute nodes are haicn*, their fqdn .localdomain;
    # inside a job SLURM names the cluster (ClusterName=haic). Asked first, so
    # a HAICORE host is never taken for bwUniCluster by an SCC domain.
    if hostname.startswith('haicn') or fqdn.startswith('haicn') \
            or os.environ.get('SLURM_CLUSTER_NAME', '').lower() == 'haic':
        return 'haicore'
    if fqdn == 'scc.kit.edu' or fqdn.endswith('.scc.kit.edu') \
            or hostname.startswith('uc3'):
        return 'bwunicluster3'
    return ''


def partition_list(value) -> tuple:
    """'cpu, cpu_il' or ['cpu', 'cpu_il'] as ('cpu', 'cpu_il'), each once."""
    if not value:
        return ()
    items = value.split(',') if isinstance(value, str) else list(value)
    out: list[str] = []
    for item in items:
        name = str(item).strip()
        if name and name not in out:
            out.append(name)
    return tuple(out)


def configured_partitions(explicit=None, *, profile: Optional[str] = None) -> tuple:
    """The candidates: given, else ``runtime.slurm.partitions`` in the settings,
    else ``DELFIN_SLURM_PARTITIONS``, else the site profile's."""
    found = partition_list(explicit)
    if not found:
        try:
            from delfin.user_settings import load_settings

            slurm = (load_settings().get('runtime') or {}).get('slurm') or {}
            found = partition_list(slurm.get('partitions', ''))
        except Exception:
            found = ()
    if not found:
        found = partition_list(os.environ.get('DELFIN_SLURM_PARTITIONS', ''))
    if not found:
        found = PROFILE_PARTITIONS.get(detect_site_profile() if profile is None else profile, ())
    return found


def partition_accepts(name, job_dir, submit_script, *, resource_args: Sequence[str] = (),
                      submit_env: Optional[Mapping[str, str]] = None,
                      sbatch: str = 'sbatch') -> Optional[bool]:
    """True or False as ``sbatch --test-only`` answered, None when SLURM could
    not be asked. Nothing is submitted."""
    try:
        done = subprocess.run(
            [sbatch, '--test-only', f'--partition={name}', *resource_args, str(submit_script)],
            cwd=str(job_dir), capture_output=True, text=True,
            env=dict(submit_env) if submit_env is not None else None, timeout=30,
        )
    except Exception:
        return None
    said = f'{done.stdout or ""}\n{done.stderr or ""}'
    if done.returncode == 0 and 'to start at' in said:
        return True
    if 'allocation failure' in said or 'error' in said.lower():
        return False
    return None


def choose_partitions(submit_script, job_dir, *, partitions=None, resource_args: Sequence[str] = (),
                      submit_env: Optional[Mapping[str, str]] = None, sbatch: str = 'sbatch',
                      profile: Optional[str] = None) -> str:
    """The candidate partitions a job fits, as one ``--partition`` value.

    A partition whose nodes cannot hold the request makes SLURM reject the
    whole job when it is listed, so each candidate is asked first. '' means
    nothing to choose: the script's own partition, or the cluster default.
    """
    candidates = configured_partitions(partitions, profile=profile)
    if len(candidates) <= 1:
        return candidates[0] if candidates else ''
    return ','.join(
        name for name in candidates
        if partition_accepts(name, job_dir, submit_script, resource_args=resource_args,
                             submit_env=submit_env, sbatch=sbatch)
    )


def script_sets_partition(script_text: str) -> bool:
    return bool(re.search(r'^#SBATCH[ \t]+(?:-p\b|--partition\b)', script_text, re.MULTILINE))


def sbatch_command(sbatch: str, submit_script, job_dir=None) -> list:
    """``sbatch`` for a script that states its own resources, with the
    partitions it fits unless the script names one.

    Never raises: when nothing can be chosen the command is plain
    ``sbatch script``, which is what these callers ran before.
    """
    path = Path(submit_script)
    cmd = [sbatch]
    try:
        if not script_sets_partition(path.read_text(encoding='utf-8', errors='replace')):
            chosen = choose_partitions(path, Path(job_dir) if job_dir else path.parent, sbatch=sbatch)
            if chosen:
                cmd.append(f'--partition={chosen}')
    except (OSError, ValueError, RuntimeError) as problem:
        # A read or probe failure must not break the submit (the command
        # below is what these callers ran before), but it is no longer
        # swallowed silently: the user sees why the partition choice is
        # missing. All three real callers (cli_step.py:223,
        # cli_pipeline.py:292, agent/slurm_tests.py:282) call this
        # without a try around it, so the catch covers the failure
        # classes the probe path can raise; anything else is a bug and
        # stays visible.
        get_logger(__name__).warning(
            'sbatch_command: partition choice skipped (%s); submitting '
            'without a --partition override', problem)
    cmd.append(str(path))
    return cmd


#: A job of at most this many cores gets room above PAL x maxcore
#: (:func:`job_memory_mb`).
SMALL_JOB_MAX_CORES = 8

#: The most room a small job gets: eight cores at a large maxcore stay
#: within the smallest bwUniCluster CPU node (256 GB).
SMALL_JOB_MAX_ROOM_MB = 16000


def job_memory_mb(pal, maxcore_mb) -> int:
    """The memory, in MB, to request for ``pal`` processes at ``%maxcore``
    ``maxcore_mb``.

    ORCA's MaxCore bounds only its dominant work arrays: "Do not be
    surprised if the program takes more than that ... you are well advised
    to provide a number that is no more than 75-80% of your physical
    memory" (ORCA 6.1 manual, 2.1.3 Global Memory Use). A request of exactly
    PAL x maxcore leaves nothing above it, and a one-core optimisation at
    %maxcore 6000 in 6000 MB was killed for memory on a compute node.

    A small job (at most :data:`SMALL_JOB_MAX_CORES` cores) therefore asks
    for a third more, so that maxcore is 75 % of what it may use: at least
    1024 MB more, at most :data:`SMALL_JOB_MAX_ROOM_MB`. A larger job asks
    for PAL x maxcore as before -- it usually fills a node, and its maxcore
    is chosen for that node; a third more would not fit there.
    """
    pal = max(1, int(pal))
    base = pal * max(1, int(maxcore_mb))
    if pal > SMALL_JOB_MAX_CORES:
        return base
    return base + min(max(1024, -(-base // 3)), SMALL_JOB_MAX_ROOM_MB)


def time_limit_seconds(time_limit) -> int:
    """SLURM's time formats in seconds: D-HH:MM:SS, D-HH:MM, D-HH,
    HH:MM:SS, MM:SS, or bare minutes."""
    text = str(time_limit).strip()
    # SLURM's longest form is D-HH:MM:SS, which splits on ':' into 3 parts.
    # A 4th field is not a SLURM time; falling through to the bare-number
    # branch would read '1:2:3:4' as 60 s, so it is refused with the reason.
    if len(text.split(':')) > 3:
        raise ValueError(f'too many colon-separated fields for a SLURM time: '
                         f'{text!r}')
    if '-' in text:
        day_part, text = text.split('-', 1)
        parts = text.split(':')
        # After a day count the first field is hours, not minutes.
        while len(parts) < 3:
            parts.append('0')
        hours, minutes, seconds = (int(x) for x in parts[:3])
        return int(day_part) * 86400 + hours * 3600 + minutes * 60 + seconds
    parts = text.split(':')
    if len(parts) == 3:
        return int(parts[0]) * 3600 + int(parts[1]) * 60 + int(parts[2])
    if len(parts) == 2:
        return int(parts[0]) * 60 + int(parts[1])
    return int(parts[0]) * 60  # SLURM treats a bare number as minutes


def normalize_time_limit(value) -> str:
    """A time limit sbatch accepts, from what was typed into a time field.

    SLURM's own forms pass through (``48:00:00``, ``2-00:00:00``, ``90``).
    Durations as people write them are converted: ``48h`` and ``2d`` become
    ``2-00:00:00``, ``90min`` becomes ``01:30:00``. Anything else raises
    ValueError with the reason.
    """
    text = str(value if value is not None else '').strip()
    if not text:
        raise ValueError('the time limit is empty')
    if text.upper() in ('UNLIMITED', 'INFINITE'):
        return text.upper()
    compact = text.replace(' ', '').lower()
    found = re.fullmatch(r'(?:(\d+)d)?(?:(\d+)h)?(?:(\d+)(?:min|m))?(?:(\d+)s)?', compact)
    if found and any(found.groups()):
        days, hours, minutes, seconds = (int(part or 0) for part in found.groups())
        total = days * 86400 + hours * 3600 + minutes * 60 + seconds
        if total <= 0:
            raise ValueError('the time limit is zero')
        whole_days, rest = divmod(total, 86400)
        hours, rest = divmod(rest, 3600)
        minutes, seconds = divmod(rest, 60)
        clock = f'{hours:02d}:{minutes:02d}:{seconds:02d}'
        return f'{whole_days}-{clock}' if whole_days else clock
    if not re.fullmatch(r'\d+-\d+(?::\d+){0,2}|\d+(?::\d+){0,2}', text):
        raise ValueError('it is not a time SLURM understands')
    if time_limit_seconds(text) <= 0:
        raise ValueError('the time limit is zero')
    return text
