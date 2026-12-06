"""The walltime warning does not end the job script's wait for its run.

Seen 2026-12-04 on a compute node: a one-core ORCA optimisation with a ten
minute limit ended after two minutes with exit 138, "ORCA did not terminate
normally", and the runner failing on a working directory that was gone.

The dashboard submits with ``--signal=B:USR1@<offset>`` (up to five minutes
before the limit) so the job script copies results back early
(``handle_early_warning``). A signal with a trap ends bash's ``wait`` at
once with 128 + the signal number -- 138 for USR1 -- while the run goes on.
The script took that for the run's end, copied, and removed the scratch
under the running ORCA.

Input: the job script's own lines -- the handler, its trap and the wait for
local_runner -- with a stand-in runner that raises the warning itself and
ends once the handler has run. Output: the exit status the script goes on
with, and the order of events. Ordered by events, never by sleeps.
"""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

TEMPLATE = (Path(__file__).resolve().parents[1]
            / "delfin" / "submit_templates" / "submit_delfin.sh")


def _function(text: str, name: str) -> str:
    match = re.search(rf"^{name}\(\) \{{\n.*?^\}}\n", text, re.S | re.M)
    assert match, f"{name} not found in the job script"
    return match.group(0)


def _the_wait(text: str) -> str:
    """From starting local_runner to the first use of its exit status."""
    start = text.index('"$PYTHON_BIN" -m delfin.dashboard.local_runner &')
    end = text.index('if [ "$EXIT_CODE" -ne 0 ]; then', start)
    return text[start:end]


def _script(tmp_path: Path, runner_exit: int, warn: bool) -> Path:
    text = TEMPLATE.read_text(encoding="utf-8")
    trap = next(line for line in text.splitlines()
                if line.startswith("trap ") and line.rstrip().endswith("SIGUSR1"))
    log = tmp_path / "events.log"
    release = tmp_path / "release"
    runner = tmp_path / "runner.sh"
    # The stand-in for "python -m delfin.dashboard.local_runner": it raises the
    # warning at its job script (only the batch shell gets it: --signal=B:),
    # then runs on until the handler has copied, and ends with its own status.
    runner.write_text(
        "#!/bin/bash\n"
        f"echo runner-started >> {log}\n"
        + (f"kill -USR1 $PPID\n"
           f"for _ in $(seq 1 600); do [ -e {release} ] && break; sleep 0.05; done\n"
           if warn else "")
        + f"echo runner-finished >> {log}\n"
        f"exit {runner_exit}\n")
    runner.chmod(0o755)
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    script = tmp_path / "wrapper.sh"
    script.write_text(
        "#!/bin/bash\nset -euo pipefail\n"
        f"RUN_DIR={run_dir}\nPYTHON_BIN={runner}\n"
        "sync_results_back() {\n"
        f"    echo \"synced $1\" >> {log}\n"
        f"    touch {release}\n"
        "}\n"
        + _function(text, "handle_early_warning")
        + trap + "\n"
        + _the_wait(text)
        + f'echo "wrapper-continued $EXIT_CODE" >> {log}\n')
    return script


def _events(tmp_path: Path, runner_exit: int, warn: bool = True) -> list[str]:
    script = _script(tmp_path, runner_exit, warn)
    done = subprocess.run(["bash", str(script)], capture_output=True, text=True,
                          timeout=120)
    assert done.returncode == 0, done.stderr
    return (tmp_path / "events.log").read_text().split("\n")[:-1]


def test_the_warning_copies_and_the_script_waits_for_the_run_to_end(tmp_path):
    events = _events(tmp_path, runner_exit=0)
    assert events[0] == "runner-started"
    assert "synced preemptive-walltime" in events, events
    assert events.index("runner-finished") < events.index("wrapper-continued 0"), events
    assert events[-1] == "wrapper-continued 0", "the run's own status, not 138"


def test_the_run_s_own_failure_is_still_its_own_status(tmp_path):
    """A run that fails after the warning reports its own exit status."""
    events = _events(tmp_path, runner_exit=3)
    assert events[-1] == "wrapper-continued 3", events


def test_without_a_warning_the_status_passes_through(tmp_path):
    events = _events(tmp_path, runner_exit=5, warn=False)
    assert events == ["runner-started", "runner-finished", "wrapper-continued 5"]


def test_a_run_that_itself_ends_with_138_is_not_waited_for_again(tmp_path):
    """138 from the run itself, with no warning, ends the wait: the loop only
    repeats a wait the handler interrupted."""
    events = _events(tmp_path, runner_exit=138, warn=False)
    assert events[-1] == "wrapper-continued 138", events
