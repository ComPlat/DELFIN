"""Git writes to a checkout, serialized across processes: UI-free.

The dashboard's header held these helpers (``delfin/dashboard/
__init__.py``) for its Pull and Rollback buttons; the agent's branch
operations (``delfin/agent/branch_ops.py``) make the same kinds of write
from the Pi's surfaces. One checkout, one lock: both call the functions
here, so a dashboard Pull and a service pull cannot interleave, and a
stale ``index.lock`` is cleared the same careful way wherever the write
comes from.

The functions moved here unchanged (names kept, so the dashboard's own
imports and the tests that pin them keep working); the dashboard imports
them back from this module.
"""

from __future__ import annotations

import fcntl
import os
import subprocess
import time
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path


def run_git_capture(repo_dir, *args):
    """Run read-only git in the given repo without taking optional index
    locks, through safe_git (no program the repository names runs);
    stderr is folded into stdout."""
    from delfin.agent import safe_git
    return safe_git.run(args, repo_dir, timeout=60, merge_stderr=True)


@contextmanager
def dashboard_git_write_lock(repo_dir, action_name, timeout=15.0):
    """Serialize repo-changing dashboard Git actions across kernels/processes."""
    lock_path = git_dir(repo_dir) / 'delfin-dashboard.lock'
    with open(lock_path, 'a+', encoding='utf-8') as handle:
        deadline = time.monotonic() + timeout
        while True:
            try:
                fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
                handle.seek(0)
                handle.truncate()
                handle.write(f'{os.getpid()} {action_name}\n')
                handle.flush()
                break
            except BlockingIOError:
                if time.monotonic() >= deadline:
                    raise RuntimeError(
                        'Another DELFIN dashboard session is already changing the Git repo. '
                        'Please wait a moment and retry.'
                    )
                time.sleep(0.2)
        try:
            yield
        finally:
            try:
                handle.seek(0)
                handle.truncate()
                handle.flush()
            except Exception:
                pass
            try:
                fcntl.flock(handle.fileno(), fcntl.LOCK_UN)
            except Exception:
                pass


def git_dir(repo_dir):
    """This checkout's own git directory.

    ``<repo>/.git`` in a main checkout; in a ``git worktree`` checkout
    ``.git`` is a file and the directory (index, index.lock) is
    ``<common>/.git/worktrees/<name>``, which only git can name."""
    plain = Path(repo_dir) / '.git'
    if plain.is_dir():
        return plain
    result = run_git_capture(repo_dir, 'rev-parse', '--absolute-git-dir')
    out = (result.stdout or '').strip()
    if result.returncode == 0 and out and Path(out).is_dir():
        return Path(out)
    return plain


def git_index_lock_path(repo_dir):
    """Return the Git index lock path for the repository."""
    return git_dir(repo_dir) / 'index.lock'


def git_index_lock_message(repo_dir):
    """Describe a present Git index lock, or return an empty string."""
    lock_path = git_index_lock_path(repo_dir)
    if not lock_path.exists():
        return ''
    try:
        stamp = datetime.fromtimestamp(lock_path.stat().st_mtime).strftime('%Y-%m-%d %H:%M:%S')
        return f'Git index lock present: {lock_path} (mtime {stamp})'
    except Exception:
        return f'Git index lock present: {lock_path}'


def _lsof_lock_verdict(lock_path):
    """What lsof answers about one lock path: 'held', 'free' or 'unknown'.

    'unknown' on EVERY way lsof fails to answer — the binary missing, a
    timeout, an unexpected exit code. A lock whose freedom lsof could not
    confirm is never treated as free: an unknown verdict must mean 'do not
    remove', because deleting an index.lock a live git still holds corrupts
    its write in progress. (lsof exit codes: 0 = some process has the file
    open, 1 = nothing matched, >1 = lsof itself failed.)"""
    try:
        result = subprocess.run(
            ['lsof', str(lock_path)],
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            text=True,
            check=False,
            timeout=10.0,
        )
    except Exception:
        return 'unknown'                      # missing, timeout, or any failure
    if result.returncode == 0:
        return 'held'
    if result.returncode == 1:
        return 'free'
    return 'unknown'


def _lock_recheck_token(_raw, path):
    """Token for the break recheck: is the renamed lock held now?

    lsof follows the file to its inode, so the verdict survives the rename
    aside; only a proven 'free' matches the judged token and lets the break
    finish, 'held' or 'unknown' puts the lock back untouched."""
    return _lsof_lock_verdict(path)


def git_index_lock_in_use(repo_dir):
    """Return whether another process currently holds the Git index lock.

    Fail-closed: when lsof cannot answer, the lock counts as in use — a
    lock nobody proved free is never reported free."""
    lock_path = git_index_lock_path(repo_dir)
    if not lock_path.exists():
        return False
    return _lsof_lock_verdict(lock_path) != 'free'


def ensure_git_index_lock_clear(repo_dir, action_name, wait_seconds=10.0):
    """Wait for an active Git index lock or remove it when it is stale.

    Stale means: lsof positively answered that no process holds it. The
    removal goes through the one safe break step
    (``lock_break.break_stale_lock``): rename aside, re-check lsof on the
    renamed file, and put it back untouched if a live git turned up (or
    lsof went blind) in between — a breaker never deletes a lock another
    holder just took."""
    from delfin.agent.lock_break import break_stale_lock
    lock_path = git_index_lock_path(repo_dir)
    removed_stale_lock = False
    break_attempts = 0
    deadline = time.monotonic() + wait_seconds
    while lock_path.exists():
        verdict = _lsof_lock_verdict(lock_path)
        if verdict != 'free':
            if time.monotonic() >= deadline:
                if verdict == 'unknown':
                    raise RuntimeError(
                        f'{action_name} blocked: lsof cannot tell whether a '
                        f'git process still holds {lock_path}, and the lock '
                        'is not removed without that proof. Check for a '
                        'running git (pgrep -a git); remove the lock only '
                        'once you know nothing holds it.'
                    )
                raise RuntimeError(
                    f'{action_name} blocked: another git process is still using {lock_path}. '
                    'Please finish that operation or close the other DELFIN session.'
                )
            time.sleep(0.2)
            continue
        outcome = break_stale_lock(
            lock_path, 'free', _lock_recheck_token)
        if outcome == 'broken':
            removed_stale_lock = True
        elif outcome == 'busy':
            raise RuntimeError(
                f'{action_name} blocked: stale Git lock could not be removed '
                f'({lock_path}).'
            )
        else:
            # 'reclaimed': a fresh holder took it while we broke -> loop
            # waits on it. 'gone': it vanished -> the condition ends.
            break_attempts += 1
            if break_attempts > 3:
                raise RuntimeError(
                    f'{action_name} blocked: {lock_path} was judged free and '
                    f'broken without being removable {break_attempts} times '
                    'in a row; it is neither clearly free nor clearly held, '
                    'and it is not removed.'
                )
    return removed_stale_lock


def git_output_mentions_index_lock(output):
    """Return whether Git output points to an index lock conflict."""
    message = (output or '').lower()
    return 'index.lock' in message or 'could not write index' in message


def run_git_write(repo_dir, *args, retry_on_index_lock=True):
    """Run a repo-changing Git command with stale-index-lock recovery."""
    from delfin.agent import safe_git
    ensure_git_index_lock_clear(repo_dir, 'Git write')
    # safe_git: no hook, filter or other program the checkout's own config
    # names runs; the user's global credential helper still answers a pull.
    result = safe_git.run(args, repo_dir, timeout=600, merge_stderr=True)
    if result.returncode == 0 or not retry_on_index_lock:
        return result
    if not git_output_mentions_index_lock(result.stdout):
        return result
    ensure_git_index_lock_clear(repo_dir, 'Git write retry', wait_seconds=1.0)
    return run_git_write(repo_dir, *args, retry_on_index_lock=False)
