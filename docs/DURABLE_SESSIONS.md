# Durable agent sessions

A DELFIN agent session survives the death of its process. The target of this
work: on 2026-11-02 the login node ended the whole user session and killed
tmux, the agent service and every agent at once. Nothing was lost only
because nothing was mid-step.

## What already existed (unchanged here)

- The agent service: a supervisor with one worker per session, detached.
- Mid-turn checkpoint (`session_store.save_turn_checkpoint`).
- The append-only step journal with OPEN steps ("may or may not have run")
  and the resume note.
- `delfin-agent resume`, session pause, progress watchdog, long_runs +
  job_wake.

## Crash-resume decisions (`delfin/agent/durable.py`)

After a `kill -9` of a worker (or the whole supervisor) mid-turn, a restart
brings the session back from checkpoint + journal, not from the start.

Decision rules:

- A **finished** step is never repeated.
- An **OPEN** step is ambiguous ("may or may not have run"). Whether it is
  repeated automatically depends on its side effects, classified by
  `durable.py`:
  - no side effect outside scratch (pure reasoning, scratch writes): the
    step MAY be re-run automatically.
  - a real side effect (commit, job submit, message send, file write
    outside the scratch): NEVER re-run automatically. The resumed session
    first CHECKS whether the effect happened (does the file/commit/job
    exist) and otherwise ASKS the person. The resume note names the
    concrete check ("is commit <sha> in git log?"), not a vague question.

`tests/test_f1_crash_resume.py` drives this with a real `os.kill(pid,
SIGKILL)` of the worker process, not a mock.

## Durable host (`delfin/agent/service/durable_host.py`)

`delfin-agent durable render` prints a SLURM job script that runs the
supervisor as a batch job on a compute node instead of on the login node
(SLURM job, walltime, `--signal=INT@<seconds>` fired before the walltime
end so the supervisor checkpoints; the person requeues/resubmits it, and
the same sessions directory keeps the same sessions).

- The script is rendered with `--export=ALL` exactly (never explicit
  environment vars), like `slurm_tests.build_job`.
- The supervisor writes a heartbeat file into the shared sessions
  directory (`write_supervisor_heartbeat`): timestamp, host, pid, session
  ids. A second supervisor for the same user refuses to start while the
  heartbeat is fresh — no two hosts drive one session.

`delfin-agent durable status` reads that heartbeat from the shared
filesystem and reports freshness, age, host, pid and the sessions on the
host.

Both actions are OFFLINE: render prints text, status reads a file. DELFIN
itself never submits from this path; the person submits the rendered
script with `sbatch`.

## Reachability across nodes

A supervisor on a compute node is not reachable through a unix socket from
the login node. Nothing new is opened: what already works through the
shared filesystem is used and extended — the session store, approvals,
messages and pause are already files. `delfin-agent approvals ls/approve`,
`messages`, `service status` and `pause` work for a session whose host is
a compute node because they read and write the same shared directory the
compute-node supervisor uses. No TCP port, no token, no wider permission.

## Sandbox on the compute node

The rendered job starts the same launcher with the same settings the login
node uses: sandbox, deny rules, self-mod guard, permission mode and the
agent cage hold identically on the compute node. Nothing in the durable
path widens any permission. `tests/test_f1_durable_host.py` checks the
rendered script's launcher line and settings against the login-node path.

## Limitations (honest list)

- Walltime: the supervisor job runs as long as its walltime; after the
  `--signal` it checkpoints, then the job ends. The person requeues the
  same script; sessions continue from the shared store.
- Probed 2026-11-09 on a compute node of the HPC cluster the project
  runs on (three short probe jobs, submitted by the operator):
  the model endpoint answers from a compute node (HTTP 401 without a
  key, 13 ms — reachability confirmed, the key stays on the login side),
  api.github.com answers (200), and bwrap runs there (rc=0, the sandbox
  cage works on a compute node). A real `scontrol requeue` keeps the job
  id (SLURM_RESTART_COUNT 0→1); the restart took about 3.5 minutes in
  this probe, so a requeued durable host can
  expect minutes of gap, not seconds — sessions wait in the shared store
  during the gap; the heartbeat goes stale and no second supervisor
  starts. The probe measured a requeue, not a timeout+resubmit; the
  walltime-end path above has not been probed live.

## Numbered checkpoints and `sessions rewind` (`delfin/agent/checkpoints.py`)

A saved session can be wound back to a numbered point. The numbering is
`T<turn>.S<step>` — the step inside the turn where the change happened, so
`T2.S1` is the first tool step of turn 2 — and `T<turn>.end` for the end of
a turn. `delfin-agent sessions checkpoints SID` lists them;
`delfin-agent sessions rewind SID --to T2.S1` performs one.

The index is **pure**: it joins three records that already existed when this
was added — the saved session's own messages (`session_store.load_session`),
the step journal (`step_journal.read_steps`) and the change journal
(`change_journal.list_changes`) — and writes nothing. `rewind` is likewise a
composition: it hands the change-journal seqs to the existing
`change_journal.revert(scope="turn", turn_seqs=...)` and the messages to the
existing save path. There is no second journal and no second revert.

### What is restorable

- **File writes and edits made through the agent's tools**, including the
  same file touched several times in one session, unwound newest first.
- **File changes made by a shell command** the agent ran. Those are journaled
  as overlay rows (`overlay: True`) and `revert` puts the original back from
  the workspace's trash, so they are restored by the same call, not by a
  second mechanism.
- **The conversation**, truncated to the chosen step. Short of a
  `--files-only` rewind, the rows cut off are kept in the session record
  (`rewind_dropped_engine`, `rewind_dropped_chat`), which is what makes a
  second rewind to a later point (`T3.end`) restore them.

### What is NOT restorable, and is reported instead

- **A file a person edited by hand after the agent wrote it.** `revert`
  compares the file's current hash with the recorded post-image; a mismatch
  is a **conflict**: the file is left exactly as the person left it, the
  rewind reports it under `conflicts`, and the rewind is refused rather than
  done partially. This is the case the design exists for — a partial restore
  that reports success is worse than a refusal.
- **A change whose pre-image was over the per-file size cap**, or was dropped
  at the session-entry cap. Those rows are listed under `uncaptured` with the
  reason (`over cap`, `dropped at the session cap`, `already undone`).
- **Anything no journal row describes**: a file another process wrote, a
  change made before the session began, network effects, a deleted
  calculation directory, or a command's effect outside the workspace overlay.
- **File permissions, ownership and timestamps.** Contents are restored, not
  metadata.
- **The model's own reasoning** — only the recorded messages come back; a
  rewind does not re-run anything.

`--dry-run` prints the same report the real call returns (`plan()` builds it,
`rewind()` reuses it), so the preview and the act cannot disagree. The report
of a real call is expected to equal its dry run.

