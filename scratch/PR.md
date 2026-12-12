# A tick pays only for starts that can succeed

**The tick currently calls `wave.start` for every run, every pass, whether or not
that run's waiting tasks could start: no room under the load cap or the live
cap, or a stage that has not moved. On the copy measured here that is one full
`wave.start` per run per tick -- validate, two `git rev-parse`s, the deny-pattern
`ls-tree`, todo bookkeeping -- and nothing to show for it. This branch remembers
the state a run's start attempt was refused in and skips the attempt until
something in that verdict could have changed; the members that start and the
order they start in are untouched.**

## Status (this arm, wave/d-tick-cost/tkc-a1)

One change, in `delfin/agent/swarm/guard.py` (the tick's start loop) and one
small module it calls. Base: `origin/main` at `0b423a7faf`.

## Prediction, written before the measurement

Predicted, on a state copy of 12 driven runs x 5 tasks (each run's first member
ended, four waiting; `max_live=1` so at most one member is live at a time):

| what | prediction |
|---|---|
| `wave.start` calls per tick, baseline | 12 (every run, every tick) |
| `wave.start` calls per tick, branch, ticks 2..n | 1 (the one run whose answer changed: its member ended and freed the place) |
| median tick time, baseline | 1.2-1.5 s |
| median tick time, branch | about a third of that (the 12 start attempts are ~75-80 % of the pass) |
| members started per tick | **unchanged**: same ids, same order, before and after |

The second prediction is the one I can be wrong about: the place frees on the
tick where the previous member ends, so a tick that starts a member still pays
for the real start. What must NOT change is which member starts.

## What I could not measure here, and why

The package asks for the real `~/delfin-swarm` runs, read-only, timed on a copy
of that state. **The cage refuses that path**: `read_file`, `list_files` and
`bash` all answer `read denied: '<root>' is outside the allowed workspace roots
and no confirm callback is configured`, for the root that CONTAINS this
worktree. So the numbers below are on a state copy of the same SHAPE that I
build myself (same code path, same `wave.start`, stand-in members instead of
model sessions, one live member at a time), and the real-run probes are named
for the integrator instead. Nothing here claims the operator's 126 s / 97 s.

## Prior art

Named before writing anything, per the rules; the sweep commands are in
`scratch/tkc/prior-art.log`.

| existing definition | why it is reused, or why not |
|---|---|
| `wave.ready` (`delfin/agent/swarm/wave.py:582`) | The verdict for a task that cannot start. The gate asks it again; it is NOT copied. |
| `wave.start` (`wave.py:1540`) | The actual start. Untouched: the gate only decides whether to call it. |
| `capacity.room` / `capacity.policy_cap` (`capacity.py:637`, `:627`) | The per-model/provider answer `wave.start` itself uses. The gate does not re-derive a cap. |
| `autoscale.live_cap` (`autoscale.py:190`) | The live cap, read as `wave.start` reads it. |
| `wave._room` (`wave.py:602`) | The host's room (load, memory) -- one call, no copy. |
| `guard.model_holds` / `wave.held_by_mass_failure` (`guard.py:1686`, `wave.py:1812`) | The hold rule. A gate that ignored a hold would start a member every tick... so it does not ignore it. |
| `guard._honeytoken` (`guard.py:869`) | The existing "cheap duty, expensive answer remembered" pattern in this module: `_ht.due()` is one `stat` per tick instead of a walk. Same idea, different question; its state lives in `honeytoken.py`, so the gate cannot reuse the function, only the shape. |
| `guard._holds`' `until` rows (`guard.py:1583`) | The existing "remembered verdict with an expiry" in the tick's own store. The gate routes through it rather than adding a second store. |
| `auto_mode`'s `fail_fp` repeat detection (`auto_mode.py:1193`) | Prior art for "consecutive identical fingerprints are the same item again". Not reused (it fingerprints a failed check's output for an iteration loop, no expiry, different object). |
| `change_journal.sha256_text` (`change_journal.py:100`) | Not reused: the gate's evidence is a structured tuple, and a digest would hide which input changed -- the report has to SAY why a start was skipped. |

## Suite control (untouched tree, before any edit)

To be filled from the recorded run under `scratch/tkc/`.
