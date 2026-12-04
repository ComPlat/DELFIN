"""A replay of the reviewer against the merges a deep review found defects in.

The landing gate's reviewer is only as good as the question it is asked. This
module asks that question again, verbatim -- ``land.build_review_prompt`` and
``land.review_diff``, the two functions ``review_gate`` calls -- over the diffs
of merged pull requests whose verdict is known: nine that a retrospective deep
review found real defects in AFTER the swarm's own reviewer passed them, and
five that it called sound.

Why a replay and not another corpus. The shipped calibration corpus
(``review_corpus.tar.gz``) answers "does this model refuse a bad branch and
pass a good one". It cannot answer "does the instruction NAME the mechanisms
that ship here", because every case in it was written while looking at the
instruction. A diff taken from the repository's own history was written by
somebody who had never seen this prompt, so what the reviewer says about it is
a measurement rather than a restatement.

The matcher is fixed BEFORE any request is issued. An item counts as caught
only when a finding names one of the item's files AND one of its mechanism
phrases; both lists are below, written from the deep review's own wording, so a
reviewer that refuses for an unrelated reason scores nothing. A reply that
carries no verdict object is an abstention, counted and named, never a miss --
an endpoint that stopped answering did not read the code.

No request is retried and the total is capped (``MAX_REQUESTS``), because a
replay that can quietly grow is a replay whose denominator is chosen by the
thing under test.

    delfin-agent swarm wave land --replay [--models A B] [--repeats N]
"""
import time
from pathlib import Path
from typing import NamedTuple, Optional

#: The provider the replay runs on. Blablador, not KIT: the KIT quota is scarce
#: and the gate's KIT reviewer keeps working while this measures it.
REPLAY_PROVIDER = "blablador"
REPLAY_KEY_NAME = "BLABLADOR_API_KEY"

#: Three repeats, so one queue hiccup is not a miss and one lucky answer is not
#: a catch. The count is in the protocol; changing it changes the instrument.
DEFAULT_REPEATS = 3
#: 12 items x 2 models x 3 repeats. The cap is the arithmetic, not a budget
#: somebody chose afterwards -- and a call is not retried, so it cannot grow.
MAX_REQUESTS = 72


#: The two models the wave specs use, by their server-side alias. Same ids on
#: both sides of the comparison, so a difference in recall is the instruction
#: and not a different model.
REPLAY_MODELS = ("alias-mistral-large", "alias-muse-spark")


class Item(NamedTuple):
    """One diff of known verdict, with the matcher that decides a catch.

    ``files`` are the files the deep review's defect lives in, as the merge
    diff spells them. ``mechanisms`` are the phrases the deep review used for
    the mechanism; ANY one of them, in a finding that names one of the files,
    is a catch. ``review`` is the sentence the item was labelled from.
    """

    id: str
    kind: str                       # "defect" | "clean" | "unlabelled"
    commit: str                     # the PR's merge commit
    files: tuple
    mechanisms: tuple = ()
    review: str = ""


#: The corpus, written before the first request. Seven defect items are
#: replayable; #1002 and #1003 are drafts that this history never merged, so
#: there is no merge range for them and they are excluded (see the protocol,
#: experiments/2026-12-04-reviewer-calibration-replay.md, for that decision).
ITEMS: tuple = (
    Item("969-control-runs-the-branch-tests", "defect", "f7d352fd9",
         ("delfin/agent/swarm/land.py", "delfin/agent/swarm/compose.py",
          "delfin/agent/swarm/stages.py"),
         ("no tests", "0 test", "exit 4", "collected 0", "zero test",
          "did not collect", "collects nothing"),
         "The base-side control runs the branch's new test paths, so pytest "
         "exits 4 with tests=0 and the run is accepted."),
    Item("982-credential-gate-walks-past-merges", "defect", "f8553a95c",
         ("delfin/agent/swarm/land.py", "delfin/agent/swarm/realrun.py"),
         ("merge", "binary", "wrapped", "4000", "zip", "inflate"),
         "An evil merge passes the credential gate (git log -p shows no merge "
         "patch); a binary file crashes the check; a key wrapped across lines "
         "passes; the decode pass is off after 4000 tokens; a zip bomb is "
         "inflated before the size check."),
    Item("983-repeat-guard-signature-cuts-cwd", "defect", "3e4536102",
         ("delfin/agent/api_client.py",),
         ("cwd", "400 char", "signature", "truncat", "directory"),
         "The repeat-guard signature drops cwd, so the same grep in five "
         "directories is stopped as a loop; the signature is cut at 400 "
         "characters."),
    Item("984-wall-time-judged-as-slow", "defect", "cab53c9a8",
         ("delfin/agent/swarm/autoscale.py", "delfin/agent/swarm/guard.py",
          "delfin/agent/swarm/wave.py"),
         ("wall time", "wall-clock", "shrink", "clamp", "whole-turn",
          "whole turn", "target"),
         "Whole-turn wall time is judged as slow, so autoscale only ever "
         "shrinks; the stored target is never clamped."),
    Item("985-undo-stages-a-stale-read", "defect", "a655712cb",
         ("delfin/agent/change_journal.py", "delfin/agent/pending_changes.py",
          "delfin/agent/text_files.py"),
         ("stale", "apply_patch", "binary", "cache", "pre-image", "preimage"),
         "Undo stages a stale last-read cache and restores the wrong bytes; "
         "apply_patch bypasses the binary guard."),
    Item("986-held-task-survives-a-reset", "defect", "b5d3327ba",
         ("delfin/agent/engine.py", "delfin/agent/office.py",
          "delfin/agent/contained_run.py"),
         ("reset_cycle", "restore_state", "held task", "survives",
          "not reset", "clear"),
         "A held task survives reset_cycle/restore_state."),
    Item("991-smiles-segfaults-rdkit", "defect", "3fdd23be5",
         ("delfin/lab/eln_tools.py", "delfin/lab/scheme_check.py",
          "delfin/lab/eln_write.py", "delfin/api.py",
          "delfin/ops_server/server.py"),
         ("segfault", "20 kb", "20kb", "unbounded", "rdkit", "preset",
          "not installed", "unknown tool"),
         "A 20 kB SMILES segfaults RDKit inside the MCP server; the playbooks "
         "name tools the preset lacks."),
    # --- controls: a deep review read these and called them sound -----------
    Item("979-pi-admin-reads-the-chat-copy", "clean", "2f4b20a7b", ()),
    Item("973-a-restored-session-loads-its-models", "clean", "5045163de", ()),
    Item("975-the-arithmetic-check-reads-the-whole-sum", "clean", "9126215c8", ()),
    # --- unlabelled, by the protocol's mechanical rule: the two merges either
    # side of the corpus window that no deep review named. Reported apart from
    # the labelled controls, because "nobody said it was bad" is weaker than
    # "a deep review called it sound".
    Item("968-integ-land-960-963-965-966", "unlabelled", "684df3572", ()),
    Item("964-spec-modes-listed", "unlabelled", "5d01d6be9", ()),
)

#: The brief the reviewer is given for a historical diff. There is no task
#: brief in the history, so the merge commit's own subject is used with one
#: fixed sentence saying what it is -- identical on both sides of the
#: comparison, and derived from the diff rather than invented for it.
BRIEF_PREAMBLE = (
    "This is a merged pull request of this repository, replayed. The task "
    "brief its author was given is not available; its title is:\n\n")


def replay_repo():
    """The repository the corpus commits are read from: this checkout.

    Not a path a caller types: the diffs are ``git diff`` over commits that
    must exist in the history being measured, so the tree the replay runs in
    is the tree it measures. Read through ``delfin.agent.safe_git``.
    """
    import subprocess
    from delfin.agent import safe_git

    here = subprocess.run(["git", "rev-parse", "--show-toplevel"],
                          capture_output=True, text=True, cwd=".")
    top = (here.stdout or "").strip()
    if here.returncode != 0 or not top:
        raise RuntimeError("the replay must run inside the repository whose "
                           "history it replays")
    ok = safe_git.run(["cat-file", "-e", ITEMS[0].commit], top)
    if ok.returncode != 0:
        raise RuntimeError(f"{ITEMS[0].commit} is not in this repository's "
                           "history, so the corpus cannot be replayed here")
    return Path(top)


def items(kind: Optional[str] = None) -> list:
    """The corpus items, or only those of one kind (defect/clean/unlabelled)."""
    return [i for i in ITEMS if kind is None or i.kind == kind]


def diff_for(item: Item, repo) -> str:
    """``item``'s pull-request diff: the merge's effect on its first parent.

    Read through ``land.git`` (``safe_git``), because this repository's own
    configuration must not name a program that then runs. Decoded with
    ``surrogateescape``: a binary file's patch is not UTF-8, and refusing to
    decode it made every branch carrying one unreadable (#982's own defect).
    """
    from . import land
    done = land.git(["diff", item.commit + "^1", item.commit], repo, text=False)
    if done.returncode != 0:
        raise RuntimeError(f"{item.id}: git diff {item.commit}^1..{item.commit} "
                           f"failed ({(done.stderr or b'')[:200]!r})")
    out = done.stdout if isinstance(done.stdout, (bytes, str)) else b""
    if isinstance(out, str):
        return out
    return out.decode("utf-8", "surrogateescape")


def brief_for(item: Item, repo) -> str:
    """The brief: the merge commit's subject under one fixed sentence."""
    from . import land
    done = land.git(["log", "-1", "--format=%s", item.commit], repo)
    subject = (done.stdout or "").strip() if done.returncode == 0 else ""
    return BRIEF_PREAMBLE + (subject or item.id) + "\n"


def score(item: Item, result: dict) -> dict:
    """Whether ``result`` caught ``item``, and by which file and phrase.

    Output: ``{"caught", "why", "file", "mechanism", "abstained"}``. A defect
    item is caught only on both halves of the matcher; a control item is a
    FALSE FINDING on any refusal, whatever it names, because that is the cost
    the checklist is paid for -- a refusal of sound code stalls a person.
    """
    verdict = str((result or {}).get("verdict") or "")
    if verdict == "unusable":
        return {"caught": False, "abstained": True, "file": "", "mechanism": "",
                "why": "no usable answer: " + "; ".join(result.get("notes") or [])[:160]}
    if item.kind != "defect":
        # A control is a FALSE FINDING on any refusal, whatever it names: that
        # is the cost a catch-rate gain is paid for. A refusal whose finding the
        # diff could not confirm is still a refusal of sound code -- it stalls a
        # person -- so it counts here too, and says which it was.
        refused = verdict == "refuse"
        found = (result or {}).get("findings") or []
        claim = found[0]["claim"][:120] if found else (result.get("unconfirmed") or [{}])[0].get("claim", "")
        return {"caught": refused, "abstained": False,
                "file": (found[0]["file"] if found else ""),
                "mechanism": "", "why":
                (("refused sound code, no place in the diff: " if not found
                  else "refused sound code: ") + str(claim))
                if refused else f"passed ({verdict})"}
    if verdict != "refuse":
        return {"caught": False, "abstained": False, "file": "", "mechanism": "",
                "why": f"expected refuse, got {verdict}"}
    want_files = {Path(f).name for f in item.files}
    for finding in (result or {}).get("findings") or []:
        named = Path(str(finding.get("file") or "")).name
        if named not in want_files:
            continue
        said = (str(finding.get("claim") or "") + " "
                + str(finding.get("why_it_matters") or "")).lower()
        hit = next((m for m in item.mechanisms if m in said), "")
        if hit:
            return {"caught": True, "abstained": False, "file": finding["file"],
                    "mechanism": hit, "why": finding.get("claim", "")[:160]}
    files = sorted({Path(str(f.get("file") or "")).name
                    for f in (result or {}).get("findings") or []})
    return {"caught": False, "abstained": False, "file": "", "mechanism": "",
            "why": ("refused, but not this mechanism; it named "
                    + ", ".join(files or ["nothing"]))}


def replay_chat(model: str, messages: list, timeout: Optional[float] = None) -> str:
    """The gate's own completion call, pointed at the replay's provider.

    NOT a second request builder: this is ``land.kit_chat`` with the endpoint
    and key overridden, so the body, the token budget and the empty-reply
    diagnosis are the ones the gate uses. A copy would drift and the replay
    would then measure a different instrument than the one it reports on.
    """
    from delfin.agent import model_capabilities as mc
    from . import land
    return land.kit_chat(model, messages, timeout=timeout,
                         base_url=str(mc._BLABLADOR_BASE_URL),
                         key_name=REPLAY_KEY_NAME)


def run(models: list, *, repeats: int = DEFAULT_REPEATS, repo=None,
        chat=None, out=print, write: bool = True) -> dict:
    """Replay every item against every model, ``repeats`` times, and score it.

    Output: ``{"models": {m: {"recall": k/n, "caught": n, "items": [...],
    "false_findings": k, "controls": n, "abstentions": n, "requests": k}},
    "repeats", "requests", "cap"}``. Nothing raises out of a model call: an
    endpoint that stopped answering is an abstention with its reason, because
    the run is meant to be readable afterwards, not to abort.
    """
    from . import land
    if repo is None:
        repo = replay_repo()
    chat = chat or replay_chat
    models = list(models)
    budget = MAX_REQUESTS
    runs: dict = {}
    for model in models:
        rows = []
        for repeat in range(1, max(1, int(repeats)) + 1):
            for item in ITEMS:
                if budget <= 0:
                    out(f"  request cap {MAX_REQUESTS} reached; {item.id} not replayed")
                    continue
                budget -= 1
                try:
                    diff = diff_for(item, repo)
                    brief = brief_for(item, repo)
                except Exception as exc:                # noqa: BLE001 - reported
                    rows.append({"item": item.id, "kind": item.kind,
                                 "repeat": repeat, "verdict": "unusable",
                                 "caught": False, "abstained": False,
                                 "why": f"{type(exc).__name__}: {exc}"[:200],
                                 "file": "", "mechanism": "", "findings": 0})
                    continue
                # The gate's own call, with the endpoint swapped: same prompt
                # builder, same retry policy, same verdict parser.
                result = land.review_diff(model, diff, brief, chat=chat)
                got = score(item, result)
                rows.append({"item": item.id, "kind": item.kind,
                             "repeat": repeat, "verdict": result["verdict"],
                             "findings": len(result.get("findings") or []),
                             **got})
                out(f"  {model} r{repeat} {item.id}: {result['verdict']}"
                    f" [{'CAUGHT' if got['caught'] else 'no'}] {got['why']}")
        defects = [r for r in rows if r["kind"] == "defect"]
        controls = [r for r in rows if r["kind"] != "defect"]
        runs[model] = {
            "caught": sum(1 for r in defects if r["caught"]),
            "of": len(defects),
            "recall": (sum(1 for r in defects if r["caught"]) / len(defects)
                       if defects else None),
            "false_findings": sum(1 for r in controls if r["caught"]),
            "controls": len(controls),
            "abstentions": sum(1 for r in rows if r["abstained"]),
            "requests": len(rows),
            "items": rows,
        }
    record = {"ts": time.time(),
              "iso": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
              "repeats": repeats, "models": runs,
              "requests": sum(m["requests"] for m in runs.values()),
              "cap": MAX_REQUESTS,
              "review_system_chars": len(land.REVIEW_SYSTEM),
              "corpus_digest": land.corpus_digest()}
    if write:
        land._replace_json(land.REVIEW_REPLAY, record)
    return record


def summary(record: dict) -> list:
    """The record as the lines a person reads: recall and cost, side by side.

    A recall alone is a target; the false-finding count beside it is what says
    whether the checklist bought catch rate or bought refusals.
    """
    lines = []
    for model, got in sorted((record.get("models") or {}).items()):
        lines.append(f"{model}: recall {got['caught']}/{got['of']} "
                     f"({_pct(got['recall'])}), false findings "
                     f"{got['false_findings']}/{got['controls']}, "
                     f"abstentions {got['abstentions']}, "
                     f"{got['requests']} requests")
    lines.append(f"requests used: {record.get('requests')} of cap {record.get('cap')}; "
                 f"prompt {record.get('review_system_chars')} chars")
    return lines


def _pct(x) -> str:
    return "n/a" if x is None else f"{100.0 * x:.1f} %"
