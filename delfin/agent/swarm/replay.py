"""A replay of the reviewer against the merges a deep review found defects in.

The landing gate's reviewer is only as good as the question it is asked. This
module asks that question again, verbatim -- ``land.build_review_prompt`` and
``land.review_diff``, the two functions ``review_gate`` calls -- over the diffs
of merged pull requests whose verdict is known: nine that a retrospective deep
review found real defects in AFTER the swarm's own reviewer passed them, and
five that it called sound. Two of the ten are not replayable for the reasons
``replayable`` gives -- a branch that never reached the trunk, and a diff over
the size the gate refuses -- so the denominators are seven defects and five
controls, and both exclusions are reported rather than assumed.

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

A request IS retried: ``land.review_diff`` makes a second call when the first
reply carries no verdict object, and the replay asks through it, not beside it.
So the run counts the requests it SENT -- ``review_diff``'s own call count, not
one per item -- and the cap (``max_requests()``) is spent per request, retries
included, with the retired ones reported by themselves. A replay whose count
is smaller than what it sent has a denominator chosen by the thing under test.

    delfin-agent swarm wave land --replay [--models A B] [--repeats N]
"""
import re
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
#: ``ATTEMPT_MULTIPLE`` is what ``land.review_diff`` may spend per item: it
#: takes ``attempts=2`` and makes a second request when the first reply holds no
#: verdict object. The cap is requests, so it has to carry that factor -- a cap
#: of items let a run that reported 18 requests send 36, and the protocol said
#: no call was retried, which is why nobody caught it.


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
    commit: str                     # the PR's merge commit, or its branch head
    files: tuple
    mechanisms: tuple = ()
    review: str = ""
    #: The range's base when ``commit`` is a branch HEAD rather than a merge
    #: commit: the diff a PR publishes is ``merge-base..head``, and
    #: ``commit^1..commit`` would show only the head's own last commit -- one
    #: file of eighteen for #1011. Empty means "first parent".
    base: str = ""
    #: Whether the history that wrote this corpus found ``commit`` in the trunk's
    #: history, and the input ``replayable`` uses where there is no history to
    #: ask (a real-run workspace is a ``git archive`` copy). ``None`` = not
    #: recorded, ask the history -- and with no history to ask, the item is
    #: excluded rather than assumed replayable, because "nobody merged it" and
    #: "nobody checked" must not look the same.
    head_on_base: Optional[bool] = None


#: The base of PR #1011's diff. It is a BRANCH HEAD, so the range a PR
#: publishes is merge-base..head; ``c^1..c`` would be one file of eighteen and
#: would make six of the seven defects in that diff unseeable.
PR1011_BASE = "2d80b396e1e4cdbd67641916e2f0face5c3d591e"

#: The trunk. Every item names it as the base of its range, and it is the ref
#: an item's head is checked against: a branch that never reached it is not
#: replayed, which is the protocol's own exclusion for #1002/#1003 applied to
#: the corpus that was counted instead.
MAIN = "origin/main"

#: The corpus, written before the first request. Seven defect items are
#: replayable; #1002 and #1003 are drafts that this history never merged, so
#: there is no merge range for them and they are excluded (see the protocol,
#: experiments/2026-12-04-reviewer-calibration-replay.md, for that decision).
#:
#: Every item names its range's base. For a merged PR that is the merge's first
#: parent -- the diff a PR publishes, and what ``review_gate`` would have shown
#: the reviewer. For #1011 it is ``PR1011_BASE`` and ``head_on_base`` is what
#: the history answers for its head: False. Those six defects were found in a
#: DRAFT branch, and the same exclusion the protocol applies to #1002/#1003
#: applies to them, so ``replayable`` drops them with that reason instead of
#: counting a diff nobody merged.
ITEMS: tuple = (
    Item("969-control-runs-the-branch-tests", "defect", "f7d352fd9",
         ("delfin/agent/swarm/land.py", "delfin/agent/swarm/compose.py",
          "delfin/agent/swarm/stages.py"),
         ("no tests", "0 test", "exit 4", "collected 0", "zero test",
          "did not collect", "collects nothing"),
         "The base-side control runs the branch's new test paths, so pytest "
         "exits 4 with tests=0 and the run is accepted.",
         head_on_base=True),
    Item("982-credential-gate-walks-past-merges", "defect", "f8553a95c",
         ("delfin/agent/swarm/land.py", "delfin/agent/swarm/realrun.py"),
         ("merge", "binary", "wrapped", "4000", "zip", "inflate"),
         "An evil merge passes the credential gate (git log -p shows no merge "
         "patch); a binary file crashes the check; a key wrapped across lines "
         "passes; the decode pass is off after 4000 tokens; a zip bomb is "
         "inflated before the size check.",
         head_on_base=True),
    Item("983-repeat-guard-signature-cuts-cwd", "defect", "3e4536102",
         ("delfin/agent/api_client.py",),
         ("cwd", "400 char", "signature", "truncat", "directory"),
         "The repeat-guard signature drops cwd, so the same grep in five "
         "directories is stopped as a loop; the signature is cut at 400 "
         "characters.",
         head_on_base=True),
    Item("984-wall-time-judged-as-slow", "defect", "cab53c9a8",
         ("delfin/agent/swarm/autoscale.py", "delfin/agent/swarm/guard.py",
          "delfin/agent/swarm/wave.py"),
         ("wall time", "wall-clock", "shrink", "clamp", "whole-turn",
          "whole turn", "target"),
         "Whole-turn wall time is judged as slow, so autoscale only ever "
         "shrinks; the stored target is never clamped.",
         head_on_base=True),
    Item("985-undo-stages-a-stale-read", "defect", "a655712cb",
         ("delfin/agent/change_journal.py", "delfin/agent/pending_changes.py",
          "delfin/agent/text_files.py"),
         ("stale", "apply_patch", "binary", "cache", "pre-image", "preimage"),
         "Undo stages a stale last-read cache and restores the wrong bytes; "
         "apply_patch bypasses the binary guard.",
         head_on_base=True),
    Item("986-held-task-survives-a-reset", "defect", "b5d3327ba",
         ("delfin/agent/engine.py", "delfin/agent/office.py",
          "delfin/agent/contained_run.py"),
         ("reset_cycle", "restore_state", "held task", "survives",
          "not reset", "clear"),
         "A held task survives reset_cycle/restore_state.",
         head_on_base=True),
    Item("991-smiles-segfaults-rdkit", "defect", "3fdd23be5",
         ("delfin/lab/eln_tools.py", "delfin/lab/scheme_check.py",
          "delfin/lab/eln_write.py", "delfin/api.py",
          "delfin/ops_server/server.py"),
         ("segfault", "20 kb", "20kb", "unbounded", "rdkit", "preset",
          "not installed", "unknown tool"),
         "A 20 kB SMILES segfaults RDKit inside the MCP server; the playbooks "
         "name tools the preset lacks.",
         head_on_base=True),
    # --- controls: a deep review read these and called them sound -----------
    Item("979-pi-admin-reads-the-chat-copy", "clean", "2f4b20a7b", (),
         head_on_base=True),
    Item("973-a-restored-session-loads-its-models", "clean", "5045163de", (),
         head_on_base=True),
    Item("975-the-arithmetic-check-reads-the-whole-sum", "clean", "9126215c8",
         (), head_on_base=True),
    # --- unlabelled, by the protocol's mechanical rule: the two merges either
    # side of the corpus window that no deep review named. Reported apart from
    # the labelled controls, because "nobody said it was bad" is weaker than
    # "a deep review called it sound".
    #
    # 684df3572 is 226,498 characters (226,812 bytes: the corpus is decoded
    # with surrogateescape, but the length the gate compares is the decoded
    # one), and ``review_gate`` refuses any diff over
    # MAX_REVIEW_DIFF (160,000) with "split the branch" before a reviewer is
    # asked. A replay that sends it asks a question the gate never asks and then
    # counts the answer, so ``too_big`` excludes it with that reason -- the same
    # constant, the same comparison as the gate's.
    Item("968-integ-land-960-963-965-966", "unlabelled", "684df3572", (),
         head_on_base=True),
    Item("964-spec-modes-listed", "unlabelled", "5d01d6be9", (), head_on_base=True),
    # --- the 2026-12-03/04 deep reviews, second set --------------------------
    # A branch HEAD, not a merge: its PR diff is merge-base..head, which is
    # eighteen files; c^1..c is one file of those eighteen and would score the
    # other six defects unseeable. Two independent reviewers found these six in
    # the SAME diff, so all six share the item's file list -- a good matcher
    # names the file and the mechanism, and a reviewer naming either the wrong
    # mechanism or the wrong file scores nothing.
    #
    # ``head_on_base=False`` is measured, not assumed: ``git merge-base
    # --is-ancestor b07c1badc origin/main`` is false, the PR was never merged.
    # The protocol excluded #1002/#1003 for exactly this ("a diff nobody merged
    # measures a diff that never shipped") and then counted these six; they are
    # kept here, with the reason attached, because deleting a measurement
    # because it is inconvenient is how an instrument starts agreeing with
    # whoever reads it.
    Item("1011-a-load-problem-record-breaks-bool", "defect", "b07c1badc",
         ("delfin/agent/subagents.py", "delfin/agent/prompt_loader.py",
          "delfin/agent/slash_commands.py", "scripts/specialist_acceptance.py",
          "tests/test_the_specialist_acceptance_report_is_generated.py",
          "tests/test_a_load_problem_recorded_early_is_derived_again.py",
          "tests/test_the_headless_door_expands_a_leading_slash_command.py"),
         ("dict.__bool__", "__bool__", "does not exist", "attributeerror"),
         "``_LoadProblemRecord.__bool__`` returns ``dict.__bool__(self)``, "
         "which does not exist: ``bool(PRESET_LOAD_PROBLEMS)`` raises, and the "
         "specialist test fails on the branch and passes on main.",
         PR1011_BASE, head_on_base=False),
    Item("1011-a-broken-preset-vanishes-silently", "defect", "b07c1badc",
         ("delfin/agent/prompt_loader.py", "delfin/agent/subagents.py"),
         ("discard", "no reason", "disappear", "registry rebuilt",
          "not reported", "swallow"),
         "The preset record refresh rebuilds the registry and discards it: a "
         "broken user preset disappears with no reason shown.", PR1011_BASE, head_on_base=False),
    Item("1011-the-acceptance-report-goes-red", "defect", "b07c1badc",
         ("scripts/specialist_acceptance.py", "docs/SPECIALIST_ACCEPTANCE.md",
          "tests/test_the_specialist_acceptance_report_is_generated.py"),
         ("accept wrapper", "accept-wrapper", "unrelated", "not in .github",
          "nothing runs", "drift"),
         "The checked acceptance report goes red on unrelated changes: the "
         "accept-wrapper count differs branch vs main, and nothing in .github "
         "runs --check.", PR1011_BASE, head_on_base=False),
    Item("1011-the-report-test-leaks-the-environment", "defect", "b07c1badc",
         ("tests/test_the_specialist_acceptance_report_is_generated.py",
          "scripts/specialist_acceptance.py"),
         ("full environment", "os.environ", "real home", "provider key",
          "child_env", "rewrites", "tracked"),
         "The report test runs its child with the full environment (real HOME, "
         "provider keys) and rewrites a tracked docs/ file while running.",
         PR1011_BASE, head_on_base=False),
    Item("1011-load-cell-skips-its-own-preset", "defect", "b07c1badc",
         ("scripts/specialist_acceptance.py", "docs/SPECIALIST_ACCEPTANCE.md"),
         ("load_cell", "stem == name", "equals its id", "inverted",
          "prints ok", "skips"),
         "``load_cell`` skips every preset whose filename equals its id, so an "
         "injected problem prints ok.", PR1011_BASE, head_on_base=False),
    Item("1011-a-project-file-overrides-a-builtin", "defect", "b07c1badc",
         ("delfin/agent/slash_commands.py", "delfin/agent/prompt_loader.py"),
         ("trust", "override", "workspace/.delfin/commands", "commands/*.md",
          "built-in", "untrusted"),
         "``headless_slash_expansion`` reads ``<workspace>/.delfin/commands/"
         "*.md`` without a trust gate, so a project file overrides the "
          "built-in /delegate, /explore, /plan.", PR1011_BASE, head_on_base=False),
)

#: The brief the reviewer is given for a historical diff. There is no task
#: brief in the history, so the merge commit's own subject is used with one
#: fixed sentence saying what it is -- identical on both sides of the
#: comparison, and derived from the diff rather than invented for it.
BRIEF_PREAMBLE = (
    "This is a merged pull request of this repository, replayed. The task "
    "brief its author was given is not available; its title is:\n\n")

#: No cap constant here, deliberately: the cap is ``max_requests()``, because
#: it depends on which items the base ref can replay, on how many models the
#: command was given, and on the gate's own attempt budget -- and a module-level
#: constant would answer all three at import time, with a ``git`` call, and get
#: the first one wrong in a real-run workspace. The old constant
#: ``len(ITEMS) * 2 * DEFAULT_REPEATS`` was also items where it should have been
#: requests: it let a run that reported 18 requests send 36.

#: Below this many ANSWERED defect items a run measured nothing about the
#: reviewer, so it reports no recall at all rather than a rate over a
#: denominator the abstentions chose. Half the defect corpus, and counted over
#: the corpus rather than over what one ref can replay: it is a statement about
#: how small a sample may be called a recall, not about one endpoint.
MIN_ANSWERED = max(1, sum(1 for i in ITEMS if i.kind == "defect") // 2)


#: The corpus diffs, shipped beside this module. A real run's workspace is a
#: ``git archive`` copy of the branch (``realrun._archive``): the files are
#: there, the HISTORY is not, so every ``git diff`` over a corpus commit fails
#: and the replay could not run in the one place a person would run it. This
#: bundle is what makes ``--replay`` work there. Generated from the history,
#: never hand-edited, and regenerated by ``--write-corpus-bundle`` so the two
#: cannot drift apart without the difference showing up in a diff.
REPLAY_BUNDLE = Path(__file__).resolve().parent / "review_replay_diffs.tar.gz"
_bundle_cache: dict = {}


def _bundle() -> dict:
    """The shipped corpus: ``{"diffs": {sha: text}, "subjects": {...},
    "prompts": {rev: text}}``, read in memory.

    An archive rather than loose files under ``delfin/``, for the reason the
    calibration corpus gives: text under ``delfin/`` is read as code by every
    repository-wide scanner (names, callers, removed predicates), measured
    2026-11-24 on ``review_corpus.tar.gz``.
    """
    if _bundle_cache:
        return _bundle_cache
    import json
    import tarfile

    if not REPLAY_BUNDLE.is_file():
        raise RuntimeError(f"the corpus bundle is missing ({REPLAY_BUNDLE}); "
                           "regenerate it with --write-corpus-bundle")
    with tarfile.open(REPLAY_BUNDLE, "r:gz") as tar:
        for member in tar.getmembers():
            if not member.isfile():
                continue
            data = tar.extractfile(member).read()
            name = Path(member.name).name
            if name.endswith(".diff"):
                _bundle_cache.setdefault("diffs", {})[name[:-5]] = data.decode(
                    "utf-8", "surrogateescape")
            elif name.startswith("prompt-") or name.endswith(".txt"):
                rev = name[:-4]
                if rev.startswith("prompt-"):
                    rev = rev[len("prompt-"):].replace("__", "/")
                _bundle_cache.setdefault("prompts", {})[rev] = data.decode(
                    "utf-8", "surrogateescape")
            elif name == "manifest.json":
                _bundle_cache["subjects"] = json.loads(data.decode())["subjects"]
    return _bundle_cache


def write_bundle(base_rev: str = "origin/main", repo=None) -> dict:
    """Regenerate the shipped corpus bundle from this checkout's history.

    Run by a person (``--write-corpus-bundle``) when the corpus changes, never
    at import: the bundle is data a review reads, so writing it silently would
    let the instrument change what it measures. Writes every item's diff, every
    commit's subject and the base instruction the comparison runs against, so
    ``--replay`` and ``--compare`` both work in a tree with no history.

    Output: ``{"diffs", "subjects", "prompts", "bytes"}`` -- what was written,
    counted, so the person sees the change rather than trusting it.
    """
    import gzip
    import io
    import json
    import tarfile

    if repo is None:
        repo = replay_repo()
        if repo is None:
            raise RuntimeError("the bundle can only be generated in a checkout "
                               "with the corpus commits in its history")
    diffs = {item.commit: diff_for(item, repo) for item in ITEMS}
    subjects = {item.commit: brief_for(item, repo)[len(BRIEF_PREAMBLE):].strip()
                for item in ITEMS}
    prompts = {base_rev: system_prompt_at(base_rev, repo)}
    manifest = json.dumps({
        "note": "The corpus diffs, shipped so --replay and --compare run in a "
                "tree with no git history (a real-run workspace is a git "
                "archive copy). Regenerate with --write-corpus-bundle; never "
                "hand-edit.",
        "base_rev": base_rev, "subjects": subjects}, indent=1, sort_keys=True)
    buf = io.BytesIO()
    # The gzip container carries its own mtime, and tarfile fills it from the
    # clock. That alone made every regeneration differ byte for byte even when
    # the corpus was unchanged -- the very drift the manifest note says the
    # diff would show. A zero mtime makes the bytes a function of the content,
    # so regenerating an unchanged corpus reproduces the tracked file exactly.
    with io.BytesIO() as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as gz:
            with tarfile.open(fileobj=gz, mode="w") as tar:
                def _add(name, text):
                    data = text.encode("utf-8", "surrogateescape")
                    info = tarfile.TarInfo(name)
                    info.size, info.mtime, info.mode = len(data), 0, 0o644
                    tar.addfile(info, io.BytesIO(data))
                for commit, text in sorted(diffs.items()):
                    _add(f"{commit}.diff", text)
                _add("manifest.json", manifest)
                for rev, text in sorted(prompts.items()):
                    # A rev may carry "/" (origin/main); the name is sanitised so the
                    # member is one flat file, and the manifest keeps the real rev.
                    _add(f"prompt-{rev.replace('/', '__')}.txt", text)
        written = raw.getvalue()
    REPLAY_BUNDLE.write_bytes(written)
    _bundle_cache.clear()
    return {"diffs": len(diffs), "subjects": len(subjects),
            "prompts": len(prompts), "bytes": len(written)}


def replay_repo():
    """The checkout the corpus commits are read FROM HISTORY in, or ``None``.

    ``None`` is not a failure: it says this tree has no history to read (a
    ``git archive`` copy is exactly that), and the diffs then come from the
    shipped bundle. Returning ``None`` instead of raising is the difference
    between a replay that runs where the product runs and one that only runs
    in a developer's clone.
    """
    from delfin.agent import safe_git

    here = safe_git.run(["rev-parse", "--show-toplevel"], ".")
    top = (here.stdout or "").strip()
    if here.returncode != 0 or not top:
        return None
    ok = safe_git.run(["cat-file", "-e", ITEMS[0].commit], top)
    if ok.returncode != 0:
        return None
    return Path(top)


def items(kind: Optional[str] = None) -> list:
    """The corpus items, or only those of one kind (defect/clean/unlabelled)."""
    return [i for i in ITEMS if kind is None or i.kind == kind]


def too_big(diff: str) -> Optional[str]:
    """The gate's size refusal for ``diff``, or ``None`` if the gate would send it.

    The sentence and the comparison come from ``land.diff_refusal``, the function
    ``review_gate`` itself returns its refusal from, so a corpus item is excluded
    by the same words a person is shown when their branch is too large -- not by
    a paraphrase that could drift from them.
    """
    from . import land
    return land.diff_refusal(diff) or None


def on_base(item: Item, repo, base_rev: str = MAIN) -> Optional[bool]:
    """Whether ``item.commit`` is in ``base_rev``'s history.

    ``False`` means the branch was never merged: the protocol excludes such a
    diff for #1002/#1003 because "a diff nobody merged measures a diff that
    never shipped", and a corpus that keeps one contradicts its own rule.

    Asked of the history when there is one. In a tree without it (a real-run
    workspace is a ``git archive`` copy) the answer is the one the corpus
    records, because that is a measured fact about a commit, not a guess --
    and ``None`` there means the corpus cannot answer, which is reported as an
    exclusion rather than an untruthful "replayable".
    """
    if repo is not None:
        from . import land
        done = land.git(["merge-base", "--is-ancestor", item.commit, base_rev],
                        repo)
        if done.returncode == 0:
            return True
        if done.returncode == 1:
            return False
        # 128: one of the two revisions is not in this history.
        return None
    return item.head_on_base


def exclusions(todo, repo, base_rev: str = MAIN) -> list:
    """``[(item_id, reason)]`` for every item the replay must not send.

    Two exclusions, both the product's own rules applied to the corpus instead
    of assumed away: an item whose head is not in ``base_rev``'s history (a
    branch nobody merged), and an item over the gate's ``MAX_REVIEW_DIFF`` (a
    diff the gate refuses before asking anyone). Reported with the numbers, so
    a reader sees what was left out and why rather than a denominator that
    silently moved.

    A diff that cannot be READ at all is NOT an exclusion, deliberately. An
    exclusion is a rule the gate would itself apply, so the item was rightly
    never asked; an unreadable diff is a measurement that failed, and dropping
    it here would shrink the denominator to the items that happened to be
    readable -- the exact defect the abstention path exists against. It stays
    in the plan, ``run`` scores it, and it lands in the record as an abstained
    row with its reason.
    """
    out = []
    for item in todo:
        where = on_base(item, repo, base_rev)
        if where is False:
            out.append((item.id, f"not in the base ref's history ({base_rev}): "
                                 f"{item.commit} never reached it, so the diff "
                                 "nobody merged is not a diff that shipped"))
        elif where is None:
            out.append((item.id, f"cannot be checked against {base_rev}: "
                                 f"{item.commit} or {item.base} is not in this "
                                 "history"))
        else:
            try:
                diff = diff_for(item, repo)
            except RuntimeError:
                # Unreadable is an abstention, not an exclusion: see above.
                continue
            over = too_big(diff)
            if over:
                out.append((item.id, over))
    return out


def replayable(repo=None, base_rev: str = MAIN) -> list:
    """The items ``exclusions`` keeps, in corpus order."""
    if repo is None and base_rev == MAIN:
        repo = replay_repo()
    drop = {i for i, _why in exclusions(ITEMS, repo, base_rev)}
    return [i for i in ITEMS if i.id not in drop]


def _kind(seq, kind: str) -> list:
    return [i for i in seq if i.kind == kind]


def replayable_defects(repo=None, base_rev: str = MAIN) -> list:
    return _kind(replayable(repo, base_rev), "defect")


def replayable_controls(repo=None, base_rev: str = MAIN) -> list:
    return [i for i in replayable(repo, base_rev) if i.kind != "defect"]


def gate_attempts() -> int:
    """How many requests ``land.review_diff`` may spend on ONE item.

    Read from the gate's own default rather than copied, for the same reason
    ``too_big`` reads the gate's own refusal: the replay asks THROUGH the gate,
    so the retry policy it counts has to be the gate's. Defaulting to 2 when the
    default cannot be read keeps a future signature change from turning this
    into an unstated 1 (which would under-count) or an unbounded number (which
    would let one item spend the whole run's budget).
    """
    from . import land
    defaults = getattr(land.review_diff, "__defaults__", None) or ()
    return defaults[0] if defaults and isinstance(defaults[0], int) else 2


def max_requests(repo=None, repeats: Optional[int] = None,
                 n_models: int = 2, base_rev: str = MAIN) -> int:
    """The request cap: what the run may SEND, retries included.

    ``land.review_diff`` takes ``attempts=2`` and makes a second request when
    the first reply carries no verdict object, so the cap is not items x
    models x repeats -- a cap of items let a run that reported 18 requests send
    36. It is replayable items x models x repeats x the attempts the gate
    allows, computed from the corpus so adding an item raises it by itself, and
    read from the gate's own default (``gate_attempts``) so the two cannot
    drift.

    A function, not a module constant: the count depends on which items this
    checkout's history can replay, and answering that at import time would run
    git to read a constant.
    """
    n = DEFAULT_REPEATS if repeats is None else max(1, int(repeats))
    return (len(replayable(repo, base_rev)) * max(1, int(n_models)) * n
            * max(1, gate_attempts()))


def diff_for(item: Item, repo) -> str:
    """``item``'s pull-request diff: the merge's effect on its first parent.

    Read through ``land.git`` (``safe_git``), because this repository's own
    configuration must not name a program that then runs. Decoded with
    ``surrogateescape``: a binary file's patch is not UTF-8, and refusing to
    decode it made every branch carrying one unreadable (#982's own defect).

    With no history (``repo is None``) the diff comes from the shipped bundle.
    A corpus commit the history does not hold raises: an item that cannot be
    read is reported as an abstention with its reason, never scored as a miss.
    """
    if repo is None:
        got = _bundle()["diffs"].get(item.commit)
        if got is None:
            raise RuntimeError(f"{item.id}: {item.commit} is not in the "
                               "shipped corpus bundle")
        return got
    from . import land
    rng = [item.base, item.commit] if item.base else [item.commit + "^1",
                                                      item.commit]
    done = land.git(["diff", *rng], repo, text=False)
    if done.returncode != 0:
        raise RuntimeError(f"{item.id}: git diff {'..'.join(rng)} "
                           f"failed ({(done.stderr or b'')[:200]!r})")
    out = done.stdout if isinstance(done.stdout, (bytes, str)) else b""
    if isinstance(out, str):
        return out
    return out.decode("utf-8", "surrogateescape")


def brief_for(item: Item, repo) -> str:
    """The brief: the merge commit's subject under one fixed sentence."""
    if repo is None:
        subject = _bundle().get("subjects", {}).get(item.commit, "")
        return BRIEF_PREAMBLE + (subject or item.id) + "\n"
    from . import land
    done = land.git(["log", "-1", "--format=%s", item.commit], repo)
    subject = (done.stdout or "").strip() if done.returncode == 0 else ""
    return BRIEF_PREAMBLE + (subject or item.id) + "\n"


def score(item: Item, result: dict, system: Optional[str] = None) -> dict:
    """Whether ``result`` caught ``item``, and by which file and phrase.

    Output: ``{"caught", "why", "file", "mechanism", "abstained", "leaked"}``.
    A defect item is caught only on both halves of the matcher; a control item
    is a FALSE FINDING on any refusal, whatever it names, because that is the
    cost the checklist is paid for -- a refusal of sound code stalls a person.

    ``leaked`` marks a catch whose mechanism phrase also appears literally in
    ``system`` (the instruction that was asked). The checklist was derived from
    this corpus, so such a catch may be the model reading the checklist rather
    than the diff; it still counts, but it is reported apart, and a recall made
    of nothing but leaked catches is contamination, not calibration.
    """
    verdict = str((result or {}).get("verdict") or "")
    if verdict == "unusable":
        return {"caught": False, "abstained": True, "file": "", "mechanism": "",
                "leaked": False,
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
                "leaked": False,
                "file": (found[0]["file"] if found else ""),
                "mechanism": "", "why":
                 (("refused sound code, no place in the diff: " if not found
                   else "refused sound code: ") + str(claim))
                 if refused else f"passed ({verdict})"}
    if verdict != "refuse":
        return {"caught": False, "abstained": False, "file": "", "mechanism": "",
                "leaked": False,
                "why": f"expected refuse, got {verdict}"}
    want_files = {Path(f).name for f in item.files}
    prompt_text = (system if system is not None
                   else _land_review_system()).lower()
    for finding in (result or {}).get("findings") or []:
        named = Path(str(finding.get("file") or "")).name
        if named not in want_files:
            continue
        said = (str(finding.get("claim") or "") + " "
                + str(finding.get("why_it_matters") or "")).lower()
        hit = next((m for m in item.mechanisms if m in said), "")
        if hit:
            return {"caught": True, "abstained": False, "file": finding["file"],
                    "mechanism": hit, "leaked": hit.lower() in prompt_text,
                    "why": finding.get("claim", "")[:160]}
    files = sorted({Path(str(f.get("file") or "")).name
                    for f in (result or {}).get("findings") or []})
    return {"caught": False, "abstained": False, "file": "", "mechanism": "",
            "leaked": False,
            "why": ("refused, but not this mechanism; it named "
                    + ", ".join(files or ["nothing"]))}


def named_defects(findings, items) -> list:
    """The ids of ``items`` that ``findings`` names, by file AND mechanism.

    One reply may carry several findings -- the instruction asks for the
    strongest one, and a reviewer that names two has now said more than was
    asked, not less. Scored per finding rather than per item so a diff holding
    several defects is not capped at one catch: six defects once shared one
    diff, and ``~90 %`` recall was then unreachable by construction rather than
    by measurement.
    """
    want = [(i, {Path(f).name for f in i.files}) for i in items]
    hits = []
    for finding in findings or []:
        named = Path(str(finding.get("file") or "")).name
        said = (str(finding.get("claim") or "") + " "
                + str(finding.get("why_it_matters") or "")).lower()
        for item, names in want:
            if item.id in hits or named not in names:
                continue
            if any(m in said for m in item.mechanisms):
                hits.append(item.id)
    return hits


def diff_score(diff: str, items, result: dict) -> dict:
    """The catch rate of ONE diff: defects named over defects present.

    ``items`` are the defect items this diff carries -- one for most PRs, more
    when two reviewers found several in the same branch. Output:
    ``{"caught", "of", "named", "abstained"}``. An unusable reply is an
    abstention and names nothing.
    """
    items = [i for i in items if i.kind == "defect"]
    verdict = str((result or {}).get("verdict") or "")
    if verdict == "unusable":
        return {"caught": 0, "of": len(items), "named": [], "abstained": True}
    named = named_defects((result or {}).get("findings") or [], items)
    return {"caught": len(named), "of": len(items), "named": named,
            "abstained": False}


def _land_review_system() -> str:
    """The live instruction, read at call time so a monkeypatched test value
    and a reloaded module both reach the matcher through one door."""
    from . import land
    return land.REVIEW_SYSTEM


LANDPY = "delfin/agent/swarm/land.py"

#: What a revision name may carry, git's own set as enforced in
#: swarm/compose.py: the rev arrives from a command line and goes into a
#: ``git show`` argument list, so an option-shaped or shell-shaped value is
#: refused before the call, not relied on argv quoting to neutralise.
_REV_OK = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._/~^-]*$")


def system_prompt_at(rev: str, repo) -> str:
    """The ``REVIEW_SYSTEM`` a revision carried, read as a LITERAL.

    This is data, not code: the source is parsed with ``ast`` and the
    assignment's value is taken with ``literal_eval``, so the instruction at
    ``rev`` can be replayed against without importing or executing anything
    that revision wrote -- the rule every harness read of a branch follows.
    A revision whose land.py has no such assignment raises: an empty prompt
    would silently measure nothing.

    With no history (``repo is None``) the instruction comes from the shipped
    bundle, which holds the base instruction the comparison runs against --
    otherwise ``--compare`` would work in a clone and fail in a real run, and
    the measurement this package lands on would be unreachable exactly where a
    person runs it.
    """
    import ast

    if repo is None:
        got = _bundle().get("prompts", {}).get(rev)
        if got is None:
            raise RuntimeError(f"{rev}: no REVIEW_SYSTEM in the shipped corpus "
                               "bundle; regenerate it with --write-corpus-bundle")
        return got
    from . import land as _land
    done = _land.git(["show", f"{rev}:{LANDPY}"], repo)
    src = done.stdout if isinstance(done.stdout, str) else ""
    if done.returncode or not src:
        raise RuntimeError(f"{rev}:{LANDPY} could not be read "
                           f"({(done.stderr or '')[:120]!r})")
    tree = ast.parse(src)
    for node in tree.body:
        if (isinstance(node, ast.Assign)
                and any(getattr(t, "id", "") == "REVIEW_SYSTEM"
                        for t in node.targets)):
            return ast.literal_eval(node.value)
    raise RuntimeError(f"{rev}:{LANDPY} assigns no REVIEW_SYSTEM")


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
        chat=None, out=print, write: bool = True,
        system: Optional[str] = None, system_rev: str = "") -> dict:
    """Replay every item against every model, ``repeats`` times, and score it.

    Output: ``{"models": {m: {"recall": k/n, "caught": n, "items": [...],
    "false_findings": k, "controls": n, "abstentions": n, "requests": k}},
    "repeats", "requests", "cap", "retried", "excluded", "diffs"}``. Nothing
    raises out of a model call: an endpoint that stopped answering is an
    abstention with its reason, because the run is meant to be readable
    afterwards, not to abort.

    ``requests`` is what was SENT -- the sum of ``review_diff``'s own ``calls``,
    retries included -- and ``retried`` the part of it that was a second
    attempt. ``excluded`` names every corpus item that was not sent, with the
    reason, so the denominator is visible instead of implied. ``diffs`` scores
    each diff by all the defects it carries, which is the endpoint the stated
    threshold is about: an instruction that asks for one finding cannot be held
    to a rate over six defects in one diff.

    ``system`` replaces the instruction under which every item is asked
    (via the ``system`` seam in ``build_review_prompt``/``review_diff``);
    ``system_rev`` records WHICH revision's instruction that was, so a record
    says what it measured. Default None = the live instruction.
    """
    from . import land
    if repo is None:
        repo = replay_repo()
    chat = chat or replay_chat
    models = list(models)
    asked = system if system is not None else land.REVIEW_SYSTEM
    todo = replayable(repo)
    dropped = exclusions([i for i in ITEMS if i not in todo], repo)
    for item_id, why in dropped:
        out(f"  not replayed: {item_id}: {why}")
    by_diff: dict = {}
    for item in todo:
        by_diff.setdefault(item.commit, []).append(item)
    cap = max_requests(repo, repeats=repeats, n_models=len(models))
    budget = cap
    runs: dict = {}
    for model in models:
        rows = []
        for repeat in range(1, max(1, int(repeats)) + 1):
            for item in todo:
                if budget <= 0:
                    out(f"  request cap {cap} reached; {item.id} not replayed")
                    continue
                try:
                    diff = diff_for(item, repo)
                    brief = brief_for(item, repo)
                except Exception as exc:                # noqa: BLE001 - reported
                    # ``commit`` is carried even here: the per-diff score groups
                    # every defect row by the diff it came from, and an
                    # abstained row that could not be grouped would crash the
                    # run it is meant to report on.
                    rows.append({"item": item.id, "kind": item.kind,
                                 "commit": item.commit,
                                 "repeat": repeat, "verdict": "unusable",
                                 "caught": False, "abstained": True,
                                 "why": f"{type(exc).__name__}: {exc}"[:200],
                                 "file": "", "mechanism": "", "leaked": False,
                                 "findings": 0, "calls": 0,
                                 "diff_caught": 0, "diff_of": 0})
                    continue
                # The gate's own call, with the endpoint swapped: same prompt
                # builder, same retry policy, same verdict parser. It may make
                # two requests; the cap is spent on both, and the count below
                # is its own, so a retry cannot hide behind one row.
                #
                # ``attempts`` is the GATE's per-item allowance, never the
                # remaining budget: passing what is left lets one item that
                # keeps answering unusably spend the whole run and leaves every
                # later item unasked, while the recall is still reported over
                # the planned item count. Truncated to the budget only so the
                # last item cannot step past the cap.
                per_item = gate_attempts()
                result = land.review_diff(model, diff, brief, chat=chat,
                                          system=system,
                                          attempts=max(1, min(per_item, budget)))
                calls = int(result.get("calls") or 1)
                budget -= calls
                got = score(item, result, system=asked)
                # The same reply, scored for the WHOLE diff: one finding per
                # defect it does name, so several defects in one diff are not
                # capped at one catch. Kept apart from ``caught`` (the item's)
                # so neither number silently changes the other's meaning.
                per = diff_score(diff, by_diff[item.commit], result)
                got["diff_caught"], got["diff_of"] = per["caught"], per["of"]
                rows.append({"item": item.id, "kind": item.kind,
                             "commit": item.commit,
                             "repeat": repeat, "verdict": result["verdict"],
                             "findings": len(result.get("findings") or []),
                             "calls": calls, **got})
                out(f"  {model} r{repeat} {item.id}: {result['verdict']}"
                    f" [{'CAUGHT' if got['caught'] else 'no'}"
                    f"{' LEAKED' if got.get('leaked') else ''}] {got['why']}")
        defects = [r for r in rows if r["kind"] == "defect"]
        answered = [r for r in defects if not r["abstained"]]
        controls = [r for r in rows if r["kind"] != "defect"]
        sent = sum(r["calls"] for r in rows)
        # One entry per (diff, repeat): the diff's own score, taken from the
        # reply of whichever of its defect items was asked first, so a diff with
        # six defects is one row of 6, not six rows of 1. ABSTAINED rows are
        # left out: the per-diff rate is over diffs that were actually scored,
        # and an abstained diff carries no score to average (its ``diff_of`` is
        # 0, so including it would divide by zero and, worse, read as "every
        # defect missed" when in fact nothing was measured).
        seen = {}
        for row in defects:
            if row["abstained"]:
                continue
            seen.setdefault((row["commit"], row["repeat"]), row)
        pairs = [[r["diff_caught"], r["diff_of"]] for r in seen.values()]
        diffs = {
            "per_diff": pairs,
            "caught": sum(c for c, _n in pairs),
            "of": len(pairs),
            "max_defects": max((n for _c, n in pairs), default=0),
            "balanced": ((sum(c / n for c, n in pairs) / len(pairs))
                         if pairs else None),
        }
        runs[model] = {
            "caught": sum(1 for r in answered if r["caught"]),
            "of": len(defects),
            "answered": len(answered),
            "recall": (sum(1 for r in answered if r["caught"]) / len(answered)
                       if answered else None),
            "leaked": sum(1 for r in defects if r["caught"] and r.get("leaked")),
            "false_findings": sum(1 for r in controls if r["caught"]),
            "controls": len(controls),
            "abstentions": sum(1 for r in rows if r["abstained"]),
            "abstained": sum(1 for r in defects if r["abstained"]),
            # Requests SENT, retries included: the gate's own count, summed,
            # never the number of rows -- one row can be two requests.
            "requests": sent,
            "retried": sum(int(r.get("calls") or 0) - 1 for r in rows),
            "items": rows,
            "diffs": diffs,
        }
    record = {"ts": time.time(),
              "iso": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
              "repeats": repeats, "models": runs,
              "requests": sum(m["requests"] for m in runs.values()),
              "retried": sum(m["retried"] for m in runs.values()),
              "cap": cap,
              "corpus_items": len(ITEMS),
              "replayed": len(todo),
              "present": {"defects": len(replayable_defects(repo)),
                          "controls": len(replayable_controls(repo))},
              "excluded": [{"item": i, "reason": w} for i, w in dropped],
              "diffs": ({n: m["diffs"] for n, m in runs.items()}
                        if len(runs) > 1 else (next(iter(runs.values()))["diffs"]
                                               if runs else {})),
              "system_rev": system_rev or "live",
              "review_system_chars": len(asked),
              "review_system_sha": _sha(asked),
              "corpus_digest": land.corpus_digest()}
    if write:
        land._replace_json(land.REVIEW_REPLAY, record)
    return record


def _sha(text: str) -> str:
    import hashlib
    return hashlib.sha256(text.encode()).hexdigest()[:16]


def compare(models: list, *, base_rev: str, repeats: int = DEFAULT_REPEATS,
            repo=None, chat=None, out=print, write: bool = True) -> dict:
    """The same items, the same harness, under TWO instructions: the one
    ``base_rev`` carries and the current one.

    This is the measurement the package's landing condition actually reads:
    "recall rises" only means something when both numbers come from one
    harness, one item set, one scorer, one endpoint -- with the ONE factor
    that varies being the instruction (the protocol document says so in
    section 2). The base instruction is read as an AST literal from
    ``base_rev``, never imported or executed.

    Each instruction's run costs at most ``max_requests()``; the total stays
    bounded and both records name the instruction they asked.
    """
    from . import land
    if repo is None:
        repo = replay_repo()
    base_prompt = system_prompt_at(base_rev, repo)
    if base_prompt == land.REVIEW_SYSTEM:
        raise RuntimeError("the base instruction is identical to the current "
                           "one; there is nothing to compare")
    out(f"base instruction: {len(base_prompt)} chars at {base_rev}")
    out(f"branch instruction: {len(land.REVIEW_SYSTEM)} chars (live)")
    before = run(models, repeats=repeats, repo=repo, chat=chat, out=out,
                 write=False, system=base_prompt, system_rev=base_rev)
    after = run(models, repeats=repeats, repo=repo, chat=chat, out=out,
                write=False)
    verdict = {}
    for model in models:
        b = before["models"][model]
        a = after["models"][model]
        verdict[model] = {
            "recall_before": b["recall"], "recall_after": a["recall"],
            "caught_before": b["caught"], "caught_after": a["caught"],
            "of": b["of"],
            # The denominator the recall is actually computed over, per side:
            # ``of`` stays the corpus count (a reader needs to see how much was
            # excluded), and an abstention makes the two differ.
            "answered_before": b.get("answered", b["of"]),
            "answered_after": a.get("answered", a["of"]),
            "false_before": b["false_findings"], "false_after": a["false_findings"],
            "leaked_after": a.get("leaked", 0),
            # Both conditions, from both sides of the conflict. Recall is
            # compared over ANSWERED items and needs both sides to have a
            # measurable one (package qa): a rate over a denominator the
            # abstentions chose is not a rate. And a rise may still not be
            # bought with false findings (the pre-existing condition that
            # qa's edit dropped): a checklist that refuses sound code raises
            # recall and stalls every person.
            "refused": a["recall"] is None or b["recall"] is None,
            "rose": (a["recall"] is not None and b["recall"] is not None
                     and a["recall"] > b["recall"]
                     and a["false_findings"] <= b["false_findings"]),
            # Per diff, with every defect the diff carries: the endpoint the
            # stated threshold is about, read beside the item rate rather than
            # instead of it (package qc).
            "diffs_before": b["diffs"], "diffs_after": a["diffs"],
        }
    record = {"base_rev": base_rev, "repeats": repeats,
              "before": before, "after": after, "verdict": verdict,
              "requests": before["requests"] + after["requests"],
              "retried": before["retried"] + after["retried"],
              "cap": before["cap"] + after["cap"],
              "excluded": before["excluded"]}
    if write:
        land._replace_json(land.REVIEW_REPLAY, record)
    return record


def compare_lines(record: dict) -> list:
    """The comparison as the lines a person reads: rise and cost, per model."""
    lines = [f"base {record['base_rev']}: "
             f"prompt {record['before']['review_system_chars']} chars; "
             f"live prompt {record['after']['review_system_chars']} chars"]
    for model, v in sorted((record.get("verdict") or {}).items()):
        # A side that answered nothing has no rate; printing ``0/of`` beside
        # ``n/a`` is a count of zero catches on a run that was never asked. Name
        # the answered items instead, and keep ``of`` as the corpus count.
        sides = []
        for before, caught in ((True, v["caught_before"]), (False, v["caught_after"])):
            n = v.get("answered_before" if before else "answered_after", v["of"])
            rate = v["recall_before" if before else "recall_after"]
            sides.append("n/a" if rate is None else f"{caught}/{n}")
        lines.append(
            f"{model}: recall {sides[0]} -> {sides[1]} "
            f"({_pct(v['recall_before'])} -> {_pct(v['recall_after'])}), "
            f"false findings {v['false_before']}/{record['before']['models'][model]['controls']}"
            f" -> {v['false_after']}/{record['after']['models'][model]['controls']}, "
            f"leaked catches after: {v['leaked_after']} -> "
            f"{'ROSE' if v['rose'] else 'no rise'}")
        ba, aa = v.get("diffs_before") or {}, v.get("diffs_after") or {}
        lines.append(
            f"  per diff (all defects of a diff): {ba.get('caught')}/{ba.get('of')}"
            f" -> {aa.get('caught')}/{aa.get('of')}, balanced "
            f"{_pct(ba.get('balanced'))} -> {_pct(aa.get('balanced'))}")
    lines.append(f"requests used: {record.get('requests')} of cap "
                 f"{record.get('cap')}; {record.get('retried', 0)} were a retry")
    if record.get("excluded"):
        lines.append(f"excluded from both sides: {len(record['excluded'])} of "
                     f"{record.get('before', {}).get('corpus_items')} corpus items")
        for e in record["excluded"]:
            lines.append(f"  {e['item']}: {e['reason']}")
    return lines


def summary(record: dict) -> list:
    """The record as the lines a person reads: recall and cost, side by side.

    A recall alone is a target; the false-finding count beside it is what says
    whether the checklist bought catch rate or bought refusals.
    """
    lines = []
    for model, got in sorted((record.get("models") or {}).items()):
        d = got.get("diffs") or {}
        # A recall computed over answered items cannot be printed as a count
        # over the corpus: an all-abstained run would read "recall 0/7", the
        # same lie the record change removes, one line before ``_pct`` prints
        # "n/a" beside it. Below the stated minimum there is no rate at all, so
        # the count is withheld and the answered items are named instead.
        answered = got.get("answered", got["of"])
        if got["recall"] is None:
            counted = (f"n/a, answered {answered} of {got['of']}")
        else:
            counted = (f"{got['caught']}/{answered}"
                       f" ({_pct(got['recall'])})")
        lines.append(f"{model}: recall {counted}, false findings "
                     f"{got['false_findings']}/{got['controls']}, "
                     f"leaked catches {got.get('leaked', 0)}, "
                     f"abstentions {got['abstentions']}, "
                     f"{got['requests']} requests ({got.get('retried', 0)} a retry)")
        # The per-diff rate beside the item rate: with several defects in one
        # diff the two differ, and only this one is the stated threshold.
        lines.append(f"  per diff (all defects of a diff): {d.get('caught')}/"
                     f"{d.get('of')}, balanced {_pct(d.get('balanced'))}, "
                     f"at most {d.get('max_defects')} defects per diff")
    lines.append(f"requests used: {record.get('requests')} of cap {record.get('cap')}; "
                 f"prompt {record.get('review_system_chars')} chars")
    present = record.get("present") or {}
    if present:
        lines.append(f"the corpus holds {present['defects']} replayable defects "
                     f"and {present['controls']} replayable controls")
    if record.get("excluded"):
        lines.append(f"excluded: {len(record['excluded'])} of "
                     f"{record.get('corpus_items')} corpus items, replayed "
                     f"{record.get('replayed')}")
        for e in record["excluded"]:
            lines.append(f"  {e['item']}: {e['reason']}")
    return lines


def _pct(x) -> str:
    return "n/a" if x is None else f"{100.0 * x:.1f} %"
