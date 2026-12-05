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
#: The cap is the arithmetic of the protocol -- items x models x repeats, with
#: the models and repeats the command defaults to -- and NOT a budget somebody
#: chose afterwards. It is defined after the corpus below, so adding an item
#: raises it by six by itself and a stale constant cannot silently truncate a
#: replay. A call is not retried, so the count cannot grow either.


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
    #: file of eighteen for the PR below. Empty means "first parent".
    base: str = ""


#: The base of PR #1011's diff. It is a BRANCH HEAD, so the range a PR
#: publishes is merge-base..head; ``c^1..c`` would be one file of eighteen and
#: would make six of the seven defects in that diff unseeable.
PR1011_BASE = "2d80b396e1e4cdbd67641916e2f0face5c3d591e"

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
    # --- the 2026-12-03/04 deep reviews, second set --------------------------
    # A branch HEAD, not a merge: its PR diff is merge-base..head, which is
    # eighteen files; c^1..c is one file of those eighteen and would score the
    # other six defects unseeable. Two independent reviewers found these six in
    # the SAME diff, so all six share the item's file list -- a good matcher
    # names the file and the mechanism, and a reviewer naming either the wrong
    # mechanism or the wrong file scores nothing.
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
         PR1011_BASE),
    Item("1011-a-broken-preset-vanishes-silently", "defect", "b07c1badc",
         ("delfin/agent/prompt_loader.py", "delfin/agent/subagents.py"),
         ("discard", "no reason", "disappear", "registry rebuilt",
          "not reported", "swallow"),
         "The preset record refresh rebuilds the registry and discards it: a "
         "broken user preset disappears with no reason shown.", PR1011_BASE),
    Item("1011-the-acceptance-report-goes-red", "defect", "b07c1badc",
         ("scripts/specialist_acceptance.py", "docs/SPECIALIST_ACCEPTANCE.md",
          "tests/test_the_specialist_acceptance_report_is_generated.py"),
         ("accept wrapper", "accept-wrapper", "unrelated", "not in .github",
          "nothing runs", "drift"),
         "The checked acceptance report goes red on unrelated changes: the "
         "accept-wrapper count differs branch vs main, and nothing in .github "
         "runs --check.", PR1011_BASE),
    Item("1011-the-report-test-leaks-the-environment", "defect", "b07c1badc",
         ("tests/test_the_specialist_acceptance_report_is_generated.py",
          "scripts/specialist_acceptance.py"),
         ("full environment", "os.environ", "real home", "provider key",
          "child_env", "rewrites", "tracked"),
         "The report test runs its child with the full environment (real HOME, "
         "provider keys) and rewrites a tracked docs/ file while running.",
         PR1011_BASE),
    Item("1011-load-cell-skips-its-own-preset", "defect", "b07c1badc",
         ("scripts/specialist_acceptance.py", "docs/SPECIALIST_ACCEPTANCE.md"),
         ("load_cell", "stem == name", "equals its id", "inverted",
          "prints ok", "skips"),
         "``load_cell`` skips every preset whose filename equals its id, so an "
         "injected problem prints ok.", PR1011_BASE),
    Item("1011-a-project-file-overrides-a-builtin", "defect", "b07c1badc",
         ("delfin/agent/slash_commands.py", "delfin/agent/prompt_loader.py"),
         ("trust", "override", "workspace/.delfin/commands", "commands/*.md",
          "built-in", "untrusted"),
         "``headless_slash_expansion`` reads ``<workspace>/.delfin/commands/"
         "*.md`` without a trust gate, so a project file overrides the "
          "built-in /delegate, /explore, /plan.", PR1011_BASE),
)

#: The brief the reviewer is given for a historical diff. There is no task
#: brief in the history, so the merge commit's own subject is used with one
#: fixed sentence saying what it is -- identical on both sides of the
#: comparison, and derived from the diff rather than invented for it.
BRIEF_PREAMBLE = (
    "This is a merged pull request of this repository, replayed. The task "
    "brief its author was given is not available; its title is:\n\n")

#: Items x models x repeats, computed from the corpus above: adding an item
#: raises it by six by itself, so a stale constant cannot silently truncate a
#: replay. A call is not retried, so it cannot grow either.
MAX_REQUESTS = len(ITEMS) * len(REPLAY_MODELS) * DEFAULT_REPEATS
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
    "repeats", "requests", "cap"}``. Nothing raises out of a model call: an
    endpoint that stopped answering is an abstention with its reason, because
    the run is meant to be readable afterwards, not to abort.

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
                                 "caught": False, "abstained": True,
                                 "why": f"{type(exc).__name__}: {exc}"[:200],
                                 "file": "", "mechanism": "", "leaked": False,
                                 "findings": 0})
                    continue
                # The gate's own call, with the endpoint swapped: same prompt
                # builder, same retry policy, same verdict parser.
                result = land.review_diff(model, diff, brief, chat=chat,
                                          system=system)
                got = score(item, result, system=asked)
                rows.append({"item": item.id, "kind": item.kind,
                             "repeat": repeat, "verdict": result["verdict"],
                             "findings": len(result.get("findings") or []),
                             **got})
                out(f"  {model} r{repeat} {item.id}: {result['verdict']}"
                    f" [{'CAUGHT' if got['caught'] else 'no'}"
                    f"{' LEAKED' if got.get('leaked') else ''}] {got['why']}")
        defects = [r for r in rows if r["kind"] == "defect"]
        answered = [r for r in defects if not r["abstained"]]
        controls = [r for r in rows if r["kind"] != "defect"]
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
            "requests": len(rows),
            "items": rows,
        }
    record = {"ts": time.time(),
              "iso": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
              "repeats": repeats, "models": runs,
              "requests": sum(m["requests"] for m in runs.values()),
              "cap": MAX_REQUESTS,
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

    Each instruction's run costs at most MAX_REQUESTS; the total stays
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
            "false_before": b["false_findings"], "false_after": a["false_findings"],
            "leaked_after": a.get("leaked", 0),
            "refused": a["recall"] is None or b["recall"] is None,
            "rose": (a["recall"] is not None and b["recall"] is not None
                                 and a["recall"] > b["recall"]),
        }
    record = {"base_rev": base_rev, "repeats": repeats,
              "before": before, "after": after, "verdict": verdict,
              "requests": before["requests"] + after["requests"],
              "cap": 2 * MAX_REQUESTS}
    if write:
        land._replace_json(land.REVIEW_REPLAY, record)
    return record


def compare_lines(record: dict) -> list:
    """The comparison as the lines a person reads: rise and cost, per model."""
    lines = [f"base {record['base_rev']}: "
             f"prompt {record['before']['review_system_chars']} chars; "
             f"live prompt {record['after']['review_system_chars']} chars"]
    for model, v in sorted((record.get("verdict") or {}).items()):
        lines.append(
            f"{model}: recall {v['caught_before']}/{v['of']} -> "
            f"{v['caught_after']}/{v['of']} "
            f"({_pct(v['recall_before'])} -> {_pct(v['recall_after'])}), "
            f"false findings {v['false_before']}/{record['before']['models'][model]['controls']}"
            f" -> {v['false_after']}/{record['after']['models'][model]['controls']}, "
            f"leaked catches after: {v['leaked_after']} -> "
            f"{'ROSE' if v['rose'] else 'no rise'}")
    lines.append(f"requests used: {record.get('requests')} of cap "
                 f"{record.get('cap')}")
    return lines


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
                     f"leaked catches {got.get('leaked', 0)}, "
                     f"abstentions {got['abstentions']}, "
                     f"{got['requests']} requests")
    lines.append(f"requests used: {record.get('requests')} of cap {record.get('cap')}; "
                 f"prompt {record.get('review_system_chars')} chars")
    return lines


def _pct(x) -> str:
    return "n/a" if x is None else f"{100.0 * x:.1f} %"
