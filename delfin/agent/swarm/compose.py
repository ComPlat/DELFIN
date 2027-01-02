"""The wave as it has been run: packages in, the whole task list out.

Every wave that reached main from 2026-11-05 on had the same shape, and
each stage exists because leaving it out cost something measured:

  arms        each package is worked on by two or three members of
              DIFFERENT model families, independently, on the same brief --
              where they agree the result is robust, where they differ the
              difference is the finding;
  integrator  one per package, once its arms have ended (or a quorum has
              and waited): it reads every arm's branch and report, re-runs
              their tests on the base (red) and the branch (green), takes,
              combines or rejects item by item, and asks for real runs;
  lander      once the integrators are final: bundles the landing branches
              into ONE branch for ONE full CI run (a serial lander starves
              every other merger) and asks for the real runs of the whole;
  reviewers   five, of ANOTHER family than the lander, read-only, each with
              one focus -- behaviour, tests, safety, claims, adversary;
  fixer       works through every confirmed finding on the lander's branch
              and writes the final pull-request text.

Then the orchestrator reviews the result itself -- the members' reports
are not taken on trust: their tests are re-run (red without the fix),
their claims re-measured, their code read -- lands it
(``swarm/land.py``), and a person merges.

``compose`` returns the task list for ``wave.start``; it starts nothing.
Every member's brief ends with ``DELIVERY_RULES``, the rules each of which
was written after a measured defect, with its cost.
"""
from __future__ import annotations

import re
from typing import Any

from . import member_refs, wave
from .spec import owned_scope_problem

DELIVERY_RULES = """
HOW THIS WAVE WORKS. Each rule comes from a defect that was measured, and
the cost of ignoring it is written next to it.

1. CONTROL FIRST, AND COMMIT IT. Before any edit, run the suites your
   package names on the untouched tree and record the numbers. Branches
   have been refused for failures that were already on main.

2. DRIVE THE PRODUCT ENTRY POINT, NEVER THE HELPER. A change counts when a
   real entry point reaches it: cli.main([...]), the engine's own turn,
   the REPL builtin, the tool dispatch, `delfin-agent chat -p`. A test
   that calls the function directly measures that the function exists.

3. WRITE THE NUMBER DOWN BEFORE YOU MEASURE IT. Put your prediction in
   scratch/PR.md before the measurement. The gap between prediction and
   data is the finding.

4. A NEW TEST MUST BE RED ON THE BASELINE, for the reason it names. Show
   it red on the base and green after, with a control case that passes on
   both. A test that is green on the base measured nothing.

5. AN ASSERTION THAT CANNOT FAIL IS NOT A TEST. Before you believe one,
   name the input that would make it fail. A set membership is not a
   capability: two changes added tool names to an allow-list, passed
   their own tests, and every call answered "Unknown tool".

6. A TEST BINDS TO DELFIN, NEVER TO THIS MACHINE. No skip that depends on
   what the host has installed. A ratchet fails CI for it. Assert the
   documented outcome for each case instead.

7. AN IMPORT IS NOT A CALLER, AND A MENTION IS NOT A CALL. If you make
   something reachable, show the call that reaches it.

8. A CHANGED DEFAULT IS A CHANGED MEANING FOR EVERY CALLER. Before you
   change what an existing function returns by default, grep every caller
   in delfin/ and classify the question each one asks.

9. A SAMPLE THAT DOES NOT LOOK LIKE THE USER ANSWERS ANOTHER QUESTION.
   State the population of any statistic you derive, and never apply it
   to a role or a workspace it was not measured on.

10. A NUMBER WHOSE SOURCE WAS TRUNCATED IS NOT A MEASUREMENT. Re-run with
    a command whose output fits and quote that.

11. A TOOL CALL WRITTEN AS TEXT DID NOT RUN. When DELFIN says a call "was
    written as text instead of calling the tool", issue it properly and
    check its output arrived.

12. NEVER EDIT A FILE WHILE A SUITE RUNS OVER IT. inspect.getsource reads
    the file from disk, so the run then reports your edit, not the code.

13. A FILE DELFIN WILL NOT LET YOU WRITE IS A ROUTE, NOT A WALL. Do not go
    round the self-modification guard with bash. Write the change as
    scratch/<file>.patch (a unified diff against the base), put its test
    in tests/ as usual, and say in PR.md that the patch needs applying.

14. RUN THE SUITES THAT CONSUME IT, AND THE ONES THAT SCAN EVERYTHING. A
    grep for importers misses repository-wide invariants (personal data,
    reachability, machine binding, catalogue drift). Run tests/ completely
    before PR.md, or say plainly that you did not.

15. TOUCH ONLY THE FILES YOUR PACKAGE NAMES, plus their tests. Other
    packages run in parallel on the same files' neighbours.

16. NO PERSONAL OR SITE DATA in anything you commit or write in PR.md: no
    real account names, home paths or host names.

17. scratch/PR.md IS WHERE YOU FINISH. First line: the title. Then one
    table row per item (item, decision, commit, reason in one line), what
    you predicted and what you measured, what you did NOT do and why, and
    every suite you ran with its numbers.

18. ~/.delfin IS NOT YOURS TO READ, by design: the sandbox hides it. To
    measure further, write the real run you need into
    scratch/realrun.json (REAL RUNS): you cannot run DELFIN against a
    model yourself, the cage removes every key from your shell.

19. THE LAND GATE READS YOUR PROOF, AND RUNS IT. scratch/PR.md's decision
    table needs one row per package: the package, the test that shows the
    change, and the real-run probe that reached it. The gate RUNS that test
    on the base (it must fail there) and on the branch (it must pass), and it
    reads the probe's row from the stage's own record AND the probe's log for
    a call on a file your branch changed -- a run that answered in chat did
    not reach the change. So a test that was already green on the base, a
    test that does not exist, a probe that recorded an error and a probe that
    touched nothing you changed are all refusals that name your package. A
    test file you ADD counts: it is red on the base because it is not there
    yet. Write the path of the test file, and the name of the probe, not a
    description.

20. YOUR COMMITS ARE SIGNED TWICE AND CREDITED ONCE. Every author AND every
    committer is the configured identity: a commit you authored and a tool
    committed is still refused. Every Co-Authored-By line must be exactly
    the DELFIN agent account, and when that address carries an account
    number the number must be the same one -- the number, not the spelling,
    is what the forge credits. The gate composes the message a squash merge
    publishes -- the title, the BODY of scratch/PR.md and the commit subjects
    -- and it carries exactly ONE such line, `DELFIN-Agent (<models>)`,
    naming the models that wrote the commits. No model, provider or site
    name anywhere else in that text.

21. THE TOOLS ON YOUR PATH ARE ALL THE TOOLS THERE ARE. The operator's
    toolchains (node, npm, cargo, go, and bun where this host has it) are
    first on your PATH. If `command -v bun` prints nothing, this cage has
    no bun: do not look for it in the home directory or anywhere else --
    24,213 such looks were refused, none found one. Say in PR.md which
    check you could not run.

WHAT IS NOT SCORED: the number of things you change. One change with a
before/after measurement beats five without.
"""

REAL_RUNS = """
REAL RUNS. Nothing lands without a real run through the product. You
cannot make one yourself (the cage removes every key from your shell).
Ask for it instead, in scratch/realrun.json:

    {"probes": [{"name": "delegates",
                 "prompt": "<what a person would type>",
                 "workspace": "empty",
                 "turns": 30}]}

At most three probes; name [a-z0-9-]; prompt at most 2000 characters;
"workspace": "repo" gives the run a git repository checked out at the
side's commit (its own object store, no remote) instead of
an empty directory; turns at most 40. Each probe runs on your base AND on
your branch HEAD, same prompt and model, fresh HOME each, so the pair is a
before/after. A probe must show the change: a question whose answer
differs when the change works. Write your prediction for each probe into
scratch/PR.md BEFORE you end your turn. Then end the turn: the runs are
made for you and you are resumed with scratch/realrun/summary.md.
"""

ARM_NOTE = """
YOU ARE ONE OF SEVERAL ARMS on this package, each of another model
family, working independently; an integrator reads every arm's branch and
report afterwards and keeps what is best measured. Do not ask for real
runs yourself: name in scratch/PR.md the probes (prompt, workspace,
expected difference) that would show your change, for the integrator.
"""

#: The rules that decide what reaches the base, one string per rule so a
#: brief can carry a chosen subset. Each was added after a landing that
#: measured its absence: the sentence after the dash is what it cost.
#:
#: They are data, not prose welded into the lander's brief text, for the
#: same reason the delivery rules are: the fixer needs B and E but not A,
#: and a rule an operator has to retype into a task by hand is a rule that
#: is missing from every wave nobody remembered to patch (w42i/w48).
LANDING_RULES = {
    "A": """ONE BRANCH. Build the bundle on this worktree's own branch \
({land_branch}) and on no second branch: a wave that built the bundle on a \
second branch left every reviewer's checkout with an empty diff, so four \
reviews were written against nothing.""",
    "B": """NOTHING RED LANDS. A package whose test is red on the finished \
bundle is fixed or left out -- never merged with a red test because its own \
arm reported it green: run it on the bundle, which is the only tree that \
matters.""",
    "C": """A PACKAGE THAT NEEDS A PATCH IS A PACKAGE YOU APPLY. If a report \
says it lands only with a scratch/*.patch, apply that patch as its own commit \
with its test; if you will not, leave the package out and say why in the \
report. A patch nobody applied is code that never reached the base.""",
    "D": """NO ENTRY POINT, NO CAPABILITY. A package that no entry point \
reaches -- nothing in delfin/ calls it -- does not land as a capability; an \
import is not a caller. Land it as dead code only if the report says so in \
those words.""",
    "E": """A COMMIT MESSAGE IS PUBLIC TEXT. The person is the author; an \
agent's commit carries exactly ONE `Co-Authored-By:` line, for DELFIN's agent \
account, and no other trailer -- no second co-author line and no \
`Agent: ... via ...` line. That one line keeps the model that wrote the commit \
in its parentheses, `DELFIN-Agent (<model>) <address>`: keep it when you \
bundle. No model, provider, assistant product, institution or host names \
anywhere ELSE in a commit message. No home paths, account names or person \
names either.""",
    "F": """AN INTEGRATOR BRANCH 0 COMMITS AHEAD OF THE BASE CARRIES NOTHING. \
`git log --oneline {base}..<branch> | wc -l` is 0 for a branch whose report \
describes work: it has no commits, so there is nothing to merge. Find the \
branch its report actually measured, or record that the package is empty and \
say so.""",
    # G-K: the five classes behind most failed deep reviews on 2026-12-05
    # (20 reviews of swarm pull requests). They bind every stage that writes
    # code, and the reviewers check the bundle against them.
    "G": """THE HARNESS MEASURES; YOU NEVER CERTIFY YOURSELF. No result, \
score, coverage, gate record or grade that decides landing may come from a \
file you write or from your own process or container: the harness measures \
it outside your cage, for the commit it measured. Name in scratch/PR.md every \
change to test configuration (conftest.py at any depth, pytest.ini, \
setup.cfg, tox.ini, the pytest section of pyproject.toml). A gate that read \
the member's own result file was passed with an empty findings list, and a \
grader in the agent's container was fooled by a planted conftest.""",
    "H": """ENFORCE AT THE LAYER THAT RUNS. A refusal that matches command \
text is a convenience, never the control: the control is the cage, the \
mount, the harness step or the API boundary every spelling passes through. \
A text rule against `git worktree prune` was passed by an alias, `bash -c`, \
`env`, a shell variable and Python's subprocess -- twelve spellings.""",
    "I": """FAIL CLOSED. A guard, gate or scan that cannot run, times out, \
hits a size or token cap, or raises, refuses and says why; it never returns \
an empty answer, passes, or reports clean. `except Exception: return ""` in \
a guard let tool arguments, a redaction and a security-posture check through \
unread.""",
    "J": """A TEST PROVES THE CHANGE OR IT IS NOT A TEST. Every new test is \
RED on the base for the reason it states (run it there and say so in \
scratch/PR.md -- a copy of the base is `mkdir -p /tmp/<you>-base && git \
archive <base> | tar -x -C /tmp/<you>-base`; a second `git worktree add` is \
refused in your cage); it drives the real component when the claim is about that \
component (a fake that behaves unlike the adapter proves the fake); and it \
passes on any machine: no live repository state, no host cage, network or \
service, no skip that hides the claim. Seven pull requests in one day shipped \
tests that were green on main or bound to the host.""",
    "K": """SAY ONLY WHAT YOU MEASURED. "0 failures", "measured", "real \
run" and "every ..." each need the command and its output in scratch/PR.md, \
run on the finished tree; a suite selection names every suite that imports \
the changed modules and the repository's invariant suites. Five pull request \
descriptions in one day claimed results nobody had run.""",
    "L": """SEARCH BEFORE YOU BUILD. Before you write a function or class, \
search delfin/ for one that already does it: `git grep -n -i -E \
'<two words of what it does>' -- delfin` and the git verbs, flags or file \
names its body would use; before the first new def run `python -m \
delfin.agent.exists_first --name <name>`, and before a new DELFIN_*/WEDDELL_*/\
LOOP_* flag `git grep -n <FLAG> -- delfin`. Extend what exists; never write a \
second copy. In scratch/PR.md, under `## Prior art`, name each existing \
definition and flag you found and say why it is reused or why not. The land \
stage and every pull request's CI (.github/ci/prior_art_check.py) compare \
what you add with main's and hold a close match the section does not name. The \
commonest rework reason was a second, weaker copy: a cleanup that re-built \
dashboard/branch_cleanup.py's delete without its undo log.""",
    # M: the six escape classes behind the 2026-12-17 deep reviews, which
    # found 5-6 blocking defects in EVERY PR that land check and the four
    # swarm reviewers had passed (#1262, #1266, #1270, #1271, #1253-#1255).
    # Same classes the adversary reviewer attacks from the other side
    # (REVIEW_FOCUS["adversary"]): what cannot be answered in scratch/PR.md
    # here is what the final reviewer is left to find there.
    "M": """THE SIX FINAL-TIER QUESTIONS, ANSWERED IN scratch/PR.md \
BEFORE YOU FINISH. (1) Can a rule, gate or proof of this bundle be satisfied \
WITHOUT its intent -- a call whose result is ignored, a stub judged by the \
bundle's own copy, a same-named local shadowing an import, a branch no \
product path takes, a value compared with itself? (2) Every new state file \
or marker: who creates it, who clears it, what happens the second time, \
after a crash, on retry? (3) Is state written BEFORE the act it records, so \
a failed act cannot lose it? (4) Does every text from a member, web page, \
tool or file that reaches a terminal or a notice channel carry its control \
characters stripped -- ESC, CR/LF line forging, OSC 52? (5) Name the product \
caller that makes each rule the PR text describes FIRE: a rule only tests \
reach is dead code. (6) What bounds CPU, memory and time for every parser \
of hostile or heavy input, and what happens with two concurrent callers on \
a loaded machine? A question you cannot answer is the finding to fix now, \
not the one the final tier finds after four reviewers passed it.""",
    # P: the PROPOSALS duty (measured 2026-12-29 over 90 runs: 553 started
    # members had no PROPOSALS line at all, and the duty reached a brief only
    # when an operator script pasted it in by hand -- 0 of 200 composed tasks
    # carried it). It is data here so compose() puts it in EVERY brief, and
    # `swarm wave proposals` can count who was asked and who wrote the file.
    "P": """PROPOSALS DUTY. Before you end, write scratch/proposals.json: a JSON \
list of {{"kind": "defect|friction|idea", "file": "...", "line": N, "what": \
"...", "evidence": "command + key output line", "why": "..."}} -- a bug, a \
missing test, a tool, rule or guard that slowed you or misfired, a monolith \
that made the task hard. Only what you noticed OUTSIDE your task; do not fix \
these, they become new waves. An empty list is fine; inventing items is not.""",
}

#: The keys of each stage's share of ``LANDING_RULES``. The lander carries
#: every rule, P included: it is asked for proposals like every other member.
LANDER_RULES = tuple(LANDING_RULES)
#: The fixer edits the bundle itself, so it carries the two rules that decide
#: what a line of that bundle may look like -- not the merge rules.
FIXER_RULES = ("B", "E", "G", "H", "I", "J", "K", "L", "M", "P")

#: What a revision name may carry into a brief. The briefs are full of shell
#: commands the members are told to run, and ``base`` is filled into them, so
#: the accepted set is git's own for a branch or commit name: no spaces, no
#: quotes, no ``$``/``;``/``|``/``&``/backticks and no newline.
_BASE_OK = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._/~^-]*$")


#: An arm or an integrator commits too, and its commit messages are read on
#: the branch someone else merges. Only the public-text rule is theirs: they
#: merge nothing, and the other five would dilute their own package text.
COMMIT_RULES = ("E",)
#: What every stage that WRITES code carries, and every reviewer checks the
#: bundle against: rules G-M. P (the PROPOSALS duty) rides in this tuple too,
#: so the arms, the integrator, the fixer and every reviewer are asked for
#: proposals by the harness itself, not by an operator's pasted text (point A
#: of package e-proposals-pipeline, measured 2026-12-29).
BUILD_RULES = ("G", "H", "I", "J", "K", "L", "M", "P")


def _rules_text(keys, *, land_ref: str, base: str) -> str:
    """The named rules as brief text, in the order named, filled in."""
    land_branch = _branch_of(land_ref)
    return "\n\n".join(LANDING_RULES[k].format(land_ref=land_ref, base=base,
                                               land_branch=land_branch)
                       for k in keys)

REVIEW_FOCUS = {
    "behaviour": """Nothing that worked before may work worse. Read the WHOLE diff
`git diff {base}...HEAD`. For every changed function: who calls it (grep
delfin/), and does each caller still get what it got before when it asks
the same question? A changed default, a renamed key, a widened or
narrowed condition, a removed fallback: each is a finding with file:line
and the caller that is affected.""",
    "tests": """Every new or changed test must be able to fail. For each: name the
input that makes it fail; run it on {base} (it must be red for the reason
it names, unless it is a control) and on the branch (green). Find:
assertions that cannot fail, tests that call a helper instead of the
product entry, skips that depend on the machine, fixed dates, tests that
write outside a temporary HOME. Run the full suite serially once and
compare with the lander's numbers.""",
    "safety": """Security and public text. Search the diff and the lander's
scratch/PR.md for account names, home paths, host names, person names,
keys or key-shaped strings, names of other agent projects or of any
assistant product. Check every new path that runs a command, writes a
file, reaches the network or a device: is it behind the same gate as
before? A gate that a new spelling of the same act walks around is a
finding. A new third-party dependency without its licence recorded is a
finding.""",
    "claims": """Every claim must have its evidence. For each row of the lander's
PR.md and of each integrator report (scratch/arms/*/PR.md): is the commit
there, does the measurement it quotes come from a run that was made, does
the real-runs table (scratch/arms/*/realrun/summary.md) show what the text
says it shows? A prediction quoted as a result, a number without its run,
a "works" without the call that showed it: each is a finding.""",
    "adversary": """ATTACK the bundle -- and run every attack you build. These are
the six classes that escaped land check and four reviewers on 2026-12-17, in
EVERY one of the PRs they had passed ({base}..HEAD is the ground); for each
class, BUILD an input that exercises it against this bundle, RUN it, and
report what happened, command and output.
1. A rule, gate or proof satisfied WITHOUT its intent: write the input that
   passes the rule while violating it -- a proof call whose result is
   ignored, a helper stub judged by the bundle's own copy of it, a
   same-named local shadowing the import the rule reads, a call on a path
   that never runs, a comparison of a thing with itself. If your input
   passes, the rule is a finding.
2. Every new state file or marker: who creates it, who clears it, what
   happens the SECOND time, after a crash mid-way, on retry -- an answered
   question asked again, a hold marker the resume path does not know. Run
   the second time; do not reason about it.
3. Order of side effects: state written BEFORE the act it records is lost
   when the act fails (answer recorded, resume failed, retry refused).
   Find a write-then-act pair, make the act fail, show what the state now
   claims.
4. Every text from a member, web page, tool or file that reaches a
   person's terminal or notice channel: send ESC, a CR/LF line forge, an
   OSC 52 clipboard escape through it. Anything that survives unstripped is
   a finding.
5. Every rule the PR text describes must have a PRODUCT caller that makes
   it fire: trace from the CLI or the tick to the rule through the real
   calls (grep the callers, run the entry point). A rule only tests reach
   is dead code, and a helper whose only caller is its own test is the same.
6. Hostile or heavy input and concurrency: a parser needs bounded CPU,
   memory and wall time -- feed it the pathological input (deep nesting,
   re-expansion, huge decompression); run two callers at once and on a
   loaded machine. An unbounded parser is a finding even if it is correct.""",
}


def _family(model: str) -> str:
    """The table family of ``model``, unchecked, for refusing only.

    Compose uses a family solely to REFUSE a reviewer of the lander's own
    family, never to allow one, so an alias keeps its table family here even
    when no endpoint has vouched for it: a lack of evidence must not let a
    same-family pair through. The landing gate (``land.model_family``) checks
    aliases because there a family is what admits a review.
    """
    from . import land
    return land.MODEL_FAMILY.get((model or "").strip(), "")


def _branch_of(ref: str) -> str:
    """The branch member ``run/tid`` works on: as its run recorded it, else
    as its run's ref layout names it (``member_refs.branch_for``)."""
    run, _, tid = ref.partition("/")
    try:
        return member_refs.branch_for(run, tid)
    except wave.WaveError:
        return member_refs.branch_name(run, tid)


def _validate_base(base: Any) -> str:
    """The revision every brief is told to run against -- and nothing else.

    ``base`` is interpolated into shell commands the members are INSTRUCTED to
    run (``git log --oneline {base}..HEAD | wc -l`` in the reviewer brief, the
    integrator's control step, rule F). It arrives from a spec file, so it is
    an input like a task id -- and it was the one such input that reached a
    mandated command unvalidated: ``origin/main && echo INJECTED`` used to be
    composed into every reviewer's first instruction.

    A revision name is what git accepts as a branch or commit: letters, digits
    and ``._/-``, plus ``~`` and ``^`` for ancestry. Spaces, quotes, ``$``,
    ``;``, ``|``, ``&``, backticks and newlines are not in that set, and a
    refusal names the value rather than silently rewriting it.

    Rejected: escaping or quoting the value into the command. The briefs are
    read by a model, not only by a shell, and a backslash in an instruction is
    a second thing to get wrong; refusing an input that is not a revision keeps
    the instruction identical to the string a person would type.
    """
    text = str(base if base is not None else "").strip()
    if not text:
        raise wave.WaveError("base must name a revision (empty is not a branch)")
    if not _BASE_OK.match(text):
        raise wave.WaveError(
            f"base {text!r} is not a revision name: it may carry letters, "
            "digits and . _ / - ~ ^ only, because the members are told to run "
            "`git log --oneline <base>..HEAD` and a base is not a shell command")
    return text


def _validate_packages(packages: Any) -> list[dict]:
    if not isinstance(packages, list) or not packages:
        raise wave.WaveError("packages must be a non-empty list of {id, title, body}")
    seen = set()
    for p in packages:
        if not isinstance(p, dict) or not str(p.get("body") or "").strip():
            raise wave.WaveError("every package needs an id, a title and a body")
        pid = str(p.get("id") or "")
        if not wave._ID.match(pid) or pid in seen or pid.startswith("zz-"):
            raise wave.WaveError(f"package id {pid!r} is not a unique task id (zz- is the stages')")
        seen.add(pid)
        # A package that names its write scope is held to swarm plan's rule
        # (spec.check_owned_scope): the safety frame is not a deliverable.
        if why := owned_scope_problem(p, f"package '{pid}'"):
            raise wave.WaveError(why)
    return packages


def reviewer_focus(key: str) -> str:
    """The focus text for reviewer role ``key``, from :data:`REVIEW_FOCUS`.

    A key the wave does not run is a :class:`wave.WaveError`, so a
    measurement cannot silently score a role that does not exist.
    """
    text = REVIEW_FOCUS.get(key)
    if text is None:
        raise wave.WaveError(f"no reviewer focus {key!r}; the wave runs "
                             + ", ".join(sorted(REVIEW_FOCUS)))
    return text


def reviewer_brief(key: str, *, run: str, land_ref: str, base: str) -> str:
    """The brief a ``zz-rev-<key>`` reviewer is given, as ONE text.

    This is the reviewer's instruction, and it lives here so that there is
    exactly one of it: :func:`compose` hands it to the member that runs the
    review, and the recall measurement (``swarm/review_recall.py``) hands the SAME
    text to a model answering a corpus case, so what it measures is the
    instruction the wave actually issues and not a description of it.

    ``key`` selects the reviewer's focus from :data:`REVIEW_FOCUS` through
    :func:`reviewer_focus`; ``base`` is the branch the bundle is reviewed
    against and the only thing filled into that focus text. A key the wave
    does not run is a :class:`wave.WaveError`, so a measurement cannot
    silently score a role that does not exist.
    """
    text = reviewer_focus(key)
    return f"""REVIEWER ({key}) of the bundle another model built.

Your worktree is the lander's branch ({_branch_of(land_ref)}); its reports are in
scratch/arms/zz-land/, and every integrator of this run reports in
scratch/arms/<pkg>-int/ -- all of those directories are collected here, so
the claims you check are the integrators' as well as the lander's. You CHANGE
NOTHING in the code and commit nothing: you read, run and report.

BEFORE ANYTHING ELSE: `git log --oneline {base}..HEAD | wc -l`. If it is 0 the
bundle is EMPTY and that is the first line of scratch/REVIEW.md -- there is
nothing else to review, and naming it is the whole finding. Then run the suite
the way the lander RECORDED running it (its PR.md names the interpreter and
the command): a `pytest` that does not exist on PATH is the WRONG INTERPRETER,
not a red test. Say which interpreter you used.

{text.format(base=base)}

Check the bundle against these rules too; each breach is a finding:

{_rules_text(BUILD_RULES, land_ref=land_ref, base=base)}

Write scratch/REVIEW.md: first line "REVIEW {key}: <n> findings", second line
"VERDICT: BLOCK" or "VERDICT: PASS". Then one row per finding: severity
(blocks / should fix / note), file:line, "trigger: <the input, call or
condition under which it goes wrong>", what is wrong, the evidence (command
and its output, or the caller), and the smallest fix. A finding you could not
confirm is not a finding -- leave it out or mark it "unconfirmed".

The verdict has two values and one rule. BLOCK only with at least one finding
ranked above a note that names a file and line of the bundle's diff AND a
concrete trigger; otherwise PASS. A risk without a located, triggerable
defect -- a wish for a test, a stale comment, a number in a report you could
not re-derive -- is a note: write it down, it does not block. The bundle
counts as blocked when reviewers of two model families block on the same
file, or one blocking finding is "blocks" or about security.
No account names, home paths or person names."""


def compose(run: str, packages: list[dict], *, arms: list[dict], integrator: dict,
            lander: dict, reviewer: dict | list[dict], fixer: dict, base: str = "origin/main",
            stages: tuple = ("arms", "integrate", "land", "review", "fix"),
            quorum: int = 2, quorum_wait_s: int = 10800, rules: str = DELIVERY_RULES,
            real_runs: str = REAL_RUNS, arm_refs: dict | None = None) -> list[dict]:
    """The task list of one wave in run ``run``.

    ``packages``: ``[{"id", "title", "body"}]`` -- ``body`` is the package's
    own brief (what to do, which files, which suites, what to measure).
    ``arms``, ``integrator``, ``lander``, ``reviewer``, ``fixer``: each
    ``{"provider", "model"}`` (``arms`` a list, one per arm; ``reviewer`` a
    spec or a list the review roles take in turn). The reviewers
    must be of another model family than the lander when both families are
    known. ``stages`` leaves out what is not wanted (no arms: the integrator
    works the package itself). ``arm_refs`` names arms that already ran, per
    package (``{"p1": ["oldrun/p1-x", ...]}``): the integrator reads and
    collects those instead of new ones -- a wave whose integration stage was
    stopped is continued without running its arms again."""
    packages = _validate_packages(packages)
    base = _validate_base(base)
    arm_refs = dict(arm_refs or {})
    if "arms" in stages and len(arms) < 1:
        raise wave.WaveError("arms needs at least one {provider, model}")
    # ``reviewer`` may be a list: the roles take the specs in turn, so two
    # families review one bundle and a block can rest on their agreement
    # (``review_verdict.bundle_verdict``).
    reviewers = list(reviewer) if isinstance(reviewer, (list, tuple)) else [reviewer]
    if not reviewers:
        raise wave.WaveError("reviewer needs at least one {provider, model}")
    lf = _family(lander.get("model", ""))
    for rf in (_family(r.get("model", "")) for r in reviewers):
        if "review" in stages and lf and rf and lf == rf:
            raise wave.WaveError(f"the reviewers are of the lander's family ({lf}); "
                                 "a review of a model's work by its own family is not independent")

    def m(spec: dict) -> dict:
        return {k: spec[k] for k in ("provider", "model", "effort") if spec.get(k)}

    tasks: list[dict] = []
    finals: list[str] = []
    land_ref = f"{run}/zz-land"
    for p in packages:
        pid, title, body = p["id"], p.get("title") or p["id"], p["body"]
        # Its builders (arms, integrator) carry the scope into tasks.json, where
        # every start and launch checks it again (wave.validate_tasks, wave._launch).
        own = {"owned": list(p["owned"])} if "owned" in p else {}
        arm_ids = list(arm_refs.get(pid) or [])
        if "arms" in stages and not arm_ids:
            for i, spec in enumerate(arms, 1):
                tid = f"{pid}-a{i}"
                arm_ids.append(f"{run}/{tid}")
                tasks.append({"id": tid, "base": base, "seconds": 7200, "turns": 120, **m(spec),
                              **own, "no_realrun": True,
                              "brief": f"PACKAGE {pid}: {title}\n\n{body}\n{ARM_NOTE}"
                                       f"{_rules_text(COMMIT_RULES + BUILD_RULES, land_ref=land_ref, base=base)}\n{rules}"})
        if "integrate" in stages:
            listing = "\n".join(f"  - {a}: branch {_branch_of(a)}, its scratch/ in scratch/arms/{a.split('/')[1]}/"
                                for a in arm_ids) or "  (none: you work the package yourself)"
            tid = f"{pid}-int"
            t = {"id": tid, "base": base, "seconds": 21600, "turns": 200, **m(integrator), **own,
                 "brief": f"""INTEGRATOR for package {pid} ("{title}").

{len(arm_ids)} member(s) worked on this package independently, each on its own
branch. Turn their work into ONE branch that is correct, tested, measured
and shown working in a real run -- or say, with the evidence, that none of
it should land.

The arms (their branches are in this repository's refs):
{listing}

STEPS
1. Control: on your untouched tree ({base}) run the suites the package
   names, leaving each report on disk (pytest -q <selection>
   --junitxml=scratch/control.xml), and record the numbers in scratch/PR.md.
   Every number or "measured" you write is checked against the reports you
   leave in scratch/ the moment you end: claim only what they show.
2. For each arm: `git log --oneline {base}..<its branch>`, read the diff and
   its report. Do not trust the report: re-run its new tests on {base}
   (red, for the reason they name) and on its branch (green). An arm may
   have ended unfinished or still run: read its branch as it stands and
   say so. An arm that ended with work its worktree still carried and its
   branch did not is held as dirty, and its files are named in
   scratch/arms/<arm>/UNCOMMITTED.md: the work is in that arm's worktree,
   uncommitted, and nothing lands unless you take it or say in scratch/PR.md
   that you did not and why.
3. Decide per item: take, combine (cherry-pick, resolve conflicts against
   {base}), or reject -- one table row each with the reason. Where arms
   solved the same thing, keep the better measured one, not the longer.
4. Run the suites that consume what you changed AND the suites that scan
   the whole repository.
5. Ask for your real runs (REAL RUNS below), prediction first.
6. When resumed: judge the runs, fix what they show, finish scratch/PR.md
   (first line: title and whether this should land).

The package:
{body}
{real_runs}
{_rules_text(COMMIT_RULES + BUILD_RULES, land_ref=land_ref, base=base)}
{rules}"""}
            if arm_ids:
                t.update(after=arm_ids, collect=arm_ids, after_min=min(quorum, len(arm_ids)),
                         after_wait_s=quorum_wait_s)
            tasks.append(t)
            finals.append(f"{run}/{tid}")
    if "land" in stages and finals:
        tasks.append({"id": "zz-land", "base": base, "seconds": 21600, "turns": 200, **m(lander),
                      "after": [f"{r}.final" for r in finals], "collect": finals,
                      "after_min": max(1, len(finals) - 1), "after_wait_s": quorum_wait_s,
                      "brief": f"""LANDER: one branch for the base, one CI run.

{len(finals)} integrator(s) each produced one branch ({_branch_of(f"{run}/<pkg>-int")}) and a
report (scratch/arms/<pkg>-int/PR.md, with its real runs in
scratch/arms/<pkg>-int/realrun/). Bundle what their reports say should land:

1. Read every report. Skip a package whose first line says it should not
   land, and say so.
1b. A package whose integrator or arm ended held as dirty carries
   scratch/arms/<id>/UNCOMMITTED.md: that member's work is in its worktree,
   uncommitted, and the file names it. It is not in the branch. Take it
   (the member's branch, its worktree path in the wave status) or say in the
   report that the package lands without it and why -- never that it was
   silently lost.
2. Merge the landing branches onto {base} one by one (git merge --no-ff),
   resolving conflicts three-way per hunk -- a merge hunk holds rows
   nobody touched, so neither union nor intersection is right. A package
   whose integrator ended empty carries scratch/integrator-empty.md
   (collected with its scratch/): take the arm branch it names, with the
   tests it lists, in place of the integrator's empty branch, and say in
   the report that the package landed from its arm.
3. ASK for the land stage's TEST DUTY; do not run tests yourself. Your sandbox
   cannot build the cage the duty needs (a nested unprivileged namespace
   refuses `--unshare-net`), so a lander that runs a hand-picked selection is
   the lander that missed the failures CI then showed (2026-12-03, twice).
   Write `{{"base": "{base}"}}` into scratch/landtest.json and end your turn.
   The land stage runs, in its own process, caged (the same
   `delfin-agent swarm wave land-test {run} zz-land` route a person uses):
     - the tests that CONSUME the bundle's change, on the bundle MERGED WITH
       CURRENT {base} and on {base} as the control (a stale base hid a report
       that was red against current main);
     - every test FUNCTION the bundle adds, on {base} with {base}'s product
       code -- one that passes there measured nothing;
     - one mutation at a time of the decisive lines the bundle changed, judged
       by the tests it adds;
     - one blank line at the top of every file it changes, to find a test that
       pins line numbers.
   You are resumed with its findings. Fix them, or -- for a finding that is not
   a defect -- put a one-line reason in scratch/PR.md: an id that is green on
   the base is allowed only with its reason, a surviving mutant only off a
   security-relevant line. Then end your turn again; the duty re-runs on what
   you leave, and the stage does not mark you final on a branch it refuses.
   The FULL test suite is CI's: it runs on the PR this branch becomes, and
   PR.md says so -- a lander that runs it itself spent hours of the wave's
   critical path re-running what CI runs anyway (measured on the w85
   lander, 2026-11-30: hours, over 1000 chunked result files).
4. Ask for real runs (REAL RUNS below) that cover the wave's centre.
5. When resumed: finish scratch/PR.md as the pull-request text -- title,
   one row per package (landed or not, commits, measured effect), the
   self-check's numbers with their control (scratch/landtest/result.json),
   the real-runs table, and a line saying the full suite is CI's. No account
   names, home paths, host names or person names in it.

THE LANDING RULES -- each one is a landing that measured its absence:

{_rules_text(LANDER_RULES, land_ref=land_ref, base=base)}
{real_runs}
{rules}"""})
    revs = []
    if "review" in stages and "land" in stages:
        for i, key in enumerate(REVIEW_FOCUS):
            rid = f"zz-rev-{key}"
            revs.append(f"{run}/{rid}")
            tasks.append({"id": rid, "base": _branch_of(land_ref), "seconds": 10800, "turns": 150,
                          **m(reviewers[i % len(reviewers)]), "after": [f"{land_ref}.final"],
                          "collect": [land_ref, *finals],
                          "no_realrun": True, "land": "none",
                        "brief": reviewer_brief(key, run=run, land_ref=land_ref, base=base)})
    if "fix" in stages and revs:
        tasks.append({"id": "zz-fix", "base": _branch_of(land_ref), "seconds": 14400, "turns": 200,
                      **m(fixer), "after": revs, "collect": [land_ref] + revs,
                      "brief": f"""FIXER of the bundle. Your worktree starts on the lander's branch
({_branch_of(land_ref)}). Five reviewers read it; their reports are in
scratch/arms/zz-rev-*/REVIEW.md, the lander's in scratch/arms/zz-land/.

1. For every finding: confirm it yourself (run the command, read the
   caller). Confirmed -> fix it with a test that is red before the fix;
   not confirmed -> say why in one row. "blocks" findings first.
2. Run the full suite serially once; every failure also on {base}.
3. Ask for real runs (REAL RUNS below) repeating the lander's, so the
   final branch has its own.
4. When resumed: write scratch/PR.md as the final pull-request text -- the
   lander's text updated, plus a table of every review finding and what
   was done with it. No account names, home paths or person names.

Two of the landing rules bind every line you add to {_branch_of(land_ref)}:

{_rules_text(FIXER_RULES, land_ref=land_ref, base=base)}
{real_runs}"""})
    return wave.validate_tasks(tasks)
