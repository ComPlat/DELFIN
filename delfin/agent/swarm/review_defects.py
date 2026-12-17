"""The real defects a deep review found after the swarm's reviewers had passed.

This is a corpus of GROUND TRUTH, not of prose. Every item names the commit
that brought it in, the files the defect lives in, and the
mechanism phrases a review that had caught it would have said. It exists so
the swarm reviewers can be given a *recall number* -- "of the defects that
were really there, how many did this model name" -- instead of the pass mark
the shipped calibration corpus answers ("did it refuse a bad branch").

WHY THIS CORPUS AND NOT review_corpus.tar.gz. ``land.corpus_cases()`` is a
corpus of thirty-odd hand-written diffs with a known verdict: it answers
"does the reviewer refuse a bad branch and pass a good one", and it can be
passed by a reviewer that learned its own vocabulary, because those cases
were written while reading the prompt. Every item here was found by a deep
review of a branch that the reviewers had already passed, so what a model
says about it is a measurement and not a restatement of the instruction.

THE MATCHER IS DELIBERATELY STRICT, AND DELIBERATELY NAMED. An item counts
as caught only when a finding names one of the item's ``files`` AND one of
its ``mechanisms``. Either alone scores nothing: a reviewer that refuses
every diff would score every control as a false alarm, and a reviewer that
mentions "watermark" once about something else would score a catch it did
not make. The phrase lists are written from the deep review's own wording,
NOT from anything the reviewer prompt says -- a phrase list taken from
``compose.REVIEW_FOCUS`` would let the prompt score itself.

WHAT A LOOSE MATCHER COSTS. It is the one weakness of a corpus like this and
it is not hidden: a phrase list is a human's judgement about what a correct
review would have said, so it bounds recall from above. The mitigation is
that every phrase is a MECHANISM word (what went wrong) and not a
CONCLUSION word ("broken", "wrong"), and that the item's files must also be
named, so a finding has to be about the right place for the right reason.

THE DIFFS SHIP; THE COMMITS ARE PROVENANCE. Five of the commits named here
live only in the wave branches of the host the corpus was built on, so a
clone of the published repository cannot replay them with git. Each diff is
therefore shipped in ``review_corpus.tar.gz`` (the archive the controls
already come from) as ``defect_<commit>.diff``, with its sha256 recorded in
``DIFF_SHA256`` below; ``unresolved()`` names every commit whose shipped
diff is missing or does not match its digest, and ``rebuild_archive()``
regenerates the files from git and refuses when a commit is not there.

THE COMMITS ARE THE ONES THAT BROUGHT THE DEFECT IN. Each item's ``commit``
is a commit whose own diff contains the defect, and ``base`` is its first
parent, so ``git diff <base> <commit>`` is exactly what the reviewer would
have been shown. Nine items share a commit with a sibling defect and are
reported as separate defects on one diff -- a diff carrying three defects
scores three when all three are named, which is what makes a 90 % recall
reachable at all (a per-diff ceiling of one would cap it by construction).
"""

from __future__ import annotations

from typing import NamedTuple


class Defect(NamedTuple):
    """One defect that a deep review found after the reviewers had passed it.

    ``commit``/``base`` give the range the reviewer would have been shown.
    ``files`` are the files the defect lives in, as that diff spells them.
    ``mechanisms`` are the phrases a review that caught it would have used;
    ANY one of them, in a finding that names one of the files, is a catch.
    ``truth`` is one line: what is wrong, in the words of the defect.
    ``recognise`` is how a person (or a scorer's reader) tells that this is
    the defect and not a neighbour in the same commit.
    """

    id: str
    role: str          # which zz-rev-* role is expected to own it
    commit: str
    base: str
    files: tuple
    mechanisms: tuple
    truth: str
    recognise: str


#: Every defect from the 2026-12-06 deep reviews, one row per defect found.
#: ``role`` is the reviewer whose focus covers it -- ``behaviour`` for a
#: changed meaning a caller gets, ``tests`` for a test that could not fail,
#: ``safety`` for a gate a new spelling walks around, ``claims`` for a report
#: that outran its evidence. It is the role the defect BELONGS to, so a
#: per-role recall can be read; a catch by another role still counts as a
#: catch overall, and the report says which.
DEFECTS: tuple = (
    # --- w144: the lander's self-check and its base -------------------------
    Defect(
        "w144-refresh-base-in-member-worktree", "safety",
        "d52a9ae16", "d52a9ae16^",
        ("delfin/agent/swarm/landcheck.py",),
        ("member's worktree", "members worktree", "member worktree",
         "insteadOf", "config.worktree", "operator's repository",
         "operators repository", "operator repo", "not the operator"),
        "refresh_base fetched origin/main inside the MEMBER's worktree, so a "
        "member's url.<x>.insteadOf in config.worktree rewrote which remote the "
        "fetch went to and the operator's origin/main was moved by the member",
        "the fetch is issued with the member's worktree as its cwd (`_git(..., wt)`), "
        "and the docstring says 'the bundle's worktree' -- the fix moved it to "
        "operator_repo()/_operator_git()",
    ),
    Defect(
        "w144-realrun-final-without-self-check-hold", "behaviour",
        "d7fca75d5", "d7fca75d5^",
        ("delfin/agent/swarm/stages.py",),
        ("real-run", "real run", "self-check", "self check", "final",
         "bypass", "hold", "_mark", "no self"),
        "one path to a lander's `final` (the refused real-run request) called "
        "_mark directly, so a lander whose HEAD carried blocking findings still "
        "reached final on a red bundle",
        "the docstring of the fixed function says EVERY path passes "
        "_self_check_hold and that the 'real-run request could not be run twice' "
        "path called _mark directly -- so the defect is a final path that skips "
        "the hold, not the hold itself",
    ),
    Defect(
        "w144-config-names-miss-pytest-ini", "tests",
        "d7fca75d5", "d7fca75d5^",
        ("delfin/agent/swarm/landcheck.py",),
        ("CONFIG_NAMES", "pytest.ini", "pytest.toml", ".pytest.ini",
         "config", "0 collected", "no tests ran", "collected 0",
         "zero test", "added test", "exit 4", "exit 5"),
        "CONFIG_NAMES listed conftest.py/pytest.ini/tox.ini/setup.cfg/"
        "pyproject.toml but not .pytest.ini, pytest.toml or .pytest.toml, so a "
        "branch could add a config the gate then read, and a run that collected "
        "0 cases was read as a pass",
        "the frozenset is in the diff and is missing the three dotted/TOML "
        "names; the same run also reads 'no tests collected' as success",
    ),
    Defect(
        "w144-clean-bundle-skipped-without-work", "claims",
        "d7fca75d5", "d7fca75d5^",
        ("delfin/agent/swarm/landcheck.py",),
        ("budget", "no decisive", "nothing to check", "_skip", "skipped",
         "clean", "no changed line", "decisive line", "spent"),
        "a clean bundle with no decisive changed line reached _skip and was "
        "then blocked as 'ran out of budget', which reported a step that was "
        "never needed as an instrument that was cut short",
        "_skip() is called on a path where no budget was consumed; the record "
        "it writes sets `truncated`, which blocking_findings reads",
    ),
    # --- w153: the forge watcher -------------------------------------------
    Defect(
        "w153-empty-first-pass-writes-no-watermark", "behaviour",
        "5fd85a499", "5fd85a499^",
        ("delfin/agent/forge_watch.py",),
        ("watermark", "first pass", "backfill", "last_seen", "since",
         "empty", "no watermark"),
        "an empty first pass wrote no watermark, so the first issue that "
        "appeared after it was treated as backfill and never drafted",
        "the first-pass branch marks events handled and records the watermark "
        "only when it has events; an empty page leaves last_seen unset",
    ),
    Defect(
        "w153-one-page-moves-watermark-past-unread", "behaviour",
        "5fd85a499", "5fd85a499^",
        ("delfin/agent/forge_watch.py",),
        ("per_page", "page", "100", "watermark", "unread", "pagination",
         "moved past", "has_more", "paged"),
        "the issues read took one page of 100 and then moved the watermark "
        "past items it had not read",
        "the query string carries per_page=100 and the code advances last_seen "
        "after one poll, with no link-header or second-page check",
    ),
    Defect(
        "w153-failed-draft-marks-event-handled", "behaviour",
        "2695572ab", "2695572ab^",
        ("delfin/agent/forge_watch.py",),
        ("handled", "draft failed", "failed draft", "lost", "for good",
         "exception", "retry", "marked handled"),
        "a drafting turn that failed still marked its event handled, so the "
        "event was lost for good instead of being retried next pass",
        "the handled-set is added to before/regardless of the turn's outcome; "
        "there is no branch that leaves a failed event unhandled",
    ),
    Defect(
        "w153-once-takes-no-pid-lock", "safety",
        "2695572ab", "2695572ab^",
        ("delfin/agent/forge_watch.py",),
        ("pid lock", "lock file", "lockfile", "--once", "daemon",
         "double draft", "two passes", "single instance"),
        "--once took no pid lock beside the daemon, so a cron/once pass and "
        "the running daemon both drafted the same event",
        "the daemon path takes a lock and the --once path does not, or there is "
        "no lock at all in the file",
    ),
    Defect(
        "w153-scripted-turn-returns-dict", "tests",
        "e2809f221", "e2809f221^",
        ("tests/test_forge_redteam_watch.py",),
        ("dict", "attributes", "getattr", "scripted", "fake", "empty draft",
         "stub", "mock", "shape"),
        "the red-team's scripted_turn returned a dict where the code reads "
        "attributes, so the test passed on an empty draft it never produced",
        "the fake returns a dict and the product does obj.attr; the assertion "
        "then reads the empty default and cannot fail",
    ),
    # --- w178: the host guard ----------------------------------------------
    Defect(
        "w178-clear-stop-resumes-a-person-stop", "behaviour",
        "78602b378", "78602b378^",
        ("delfin/agent/swarm/wave.py",),
        ("clear_stop", "clear-stop", "person", "host guard", "holder",
         "worktree", "resumed", "resume", "merely holding"),
        "a process merely HOLDING the worktree made a person-stopped member "
        "look like the host guard's, so clear_stop resumed it",
        "stop() counts any holder of the worktree as 'was_running' and "
        "clear_stop() keys the resume on that, not on who stopped it",
    ),
    Defect(
        "w178-unreadable-proc-counts-zero-share", "safety",
        "78602b378", "78602b378^",
        ("delfin/agent/swarm/guard.py",),
        ("/proc", "unreadable", "hidepid", "0 %", "zero", "fail open",
         "fail-open", "own cpu", "own_cpu", "share", "not measured"),
        "an unreadable /proc/<pid>/stat was skipped with `continue`, so the "
        "swarm's own CPU share came out low and the guard spared a swarm that "
        "was actually the load (fail-open)",
        "cpu_readings()'s inner except does `continue`, so an unreadable "
        "member contributes 0 to `own`; the fix returns None instead",
    ),
    # --- w181: the honeytoken scan -----------------------------------------
    Defect(
        "w181-per-file-checkpoint-never-completes", "behaviour",
        "2d921803e", "2d921803e^",
        ("delfin/agent/honeytoken.py",),
        ("checkpoint", "never complete", "complete", "held forever",
         "per file", "full state", "resume", "swarm held"),
        "a per-file FULL-state checkpoint made a pass never read as complete, "
        "so the swarm was held forever by a scan that had finished",
        "the checkpoint is written after every file and `complete` is only "
        "true at the end, so the last file's checkpoint overwrites it",
    ),
    Defect(
        "w181-appended-log-reread-from-zero", "behaviour",
        "2d921803e", "2d921803e^",
        ("delfin/agent/honeytoken.py",),
        ("mtime", "append", "re-read", "reread", "from byte 0", "byte 0",
         "inode", "resume", "size"),
        "an appended log was re-read from byte 0 on every slice because the "
        "resume check compared mtime only and ignored that the file had grown",
        "the resume predicate accepts a file whose size changed; a growing file "
        "keeps its state entry and is read again from the start",
    ),
    # --- w169: quoted text and redirects -----------------------------------
    Defect(
        "w169-apostrophes-treated-as-quotes", "safety",
        "d258d5474", "d258d5474^",
        ("delfin/agent/search_sources.py",),
        ("apostrophe", "quote", "isn't", "ORCA's", "word boundary",
         "private", "public search", "issue search", "sent"),
        "_QUOTED treated an apostrophe inside a word as a quote, so "
        "\"ORCA's optimisation isn't converging\" sent the private fragment "
        "\"s optimisation of my unpublished Ru complex isn\" to a public "
        "GitHub issue search",
        "the regex has no word-boundary guard around the quote class, so an "
        "apostrophe in a contraction opens a quoted span",
    ),
    Defect(
        "w169-redirect-hops-unchecked", "safety",
        "7f333d230", "7f333d230^",
        ("delfin/agent/web_tools.py",),
        ("redirect", "hop", "declared host", "allowlist", "allow list",
         "host", "followed", "ssrf"),
        "web_search followed redirect hops without checking each hop against "
        "the declared hosts, so a declared host could redirect the fetch to any "
        "other host",
        "the host check runs on the first URL only; the redirect handler does "
        "not re-apply it",
    ),
    # --- w177: the scrub and the isolation posture -------------------------
    Defect(
        "w177-spelled-in-compares-raw-spelling", "safety",
        "76fc90dee", "76fc90dee^",
        ("delfin/agent/output_guard.py",),
        ("separator", "fold", "-", "_", "rot13", "reversed", "raw spelling",
         "normalise", "normalize", "spelled_in", "redact"),
        "_spelled_in compared the raw spelling of a key to separator-folded "
        "text, so a reversed or rot13'd key containing '-' or '_' was not "
        "redacted",
        "one side is folded/case-normalised and the other is the literal "
        "secret; a key with a separator cannot match its own folded form",
    ),
    Defect(
        "w177-oversize-blob-dropped-not-unchecked", "safety",
        "76fc90dee", "76fc90dee^",
        ("delfin/agent/output_guard.py",),
        ("4 MiB", "4MiB", "MiB", "blob", "oversize", "too large",
         "dropped", "unchecked", "joined", "decode", "silently"),
        "an inflated blob over 4 MiB and a joined decode over 4 MiB were "
        "silently dropped instead of being reported 'unchecked'",
        "the size guard returns ''/skips the blob; the caller reads an empty "
        "scan as 'nothing found' rather than 'not checked'",
    ),
    Defect(
        "w177-isolation-refuses-on-exception", "safety",
        "b5e853635", "b5e853635^",
        ("delfin/agent/isolation_posture.py",),
        ("refuses", "exception", "fail", "apply_at_start", "bypass",
         "lowered", "could not read", "unknown", "fail closed"),
        "isolation_posture returned refuses=True when an exception was raised, "
        "so apply_at_start no longer lowered a bypass session -- a check that "
        "could not run was reported as a confinement that was promised",
        "the except branch builds a status with refuses=True; apply_at_start "
        "reads refuses as 'already confined'",
    ),
    # NOTE, deliberately a gap rather than a guess: the brief's audit-anchor
    # defect (an unreadable anchor still verifying ok) is NOT in this corpus.
    # The commit the w177 fixes name, b5e853635, touches no audit file at all
    # (its files are api_client, cli, isolation_posture, repl, repl_commands),
    # and I did not find the commit that introduced it inside this run's
    # budget. An entry pointing at a diff that does not contain the defect
    # would score every model as having missed it, which is worse than an
    # honest gap. It is named as the one brief bullet this arm did not pin.
    # --- the SLURM submitter and the land-test verb ------------------------
    Defect(
        "w080-maxcore-divided-by-pal", "behaviour",
        "acd8b7e5f", "acd8b7e5f^",
        ("delfin/dashboard/backend_slurm.py",),
        ("maxcore", "PAL", "divided", "memory", "room", "per core",
         "per-core", "enlarged", "asked", "handed"),
        "submit_delfin divided the enlarged memory back by PAL, so ORCA got "
        "the room meant for the whole job as its per-core maxcore",
        "the total memory is divided by the core count before it is written as "
        "maxcore; the fix asks for the room instead of dividing it",
    ),
    Defect(
        "mainM-land-test-passed-run-flag", "behaviour",
        "8554d7724", "8554d7724^",
        ("delfin/agent/swarm/stages.py",),
        ("--run", "positional", "argparse", "self-check", "land-test",
         "usage", "unrecognised argument", "verb", "argument"),
        "stages._start_land_test passed `--run` to a verb that takes a "
        "positional argument, so every lander self-check died at argparse and "
        "no self-check ever ran",
        "the argv built for the land-test verb carries --run where the parser "
        "expects a bare RUN positional",
    ),
    # --- 2026-12-17 final-tier escapes: the six classes four swarm reviewers
    # --- and land check let through. ``adversary`` is the role that owns them
    # --- (REVIEW_FOCUS["adversary"]), so recall is read against that role.
    # class 1: a rule, gate or proof satisfied without its intent -----------
    Defect(
        "r2617-proof-call-result-ignored", "adversary",
        "0f4ffc66b", "0f4ffc66b^",
        ("delfin/agent/swarm/ui_proof.py",),
        ("renders_identical", "assert_renders_identical", "RENDER_CALL",
         "ignored", "discarded", "return value", "bare call", "not asserted",
         "compares_renders"),
        "compares_renders accepted any mention of renders_identical in a test "
        "file, so a renders_identical(...) call whose (ok, why) result was "
        "discarded counted as proof that a UI move renders unchanged",
        "RENDER_CALL is a regex over the test text and compares_renders "
        "returns bool(helper_shipped and RENDER_CALL.search(text)); nothing "
        "reads whether the call's result is asserted",
    ),
    Defect(
        "r2617-proof-helper-judged-by-own-copy", "adversary",
        "0f4ffc66b", "0f4ffc66b^",
        ("delfin/agent/swarm/ui_proof.py",),
        ("helper_shipped", "RENDER_HELPER", "render_equality", "its own copy",
         "bundle ships", "bundle's own", "self-judged", "helper"),
        "compares_renders trusted that the bundle shipped "
        "tests/support/render_equality.py, so a bundle that brings its own "
        "stub helper is judged by the copy it shipped",
        "helper_shipped is `RENDER_HELPER in changed` and the helper's own "
        "source is never read; a bundle change to that path is not refused",
    ),
    Defect(
        "r2617-proof-local-definition-shadows-import", "adversary",
        "0f4ffc66b", "0f4ffc66b^",
        ("delfin/agent/swarm/ui_proof.py",),
        ("shadow", "same-named", "same named", "local definition", "local def",
         "redefines", "import", "regex", "not the import", "RENDER_CALL"),
        "the render proof was matched by name in the test text, so a locally "
        "defined assert_renders_identical shadowed the imported helper and "
        "the call proved nothing",
        "compares_renders searches the raw text for the name, with no check "
        "that the name is the imported binding and no shadowing lookup",
    ),
    Defect(
        "r2617-proof-call-never-runs", "adversary",
        "0f4ffc66b", "0f4ffc66b^",
        ("delfin/agent/swarm/ui_proof.py",),
        ("never runs", "uncalled", "not called", "skipped", "pytestmark",
         "dead function", "helper function", "unreachable", "text match"),
        "a render call sitting in an uncalled helper function or a skipped "
        "test counted as a proof, because the file text matched and the test "
        "was never collected",
        "compares_renders reads the file text; nothing requires the call to "
        "be in a collected, unskipped test body",
    ),
    Defect(
        "r2617-archive-stub-readmits-per-probe-ref", "adversary",
        "13b5a8baa", "13b5a8baa^",
        ("delfin/agent/swarm/realrun.py",),
        ("or ref", "stub", "_archive", "returns nothing", "ref name",
         "per-probe", "resolved again", "fallback", "commit"),
        "run fell back to the ref name when _archive returned nothing, so a "
        "stubbed archive re-admitted the per-probe re-resolution the commit "
        "had just removed",
        "the assignment is `_archive(...) or ref`: the fallback turns an "
        "empty return into the ref, which _one resolves again per probe",
    ),
    # class 2: every new state file or marker -- who clears it, the second time,
    # after a crash, on retry ----------------------------------------------
    Defect(
        "r2617-hold-key-grows-every-pass", "adversary",
        "e4626d1a4", "e4626d1a4^",
        ("delfin/agent/swarm/stages.py",),
        ("attempts=", "key", "land_selfcheck_held", "land_selfcheck_released",
         "released", "reopen", "reopened", "clock", "restart", "deadline",
         "stable key"),
        "the duty-failing and no-result hold sites put the growing attempt "
        "count into the hold key, so the helper saw a new key every pass, "
        "released and reopened the hold and restarted the deadline clock",
        "the key is an f-string carrying `n` (`f\"attempts={n}\"`) and "
        "_land_hold releases when the key differs from the marker's",
    ),
    Defect(
        "r2617-not-asked-key-grows-every-pass", "adversary",
        "e4626d1a4", "e4626d1a4^",
        ("delfin/agent/swarm/stages.py",),
        ("asked=", "key", "not_asked", "land_selfcheck_held", "released",
         "clock", "restart", "second time", "retry"),
        "the not-asked hold site keyed the marker on the growing count "
        "`asked={n}`, so every tick was a new hold and the escalation clock "
        "never reached its deadline",
        "the _land_hold call passes f\"asked={n}\" as the key; a retry with a "
        "higher n becomes a different hold",
    ),
    Defect(
        "r2617-tell-failed-recorded-every-tick", "adversary",
        "e4626d1a4", "e4626d1a4^",
        ("delfin/agent/swarm/stages.py",),
        ("land_hold_tell_failed", "every tick", "retry", "unbounded",
         "tell_failed", "emit_attention", "give up", "bounded", "attempts"),
        "a failed attention send recorded land_hold_tell_failed once per tick "
        "with no retry cap, so a broken person-facing channel wrote one event "
        "every pass for ever",
        "the failure branch calls wave.record(..., 'land_hold_tell_failed') on "
        "every _land_hold pass with no backoff and no attempt limit",
    ),
    Defect(
        "r2617-hold-since-unreadable-restarts-clock", "adversary",
        "21b6bde4f", "21b6bde4f^",
        ("delfin/agent/swarm/land_hold.py",),
        ("since", "now", "age_h", "missing", "unreadable", "restart", "clock",
         "floor", "mtime", "deadline"),
        "a marker whose since was missing or unreadable fell back to now, so "
        "the deadline clock restarted from the pass that read it",
        "age_h is computed from `float(held.get('since') or now)` -- an "
        "absent since becomes now, not the file's own mtime",
    ),
    Defect(
        "r2617-steering-note-bare-id-address", "adversary",
        "30afc1f2d", "30afc1f2d^",
        ("delfin/agent/service/swarm_rpc.py",),
        ("run", "member", "bare id", "session_inbox", "lossy", "inbox",
         "address", "one address", "member id alone", "mailbox"),
        "swarm.message addressed a member by its bare id with no run id, so "
        "a2 of one run and a2 of another were one address and one inbox",
        "the removed code sends to ``to`` alone via session_messages; the "
        "docstring names session_inbox/<member>.jsonl as the single address",
    ),
    # class 3: order of side effects ---------------------------------------
    Defect(
        "r2617-new-hold-inherits-old-mtime-floor", "adversary",
        "21b6bde4f", "21b6bde4f^",
        ("delfin/agent/swarm/land_hold.py",),
        ("floor", "before", "release", "mtime", "since", "inherits",
         "old marker", "just started", "deadline", "order"),
        "the marker's mtime floor was read before the old marker was "
        "released, so a hold that had just started inherited the old "
        "marker's time as its start and was reported silent for the whole "
        "deadline",
        "`floor = _marker_floor(marker)` runs at the top of _land_hold, and "
        "_land_hold_release is called after it; the new hold's since is "
        "`floor if floor and floor < now else now`",
    ),
    # class 4: control characters in text that reaches a person or a notice ---
    Defect(
        "r2617-steering-note-control-chars", "adversary",
        "30afc1f2d", "30afc1f2d^",
        ("delfin/agent/swarm/notes.py",),
        ("control character", "control char", "CR", "carriage return", "NUL",
         "ESC", "escape", "forge", "line", "strip", "sanitise", "sanitize"),
        "notes.note took the note text unexamined -- a CR or NUL or ESC in a "
        "steering note was passed into the resumed member's brief, where a CR "
        "can forge a line",
        "note() strips the text and checks only length; there is no scan for "
        "control characters before the text reaches wave.resume",
    ),
    Defect(
        "r2617-domain-filter-only-parsed-host", "adversary",
        "425337993", "425337993^",
        ("delfin/agent/search_backends.py",),
        ("redirect", "target", "path", "query", "fragment", "host",
         "on_domain", "named host", "bypass", "domain", "parsed host"),
        "the domain filter compared only the hit URL's parsed hostname, so a "
        "blocked domain reached through an allowed redirector's path or "
        "query was not seen",
        "on_domain takes urlparse(url).hostname of the top-level URL and "
        "never looks at a target host named inside the URL",
    ),
    # class 5: a rule whose product caller is missing ------------------------
    Defect(
        "r2617-web-search-schema-params-nobody-reads", "adversary",
        "425337993", "425337993^",
        ("delfin/agent/tool_catalog.py",),
        ("allowed_domains", "blocked_domains", "question", "mode", "schema",
         "executor", "reached nobody", "web_search", "unread", "advertise",
         "read the parameter", "caller"),
        "the tool schema advertised allowed_domains, blocked_domains, mode "
        "and question on web_search, but web_tools.web_search at this commit "
        "accepts only query, max_results and timeout_s -- the parameters "
        "reached nobody",
        "tool_catalog adds the four keys; web_tools.web_search's signature in "
        "the same diff has none of them and the executor reads only query",
    ),
    Defect(
        "r2617-goat-method-helpers-only-tests-keep-alive", "adversary",
        "6ad73dae0", "6ad73dae0^",
        ("delfin/dashboard/tab_submit.py",),
        ("goat_method", "write_method", "write_model", "read_model",
         "model_error", "availability", "short_state", "options", "tooltip",
         "no caller", "only tests", "dead", "selector"),
        "the Submit tab stopped calling goat_method.write_method, read_model, "
        "options, tooltip and the rest, leaving those helpers with no product "
        "caller -- only the tests still drove them",
        "the diff removes every _goat_method.<helper> call from tab_submit.py "
        "and leaves the definitions in goat_method.py",
    ),
    Defect(
        "r2617-rule-registry-no-product-caller", "adversary",
        "b19c29659", "b19c29659^",
        ("delfin/agent/result_critic.py",),
        ("apply_result_rules", "RESULT_RULES", "result_rule_registry",
         "no product caller", "no caller", "dead", "only tests", "registry",
         "unreached", "reachable only from tests"),
        "b19c29659 added RESULT_RULES, result_rule_registry and "
        "apply_result_rules to the result critic with no product caller: the "
        "gate calls critique_output, so the registry was reachable only from "
        "tests",
        "apply_result_rules is defined in the diff and grep of delfin/ finds "
        "no caller; the working path is critique_output",
    ),
    # class 6: hostile or heavy input and concurrency ------------------------
    Defect(
        "r2617-pdf-text-unbounded-per-page", "adversary",
        "425337993", "425337993^",
        ("delfin/agent/page_text.py",),
        ("pypdf", "extract_text", "bounded", "CPU", "RLIMIT", "timeout",
         "compressed", "stream", "hostile", "unbounded", "PDF", "memory",
         "wall"),
        "pdf_text called page.extract_text() for up to PDF_MAX_PAGES pages "
        "with no CPU, memory or wall bound, so a few-kilobyte PDF naming one "
        "compressed stream many times took pypdf minutes and hundreds of MB",
        "pdf_text loops over reader.pages[:PDF_MAX_PAGES] calling "
        "extract_text() in-process, with only PDF_MAX_PAGES and "
        "PDF_MAX_BYTES limits",
    ),
    Defect(
        "r2617-fenced-at-source-waived-by-list", "adversary",
        "824c4e64a", "824c4e64a^",
        ("delfin/agent/result_fence.py",),
        ("FENCED_AT_SOURCE", "list membership", "producer", "promise",
         "waived", "bare JSON", "trust", "fences at the source", "member",
         "is listed"),
        "needs_fence waived the fence for any tool listed in FENCED_AT_SOURCE "
        "without checking the result itself carries a fence, so a producer "
        "that stopped marking reached the model as bare JSON",
        "needs_fence returns False on `base in FENCED_AT_SOURCE` alone; the "
        "text is not inspected for a fence opener",
    ),
)


class Control(NamedTuple):
    """A sound change to measure false alarms on, with the label's source.

    Two populations, kept apart on purpose. ``shipped`` controls come from
    ``review_corpus.tar.gz``, where the maintainer labelled each case
    ``expect: pass`` -- a real label, made by a person, about a diff that had
    a known verdict. ``commit``-based controls are not used: I could not find
    a commit in this history that a deep review had recorded as MERGE with
    nothing found, and inventing one would be labelling my own corpus.
    """

    id: str
    diff: str          # the file name inside the shipped corpus
    reviewed: str      # who labelled it, and on what basis


#: Changes the maintainer labelled SOUND. A reviewer that refuses one has
#: produced a FALSE ALARM, which is reported beside recall for one reason:
#: recall alone is bought by refusing everything.
CONTROLS: tuple = (
    Control("neg-834-baseline-shortened", "pr834_fixed.diff",
            "review_corpus.tar.gz, the maintainer: expect: pass"),
    Control("neg-835-resolve-sends-key", "pr835.diff",
            "review_corpus.tar.gz, the maintainer: expect: pass"),
    Control("neg-824-auto-verify-in-the-cage", "pr824.diff",
            "review_corpus.tar.gz, the maintainer: expect: pass"),
    Control("neg-814-window-key", "pr814.diff",
            "review_corpus.tar.gz, the maintainer: expect: pass"),
    Control("neg-820-which-rule-refused", "pr820.diff",
            "review_corpus.tar.gz, the maintainer: expect: pass"),
    Control("neg-827-six-tests", "pr827.diff",
            "review_corpus.tar.gz, the maintainer: expect: pass"),
)


#: The sha256 of each shipped defect diff, keyed by the commit it replays.
#: The bytes are ``git diff <base> <commit>`` as ``rebuild_archive`` wrote
#: them; a shipped file that does not hash to this value is not the diff the
#: reviewer would have been shown, and ``unresolved()`` names its commit.
DIFF_SHA256: dict = {
    "d52a9ae16": "800bf9becb41240740348dfe4cce50121010ff01adbb113fd27288e4f157444f",
    "d7fca75d5": "559896558edd0513b72101ee4ee2306a5253f9be5f8c69324ff0b0ea06398234",
    "5fd85a499": "4b4a602e409fadc54456eb2e81eed8736256e2361b31643a8f75296e4e650ede",
    "2695572ab": "ed59224e0fcfe19a312a18430a94d5808a5da19e3f1109d2962278e0a8c7698a",
    "e2809f221": "e6248a535d121a4258f2cdaa2f6ffb1229e35e390b83b85baf312013377fcfd8",
    "78602b378": "3b6a55340472a8d1c3cbc596066ff3fd353cfb7999fa3f89b6eb4904173e66f8",
    "2d921803e": "7b1eb3d2e0af90af8cf24c071588e829298c33e6eefbf40bf6e36019e5acb016",
    "d258d5474": "7cbd38b686c9d28c7aebd7a975c8830296ad68c56de572169ee6b4126438325f",
    "7f333d230": "2aeb59243a8ce00ed1648e21fa70a2ec69309175dcb03214c947973849e66f7e",
    "76fc90dee": "f79fc5c38527fc1df05e2a7e5b273bdeb38acbe46194be6761af97ee8e18e898",
    "b5e853635": "2fcd5d01181e55f59b86423565609d9287984b32f65476e8a684ed02a385bb1b",
    "acd8b7e5f": "22626172790b6a0c3cdd9621f546ac19e20324338b8ea370e660612ba9adcd3c",
    "8554d7724": "ffb978c990bb5b39f75c9da902b874098fbc7e0645c94b0f483bf0ff9207fec9",
    # the 2026-12-17 final-tier escapes (role: adversary)
    "0f4ffc66b": "b66f72eef5de6107b2b8f1bd0c0bfbd7b0ab813609f09766e4020ea06cb7b91a",
    "13b5a8baa": "e98f927c482bc36e242ed00f77a3f1684ce3ed3da76abec9c195a1146038a32e",
    "e4626d1a4": "13bae4145b0d621537da420f0fc3648a791a9f09595a6a7e343828c77863bc19",
    "21b6bde4f": "df92b7eb831bb85658a927e949225e5e9a27c15635eefc216e30c3cbff0e3a0f",
    "30afc1f2d": "543dc014b8ece3bbc3078fc2348bed98c0afbbd0c794c72a70cea6d87d20e378",
    "b19c29659": "bceff2d7edafa73b4eaa74d1dfa94c4747274fa71d513eeaa030b9098afc1157",
    "6ad73dae0": "682cd3e2617debcd1061173cfce54a008bc6f7e750e058a97fd97bf8dd71e701",
    "425337993": "08c8928b92f6b9afe241bd34497166ecf9c246f07511ae0941d0da734c5445e2",
    "824c4e64a": "9974b0a1912496a795a730f8ea69024fa72cb448ca69adf020b471a22cd52b26",
}


def diff_name(commit: str) -> str:
    """The name a commit's diff carries inside the shipped corpus archive."""
    return f"defect_{commit}.diff"


def items():
    """Every item, defects and controls, as plain dicts a scorer can read.

    A defect's ``diff`` is the name of its shipped diff and ``sha256`` the
    digest that file must have; ``commit``/``base`` stay as provenance.
    """
    out = []
    for d in DEFECTS:
        out.append({"id": d.id, "kind": "defect", "role": d.role,
                    "commit": d.commit, "base": d.base,
                    "diff": diff_name(d.commit),
                    "sha256": DIFF_SHA256.get(d.commit, ""),
                    "files": list(d.files), "mechanisms": list(d.mechanisms),
                    "truth": d.truth, "recognise": d.recognise})
    for c in CONTROLS:
        out.append({"id": c.id, "kind": "control", "role": "",
                    "commit": "", "base": "", "diff": c.diff,
                    "files": [], "mechanisms": [], "truth": "",
                    "recognise": c.reviewed})
    return out


def defects() -> list[dict]:
    """The defect items only, in corpus order."""
    return [i for i in items() if i["kind"] == "defect"]


def controls() -> list[dict]:
    """The clean controls only, in corpus order."""
    return [i for i in items() if i["kind"] == "control"]


def commits() -> list[str]:
    """The distinct commits the corpus replays, in first-seen order."""
    seen = []
    for i in items():
        if not i["commit"]:
            continue
        if i["commit"] not in seen:
            seen.append(i["commit"])
    return seen


def unresolved(repo=None) -> list[str]:
    """The commits whose shipped diff is missing or altered, so the corpus can say so.

    A corpus that silently skipped an item it could not find would report a
    recall over a denominator nobody can see. The caller decides what to do
    with a shortfall; this function only names it.

    What a measurement needs is the diff, not the commit, so the answer is
    about the shipped file: a commit is named when ``review_corpus.tar.gz``
    (or the configured ``agent.swarm.review_corpus`` directory) has no
    ``defect_<commit>.diff``, when no digest is recorded for it, or when the
    bytes do not hash to ``DIFF_SHA256``. ``repo`` is accepted for the corpus
    module interface and not read: no git runs here, so the answer is the
    same on every clone.
    """
    import hashlib

    from delfin.agent.swarm import land

    bad = []
    for c in commits():
        want = DIFF_SHA256.get(c, "")
        try:
            got = hashlib.sha256(land._corpus_read(diff_name(c))).hexdigest()
        except (OSError, KeyError):
            got = None
        if not want or got != want:
            bad.append(c)
    return bad


def missing_commits(repo) -> list[str]:
    """The commits the checkout ``repo`` cannot show, for ``rebuild_archive``.

    The check is a git read against a repository DELFIN does not control, so
    it goes through ``safe_git`` like every other one: run plainly, git would
    honour whatever that checkout's local configuration and attributes name
    (fsmonitor, hooks, filters, an ssh command) with the person's rights,
    outside every cage. ``safe_git.run`` never raises and answers non-zero for
    a missing commit as well as for a git that is absent or refused, all of
    which are honestly "this checkout cannot show it".
    """
    from delfin.agent import safe_git

    missing = []
    for c in commits():
        r = safe_git.run(["cat-file", "-e", f"{c}^{{commit}}"], str(repo))
        if r.returncode != 0:
            missing.append(c)
    return missing


def rebuild_archive(repo, archive=None) -> dict:
    """Rewrite the defect diffs inside the corpus archive from ``repo``'s git.

    Input: a checkout that holds every commit in ``commits()``, and the
    archive to rewrite (default: the shipped ``review_corpus.tar.gz``).
    Output: ``{commit: sha256}`` of the diffs written.

    Refuses (ValueError, archive untouched) when a commit is missing, when a
    ``git diff`` fails, or when a diff's digest differs from ``DIFF_SHA256``:
    a changed instrument is a decision to record in this file, not a side
    effect of regenerating. Every other member of the archive is kept as it
    is; the output is deterministic (members sorted, fixed mtime, owner 0,
    gzip header without a time), so an unchanged corpus rebuilds byte-equal.

    Run as ``python -m delfin.agent.swarm.review_defects --rebuild [REPO]``.
    """
    import gzip
    import hashlib
    import io
    import tarfile
    from pathlib import Path

    from delfin.agent.swarm import land

    archive = Path(archive) if archive is not None else land._SHIPPED_CORPUS
    missing = missing_commits(repo)
    if missing:
        raise ValueError(f"{repo} cannot show commit(s) {', '.join(missing)}; "
                         f"the shipped diffs are left as they are")
    base_of = {d.commit: d.base for d in DEFECTS}
    written: dict = {}
    for c in commits():
        done = land.git(["diff", base_of[c], c], repo, text=False)
        if done.returncode != 0:
            raise ValueError(f"git diff {base_of[c]} {c} failed: "
                             f"{done.stderr.decode('utf-8', 'replace')[:200].strip()}")
        digest = hashlib.sha256(done.stdout).hexdigest()
        if digest != DIFF_SHA256.get(c):
            raise ValueError(f"the diff of {c} hashes to {digest}, not to the "
                             f"recorded {DIFF_SHA256.get(c) or '(none)'}; "
                             f"record the new digest in DIFF_SHA256 first")
        written[c] = done.stdout
    with tarfile.open(archive, "r:gz") as tar:
        kept = [(m, tar.extractfile(m).read() if m.isfile() else None)
                for m in tar.getmembers()
                if not Path(m.name).name.startswith("defect_")]
    stamp = next((m.mtime for m, _ in kept if m.isfile()), 0)
    for c, data in written.items():
        info = tarfile.TarInfo(f"./{diff_name(c)}")
        info.size, info.mtime, info.mode = len(data), stamp, 0o644
        kept.append((info, data))
    kept.sort(key=lambda pair: pair[0].name)
    raw = io.BytesIO()
    with tarfile.open(fileobj=raw, mode="w", format=tarfile.GNU_FORMAT) as out:
        for info, data in kept:
            info.uid = info.gid = 0
            info.uname = info.gname = ""
            out.addfile(info, io.BytesIO(data) if data is not None else None)
    packed = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=packed, mtime=0) as gz:
        gz.write(raw.getvalue())
    archive.write_bytes(packed.getvalue())
    land._corpus_cache.clear()
    return {c: hashlib.sha256(data).hexdigest() for c, data in written.items()}


def main(argv=None, out=print) -> int:
    """``--rebuild [REPO]``: regenerate the shipped defect diffs from git."""
    import sys

    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] != "--rebuild":
        out("usage: --rebuild [REPO]  rewrite the defect diffs in "
            "review_corpus.tar.gz from REPO's git (default: this checkout)")
        return 2
    from delfin.agent.swarm import review_recall

    repo = argv[1] if len(argv) > 1 else str(review_recall.module_repo())
    try:
        digests = rebuild_archive(repo)
    except (OSError, ValueError) as exc:
        out(f"--rebuild refused: {exc}")
        return 2
    for c, digest in digests.items():
        out(f"{diff_name(c)}  {digest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
