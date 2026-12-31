"""Every pull request is checked for prior art and twin flags, on real revisions.

The check (``delfin.agent.ci_prior_art``) answers two questions of a range of
commits, the way the swarm land stage answers them of a bundle:

* does a PUBLIC definition the range add resemble one main already has?
  (``prior_art.candidates``, the same inverted-index search);
* does the range add a read of a ``DELFIN_*``/``WEDDELL_*``/``LOOP_*`` flag
  that is a twin of an existing one? (``env_flags.twin_of``).

These tests drive the real component against FIXTURE repositories with real
git revisions -- base commit, head commit, the range between -- because the
check's whole input is "what changed between two revisions" and a fake that
answers with a canned list proves the fake. Every case is red on the base for
the reason it names: on ``origin/main`` neither ``delfin.agent.ci_prior_art``
nor ``delfin.agent.env_flags`` exists, so every test here fails at the import
of the missing module; the CONTROL test (a range that adds nothing resembling)
passes on both once the module exists, because it asserts the clean answer,
not the presence of the module.

The five required cases, each with its failing input named in its docstring:

1. a public twin FAILS (no explanation);
2. an underscore homonym only INFORMS;
3. an explained twin PASSES (named under ``## Prior art``);
4. a new twin flag FAILS;
5. a second reader of an existing flag INFORMS.

Plus the allowlist's two rules and the fail-closed rule.
"""
from __future__ import annotations

import subprocess
import textwrap
from pathlib import Path

import pytest

#: The module under test is imported INSIDE the claim tests, never at module
#: level: on ``origin/main`` it does not exist, and a module-level import
#: would make every test -- including the control, whose job is to PASS on the
#: base -- fail at collection. The control below uses only code that exists on
#: the base (git itself), so it is green on both sides; the claims import here
#: and are red on the base for the reason their docstrings name.
CI = None


def _ci():
    global CI
    if CI is None:
        import delfin.agent.ci_prior_art as module
        CI = module
    return CI


def _check_error():
    return _ci().CheckError

#: Two functions of one mechanism, different names and literals: exactly the
#: copy the check exists to catch. Over ``prior_art._MIN_BODY_LINES`` so the
#: seed is a real candidate and not a stub the floor would swallow.
_TWIN_B = '''\
def collect_report_rows(entries, limit):
    """Walk the entries and keep the ones the limit allows."""
    kept = []
    total = 0
    for entry in entries:
        if entry is None:
            continue
        size = len(entry)
        if size > limit:
            continue
        total += size
        if total > 1000:
            break
        kept.append(entry)
    labels = [str(item) for item in kept]
    return kept, total, ",".join(labels)
'''

#: The same mechanism, the same body literals, a different public name: the
#: name-similarity signal alone does not fire, the body does.
_TWIN_C = '''\
def gather_report_rows(records, limit):
    """Walk the records and keep the ones the limit allows."""
    kept = []
    total = 0
    for record in records:
        if record is None:
            continue
        size = len(record)
        if size > limit:
            continue
        total += size
        if total > 1000:
            break
        kept.append(record)
    labels = [str(item) for item in kept]
    return kept, total, ",".join(labels)
'''

#: An underscore helper that shares its body with a private helper main has:
#: the homonym case, which must only inform.
_PRIVATE_HELPER = '''\
def _normalise_entry_path(raw):
    """Normalise one entry path the way the report walker does."""
    cleaned = raw.strip().replace("\\\\ ", " ")
    if not cleaned:
        return "."
    return cleaned.lower()
'''

_PRIVATE_MAIN = '''\
def _normalise_entry_path(raw):
    """Normalise one entry path the way the report walker does."""
    cleaned = raw.strip().replace("\\\\ ", " ")
    if not cleaned:
        return "."
    return cleaned.lower()
'''


def _git(root: Path, *args: str) -> str:
    r = subprocess.run(["git", "-C", str(root), *args],
                       capture_output=True, text=True, check=True)
    return r.stdout.strip()


def _repo(tmp_path: Path, files: dict[str, str], message: str) -> Path:
    """A git repository with *files* committed once; returns its root."""
    root = tmp_path / "repo"
    root.mkdir()
    _git(root, "init", "-q")
    _git(root, "config", "user.email", "test@example.invalid")
    _git(root, "config", "user.name", "Test")
    for rel, text in files.items():
        target = root / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(textwrap.dedent(text), encoding="utf-8")
    _git(root, "add", "-A")
    _git(root, "commit", "-q", "-m", message)
    return root


def _commit(root: Path, files: dict[str, str], message: str) -> str:
    """Commit *files* on top of whatever the repository holds; the new head."""
    for rel, text in files.items():
        target = root / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(textwrap.dedent(text), encoding="utf-8")
    _git(root, "add", "-A")
    _git(root, "commit", "-q", "-m", message)
    return _git(root, "rev-parse", "HEAD")


def _allow(root: Path, rows: dict[str, str] | None = None) -> None:
    """Write the fixture's allowlist at the path the check reads."""
    path = root / _ci().ALLOWLIST_RELPATH
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["# fixture allowlist"]
    for key, reason in (rows or {}).items():
        lines.append(f"{key}\t{reason}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _check(root: Path, base: str, head: str, body: str = ""):
    return _ci().check(root, f"{base}..{head}", body)


# ---------------------------------------------------------------------------
# The fixture repositories
# ---------------------------------------------------------------------------

@pytest.fixture()
def twin_repo(tmp_path: Path):
    """Base has the mechanism in one module; head adds a public twin."""
    root = _repo(tmp_path, {
        "delfin/alpha.py": _TWIN_B,
        "delfin/quiet.py": '"""A module with no definitions of its own."""\n',
    }, "base")
    base = _git(root, "rev-parse", "HEAD")
    head = _commit(root, {"delfin/beta.py": _TWIN_C}, "add a twin")
    return root, base, head


@pytest.fixture()
def homonym_repo(tmp_path: Path):
    """Base has a private helper; head adds an underscore homonym elsewhere."""
    root = _repo(tmp_path, {
        "delfin/walker.py": _PRIVATE_MAIN,
        "delfin/quiet.py": '"""A module with no definitions of its own."""\n',
    }, "base")
    base = _git(root, "rev-parse", "HEAD")
    head = _commit(root, {"delfin/other.py": _PRIVATE_HELPER}, "add a homonym")
    return root, base, head


@pytest.fixture()
def flag_repo(tmp_path: Path):
    """Base reads DELFIN_CACHE_TTL_SECONDS; head reads a twin and a new one.

    The twin shares TWO rare parts with the existing flag (``cache``, ``ttl``)
    -- ``DELFIN_CACHE_TTL_SECONDS`` and ``DELFIN_CACHE_TTL_MILLIS`` split to
    ``{cache, ttl, seconds}`` and ``{cache, ttl, millis}``. A plural suffix
    alone would share only one part and is NOT a twin (the module documents a
    plural as a different word), so the fixture uses a two-part overlap. The
    unrelated brand-new flag shares no part and must not fail.
    """
    root = _repo(tmp_path, {
        "delfin/settings.py": textwrap.dedent('''\
            import os

            def cache_ttl_seconds():
                return int(os.environ.get("DELFIN_CACHE_TTL_SECONDS", "10"))
            '''),
        "delfin/quiet.py": '"""A module with no definitions of its own."""\n',
    }, "base")
    base = _git(root, "rev-parse", "HEAD")
    head = _commit(root, {"delfin/more.py": textwrap.dedent('''\
        import os

        def cache_ttl_millis():
            return int(os.environ.get("DELFIN_CACHE_TTL_MILLIS", "10"))

        def unrelated_setting():
            return os.getenv("DELFIN totally-new-unique-name", "x")
        ''')}, "add flags")
    return root, base, head


# ---------------------------------------------------------------------------
# The five required cases
# ---------------------------------------------------------------------------

def test_a_public_twin_fails(twin_repo):
    """Case 1. Failing input: base holds ``collect_report_rows``; head adds
    ``gather_report_rows`` with the same body literals. The range adds a
    PUBLIC definition that resembles one main has, with no explanation: the
    check must exit 1 and name both sides. On the base the module does not
    exist, so this test is red there for that reason."""
    root, base, head = twin_repo
    code, lines = _check(root, base, head)
    assert code == 1, f"a public twin passed the check: {lines}"
    joined = "\n".join(lines)
    assert "delfin/beta.py::gather_report_rows" in joined
    assert "collect_report_rows" in joined


def test_an_underscore_homonym_only_informs(homonym_repo):
    """Case 2. Failing input: base holds ``_normalise_entry_path``; head adds
    the same-named private helper in another module. A private homonym is a
    note, never a failure: exit 0, and the note names both sides. Measured
    2026-12-27/28, 4 of 4 such blocks in a local edit hook were false alarms."""
    root, base, head = homonym_repo
    code, lines = _check(root, base, head)
    assert code == 0, f"an underscore homonym failed the check: {lines}"
    joined = "\n".join(lines)
    assert "private homonym" in joined
    assert "_normalise_entry_path" in joined


def test_an_explained_twin_passes(twin_repo):
    """Case 3. Failing input: the same public twin as case 1, but the pull
    request body names the existing definition under ``## Prior art``. The
    same rule ``prior_art.unexplained`` applies to a bundle must let it
    through: exit 0, with the match printed as explained."""
    root, base, head = twin_repo
    body = textwrap.dedent("""\
        # A pull request

        ## Prior art

        ``collect_report_rows`` in delfin/alpha.py is the one this builds on;
        the new name differs on purpose because the call site reads better.

        ## Tests

        see tests/test_x.py
        """)
    code, lines = _check(root, base, head, body)
    assert code == 0, f"an explained twin still failed: {lines}"
    assert any("explained" in line for line in lines), lines


def test_a_new_twin_flag_fails(flag_repo):
    """Case 4. Failing input: base reads ``DELFIN_CACHE_TTL_SECONDS``; head
    reads ``DELFIN_CACHE_TTL_MILLIS`` -- two rare parts shared (cache, ttl).
    A new flag no file read before that is a twin of an existing one must
    fail: exit 1, naming both. The unrelated brand-new flag in the same
    commit must NOT fail (it shares no rare parts)."""
    root, base, head = flag_repo
    code, lines = _check(root, base, head)
    assert code == 1, f"a twin flag passed the check: {lines}"
    joined = "\n".join(lines)
    assert "DELFIN_CACHE_TTL_MILLIS" in joined
    assert "DELFIN_CACHE_TTL_SECONDS" in joined
    assert "totally-new-unique-name" not in joined


def test_a_second_reader_of_an_existing_flag_informs(tmp_path: Path):
    """Case 5. Failing input: base reads ``DELFIN_SHARED_SETTING`` in one
    module; head adds a read of the SAME flag in another module. A second
    reader of one setting is legal and must only inform: exit 0, with the
    note naming the new module."""
    root = _repo(tmp_path, {
        "delfin/one.py": textwrap.dedent('''\
            import os

            def shared_value():
                return os.environ.get("DELFIN_SHARED_SETTING", "a")
            '''),
        "delfin/quiet.py": '"""A module with no definitions of its own."""\n',
    }, "base")
    base = _git(root, "rev-parse", "HEAD")
    head = _commit(root, {"delfin/two.py": textwrap.dedent('''\
        import os

        def shared_value_elsewhere():
            return os.environ.get("DELFIN_SHARED_SETTING", "a")
        ''')}, "read the same flag again")
    code, lines = _check(root, base, head)
    assert code == 0, f"a second reader failed the check: {lines}"
    joined = "\n".join(lines)
    assert "second reader" in joined
    assert "delfin/two.py" in joined


# ---------------------------------------------------------------------------
# The control and the fail-closed rules
# ---------------------------------------------------------------------------

def test_a_range_that_adds_nothing_resembling_is_clean(tmp_path):
    """Control: a range whose only change is a docstring edit adds no
    definition and reads no flag; the check answers clean (exit 0). Passes on
    both sides of the change once the module exists -- it asserts the clean
    answer, not the module's presence.

    The range carries ONLY the comment edit: the base holds no other commit.
    (Before the qualified-vs-bare fix this test used a fixture whose range
    also added a twin in ``delfin/beta.py``; the defect marked the base
    definition moved and the twin escaped, so exit 0 was the bug's answer,
    not the check's. Measuring the stated intent needs a range that truly
    adds nothing.)
    """
    root = _repo(tmp_path, {
        "delfin/alpha.py": _TWIN_B,
        "delfin/quiet.py": '"""A module with no definitions of its own."""\n',
    }, "base")
    base = _git(root, "rev-parse", "HEAD")
    head = _commit(root, {"delfin/alpha.py": _TWIN_B + "\n# a comment\n"},
                   "touch a comment")
    code, lines = _check(root, base, head)
    assert code == 0, lines
    assert any("no unexplained" in line for line in lines)


def test_an_unparsable_file_refuses_instead_of_reporting_clean(tmp_path: Path):
    """Fail closed: a head file that does not parse makes the check exit 2
    and say why. A file the census cannot see would report its reads as new;
    the honest answer is "could not run"."""
    root = _repo(tmp_path, {
        "delfin/alpha.py": "def alpha_one(x):\n    return x + 1\n",
    }, "base")
    base = _git(root, "rev-parse", "HEAD")
    head = _commit(root, {"delfin/broken.py": "def broken(:\n    pass\n"},
                   "add a file that does not parse")
    code, lines = _check(root, base, head)
    assert code == 2, f"an unparsable file did not refuse: {lines}"
    assert any("could not run" in line or "does not parse" in line
               for line in lines)


def test_a_bad_range_is_refused(tmp_path: Path):
    """Fail closed: ``--range`` that is not A..B raises CheckError; the CLI
    turns it into exit 2. Failing input: a range with no ``..``."""
    root = _repo(tmp_path, {"delfin/alpha.py": "def alpha_one(x):\n    return x\n"},
                 "base")
    with pytest.raises(_check_error()):
        _ci().check(root, "not-a-range", "")


def test_a_git_refused_diff_refuses_instead_of_reporting_clean(tmp_path: Path):
    """Fail closed at the git layer: a range whose head is a revision git
    cannot read makes ``changed_product_files`` raise, and ``check()`` turns
    that into exit 2 -- the check never reports "the range changes nothing"
    when the diff it needs was refused. Failing input: a valid range whose
    head names a revision that does not exist. Mutant-killing: dropping the
    raise would let the refusal read as an empty diff
    and the check would exit 0 (clean) on a range it never examined."""
    root = _repo(tmp_path, {"delfin/alpha.py": "def alpha_one(x):\n    return x\n"},
                 "base")
    base = _git(root, "rev-parse", "HEAD")
    code, lines = _check(root, base, "no-such-revision-xyz")
    assert code == 2, f"a git-refused diff did not refuse: {lines}"
    assert any("could not run" in line or "failed" in line for line in lines), lines


def test_an_explained_flag_passes(flag_repo):
    """The flag path of the explanation rule, in both directions. A twin
    flag NAMED under ``## Prior art`` in the pull request body is explained:
    exit 0, with the match printed as explained. The SAME range with the
    explanation REMOVED must fail: exit 1. Mutant-killing: negating the
    ``flag not in explained`` gate would pass the
    unexplained twin and fail the explained one -- the inverse of this rule."""
    root, base, head = flag_repo
    body = textwrap.dedent("""\
        # A pull request

        ## Prior art

        ``DELFIN_CACHE_TTL_MILLIS`` is a deliberate twin of the existing
        ``DELFIN_CACHE_TTL_SECONDS`` in delfin/settings.py; the new name
        differs on purpose because it reads better.

        ## Tests

        see tests/test_x.py
        """)
    code, lines = _check(root, base, head, body)
    assert code == 0, f"an explained flag still failed: {lines}"
    # The explained line must NAME THE NEW flag and its twin: a report that
    # only says "explained" without naming what was explained cannot be
    # reviewed. Mutant-killing: negating the explained branch
    # drops this line entirely -- the twin stays unexplained in the report.
    explained = [line for line in lines
                 if line.startswith("explained") and "new flag" in line]
    assert len(explained) == 1, f"expected exactly one explained line: {lines}"
    assert "DELFIN_CACHE_TTL_MILLIS" in explained[0], lines
    assert "DELFIN_CACHE_TTL_SECONDS" in explained[0], lines
    code, lines = _check(root, base, head, "")
    assert code == 1, f"an unexplained flag passed the check: {lines}"


def test_the_module_publishes_its_whole_surface():
    """``__all__`` is the module's published surface. Dropping an element
    would make the name unavailable to ``from delfin.agent.ci_prior_art
    import *`` while the module still defined it -- a silent gap between
    what the module offers and what a star-import delivers. Failing input:
    a name the module defines but no longer lists. Mutant-killing: removing
    any element of ``__all__`` fails this."""
    module = _ci()
    for name in ("check", "run", "load_allowlist", "CheckError",
                 "changed_product_files", "env_flag_findings",
                 "prior_art_findings", "ALLOWLIST_RELPATH"):
        assert name in module.__all__, f"{name} missing from __all__"
        assert hasattr(module, name), f"{name} in __all__ but not defined"


# ---------------------------------------------------------------------------
# The allowlist's two rules
# ---------------------------------------------------------------------------

def test_an_allowed_twin_is_reported_not_failed(twin_repo):
    """The allowlist door: a reviewed row naming the existing definition turns
    the case-1 failure into a printed ALLOWED line and exit 0."""
    root, base, head = twin_repo
    _allow(root, {"collect_report_rows": "the second reader is the call site "
                                         "the operator reviewed"})
    code, lines = _check(root, base, head)
    assert code == 0, f"an allowed twin still failed: {lines}"
    assert any("ALLOWED" in line for line in lines), lines


def test_an_allowlist_row_without_a_reason_is_a_failure(tmp_path: Path):
    """A row with a name but no reason is itself a failure: an exemption with
    no stated reason is not a review. Exit 1, naming the row."""
    root = _repo(tmp_path, {"delfin/alpha.py": "def alpha_one(x):\n    return x\n"},
                 "base")
    base = _git(root, "rev-parse", "HEAD")
    head = _commit(root, {"delfin/beta.py": "def beta_two(x):\n    return x\n"},
                   "add")
    path = root / _ci().ALLOWLIST_RELPATH
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("some_name\n", encoding="utf-8")   # no TAB, no reason
    code, lines = _check(root, base, head)
    assert code == 1, f"a reason-less allowlist row did not fail: {lines}"
    assert any("allowlist" in line for line in lines), lines


def test_a_stale_allowlist_row_is_reported(twin_repo):
    """A row whose name is not in the head tree is reported as stale, so the
    exemption cannot silently cover a future finding; a row whose name the
    range ADDS is in the head tree and is not stale. Exit stays 0 (the row is
    a note), but the line says delete it."""
    root, base, head = twin_repo
    _allow(root, {"never_produced_name": "a row that matches nothing here",
                  "gather_report_rows": "the name the range adds"})
    code, lines = _check(root, base, head)
    joined = "\n".join(lines)
    assert "stale" in joined and "never_produced_name" in joined
    stale_lines = [line for line in lines if "stale" in line]
    assert all("gather_report_rows" not in line for line in stale_lines), \
        f"a row the range produces was reported stale: {lines}"


def test_flag_reads_counts_all_three_read_spellings():
    """The census counts every environment read spelling: ``os.environ.get``,
    ``os.getenv`` and ``os.environ["KEY"]`` (the subscript). A census that
    misses the subscript would report a flag read that way as NEW, and the
    twin check would fail a change that only read an existing setting the
    way ``delfin/agent/api_client.py`` reads it. Mutant-killing: dropping the
    subscript branch of ``flag_reads_tree`` fails this test."""
    from delfin.agent.env_flags import flag_reads

    source = textwrap.dedent("""\
        import os

        def alpha():
            return os.environ.get("DELFIN_ALPHA_MODE", "a")

        def beta():
            return os.getenv("DELFIN_ALPHA_FALLBACK", "b")

        def gamma():
            return os.environ["DELFIN_ALPHA_SUBSCRIPT"]
        """)
    found = flag_reads("delfin/agent/alpha.py", source)
    flags = {name for name, _ in found}
    assert "DELFIN_ALPHA_MODE" in flags, "os.environ.get read missed"
    assert "DELFIN_ALPHA_FALLBACK" in flags, "os.getenv read missed"
    assert "DELFIN_ALPHA_SUBSCRIPT" in flags, (
        "os.environ[...] subscript read missed — the census reports a read "
        "of an existing flag as new when the file reads it by subscript")
    assert len(flags) == 3, flags


def test_multi_module_excludes_single_reader_flags():
    """``env_flags.multi_module`` answers "which flags does MORE THAN ONE
    module read" -- the frozen census's question. A census that returned
    every flag (the exclusion dropped, ``> 1`` -> ``>= 1``) would fail the
    ratchet for every new single-module flag and freeze a meaningless
    number. Mutant-killing: the mutant returns single-reader flags too."""
    from delfin.agent.env_flags import multi_module

    census = {
        "DELFIN_SHARED_SETTING": [("delfin/a.py", 10), ("delfin/b.py", 20)],
        "DELFIN_ONE_MODULE_ONLY": [("delfin/a.py", 30)],
    }
    result = multi_module(census)
    assert "DELFIN_SHARED_SETTING" in result, (
        "a genuinely two-module flag must be in the census")
    assert "DELFIN_ONE_MODULE_ONLY" not in result, (
        "a flag one module reads must NOT be in the census -- the mutant "
        "counted it, which would freeze every flag as multi-module")


def test_flag_reads_ignores_non_flag_names():
    """``flag_reads_tree`` counts only reads whose key matches ``FLAG_NAME``
    (``DELFIN_*``, ``WEDDELL_``, ``LOOP_``). A census without that gate
    counts ``PATH``, ``HOME`` and every other environment variable as a
    flag, and the twin check would then compare a PR's ``PATH`` read with
    an existing DELFIN_ flag and freeze a census of settings DELFIN does
    not own. Mutant-killing: dropping the ``FLAG_NAME`` gate fails this
    test."""
    from delfin.agent.env_flags import flag_reads

    source = textwrap.dedent("""\
        import os

        def paths_and_settings():
            return (
                os.environ.get("PATH", "/usr/bin"),
                os.environ["HOME"],
                os.getenv("DELFIN_ALPHA_OWN", "x"),
            )
        """)
    found = flag_reads("delfin/agent/alpha.py", source)
    flags = {name for name, _ in found}
    assert "DELFIN_ALPHA_OWN" in flags, "the DELFIN_ flag itself must be counted"
    assert "PATH" not in flags, (
        "PATH is not a DELFIN/WEDDELL/LOOP flag: without the FLAG_NAME gate "
        "the census counts every environment variable as a flag")
    assert "HOME" not in flags, (
        "HOME is not a DELFIN/WEDDELL/LOOP flag: the subscript read must be "
        "excluded by the same gate")


# ---------------------------------------------------------------------------
# Pinning: the added/produced comparison compares like keys
# ---------------------------------------------------------------------------

#: A range that CHANGES a file without adding its definition. ``now``'s keys
#: are qualified (``path::qualname``) while ``pa.definitions`` returns bare
#: qualnames; pinning that both sides compare BARE, so a comment-only edit
#: produces nothing and fails nothing.
def _comment_only_repo(tmp_path: Path):
    """Base has a public definition; head changes only a comment in that file."""
    root = _repo(tmp_path, {
        "delfin/alpha.py": _TWIN_B,
        "delfin/gamma.py": _TWIN_B,
    }, "base")
    base = _git(root, "rev-parse", "HEAD")
    head = _commit(root, {"delfin/alpha.py": _TWIN_B + "\n# touched\n"},
                   "comment only")
    return root, base, head


def test_a_comment_only_edit_produces_nothing(tmp_path):
    """A range that edits only a comment adds no definition, so it reports
    nothing at all -- not even a note.

    Red for the stated reason before the key fix: ``now``'s qualified keys
    never matched ``was``'s bare names, so the unchanged definition was
    counted as added and compared with its own copy in gamma.py -- a FAIL
    for code the range did not touch.
    """
    root, base, head = _comment_only_repo(tmp_path)
    failures, info = _ci().prior_art_findings(root, base, head, "", {})
    assert failures == [] and info == [], (failures, info)


# ---------------------------------------------------------------------------
# The rework round: stale semantics, exact flag match, rarity twin
# ---------------------------------------------------------------------------

def test_an_untouched_allowlist_row_is_not_stale(tmp_path):
    """Spec E: a row is stale when its key is ABSENT FROM THE HEAD TREE, not
    when "nothing in this range matches it". A PR that does not touch an
    accepted row must not report that row as stale -- under the old rule every
    PR that does not touch a row reported EVERY row as stale, so the note
    cried wolf on every pull request.

    Red before the fix: the old rule reported ``collect_report_rows`` stale
    here because the comment-only range produced nothing, even though the
    definition sits in the head tree untouched.
    """
    root, base, head = _comment_only_repo(tmp_path)
    _allow(root, {"collect_report_rows": "the fixture's accepted mechanism"})
    code, lines = _check(root, base, head)
    assert code == 0, lines
    joined = "\n".join(lines)
    assert "stale" not in joined, (
        "an untouched allowlist row must not be reported stale: "
        f"{lines}")


def test_a_row_whose_definition_left_the_tree_is_stale(tmp_path):
    """The other direction of spec E: a row whose key the head tree no longer
    holds IS stale, and the note must name it. Failing input: base defines
    ``obsolete_helper``; head deletes the file that holds it. The row names
    the deleted definition, so it is reported stale."""
    root = _repo(tmp_path, {
        "delfin/gone.py": "def obsolete_helper(x):\n    return x\n",
        "delfin/quiet.py": '"""A module with no definitions of its own."""\n',
    }, "base")
    base = _git(root, "rev-parse", "HEAD")
    head = _commit(root, {"delfin/quiet.py": '"""still here."""\n'},
                   "delete the file")
    # the delete: git rm the file in the head commit
    _git(root, "rm", "-q", "delfin/gone.py")
    _git(root, "commit", "-q", "-m", "remove obsolete_helper")
    head = _git(root, "rev-parse", "HEAD")
    _allow(root, {"obsolete_helper": "it was accepted once"})
    code, lines = _check(root, base, head)
    stale = [line for line in lines if "stale" in line]
    assert stale, f"the deleted definition's row was not reported stale: {lines}"
    assert any("obsolete_helper" in line for line in stale), lines


def test_a_flag_mention_of_a_longer_name_does_not_explain_it(tmp_path):
    """The explained-flag gate matches the NEW flag's name as a whole word,
    not as a substring: a section that mentions ``DELFIN_CACHE_TTL_MILLIS``
    must NOT "explain" an unrelated new ``DELFIN_CACHE_TTL`` twin, or the
    explanation rule is satisfied by a mention of a different setting.

    Red before the fix: ``flag not in explained`` was a substring test on the
    section text, so the longer name's mention explained the shorter one and
    the twin passed.
    """
    root = _repo(tmp_path, {
        "delfin/settings.py": textwrap.dedent('''\
            import os

            def cache_ttl_seconds():
                return int(os.environ.get("DELFIN_CACHE_TTL_SECONDS", "10"))
            '''),
        "delfin/quiet.py": '"""A module with no definitions of its own."""\n',
    }, "base")
    base = _git(root, "rev-parse", "HEAD")
    head = _commit(root, {"delfin/more.py": textwrap.dedent('''\
        import os

        def cache_ttl():
            return int(os.environ.get("DELFIN_CACHE_TTL", "10"))
        ''')}, "add the twin")
    # The section names the LONGER flag only -- a substring test would call
    # DELFIN_CACHE_TTL explained by this mention; a whole-word match must not.
    body = textwrap.dedent("""\
        # A pull request

        ## Prior art

        ``DELFIN_CACHE_TTL_MILLIS`` is a deliberate twin of the existing
        ``DELFIN_CACHE_TTL_SECONDS``; mentioned here so the substring trap
        has its mention.

        ## Tests

        see tests/test_x.py
        """)
    code, lines = _check(root, base, head, body)
    assert code == 1, (
        "a longer name's mention must not explain the shorter twin: "
        f"{lines}")
    joined = "\n".join(lines)
    assert "DELFIN_CACHE_TTL" in joined and "FAIL" in joined, lines


# ---------------------------------------------------------------------------
# The rest of the selection rules, each pinned by the input that breaks it
# ---------------------------------------------------------------------------

def test_a_twin_under_a_test_directory_is_not_checked(tmp_path: Path):
    """Test code is not product code: a twin the range adds under a ``tests``
    directory inside ``delfin/`` is not a finding. Failing input: dropping
    the test-directory exclusion of ``changed_product_files``."""
    root = _repo(tmp_path, {"delfin/alpha.py": _TWIN_B}, "base")
    base = _git(root, "rev-parse", "HEAD")
    head = _commit(root, {"delfin/tests/helpers.py": _TWIN_C}, "test helper")
    assert _ci().changed_product_files(root, base, head) == []
    code, lines = _check(root, base, head)
    assert code == 0, lines


def test_a_moved_definition_is_not_prior_art(tmp_path: Path):
    """A definition the range moves (deleted at its old place, added at the
    new one) is not a second copy. Failing input: not passing the removed
    definitions to ``prior_art.candidates`` as ``moved``."""
    root = _repo(tmp_path, {"delfin/alpha.py": _TWIN_B,
                            "delfin/quiet.py": '"""q."""\n'}, "base")
    base = _git(root, "rev-parse", "HEAD")
    (root / "delfin" / "alpha.py").unlink()
    head = _commit(root, {"delfin/beta.py": _TWIN_C}, "move it")
    code, lines = _check(root, base, head)
    assert code == 0, lines
    assert not any("resembles" in line for line in lines), lines


def _flag_base(tmp_path: Path, flags: list[str]) -> Path:
    body = "import os\n\n" + "".join(
        f"V{i} = os.environ.get({f!r})\n" for i, f in enumerate(flags))
    return _repo(tmp_path, {"delfin/settings.py": body}, "base")


def _add_flag(root: Path, flag: str) -> str:
    return _commit(root, {"delfin/more.py":
                          f"import os\n\nX = os.environ.get({flag!r})\n"},
                   "add a flag")


def test_one_shared_rare_part_is_not_a_twin(tmp_path: Path):
    """``DELFIN_CACHE_LIMIT`` shares only ``cache`` with
    ``DELFIN_CACHE_TTL_SECONDS``: one part is not a second name for one
    setting. Failing input: the twin threshold lowered from two parts to one."""
    root = _flag_base(tmp_path, ["DELFIN_CACHE_TTL_SECONDS"])
    base = _git(root, "rev-parse", "HEAD")
    head = _add_flag(root, "DELFIN_CACHE_LIMIT")
    code, lines = _check(root, base, head)
    assert code == 0, lines


def test_common_name_parts_do_not_make_a_twin(tmp_path: Path):
    """``dir`` and ``root`` sit in many flags that do different jobs; a new
    flag sharing only such common parts is not a twin. Failing input: every
    shared part counted, rare or not."""
    common = [f"DELFIN_{w}_DIR_ROOT" for w in ("ALPHA", "BETA", "GAMMA", "DELTA")]
    root = _flag_base(tmp_path, common)
    base = _git(root, "rev-parse", "HEAD")
    head = _add_flag(root, "DELFIN_OMEGA_DIR_ROOT")
    code, lines = _check(root, base, head)
    assert code == 0, lines
    from delfin.agent import env_flags
    assert env_flags.twin_of("DELFIN_OMEGA_DIR_ROOT",
                             {f: [] for f in common}) == ""
    # CONTROL: the same overlap on RARE parts is a twin.
    assert env_flags.twin_of("DELFIN_OMEGA_DIR_ROOT",
                             {"DELFIN_ALPHA_DIR_ROOT": []}).startswith(
        "DELFIN_ALPHA_DIR_ROOT")


def test_an_allowed_twin_flag_is_reported_not_failed(flag_repo):
    """The allowlist door for a flag: a reviewed row naming the new flag
    turns its failure into an ALLOWED line. Failing input: the flag side
    ignoring the allowlist."""
    root, base, head = flag_repo
    _allow(root, {"DELFIN_CACHE_TTL_MILLIS": "a different unit, reviewed"})
    code, lines = _check(root, base, head)
    assert code == 0, lines
    assert any(line.startswith("ALLOWED new flag DELFIN_CACHE_TTL_MILLIS")
               for line in lines), lines


def test_the_repository_allowlist_reads_clean():
    """The reviewed list the CI step reads parses: every row has a reason."""
    root = Path(__file__).resolve().parents[1]
    assert (root / _ci().ALLOWLIST_RELPATH).is_file()
    assert isinstance(_ci().load_allowlist(root), dict)


def _script(root: Path, rev_range: str, body: str):
    import os
    import sys
    script = Path(__file__).resolve().parents[1] / ".github" / "ci" / "prior_art_check.py"
    env = {**os.environ, "PR_BODY": body}
    return subprocess.run([sys.executable, str(script), "--range", rev_range,
                           "--root", str(root)], capture_output=True,
                          text=True, env=env, timeout=120)


def test_the_ci_script_fails_a_twin_and_passes_it_explained(twin_repo):
    """The CI step's own command line: the twin fails with its FAIL line, the
    same range passes once the description names the existing definition,
    and the description is read from ``PR_BODY`` (never the command line)."""
    root, base, head = twin_repo
    _allow(root)
    bad = _script(root, f"{base}..{head}", "")
    assert bad.returncode == 1, bad.stdout + bad.stderr
    assert "FAIL: " in bad.stdout and "collect_report_rows" in bad.stdout
    ok = _script(root, f"{base}..{head}",
                 "## Prior art\n- collect_report_rows: deliberate copy.\n")
    assert ok.returncode == 0, ok.stdout + ok.stderr
    assert "prior-art check:" in ok.stdout and " s" in ok.stdout.splitlines()[-1]


def test_the_ci_script_refuses_a_bad_range(twin_repo):
    root, _, _ = twin_repo
    r = _script(root, "not-a-range", "")
    assert r.returncode == 2, r.stdout + r.stderr


def test_the_ci_step_runs_the_script_on_every_pull_request():
    """The step is wired into the lint job with the description in the
    environment and the merge ref's first parent as the base."""
    root = Path(__file__).resolve().parents[1]
    ci = (root / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
    lint = ci[ci.index("\n  lint:"):]
    lint = lint[:lint.index("\n  coverage-shard:")]
    assert 'python .github/ci/prior_art_check.py --range "HEAD^1..HEAD"' in lint
    assert "PR_BODY: ${{ github.event.pull_request.body }}" in lint
    assert "fetch-depth: 2" in lint



#: Import name -> the package the CI step installs for it.
_PIP_NAME = {"yaml": "pyyaml"}


def test_the_ci_step_installs_what_the_script_imports(tmp_path):
    """The lint job runs the step right after ``setup-python``: an interpreter
    with the standard library and nothing else. The script imports
    ``delfin.agent.ci_prior_art`` and with it the ``delfin.agent.swarm``
    package, whose ``__init__`` imports ``yaml``. Failing input: a step that
    installs nothing (ModuleNotFoundError, exit 1, on every pull request).

    Measured with ``python -S`` (no site-packages: the runner's shape), each
    missing module stubbed in turn so every one is named, not only the first.
    """
    import re
    import sys
    root = Path(__file__).resolve().parents[1]
    ci = (root / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
    lint = ci[ci.index("\n  lint:"):]
    lint = lint[:lint.index("\n  coverage-shard:")]
    step = lint[lint.index("- name: Prior art and twin flags"):]
    step = step[:step.index("\n      - name:")]
    run = step[:step.index("prior_art_check.py")]
    installed = set()
    for line in re.findall(r"pip install ([^\n]+)", run):
        installed |= {w.lower() for w in line.split() if not w.startswith("-")
                      and not w.endswith(".txt")}
    stubs = tmp_path / "stubs"
    stubs.mkdir()
    missing = []
    from conftest import child_env      # the child imports delfin: no real home
    env = {k: v for k, v in child_env(tmp_path).items() if not k.startswith("PYTHON")}
    env["PYTHONPATH"] = str(stubs)
    for _ in range(20):
        r = subprocess.run([sys.executable, "-S", "-c",
                            "import sys; sys.path.insert(1, sys.argv[1]); "
                            "import delfin.agent.ci_prior_art", str(root)],
                           capture_output=True, text=True, env=env, timeout=120)
        m = re.search(r"No module named '([^'.]+)", r.stderr)
        if r.returncode == 0 or not m:
            assert r.returncode == 0, r.stderr[-800:]
            break
        missing.append(m.group(1))
        (stubs / f"{m.group(1)}.py").write_text("")
    need = {_PIP_NAME.get(m, m) for m in missing}
    assert need <= installed, (
        f"the prior-art step imports {sorted(need)} but installs "
        f"{sorted(installed)} before it runs")

def test_the_build_rules_name_the_look_first_step():
    """Builders see the same question before they write: the swarm build
    rules (``compose`` rule L, the prior-art rule every builder brief carries)
    name the exists-first command, the flag grep and the CI check."""
    from delfin.agent.swarm import compose
    text = compose._rules_text(compose.BUILD_RULES, land_ref="r/zz-land",
                               base="origin/main")
    assert "python -m delfin.agent.exists_first --name <name>" in text
    assert "git grep -n <FLAG> -- delfin" in text
    assert ".github/ci/prior_art_check.py" in text


def test_exists_first_names_a_near_identical_definition(tmp_path, capsys):
    """The builder's command reports an existing definition whose name is the
    same words in another order, and stays quiet for an unrelated name.
    Failing input: the command printing nothing (it compared a body that
    does not exist yet)."""
    from delfin.agent import exists_first
    root = _repo(tmp_path, {"delfin/store.py":
                            "def write_text_atomic(path, text):\n"
                            "    return path, text\n"}, "base")
    assert exists_first.main(["--name", "atomic_write_text",
                              "--workspace", str(root)]) == 0
    out = capsys.readouterr().out
    assert "write_text_atomic exists at delfin/store.py:1" in out, out
    assert exists_first.main(["--name", "render_summary_table",
                              "--workspace", str(root)]) == 0
    assert "nothing in the workspace resembles" in capsys.readouterr().out


def test_the_envflags_verb_reports_the_census(tmp_path, capsys):
    """``delfin-dev envflags`` reaches ``env_flags.main``: the summary names
    the multi-module flag of the tree it is pointed at."""
    from delfin import dev_cli
    root = _repo(tmp_path, {
        "delfin/__init__.py": "",
        "delfin/a.py": 'import os\nX = os.environ.get("DELFIN_SHARED_KNOB")\n',
        "delfin/b.py": 'import os\nY = os.getenv("DELFIN_SHARED_KNOB")\n',
    }, "base")
    assert dev_cli.main(["envflags", "--root", str(root)]) == 0
    out = capsys.readouterr().out
    assert "multi    1 flags read in more than one module" in out, out
    assert "DELFIN_SHARED_KNOB: delfin/a.py:2, delfin/b.py:2" in out, out


def test_the_parallel_parse_gives_the_serial_answer(twin_repo, monkeypatch):
    """A whole tree is parsed by a bounded pool; its report is the serial
    one, and a file that does not parse in a worker still refuses (exit 2)."""
    root, base, head = twin_repo
    serial = _check(root, base, head)
    monkeypatch.setattr(_ci(), "PARALLEL_FROM", 1)
    monkeypatch.setattr(_ci(), "PARSE_WORKERS", 2)
    monkeypatch.setattr(_ci().os, "cpu_count", lambda: 2)
    assert _check(root, base, head) == serial
    broken = _commit(root, {"delfin/broken.py": "def oops(:\n"}, "broken")
    code, lines = _check(root, base, broken)
    assert code == 2 and "does not parse" in "\n".join(lines), lines


def test_a_sibling_in_the_same_module_only_informs(tmp_path: Path):
    """The question is whether ANOTHER module already has the mechanism: a
    twin the range adds next to its sibling in the same file is a note.
    Failing input: same-module matches treated like cross-module ones."""
    root = _repo(tmp_path, {"delfin/alpha.py": _TWIN_B}, "base")
    base = _git(root, "rev-parse", "HEAD")
    head = _commit(root, {"delfin/alpha.py": _TWIN_B + "\n\n" + _TWIN_C},
                   "a sibling")
    code, lines = _check(root, base, head)
    assert code == 0, lines
    assert any("in the same module" in line for line in lines), lines


def test_a_public_twin_renamed_private_only_informs_in_ci(tmp_path: Path):
    """In CI a person reviews the pull request: a public mechanism copied as
    an underscore helper into another module is a note there. The land gate,
    where nobody reads the bundle's names, holds the same pair
    (``prior_art.verdicts``' default)."""
    root = _repo(tmp_path, {"delfin/alpha.py": _TWIN_B}, "base")
    base = _git(root, "rev-parse", "HEAD")
    head = _commit(root, {"delfin/beta.py": _TWIN_C.replace(
        "def gather_report_rows", "def _gather_report_rows")}, "a private copy")
    code, lines = _check(root, base, head)
    assert code == 0, lines
    assert any("_gather_report_rows" in line and "homonym" in line for line in lines), lines
    from delfin.agent.swarm import landcheck, prior_art as pa
    found = landcheck.prior_art(root, base, head)
    assert [k for k, _ in pa.verdicts(found, "")] == ["unexplained"], found


def test_a_sibling_is_held_at_the_land_gate(tmp_path: Path):
    """The control of ``test_a_sibling_in_the_same_module_only_informs``: the
    same pair is a note in CI and blocks at the land gate."""
    root = _repo(tmp_path, {"delfin/alpha.py": _TWIN_B}, "base")
    base = _git(root, "rev-parse", "HEAD")
    head = _commit(root, {"delfin/alpha.py": _TWIN_B + "\n\n" + _TWIN_C}, "a sibling")
    from delfin.agent.swarm import landcheck, prior_art as pa
    found = landcheck.prior_art(root, base, head)
    assert [k for k, _ in pa.verdicts(found, "", strict_names=False)] == ["same-module"]
    assert [k for k, _ in pa.verdicts(found, "")] == ["unexplained"]


# ---------------------------------------------------------------------------
# Merge-train batches and the description's every section
# ---------------------------------------------------------------------------

#: The shape merge_train_batch.sh writes: the fixed first sentence, the
#: member list, then (since the train copies them) each member's section.
_BATCH_BODY = textwrap.dedent("""\
    Lands these pull requests together. This pull request's CI tests their combination on current main.

    - #11 Add the walker
    - #12 Add the report rows

    Each head is merged unchanged (one merge commit per pull request, no squash). Opened by merge_train_batch.sh.

    ## Prior art

    ### #11
    - nothing reused

    ### #12
    - ``collect_report_rows`` (delfin/alpha.py) is the base; deliberate copy.
    """)


def test_a_batch_passes_on_its_members_copied_sections(twin_repo):
    """A batch description carries each member's ``## Prior art`` section
    under ``### #n``; the member that explained the twin explains it for the
    batch too. Failing input: the same batch without the copied sections
    (the description the train wrote before) -- every batch went red."""
    root, base, head = twin_repo
    title = "Batch: #11 #12"
    code, lines = _ci().check(root, f"{base}..{head}", _BATCH_BODY, title)
    assert code == 0, lines
    assert any(line.startswith("batch of #11 #12") for line in lines), lines
    bare = _BATCH_BODY[:_BATCH_BODY.index("## Prior art")]
    code, lines = _ci().check(root, f"{base}..{head}", bare, title)
    assert code == 1, lines
    assert any("answered by no member" in line for line in lines), lines


def test_a_batch_without_the_member_who_explained_still_fails(twin_repo):
    """A batch is not a pass by its title: the sections must answer the
    finding. Failing input: a ``Batch:`` title with members whose sections
    name something else."""
    root, base, head = twin_repo
    body = _BATCH_BODY.replace("``collect_report_rows`` (delfin/alpha.py)",
                               "``other_name``")
    code, lines = _ci().check(root, f"{base}..{head}", body, "Batch: #11 #12")
    assert code == 1, lines
    assert any("collect_report_rows" in line and line.startswith("FAIL")
               for line in lines), lines


def test_every_prior_art_section_counts(twin_repo):
    """Two ``## Prior art`` sections (two members appended one after the
    other): the second one's name counts. Failing input: only the first
    section read (``prior_art_section``'s rule)."""
    root, base, head = twin_repo
    body = ("## Prior art\n- something else\n\n## Tests\nx\n\n"
            "## Prior art (#12)\n- collect_report_rows: deliberate copy.\n")
    code, lines = _check(root, base, head, body)
    assert code == 0, lines


def test_a_heading_in_a_fence_does_not_open_a_section():
    text = _ci().prior_art_text(
        "## Tests\n```\n## Prior art\nfenced_name\n```\n## Prior art\nreal\n")
    assert "real" in text and "fenced_name" not in text, text
    assert _ci().prior_art_text("## Tests\nnone\n") == ""


@pytest.mark.parametrize("title, body, want", [
    ("Batch: #1555 #1678 #1693", "", [1555, 1678, 1693]),
    ("Batch: #7", "", [7]),
    ("Fix: #12 is broken", "", []),
    ("Batch: #1 and more", "", []),
    ("edited by hand", "Lands these pull requests together. x\n\n- #4 a\n- #5 b\n", [4, 5]),
    ("an ordinary PR", "- #4 a list that is not a batch\n", []),
])
def test_the_batch_members_are_read_from_title_or_body(title, body, want):
    assert _ci().batch_members(title, body) == want


def test_the_ci_step_reads_its_text_from_the_environment_only():
    """The title and the description are anyone's text: they reach the
    script through ``env:``, never through ``${{ }}`` in the ``run:`` block,
    and the workflow runs on ``pull_request`` (not ``pull_request_target``)
    with ``contents: read`` and no write permission anywhere."""
    root = Path(__file__).resolve().parents[1]
    ci = (root / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
    lint = ci[ci.index("\n  lint:"):]
    lint = lint[:lint.index("\n  coverage-shard:")]
    step = lint[lint.index("- name: Prior art and twin flags"):]
    step = step[:step.index("\n      - name:")]
    run = step[step.index("        run: |"):]
    assert "${{" not in run, run
    assert "PR_TITLE: ${{ github.event.pull_request.title }}" in step
    assert "PR_BODY: ${{ github.event.pull_request.body }}" in step
    assert "pull_request_target" not in ci
    assert "\npermissions:\n  contents: read\n" in ci
    assert ": write" not in ci


def test_the_ci_script_passes_the_title_from_the_environment(twin_repo):
    root, base, head = twin_repo
    _allow(root)
    import os
    import sys
    script = Path(__file__).resolve().parents[1] / ".github" / "ci" / "prior_art_check.py"
    # The sections alone, without the member list: only the title names
    # the members, so the line below proves the title reached the check.
    sections = _BATCH_BODY[_BATCH_BODY.index("## Prior art"):]
    env = {**os.environ, "PR_BODY": sections, "PR_TITLE": "Batch: #11 #12"}
    r = subprocess.run([sys.executable, str(script), "--range", f"{base}..{head}",
                        "--root", str(root)], capture_output=True, text=True,
                       env=env, timeout=120)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "batch of #11 #12" in r.stdout


# ---------------------------------------------------------------------------
# The false reds measured on the last 40 merged pull requests (2026-12-31)
# ---------------------------------------------------------------------------

_QUIET = '"""A module with no definitions of its own."""\n'


def _range(tmp_path: Path, base_files: dict[str, str], head_files: dict[str, str]):
    tmp_path.mkdir(parents=True, exist_ok=True)
    root = _repo(tmp_path, {**base_files, "delfin/quiet.py": _QUIET}, "base")
    base = _git(root, "rev-parse", "HEAD")
    head = _commit(root, head_files, "change")
    return root, base, head


def test_options_cut_out_of_a_parser_do_not_resemble_it(tmp_path: Path):
    """A split moves a parser's options into a new module; the existing
    parser is compared as it stands AFTER the change. Failing input (#1651):
    the base ``build_parser`` still held the options, so each new
    ``configure_parser`` resembled the code it was cut from."""
    full = textwrap.dedent('''\
        def build_parser(ap):
            sub = ap.add_subparsers()
            p = sub.add_parser("doctor")
            p.add_argument("--live-probe")
            p.add_argument("--repair-now")
            p.add_argument("--workspace-dir")
            return ap
        ''')
    cut = textwrap.dedent('''\
        def build_parser(ap):
            sub = ap.add_subparsers()
            from delfin.cli_doctor import configure_parser
            configure_parser(sub)
            return ap
        ''')
    leaf = textwrap.dedent('''\
        def configure_parser(sub):
            p = sub.add_parser("doctor")
            p.add_argument("--live-probe")
            p.add_argument("--repair-now")
            p.add_argument("--workspace-dir")
            return p
        ''')
    root, base, head = _range(tmp_path, {"delfin/cli.py": full},
                              {"delfin/cli.py": cut, "delfin/cli_doctor.py": leaf})
    code, lines = _check(root, base, head)
    assert code == 0, lines
    # Control: the same leaf with the base parser left whole is a copy.
    root2, base2, head2 = _range(tmp_path / "copy", {"delfin/cli.py": full},
                                 {"delfin/cli_doctor.py": leaf})
    code, lines = _check(root2, base2, head2)
    assert code == 1 and any("build_parser" in l for l in lines), lines
    # The land gate applies the same rule (``prior_art.change_records``): the
    # split is no candidate there either, the copy is (it compared against
    # the base records before, and held #1651's split).
    from delfin.agent.swarm import landcheck
    split = landcheck.prior_art(root, base, head)
    assert not [c for c in split if c["existing_name"] == "build_parser"], split
    copy = landcheck.prior_art(root2, base2, head2)
    assert [c for c in copy if c["existing_name"] == "build_parser"], copy


def test_operator_literals_are_no_evidence(tmp_path: Path):
    """``'<='``, ``'=='``, ``'>='`` are spelled alike by every comparison
    table. Failing input (#1693): a version ``compare`` resembled an integer
    comparator through them alone."""
    old = textwrap.dedent('''\
        def compare_ints(left, op, right):
            if not isinstance(left, int):
                return False
            table = {"<": left < right, "<=": left <= right, ">": left > right,
                     ">=": left >= right, "==": left == right}
            return table[op]
        ''')
    new = textwrap.dedent('''\
        def compare_versions(left, op, right):
            a, b = tuple(left), tuple(right)
            n = max(len(a), len(b))
            a += (0,) * (n - len(a))
            b += (0,) * (n - len(b))
            return {"<": a < b, "<=": a <= b, ">": a > b, ">=": a >= b, "==": a == b}[op]
        ''')
    root, base, head = _range(tmp_path, {"delfin/checks.py": old},
                              {"delfin/versions.py": new})
    code, lines = _check(root, base, head)
    assert code == 0, lines


def test_a_function_is_not_compared_with_a_whole_class(tmp_path: Path):
    """A class record carries every literal of its body; a small function
    that reads three of its field names is a consumer, not a twin. Failing
    input (#1549): ``scan_session`` resembled ``AgentEngine``. A METHOD with
    the same literals is still compared (control)."""
    engine = textwrap.dedent('''\
        class Engine:
            FIELDS = ("observed_files", "observed_urls", "session_tool_names")

            def __init__(self):
                self.state = {}
                self.count = 0
                self.done = False
        ''')
    scan = textwrap.dedent('''\
        def scan_session(record):
            files = record.get("observed_files", [])
            urls = record.get("observed_urls", [])
            tools = record.get("session_tool_names", [])
            return len(files), len(urls), len(tools)
        ''')
    root, base, head = _range(tmp_path, {"delfin/engine.py": engine},
                              {"delfin/bench.py": scan})
    code, lines = _check(root, base, head)
    assert code == 0, lines
    with_method = engine + textwrap.dedent('''\

            def observed(self, record):
                files = record.get("observed_files", [])
                urls = record.get("observed_urls", [])
                tools = record.get("session_tool_names", [])
                return files, urls, tools
        ''').replace("\n", "\n    ").rstrip() + "\n"
    root2, base2, head2 = _range(tmp_path / "m", {"delfin/engine.py": with_method},
                                 {"delfin/bench.py": scan})
    code, lines = _check(root2, base2, head2)
    assert code == 1 and any("Engine.observed" in l for l in lines), lines


def test_two_classes_of_one_role_are_not_twins_by_the_role_word(tmp_path: Path):
    """``RandomSampleStrategy`` and ``RandomMutationStrategy`` share the
    family's role word, not a mechanism. Failing input (#1653): the name
    rule counted ``strategy``. Controls: two classes that share two parts
    besides the role still fail, and two FUNCTIONS keep every part
    (the shape of ``standard_state_*_kcal``, #1555, a real twin)."""
    def klass(name, extra):
        return textwrap.dedent(f'''\
            class {name}:
                def __init__(self, n):
                    self.n = n
                    self.{extra} = 0
                    self.kept = []
            ''')
    root, base, head = _range(
        tmp_path, {"delfin/bench.py": klass("RandomMutationStrategy", "flips")},
        {"delfin/space.py": klass("RandomSampleStrategy", "drawn")})
    code, lines = _check(root, base, head)
    assert code == 0, lines
    root, base, head = _range(
        tmp_path / "c", {"delfin/bench.py": klass("ShellDrawSampler", "flips")},
        {"delfin/space.py": klass("ShellDrawPicker", "drawn")})
    code, lines = _check(root, base, head)
    assert code == 1 and any("ShellDrawSampler" in l for l in lines), lines

    def fn(name):
        return textwrap.dedent(f'''\
            def {name}(t):
                v = 0.0821 * t
                r = 0.0019872 * t
                import math
                return r * math.log(v)
            ''')
    # Two shared parts, one of them last: dropping it would hide the twin.
    root, base, head = _range(
        tmp_path / "f", {"delfin/types.py": fn("solvation_shift_kcal")},
        {"delfin/stability.py": fn("solvation_correction_kcal")})
    code, lines = _check(root, base, head)
    assert code == 1 and any("solvation_shift_kcal" in l for l in lines), lines


def test_one_class_name_in_two_modules_is_still_a_twin(tmp_path: Path):
    """The role word is dropped only when it is all two class names share
    besides what tells them apart. Failing input: ``CacheStrategy`` copied
    whole into another module -- without its role word each name kept one
    part, so the name rule (two shared parts) no longer saw the copy."""
    klass = textwrap.dedent('''\
        class CacheStrategy:
            def __init__(self, n):
                self.n = n
                self.kept = []
                self.total = 0
        ''')
    root, base, head = _range(tmp_path, {"delfin/bench.py": klass},
                              {"delfin/space.py": klass})
    code, lines = _check(root, base, head)
    assert code == 1 and any("CacheStrategy" in l for l in lines), lines


def test_a_name_after_the_prior_art_section_explains_nothing(twin_repo):
    """Each section ends at the next heading of its level: the name under
    a LATER ``## Tests`` does not count. Failing input: a reader that kept
    every line after the first ``Prior art`` heading."""
    root, base, head = twin_repo
    body = ("## Prior art\n- nothing reused\n\n"
            "## Tests\n- collect_report_rows is exercised by the new suite\n")
    code, lines = _check(root, base, head, body)
    assert code == 1, lines
    assert "collect_report_rows" not in _ci().prior_art_text(body)


def test_a_copy_of_a_definition_the_change_also_edits_is_still_a_twin(tmp_path: Path):
    """The head record of an edited definition is still compared: a copy
    whose source the same change touches (a line added, its file changed)
    stays a finding. Failing input: a check that left the definitions of
    changed files out of the comparison instead of reading them at head."""
    src = textwrap.dedent('''\
        def read_probe_keys(raw):
            x = raw.get("alpha_probe_key")
            y = raw.get("beta_probe_key")
            z = raw.get("gamma_probe_key")
            return x, y, z
        ''')
    edited = src.replace("    return x, y, z", "    x = x or None\n    return x, y, z")
    copy = src.replace("read_probe_keys", "fetch_fields")
    root, base, head = _range(tmp_path, {"delfin/x.py": src},
                              {"delfin/x.py": edited + "\nVALUE = 1\n",
                               "delfin/y.py": copy})
    code, lines = _check(root, base, head)
    assert code == 1 and any("read_probe_keys" in l for l in lines), lines
