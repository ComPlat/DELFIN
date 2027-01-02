"""Fixture hygiene: personal data, provenance and parseability of fixtures.

Three classes a final review kept refusing on the fixture bundles (seeded
set 2026-12-22: fixtures carried a personal-looking home path; a program
output shipped with no provenance; a JSON fixture did not parse). Each is
decidable from the diff and the tree, so it is answered here -- the same
place as :mod:`.prechecks`, through the same ``run`` -- before any reviewer
reads the bundle:

``fixture-personal-data`` (blocking)
    An added or changed file under ``tests/fixtures/`` or ``test-evidence/``,
    or a new test file, carries a personal home path (pr_hygiene's rule,
    LOADED from ``.github/ci/pr_hygiene.py``, never copied), an e-mail
    address (``knowledge_check._EMAIL_RE``, the one pattern the repository
    has), this site's host name (``socket.gethostname`` up to the first dot,
    the rule of ``land.py``'s public-message check), or an account name the
    run's own state names (``job.git_identity`` of the bundle repository:
    the name and the local part of the e-mail its commits are made as).
    None of these is hard-coded: they are read from the run's own state.
``fixture-provenance-missing`` (blocking)
    A NEW file that sniffs as program output (a ``.out``/``.log`` with a
    program banner, or a banner inside any text fixture) needs a row in
    ``tests/fixtures/PROVENANCE.json``:
    ``{"path": ..., "source": "archive:<sha256>" | "cut:<repo path>@<commit> <edit>" | "synthetic: <why>"}``.
    A ``cut:`` row is RE-DERIVED by the harness (the named commit's file with
    the named edit applied) and must come out byte-identical; a ``synthetic:``
    row may not be read as program output by a test that names it (the test
    text says synthetic). A missing row is the finding. A ``synthetic:`` row
    whose file is read by a test that calls it program output is refused:
    the label and the reading must agree.
``fixture-parse-error`` (blocking)
    A structured fixture (``.json``/``.yaml``/``.yml``/``.toml``) the bundle
    adds or changes does not parse; an ``.xyz`` fixture's atom-count line does
    not match its atom lines.
``fixture-twin`` (a NOTE, see :data:`prechecks.BLOCKING`)
    A fixture byte-identical (sha256) to another fixture under the same root.

Every reader is fail-closed through the caller: an exception reaches
``landcheck.run``, which records the class NOT MEASURED -- an unreadable
file is a finding, never an empty answer.
``fixture-hand-typed-output`` (blocking)
    A ``PROVENANCE.json`` row claims ``synthetic`` while the fixture's head
    sniffs as program output: a hand-made file presented as real output --
    the chemistry lane rule, answered mechanically. (From arm a1's
    detector; the class fires beside ``fixture-provenance-missing``.)

"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import re
import socket
import sys
from pathlib import Path

#: The roots whose fixtures carry the personal-data rule.
FIXTURE_ROOTS = ("tests/fixtures/", "test-evidence/")

#: Structured fixture suffixes and the parser each names.
STRUCTURED = (".json", ".yaml", ".yml", ".toml")

#: A program banner in a fixture's head: the names a program's own header
#: line carries, matched case-insensitively (a banner deep in a log is not a
#: head).
_BANNER = re.compile(
    r"\b(?:ORCA|xtb|CREST|Gaussian|G16|Q-Chem|Turbomole|Psi4|NWChem)\b",
    re.IGNORECASE)
_OUTPUT_SUFFIXES = (".out", ".log")
#: A ``.out``/``.log`` additionally names its program, as a program's own
#: header line does ("PROGRAM X", the program's version or a copyright). The
#: suffix rule the spec states ("`.out`/`.log` with a program header") is
#: therefore this rule and not the banner rule: a log with neither is not
#: presented as program output, and the class that demands its provenance row
#: does not fire on it.
_PROGRAM_HEADER = re.compile(
    r"\b(?:PROGRAM|VERSION|Copyright|\(C\))\b", re.IGNORECASE)
_HEAD_LINES = 20
#: Bytes read per file: a fixture is small; a heavy file is refused by the
#: caller's size cap before it gets here, and this is the second bound.
_HEAD_BYTES = 64 * 1024

PROVENANCE_PATH = "tests/fixtures/PROVENANCE.json"


# -- readers of the repository's own rules (loaded, never copied) ----------------


def _load_by_path(name: str, path: Path):
    """A repository module loaded by path, the ``dev_precheck._ci_shards_module``
    pattern: it is not a package module, and it must not be imported into the
    product's namespace as if it were one. Its module level runs; a failure
    raises (the caller records the class NOT MEASURED)."""
    spec = importlib.util.spec_from_file_location(f"_delfin_{name}", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {name} from {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module       # its dataclasses look themselves up
    try:
        spec.loader.exec_module(module)
    finally:
        sys.modules.pop(spec.name, None)
    return module


def _hygiene(repo: Path):
    """The home-path rule the fixtures are held to: THIS product tree's
    ``.github/ci/pr_hygiene.py``, loaded by path (the
    ``dev_precheck._ci_shards_module`` pattern), never copied. Deliberately
    NOT the bundle's own copy: a bundle could plant a weakened rule in its
    worktree and be judged by it. No rule here is a refusal (the caller
    records NOT MEASURED), never a check that silently finds nothing."""
    path = (Path(__file__).resolve().parents[3]
            / ".github" / "ci" / "pr_hygiene.py")
    if not path.is_file():
        raise RuntimeError(
            "no .github/ci/pr_hygiene.py in this tree: the home-path rule "
            "the fixtures are held to cannot be loaded")
    return _load_by_path("pr_hygiene", path)


def _email_pattern():
    """``knowledge_check._EMAIL_RE``: the one e-mail pattern the repository
    has (it caught a truncated address once; the pattern is measured)."""
    from delfin.agent import knowledge_check
    return knowledge_check._EMAIL_RE


def site_host() -> str:
    """This site's host name: ``socket.gethostname`` up to the first dot,
    the derivation of ``land.py``'s public-message check. "" when the host
    names itself shorter than three characters (a name that short matches
    prose). The rule is ``land._host_names``'s (land.py); the two change
    together."""
    host = (socket.gethostname() or "").split(".")[0].strip()
    return host if len(host) > 3 else ""


def run_account_names(wt) -> tuple[str, ...]:
    """The account names the run's own state carries: what ``job.git_identity``
    gives for the bundle repository -- the name and the local part of the
    e-mail the members' commits are made as. Never hard-coded. A repository
    with no identity configured names no account (there is nothing to leak)."""
    from . import job
    ident = job.git_identity(Path(wt)) or {}
    names = set()
    for value in (ident.get("name"), ident.get("email")):
        value = (value or "").strip()
        if not value:
            continue
        if "@" in value:
            value = value.split("@", 1)[0]
        if len(value) >= 4:
            names.add(value)
    return tuple(sorted(names))


# -- the entry point ---------------------------------------------------------------


def run(wt, base: str, rev: str = "HEAD") -> list[dict]:
    """Every fixture finding on ``base...rev``, in the shape ``prechecks.run``
    stamps ``blocking`` onto. Fail-closed: a read that fails raises."""
    from . import landcheck as lc
    changed = lc.changed_paths(wt, base, rev)
    if not changed:
        return []
    repo = Path(wt)
    texts = _fixture_texts(repo, rev, changed)
    new = lc._new_paths(wt, base, rev)
    out: list[dict] = []
    out += personal_data(repo, rev, changed, new, texts)
    out += provenance(repo, base, rev, changed, new, texts)
    out += parse_ok(repo, rev, changed, texts)
    out += twins(repo, rev, changed, texts)
    out += unreadable(repo, rev, changed, texts)
    return out


def unreadable(repo: Path, rev: str, changed: list[str],
               texts: dict[str, str]) -> list[dict]:
    """A changed fixture the branch holds but the text read does not give
    (a symlink, a submodule): every class above skips it, so it is a
    ``fixture-parse-error`` here instead of a silent pass. A deleted
    fixture is not at ``rev`` and names nothing."""
    missing = sorted(p for p in changed if p.startswith(FIXTURE_ROOTS)
                     and p != PROVENANCE_PATH and p not in texts)
    if not missing:
        return []
    from . import landcheck as lc
    r = lc._git(["ls-tree", "-r", "-z", rev, "--", *missing], repo)
    if r.returncode != 0:
        raise RuntimeError(
            f"git ls-tree at {rev} failed: {(r.stderr or '')[-200:]!r}")
    out: list[dict] = []
    for entry in (r.stdout or "").split("\0"):
        meta, tab, path = entry.partition("\t")
        if not tab or path not in missing:
            continue
        out.append({"cls": "fixture-parse-error", "file": path, "line": 1,
                    "text": (f"the check cannot read it as a file (git mode "
                             f"{meta.split()[0]}): a fixture is a regular "
                             f"file the branch carries")})
    return out


def _fixture_texts(repo: Path, rev: str, changed: list[str]) -> dict[str, str]:
    """``{path: content}`` at ``rev`` of every CHANGED path under the fixture
    roots, plus every changed test file (personal data also lives in a test's
    text). Content is read through git, so the check reads what the branch
    carries, not what a worktree happens to hold."""
    from . import prechecks
    # PROVENANCE.json is excluded from the text scan: its ``cut:`` rows carry
    # ``path@commit``, whose ``@`` the truncated-email form would match; the
    # file is validated whole by the provenance check (parsed, cut rows
    # re-derived), and its ``@`` is structure, not an address.
    want = {p for p in changed if p != PROVENANCE_PATH
            and (p.startswith(FIXTURE_ROOTS)
                 or (p.startswith("tests/") and p.endswith(".py")))}
    return prechecks._texts(repo, rev, want)


def _lines_of(text: str) -> list[str]:
    return text.splitlines()


# -- A. personal data ----------------------------------------------------------------


def personal_data(repo: Path, rev: str, changed: list[str], new,
                  texts: dict[str, str]) -> list[dict]:
    """``fixture-personal-data``: one finding per changed fixture file (or
    new test file) whose text carries a personal home path, an e-mail,
    the site's host name, or an account name the run's state carries.

    Every line of a fixture is read: a fixture's whole content is the
    bundle's claim about its data, and a personal path on a line the diff
    did not add is still a personal path a reviewer would find."""
    hygiene = _hygiene(repo)
    email_re = _email_pattern()
    host = site_host()
    accounts = run_account_names(repo)
    targets = {p for p in changed if p.startswith(FIXTURE_ROOTS)}
    targets |= {p for p in new if p.startswith("tests/") and p.endswith(".py")}
    if not targets:
        return []
    out: list[dict] = []
    host_re = (re.compile(r"\b%s\b" % re.escape(host), re.IGNORECASE)
               if host else None)
    for path in sorted(targets & set(texts)):
        for n, line in enumerate(_lines_of(texts[path]), 1):
            hits = []
            for hit in hygiene.personal_paths(line):
                # Rule 16: the finding names the rule, never the personal
                # value -- the matched path text is not quoted into it.
                hits.append("personal home path")
            # The same rule for every kind: the finding names the kind,
            # never the matched value.
            if email_re.search(line):
                hits.append("e-mail address")
            if host_re and host_re.search(line):
                hits.append("this site's host name")
            if any(re.search(r"\b%s\b" % re.escape(name), line)
                   for name in accounts):
                hits.append("account name of the run's state")
            if hits:
                out.append({"cls": "fixture-personal-data", "file": path,
                            "line": n,
                            "text": ("fixture carries personal data: "
                                     + "; ".join(hits)
                                     + ". Fixtures and evidence files carry no "
                                       "personal data: use a placeholder home "
                                       "path (/home/<user>/) and a synthetic "
                                       "address or account")})
    return out


# -- B. provenance ------------------------------------------------------------------


def looks_like_program_output(name: str, text: str) -> bool:
    """Whether a file sniffs as program output -- the spec's two shapes.

    * a ``.out``/``.log`` with a program header: the suffix names an output
      file and its head names the program that wrote it ("ORCA", "xtb", a
      PROGRAM/VERSION line). Either signal with the suffix is enough -- a
      cut of an ORCA log keeps the banner; a log whose header only says
      "VERSION 6.5" still is one.
    * any other fixture whose head carries a banner: a cut of program output
      saved under a neutral name is the same hand-typed number wearing a
      different name, so the banner alone demands the provenance row.
    """
    head = "\n".join(_lines_of(text)[:_HEAD_LINES])[:_HEAD_BYTES]
    if name.endswith(_OUTPUT_SUFFIXES):
        return bool(_BANNER.search(head) or _PROGRAM_HEADER.search(head))
    return bool(_BANNER.search(head))


_CUT = re.compile(
    r"^cut:(?P<path>\S+@\S+)\s+"
    r"(?P<edit>truncate after line \d+|delete lines \d+-\d+)$")


def _cut_text(source: str):
    """The ``cut:`` row parsed, or None: the form is
    ``cut:<repo path>@<commit> <edit>``, the edit ``truncate after line N``
    or ``delete lines M-N``. The commit is what ``@`` separates: the part
    before it is the repository path the cut was taken from."""
    m = _CUT.match(source.strip())
    if not m:
        return None
    path, _, commit = m.group("path").partition("@")
    if not path or not commit:
        return None
    return path, commit, m.group("edit")


def provenance(repo: Path, base: str, rev: str, changed: list[str], new,
               texts: dict[str, str]) -> list[dict]:
    """``fixture-provenance-missing``: every NEW file that sniffs as program
    output needs a re-derivable row in ``tests/fixtures/PROVENANCE.json``.
    A ``cut:`` row is re-derived from the named commit's file and compared
    byte for byte; a row that does not reproduce the file is the finding."""
    # Every CHANGED fixture that sniffs as program output needs a row: a cut
    # row can be attached to a file the bundle MODIFIES too, and a row that
    # does not re-derive is a finding either way.
    outputs = {p for p in changed if p.startswith(FIXTURE_ROOTS)
               and looks_like_program_output(p, texts.get(p) or "")}
    rows = _provenance_rows(repo, rev)
    # A synthetic row is checked even when the file does not sniff: a test
    # that READS it as program output makes the label a lie either way.
    labelled = {str(r.get("path")) for r in rows
                if str(r.get("source") or "").startswith("synthetic:")}
    outputs |= {p for p in changed if p in labelled
                and p.startswith(FIXTURE_ROOTS)}
    if not outputs:
        return []
    out: list[dict] = []
    for path in sorted(outputs):
        row = next((r for r in rows if r.get("path") == path), None)
        if row is None:
            out.append({"cls": "fixture-provenance-missing", "file": path,
                        "line": 1,
                        "text": (f"sniffs as program output but has no row in "
                                 f"{PROVENANCE_PATH}: add "
                                 f"{{\"path\": \"{path}\", \"source\": "
                                 f"\"archive:<sha256>|cut:<repo path>@<commit> "
                                 f"<edit>|synthetic: <why>\"}}")})
            continue
        source = str(row.get("source") or "")
        if source.startswith("cut:"):
            why = _cut_reproduces(repo, path, source, texts.get(path) or "")
            if why:
                out.append({"cls": "fixture-provenance-missing", "file": path,
                            "line": 1,
                            "text": (f"its provenance row's cut does not "
                                     f"reproduce the file: {why}")})
        elif source.startswith("archive:"):
            # Arm a1's re-derivation: an ``archive:<sha256>`` row must
            # reproduce the file byte for byte -- the harness re-derives it.
            expected = source.split("archive:", 1)[1].split()[0]
            actual = hashlib.sha256(
                (texts.get(path) or "").encode("utf-8", "replace")).hexdigest()
            if expected != actual:
                out.append({"cls": "fixture-provenance-missing", "file": path,
                            "line": 1,
                            "text": "archive hash does not re-derive from "
                                    "the file"})
        elif source.startswith("synthetic:"):
            # Arm a1's chemistry-lane rule: the row says synthetic while the
            # file itself carries a program banner -- hand-typed numbers
            # presented as real output.
            if looks_like_program_output(path, texts.get(path) or ""):
                out.append({"cls": "fixture-hand-typed-output", "file": path,
                            "line": 1,
                            "text": ("the row says synthetic while the file "
                                     "carries a program banner: hand-typed "
                                     "output, not real output")})
        if source.startswith("synthetic:") and _read_as_output(repo, rev, path):
            # A synthetic row may not be named as program output by the tests
            # that read it: the label and the reading must agree (spec point
            # B). A test that reads it and says so is named.
            out.append({"cls": "fixture-provenance-missing", "file": path,
                        "line": 1,
                        "text": (f"its provenance row says synthetic but "
                                 f"{_read_as_output(repo, rev, path)} reads it "
                                 f"as program output: a synthetic fixture may "
                                 f"not be presented as program output in the "
                                 f"tests that read it (the test text says "
                                 f"synthetic)")})
    return out


def _read_as_output(repo: Path, rev: str, path: str) -> str:
    """The test that reads ``path`` and presents it as program output, or "".

    The rule the spec states: a ``synthetic:`` row's file may not be named
    as program output in the tests that read it -- the test text says
    synthetic. So a test that mentions the fixture's path AND a program
    banner, WITHOUT the word ``synthetic`` anywhere in it, is the lie; a
    test that says synthetic is honest whatever it reads."""
    from . import prechecks
    tail = path.rsplit("/", 1)[-1]
    tests = prechecks._grep(repo, rev, [tail], "tests")
    for test in sorted(tests):
        src = prechecks._text(repo, rev, test) or ""
        if "synthetic" in src.lower():
            continue
        if tail in src and _BANNER.search(src):
            return test
    return ""


def _cut_reproduces(repo: Path, path: str, source: str, actual: str) -> str:
    """Why the ``cut:`` row does not re-derive ``path`` -- "" when it does.

    The cut is re-derived from the COMMIT it names: ``git show <commit>``
    gives the file as it was, the edit is applied to it, and the result must
    be byte-identical to the fixture. A commit the repository does not have
    is a refusal, not a pass: the row claims a derivation nobody can repeat."""
    parsed = _cut_text(source)
    if not parsed:
        return (f"the source {source!r} is not "
                f"'cut:<repo path>@<commit> truncate after line N' or "
                f"'... delete lines M-N'")
    target, commit, edit = parsed
    if (not re.fullmatch(r"[0-9a-fA-F]{7,40}", commit)
            or target.startswith("-")):
        # Only a hex commit id and a plain path reach git's argv.
        return (f"the cut names {commit!r}:{target!r}, which is not "
                f"'<repo path>@<hex commit id>'")
    from . import landcheck as lc
    r = lc._git(["rev-parse", "--verify", "--quiet", f"{commit}^{{commit}}"], repo)
    if r.returncode != 0 or not (r.stdout or "").strip():
        return f"the cut names {commit!r}, which is not a commit of this repository"
    content = _show_at(repo, f"{commit}:{target}")
    if content is None:
        return (f"the cut names {commit!r}:{target!r}, which this repository "
                f"does not hold")
    lines = _lines_of(content)
    m = re.fullmatch(r"truncate after line (\d+)|delete lines (\d+)-(\d+)",
                     edit)
    if m and m.group(1):
        n = int(m.group(1))
        if n > len(lines):
            return (f"truncate after line {n} is past the end of "
                    f"{commit!r}:{target!r} ({len(lines)} lines)")
        rebuilt = "\n".join(lines[:n])
    elif m:
        lo, hi = int(m.group(2)), int(m.group(3))
        if not (1 <= lo <= hi <= len(lines)):
            return (f"delete lines {lo}-{hi} is outside {commit!r}:{target!r} "
                    f"({len(lines)} lines)")
        rebuilt = "\n".join(lines[:lo - 1] + lines[hi:])
    else:
        return f"the edit {edit!r} cannot be applied"
    if rebuilt != actual.rstrip("\n") and rebuilt + "\n" != actual:
        return (f"re-deriving {commit!r}:{target!r} with '{edit}' gives a "
                f"different file (first difference at line "
                f"{_first_diff_line(rebuilt, actual) or '?'})")
    return ""


def _show_at(repo: Path, spec: str) -> str | None:
    """``git show <spec>``'s content, or None when git refuses. The blob is
    read through the land gate's own git, like every other read here."""
    from . import landcheck as lc
    r = lc._git(["show", spec], repo)
    if r.returncode != 0:
        return None
    return r.stdout or ""


def _first_diff_line(a: str, b: str) -> int | None:
    for i, (x, y) in enumerate(zip(_lines_of(a), _lines_of(b)), 1):
        if x != y:
            return i
    return None


def _provenance_rows(repo: Path, rev: str) -> list[dict]:
    """The rows of ``tests/fixtures/PROVENANCE.json`` at ``rev``. A file that
    does not parse is a refusal (the caller records NOT MEASURED), never an
    empty answer: a provenance check that reads a broken table as 'no rows'
    would pass every bundle."""
    from . import prechecks
    text = prechecks._text(repo, rev, PROVENANCE_PATH)
    if text is None:
        return []
    try:
        rows = json.loads(text)
    except json.JSONDecodeError as exc:
        raise RuntimeError(f"{PROVENANCE_PATH} does not parse: {exc}") from exc
    if not isinstance(rows, list) or any(not isinstance(r, dict) for r in rows):
        raise RuntimeError(f"{PROVENANCE_PATH} is not a list of row objects")
    return rows


# -- C. parse and twins ----------------------------------------------------------------


def parse_ok(repo: Path, rev: str, changed: list[str],
             texts: dict[str, str]) -> list[dict]:
    """``fixture-parse-error``: structured fixtures parse; an ``.xyz``'s
    atom-count line matches its atom lines."""
    out: list[dict] = []
    for path in sorted(p for p in changed if p.startswith(FIXTURE_ROOTS)):
        text = texts.get(path)
        if text is None:
            continue
        if path.endswith(STRUCTURED):
            why = _parse_error(path, text)
            if why:
                out.append({"cls": "fixture-parse-error", "file": path,
                            "line": 1, "text": why})
        elif path.endswith(".xyz"):
            why = _xyz_error(text)
            if why:
                out.append({"cls": "fixture-parse-error", "file": path,
                            "line": 1, "text": why})
    return out


def _parse_error(path: str, text: str) -> str:
    try:
        if path.endswith(".json"):
            json.loads(text)
        elif path.endswith((".yaml", ".yml")):
            import yaml
            yaml.safe_load(text)
        elif path.endswith(".toml"):
            import tomllib
            tomllib.loads(text)
    except Exception as exc:  # a parse failure is the finding, named
        return (f"{path} does not parse: {type(exc).__name__}: "
                f"{str(exc)[:200]}")
    return ""


def _xyz_error(text: str) -> str:
    """The atom-count line of an ``.xyz`` matches the atom lines after it.
    A file with no count line is refused too: the count is the fixture's own
    claim about itself."""
    lines = _lines_of(text)
    if len(lines) < 3:
        return "an .xyz fixture needs a count line, a comment and atom lines"
    try:
        count = int(lines[0].split()[0])
    except (ValueError, IndexError):
        return f"the .xyz count line {lines[0]!r} is not a number"
    atoms = [ln for ln in lines[2:] if ln.strip()]
    if len(atoms) != count:
        return (f"the .xyz count line says {count} but {len(atoms)} atom "
                f"lines follow")
    return ""


def twins(repo: Path, rev: str, changed: list[str],
          texts: dict[str, str]) -> list[dict]:
    """``fixture-twin`` (a NOTE): a fixture byte-identical to another fixture
    under the same root. One finding per duplicate pair, named once."""
    same_root: dict[str, list[str]] = {}
    for path in sorted(p for p in changed if p.startswith(FIXTURE_ROOTS)
                       and p != PROVENANCE_PATH):
        text = texts.get(path)
        if text is None:
            continue
        root = path.rsplit("/", 1)[0]
        same_root.setdefault(root, []).append(path)
    out: list[dict] = []
    seen: set[tuple[str, str]] = set()
    for root, paths in sorted(same_root.items()):
        by_hash: dict[str, list[str]] = {}
        for path in paths:
            by_hash.setdefault(hashlib.sha256(
                texts[path].encode()).hexdigest(), []).append(path)
        for group in by_hash.values():
            if len(group) < 2:
                continue
            for path in group[1:]:
                key = (group[0], path)
                if key in seen:
                    continue
                seen.add(key)
                out.append({"cls": "fixture-twin", "file": path, "line": 1,
                            "text": (f"byte-identical (sha256) to {group[0]}; "
                                     f"an identical fixture under another name "
                                     f"is a second copy of one file")})
    return out
