"""Reaction-SMARTS rule files: loadable, refused, in file order.

A rule file holds one entry per line:

* ``SMARTS  # comment`` -- a reaction SMARTS with its comment;
* a blank line or a line that is only a comment carries no entry.

Three kinds live beside this module under ``delfin/chemdarwin/rules/``:
``organic.txt`` (the curated mutation rules), ``forbidden.txt`` (a formed
match blocks a candidate) and ``protected.txt`` (a match that must
survive). One loader reads all three; the format is the same.

The loader refuses rather than skips. A malformed line raises
:class:`RuleFileError` **with its 1-based line number**, because a rule
set a chemist curates is edited by hand and a silent skip would turn a
typo into a rule nobody knows is missing. The same discipline covers
duplicate names: ``register_rule_file`` feeds the registry, whose
``register_operator`` already refuses a duplicate, so a file that names
two rules the same name fails the run instead of silently replacing
(see ``registry._register``).

Order is part of the data. Entries come back in FILE ORDER -- the order
they are written in the file -- never sorted, so a chemist's reading
order survives round-trips through the loader. Where the *registry*
iterates, it sorts by name (its own determinism guarantee); the loader
does not sort, and the registry does not re-order the file.
"""

from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass
from pathlib import Path

__all__ = [
    "Rule",
    "RuleFileError",
    "load_rule_file",
    "load_pattern_file",
    "register_rule_file",
    "rules_default_text",
    "shipped_rules_dir",
    "SHIPPED_ORGANIC_RULES",
    "SHIPPED_FORBIDDEN_PATTERNS",
    "SHIPPED_PROTECTED_PATTERNS",
]


@dataclass(frozen=True)
class Rule:
    """One loaded rule: the SMARTS, its comment, and where it came from."""

    smarts: str
    comment: str
    line_number: int
    #: How many reactant templates the reaction declares, read from the
    #: compiled reaction at load time. An operator built with the wrong
    #: number is handed the wrong reactant count and never fires.
    arity: int = 1


class RuleFileError(ValueError):
    """A rule file that cannot be loaded, with the line that broke it."""


def _strip_comment(line: str) -> tuple[str, str]:
    """Split ``SMARTS  # comment`` into its two halves.

    A line that is only a comment returns nothing. The separator is
    `` # `` -- whitespace, hash, whitespace -- so a SMARTS that contains a
    ``#`` inside brackets (``[#8]``) is not cut; the space before the
    hash is what the file format fixes.
    """
    marker = " #"
    if marker in line:
        smarts, _, comment = line.partition(marker)
        return smarts.strip(), comment.strip()
    return line.strip(), ""


def _compiled_reaction(smarts: str):
    """The compiled reaction, or None when RDKit refuses the SMARTS."""
    from rdkit import RDLogger
    from rdkit.Chem import AllChem

    RDLogger.DisableLog("rdApp.error")
    try:
        reaction = AllChem.ReactionFromSmarts(smarts)
    except Exception:
        return None
    finally:
        RDLogger.EnableLog("rdApp.error")
    if reaction is None or reaction.GetNumReactantTemplates() < 1:
        return None
    # Compiling is not the same as being runnable: "[C:1][C:1]>>[C:1]N"
    # compiles, registers, and then fails inside the run with
    # "initMatchers() must be called before runReactants()" because its
    # reactant map numbers repeat. Validate() is what RDKit knows about
    # that, and Initialize() is what a runnable reaction needs anyway.
    try:
        reaction.Initialize()
        _warnings, errors = reaction.Validate(silent=True)
    except Exception:
        return None
    if errors:
        return None
    return reaction


def _declared_count(comment_line: str, kind: str) -> int | None:
    """The count a header comment declares ("# rules: 18"), if any."""
    match = re.match(rf"#\s*{kind}:\s*(\d+)\s*$", comment_line)
    return int(match.group(1)) if match else None


def _valid_pattern(smarts: str) -> bool:
    """Whether RDKit can read *smarts* as a substructure pattern."""
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.error")
    try:
        return Chem.MolFromSmarts(smarts) is not None
    except Exception:
        return False
    finally:
        RDLogger.EnableLog("rdApp.error")


def load_rule_file(path: Path | str) -> list[Rule]:
    """Read a rule file: one ``SMARTS  # comment`` per line, in file order.

    Raises :class:`RuleFileError` with the 1-based line number for a line
    that carries neither a comment nor a SMARTS with ``>>`` -- never a
    silent skip. A missing file raises the same error, so a caller that
    points ``--rules`` at a typo learns the path, not ``None``.
    """
    file = Path(path)
    if not file.is_file():
        raise RuleFileError(f"rule file not found: {file}")
    rules: list[Rule] = []
    declared: int | None = None
    for number, raw in enumerate(
            file.read_text(encoding="utf-8").splitlines(), start=1):
        stripped = raw.strip()
        if not stripped or stripped.startswith("#"):
            count = _declared_count(stripped, "rules")
            if count is not None:
                declared = count
            continue
        smarts, comment = _strip_comment(stripped)
        if ">>" not in smarts:
            raise RuleFileError(
                f"{file}:{number}: not a reaction SMARTS "
                f"(no '>>'): {stripped!r}")
        # Compiled here, not when a run first draws it: a line like
        # "[NOT_AN_ATOM:1]>>[C:1]" has a ">>" and loaded fine, registered
        # as an operator, and then raised from inside the GA -- outside the
        # command line's argument handling and without the file and line
        # this loader exists to give. The reactant-template count comes
        # from the same compile (see register_rule_file).
        reaction = _compiled_reaction(smarts)
        if reaction is None:
            raise RuleFileError(
                f"{file}:{number}: RDKit cannot compile or validate this "
                f"reaction "
                f"SMARTS: {smarts!r}")
        rules.append(Rule(smarts=smarts, comment=comment,
                          line_number=number,
                          arity=int(reaction.GetNumReactantTemplates())))
    if not rules:
        raise RuleFileError(f"{file}: no rules in it")
    if declared is not None and declared != len(rules):
        # The count the file declares in its header. Without it a
        # truncated file is still a syntactically valid file: deleting
        # the last complete reaction left 17 rules that loaded happily,
        # so "a wheel that shipped a truncated rule file fails loudly at
        # import" was not true of any file but an empty one.
        raise RuleFileError(
            f"{file}: the header declares {declared} rules but the file "
            f"holds {len(rules)}; it looks truncated or edited")
    return rules


def load_pattern_file(path: Path | str) -> list[str]:
    """Read a forbidden/protected pattern file: one SMARTS per line.

    Same refusals as :func:`load_rule_file` -- a malformed line raises
    with its line number; a missing file raises; an empty file returns
    an empty list, which is a legitimate answer (``protected.txt`` ships
    empty on purpose).
    """
    file = Path(path)
    if not file.is_file():
        raise RuleFileError(f"pattern file not found: {file}")
    patterns: list[str] = []
    declared: int | None = None
    for number, raw in enumerate(
            file.read_text(encoding="utf-8").splitlines(), start=1):
        stripped = raw.strip()
        if not stripped or stripped.startswith("#"):
            count = _declared_count(stripped, "patterns")
            if count is not None:
                declared = count
            continue
        # ``splitlines`` already consumed \r and \n, so the controls that
        # can still reach a terminal are the rest of C0/C1 -- ESC opening
        # a terminal escape, and the OSC string terminators a forged line
        # needs.  A refusal here keeps a pattern file from carrying a
        # terminal command inside a SMARTS string.
        if any(ord(c) < 32 or 127 <= ord(c) < 160 for c in stripped):
            raise RuleFileError(f"{file}:{number}: control character")
        # A pattern RDKit cannot read is not a constraint: it used to load,
        # and the engine then dropped it silently when MolFromSmarts
        # returned None -- so a typo in a shipped pattern file removed a
        # chemical constraint and nothing said so.
        if not _valid_pattern(stripped):
            raise RuleFileError(
                f"{file}:{number}: RDKit cannot read this pattern: "
                f"{stripped!r}")
        patterns.append(stripped)
    if declared is not None and declared != len(patterns):
        raise RuleFileError(
            f"{file}: the header declares {declared} patterns but the "
            f"file holds {len(patterns)}; it looks truncated or edited")
    return patterns


def shipped_rules_dir() -> Path:
    """The ``rules/`` directory this package ships."""
    return Path(__file__).resolve().parent / "rules"


#: The shipped curated rules, loaded at import from the packaged files.
#: A broken install raises here, which is the point: a wheel that shipped
#: a truncated rule file fails loudly at import, not quietly at run time.
SHIPPED_ORGANIC_RULES = load_rule_file(
    shipped_rules_dir() / "organic.txt")
SHIPPED_FORBIDDEN_PATTERNS = load_pattern_file(
    shipped_rules_dir() / "forbidden.txt")
SHIPPED_PROTECTED_PATTERNS = load_pattern_file(
    shipped_rules_dir() / "protected.txt")


def register_rule_file(path: Path | str) -> list[str]:
    """Register every rule in *path* as an operator, and return the names.

    The registry's ``register_operator`` refuses a duplicate name, so a
    file loaded twice, or two files that name one rule the same, fail
    here rather than silently replacing -- the loader does not route
    around that refusal. Names come from the comment; a rule without one
    is named from the SMARTS, so the file stays the single source.
    """
    from .operators import ReactionSmartsOperator
    from .registry import register_operator

    from .registry import unregister_operator

    rules = load_rule_file(path)
    names: list[str] = []
    for rule in rules:
        name = rule.comment or rule.smarts
        # A stable class name: the digest of the path and the line number,
        # never ``hash()``, which is salted per process and would make the
        # name -- and so any record that prints it -- vary between runs.
        digest = hashlib.sha256(
            f"{Path(path).resolve()}:{rule.line_number}".encode("utf-8")
        ).hexdigest()[:8]
        cls = type(
            f"RuleOperator_{digest}",
            (ReactionSmartsOperator,),
            # The arity the reaction itself declares. Hard-coding 1 let a
            # valid crossover ("[cH:1].[cH:2]>>[c:1][c:2]") register and
            # then never fire: RDKit refuses a one-molecule call on a
            # two-template rule, so every application came back empty.
            {"name": name, "smarts": rule.smarts,
             "arity": getattr(rule, "arity", 1) or 1},
        )
        try:
            register_operator(cls)
        except ValueError:
            # All or nothing: a file whose fifth line duplicates a name
            # used to leave its first four operators registered, so the
            # refused command still changed the process and a corrected
            # retry hit "already registered" on the lines that were fine.
            for done in names:
                unregister_operator(done)
            raise
        names.append(name)
    return names


def rules_default_text() -> str:
    """The shipped rule text, in the form the dashboard textarea shows.

    One ``SMARTS  # comment`` per line, in file order -- the same text a
    user could paste, so the shipped file and the box never disagree.
    """
    return "\n".join(
        f"{rule.smarts}  # {rule.comment}" if rule.comment else rule.smarts
        for rule in SHIPPED_ORGANIC_RULES)
