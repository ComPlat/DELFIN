"""Fragment assembly: cut a molecule at its own bonds, graft a library piece.

This is the fragment level of the three the package offers -- string edits,
FRAGMENT edits, reaction edits -- and the level published matched-pair work
builds on (Dalke, Hert, Kramer, *J. Chem. Inf. Model.* 58, 902 (2018);
Polishchuk, *J. Cheminform.* 12, 28 (2020)). Nothing here is specific to a
property or a compound class: what a space of chromophores, emitters or
ligands differs in is the LIBRARY the caller names, not this code.

Two operations, both of them RDKit's own:

``cuts_of``
    cut the parent at one or two acyclic single bonds with
    ``rdMMPA.FragmentMol``, exactly as matched-pair analysis does, and
    report each cut as "what stays" and "what came out". One cut takes a
    terminal group off (a donor, an acceptor, a substituent); two cuts take
    the middle out and leave the two ends (a bridge, a linker).

``graft``
    put a library fragment where the cut piece was, with ``Chem.molzip``,
    which joins two molecules on matching ``[*:n]`` attachment labels.

Why this is not a reaction rule: a reaction SMARTS adds or changes atoms at
a matched pattern, so a library of 40 acceptors needs 40 hand-written
reactions and still cannot say WHICH group it replaced. A cut names the
piece it removed, so the record carries the transformation itself --
``C[*:1] -> [*:1]C#N`` -- and one library file serves every position the
cut can land on.

Measured on 4-dimethylamino-4'-nitrostilbene (2026-12-25): 5 single cuts
and 11 double cuts; grafting a tricyanofuran acceptor onto the single cut
that removes the nitro group gives the published FTC-type chromophore, and
grafting the vinyl bridge back onto the double cut that removes it returns
the seed unchanged, stereochemistry included -- the control case that says
the cut and the graft are inverse.

THE FILE FORMAT is the rule files' format, deliberately: one entry per
line, ``# comment`` names it, a ``# fragments: N`` header is checked
against what loaded, and a line RDKit cannot read is refused with its
1-based line number. A second parser would be a second thing to keep in
step, so this module reuses the rule loader's line handling.

NOT built here: the pattern filters (forbidden/protected) and the validity
guards, which belong to the morphing engine that owns them; a caller that
needs them drives a rule set. What this module guarantees is weaker and
exact: every product is a sanitised molecule, or it is refused with a
reason naming the fragment and the cut.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .rules import (MAX_RULE_LINE_BYTES, _declared_count, _strip_comment,
                    rule_file_digest, rule_file_digest_bytes)

__all__ = ["Cut", "Fragment", "FragmentFileError", "attachment_labels",
           "load_library_with_digest",
           "cut_attaches_to", "cuts_of", "fragment_file_digest", "graft",
           "load_attachment_pattern", "load_fragment_file"]

#: How many bonds one cut breaks at most. One takes a terminal group out,
#: two take the middle out; three and more leave pieces no single library
#: entry can fill, so the library's own attachment count stops at two.
MAX_CUTS = 2

#: Heavy atoms a kept piece must still carry for a replacement to be
#: proposed. Cutting both N-methyls off a dimethylamino donor leaves two
#: methyls and a two-point hole: bridging THOSE is how a fragment space
#: fills with molecules nobody wanted.
MIN_KEPT_HEAVY_ATOMS = 3

#: The largest share of the parent's heavy atoms one replacement may take
#: out. This is matched-pair analysis's own constraint -- the variable part
#: is smaller than the constant part (Dalke, Hert, Kramer 2018) -- and it is
#: what separates "replace the acceptor" from "keep the acceptor and throw
#: the chromophore away". Measured on the stilbene seed (2026-12-25):
#: without it, 15 cuts, among them one that keeps the dimethylamino group
#: alone and removes everything else; with it, the cuts that remain are the
#: terminal groups and the bridge.
MAX_REMOVED_FRACTION = 0.4


class FragmentFileError(ValueError):
    """A fragment library file that cannot be read, with file and line."""


@dataclass(frozen=True)
class Fragment:
    """One library entry: a piece with labelled attachment points."""

    smiles: str
    comment: str
    line_number: int
    #: The ``[*:n]`` labels it carries, sorted. Its length is the number of
    #: cuts it can fill: 1 a terminal group, 2 a bridge.
    attachments: tuple[int, ...]

    @property
    def arity(self) -> int:
        return len(self.attachments)


@dataclass(frozen=True)
class Cut:
    """One cut of a parent: what stays, what came out, how many points."""

    #: What stays, carrying the attachment labels. For a middle cut this is
    #: two disconnected pieces in one SMILES, joined by a dot.
    keep: str
    #: The piece the cut removed, carrying the same labels.
    removed: str
    #: How many attachment points ``keep`` carries (1 or 2).
    arity: int


def attachment_labels(mol) -> tuple[int, ...]:
    """The ``[*:n]`` labels of a molecule, sorted, without duplicates."""
    labels = {atom.GetAtomMapNum() for atom in mol.GetAtoms()
              if atom.GetAtomicNum() == 0 and atom.GetAtomMapNum()}
    return tuple(sorted(labels))


def fragment_file_digest(path: Path | str) -> str:
    """The sha256 of the library's bytes, for the space record."""
    return rule_file_digest(path)


def load_fragment_file(path: Path | str) -> list[Fragment]:
    """Read a fragment library: one ``SMILES  # name`` per line, in order.

    Every entry must be a molecule RDKit can read and must carry one or two
    attachment points written as ``[*:1]`` / ``[*:2]`` -- a piece with none
    cannot be grafted anywhere, and a caller who wrote a plain molecule
    into a library learns that from the line number rather than from an
    empty space.
    """
    file = Path(path)
    if not file.is_file():
        raise FragmentFileError(f"fragment file not found: {file}")
    return _fragments_from_text(file.read_text(encoding="utf-8"), file)


def _fragments_from_text(text: str, file: Path) -> list[Fragment]:
    """Parse a library's TEXT: the one parser both entry points share.

    Taking the text instead of the path is what lets
    :func:`load_library_with_digest` read the file once and give the SAME
    bytes to the parser, to the directive and to the digest.
    """
    from rdkit import Chem

    fragments: list[Fragment] = []
    declared: int | None = None
    for number, raw in enumerate(text.splitlines(), start=1):
        # The bound the rule loader carries, for the measured reason: the
        # parse cost of one line scales with the line, and an unbounded
        # read was measured past 8 GiB of resident memory on a 20 MiB one.
        if len(raw.encode("utf-8")) > MAX_RULE_LINE_BYTES:
            raise FragmentFileError(
                f"{file}:{number}: line exceeds {MAX_RULE_LINE_BYTES} "
                f"bytes (the parse is unbounded past that)")
        stripped = raw.strip()
        if not stripped or stripped.startswith("#"):
            count = _declared_count(stripped, "fragments")
            if count is not None:
                declared = count
            continue
        smiles, comment = _strip_comment(stripped)
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise FragmentFileError(
                f"{file}:{number}: RDKit cannot read this fragment: "
                f"{smiles!r}")
        labels = attachment_labels(mol)
        if not labels:
            raise FragmentFileError(
                f"{file}:{number}: no attachment point in {smiles!r}; a "
                f"library entry carries [*:1] where it joins the molecule")
        if len(labels) > MAX_CUTS:
            raise FragmentFileError(
                f"{file}:{number}: {len(labels)} attachment points in "
                f"{smiles!r}; this assembly fills one or two")
        if labels != tuple(range(1, len(labels) + 1)):
            raise FragmentFileError(
                f"{file}:{number}: the attachment points of {smiles!r} are "
                f"labelled {list(labels)}; they are numbered from 1 so a "
                f"cut and a fragment meet on the same labels")
        fragments.append(Fragment(smiles=smiles, comment=comment,
                                  line_number=number, attachments=labels))
    if not fragments:
        raise FragmentFileError(f"{file}: no fragments in it")
    if declared is not None and declared != len(fragments):
        raise FragmentFileError(
            f"{file}: the header declares {declared} fragments but the file "
            f"holds {len(fragments)}; it looks truncated or edited")
    return fragments


def _heavy_atoms(smiles: str) -> int:
    """Heavy atoms of a piece, attachment points not counted."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        return 0
    return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() > 1)


def cuts_of(smiles: str, *, max_cuts: int = MAX_CUTS,
            min_kept: int = MIN_KEPT_HEAVY_ATOMS,
            max_removed_fraction: float = MAX_REMOVED_FRACTION) -> list[Cut]:
    """Every cut of *smiles*: what stays and what came out.

    A single cut yields BOTH readings -- either side can be the part that
    stays -- because which half is "the molecule" and which is "the group"
    is the caller's question, not the cutter's. A double cut yields the one
    reading this assembly can fill: the two ends stay and the middle goes,
    which is what replacing a bridge means.

    Two size constraints decide which cuts are offered at all: a piece
    smaller than *min_kept* heavy atoms is not offered as the part that
    stays, and a cut that removes more than *max_removed_fraction* of the
    parent's heavy atoms is not offered at all. See :data:``MIN_KEPT_HEAVY_ATOMS``.
    """
    from rdkit import Chem
    from rdkit.Chem import rdMMPA

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return []
    parent_heavy = sum(1 for atom in mol.GetAtoms()
                       if atom.GetAtomicNum() > 1)
    budget = max_removed_fraction * parent_heavy
    cuts: list[Cut] = []
    seen: set[tuple[str, str]] = set()
    for core, chains in rdMMPA.FragmentMol(mol, maxCuts=max_cuts,
                                           resultsAsMols=False):
        pieces = [p for p in chains.split(".") if p]
        if not core:
            # One cut: FragmentMol hands back the two halves and names
            # neither a core, so both readings are offered.
            if len(pieces) != 2:
                continue
            for keep, removed in ((pieces[0], pieces[1]),
                                  (pieces[1], pieces[0])):
                if _heavy_atoms(keep) < min_kept:
                    continue
                if _heavy_atoms(removed) > budget:
                    continue
                if (keep, removed) not in seen:
                    seen.add((keep, removed))
                    cuts.append(Cut(keep=keep, removed=removed, arity=1))
            continue
        # Two cuts: the two ends stay, the middle (the core) comes out.
        if len(pieces) != 2:
            continue
        if any(_heavy_atoms(piece) < min_kept for piece in pieces):
            continue
        if _heavy_atoms(core) > budget:
            continue
        keep = ".".join(pieces)
        if (keep, core) not in seen:
            seen.add((keep, core))
            cuts.append(Cut(keep=keep, removed=core, arity=2))
    return cuts


def graft(cut: Cut, fragment: Fragment) -> tuple[str | None, str]:
    """Graft *fragment* into *cut*; the product, or ``None`` and a reason.

    Returns the canonical isomeric SMILES: the configuration of a double
    bond the cut did not touch is part of which molecule this is, so it is
    kept in the product string.
    """
    from rdkit import Chem

    if fragment.arity != cut.arity:
        return None, (f"{fragment.smiles} has {fragment.arity} attachment "
                      f"point(s), the cut offers {cut.arity}")
    keep = Chem.MolFromSmiles(cut.keep)
    piece = Chem.MolFromSmiles(fragment.smiles)
    if keep is None or piece is None:
        return None, f"RDKit cannot read the cut {cut.keep!r}"
    try:
        joined = Chem.molzip(keep, piece)
        # molzip carries the piece's bond directions into the product but
        # does not always derive the configuration from them: with RDKit
        # 2026.03 a double bond whose two reference atoms are BOTH
        # attachment points -- the (E)-vinylene bridge of a stilbene --
        # came back configured in 58 of 200 identical calls and flat in the
        # other 142 (RDKit 2025.03: 200 of 200). Reading the configuration
        # back from the directions makes it 200 of 200 in both, and a (Z)
        # bridge stays (Z).
        Chem.SetBondStereoFromDirections(joined)
        Chem.SanitizeMol(joined)
    except Exception as exc:  # RDKit raises its own exception types
        return None, (f"grafting {fragment.smiles} onto {cut.keep} is not a "
                      f"molecule: {exc}")
    if attachment_labels(joined):
        return None, (f"grafting {fragment.smiles} onto {cut.keep} left an "
                      f"open attachment point")
    return Chem.MolToSmiles(joined), ""

#: The header directive that names WHERE a library's pieces may be grafted:
#: ``# attach: <SMARTS>``, matched against the parent atom that carried the
#: piece the cut took out. A library of conjugated end groups belongs on an
#: aromatic or vinylic carbon; grafted onto the nitrogen of a dialkylamino
#: donor or onto a quaternary sp3 carbon the same piece makes a molecule
#: nobody would synthesise. Published fragment replacement decides this from
#: the chemical context the fragment was observed in (Polishchuk,
#: *J. Cheminform.* 12, 28 (2020)); a curated library has no observations to
#: draw on, so it DECLARES its context and the source enforces it.
#: Measured on 4-dimethylamino-4'-nitrostilbene (2026-12-26): without the
#: directive the three shipped NLO libraries reach 211 molecules, among them
#: N-cyanamides and N-nitramines of the donor; with it the space is smaller
#: and every product keeps the donor it started from.
ATTACH_DIRECTIVE = "attach:"


def load_attachment_pattern(path: Path | str) -> str | None:
    """The library's ``# attach: <SMARTS>`` context, or ``None``.

    ``None`` means the file named no context: every cut is then offered,
    which is what a library of whole scaffolds wants and what a library of
    end groups does not. A pattern RDKit cannot read, an empty one, or a
    second and different one are refused with the file's line number --
    silently ignoring a misspelt directive would widen the space without
    saying so.
    """
    file = Path(path)
    if not file.is_file():
        raise FragmentFileError(f"fragment file not found: {file}")
    return _attachment_pattern_from_text(
        file.read_text(encoding="utf-8"), file)


def load_library_with_digest(
        path: Path | str) -> tuple[list[Fragment], str | None, str]:
    """Read ONCE: the fragments, the attachment directive and the digest.

    Three reads of one path (the pieces, the directive, the sha256) can see
    three different files: a library replaced between them leaves a source
    grafting the pieces of the first read while the record names the bytes
    of the last. One read feeds all three here, so a space's ``sha256``
    names the bytes its molecules were actually grafted from.
    """
    file = Path(path)
    if not file.is_file():
        raise FragmentFileError(f"fragment file not found: {file}")
    data = file.read_bytes()
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise FragmentFileError(f"{file}: not UTF-8 text ({exc})") from exc
    return (_fragments_from_text(text, file),
            _attachment_pattern_from_text(text, file),
            rule_file_digest_bytes(data))


def _attachment_pattern_from_text(text: str, file: Path) -> str | None:
    """The directive in a library's TEXT (see :func:`_fragments_from_text`)."""
    from rdkit import Chem

    found: str | None = None
    for number, raw in enumerate(text.splitlines(), start=1):
        stripped = raw.strip()
        if not stripped.startswith("#"):
            continue
        body = stripped.lstrip("#").strip()
        if not body.lower().startswith(ATTACH_DIRECTIVE):
            continue
        smarts = body[len(ATTACH_DIRECTIVE):].strip()
        if not smarts:
            raise FragmentFileError(
                f"{file}:{number}: '# {ATTACH_DIRECTIVE}' names no pattern")
        if Chem.MolFromSmarts(smarts) is None:
            raise FragmentFileError(
                f"{file}:{number}: RDKit cannot read this attachment "
                f"pattern: {smarts!r}")
        if found is not None and found != smarts:
            raise FragmentFileError(
                f"{file}:{number}: a second attachment pattern {smarts!r}; "
                f"the file already declared {found!r}")
        found = smarts
    return found


def cut_attaches_to(cut: Cut, pattern) -> bool:
    """Whether every atom *cut* exposed is one *pattern* matches.

    *pattern* is a compiled RDKit SMARTS query, or ``None`` for a library
    that declared no context, which offers every cut. For a two-point cut
    BOTH exposed atoms must match: a bridge joins two ends and a bridge
    library that fits one of them does not fit the cut.
    """
    from rdkit import Chem

    if pattern is None:
        return True
    keep = Chem.MolFromSmiles(cut.keep)
    if keep is None:
        return False
    anchors = {neighbour.GetIdx()
               for atom in keep.GetAtoms()
               if atom.GetAtomicNum() == 0 and atom.GetAtomMapNum()
               for neighbour in atom.GetNeighbors()}
    if not anchors:
        return False
    matched = {match[0] for match in keep.GetSubstructMatches(pattern)}
    return anchors <= matched
