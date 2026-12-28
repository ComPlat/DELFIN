"""String mutation: the SELFIES level of the three the package offers.

Three levels of edit reach a molecule -- STRING edits, fragment edits
(:mod:``delfin.chemdarwin.fragments``), reaction edits
(:mod:``delfin.chemdarwin.rules``) -- and this is the first. A SELFIES string
(Krenn, Haese, Nigam, Friederich, Aspuru-Guzik, *Mach. Learn.: Sci.
Technol.* 1, 045024 (2020)) decodes to a valid molecule for EVERY token
sequence, so a random edit of the string is a random molecule rather than a
parse error. The edit set here -- replace, insert, delete one token -- is
the one STONED published (Nigam, Pollice, Krenn, dos Passos Gomes,
Aspuru-Guzik, *Chem. Sci.* 12, 7079 (2021)), implemented from the paper:
the authors' repository carries no licence file (see
``docs/design/chemdarwin-licence-audit.md``), so no line of it is used here.

WHAT THIS LEVEL IS GOOD FOR, measured before it was offered. On
4-dimethylamino-4'-nitrostilbene (2026-12-26), 300 random single-token
edits give 189 distinct molecules, and among them are dearomatised rings,
alkyl iodides and carbenium ions -- valid molecules, and not chromophores.
Restricting the alphabet to the parent's own tokens does not fix it (146
distinct, same kinds). The level is therefore WIDE, not SAFE: what makes it
usable is the caller's constraint (:class:``delfin.chemdarwin.space.Gate``),
which refuses a product that loses the substructure the caller named. A
space that wants only sensible chromophores uses the fragment level; a
space that wants to leave the neighbourhood the rules can reach uses this
one, with the core protected.

The ``selfies`` package (aspuru-guzik-group/selfies, Apache-2.0, reviewed in
the licence audit) is neither shipped nor installed by DELFIN: the import is
guarded and an absent package is refused by name.
"""
from __future__ import annotations

import importlib.util
import random
from collections.abc import Sequence

__all__ = ["ALPHABET_KINDS", "EDIT_KINDS", "alphabet_for", "mutate",
           "selfies_importable", "selfies_version", "tokens_of"]

#: The edits one mutation makes, as published: a token replaced by another,
#: a token inserted, a token deleted. Nothing here is specific to a
#: property, and nothing is weighted: the caller's RNG draws uniformly, so
#: two runs with the same seed are the same space.
EDIT_KINDS = ("replace", "insert", "delete")

#: Where the tokens an edit may introduce come from.
#:
#: ``robust`` is the SELFIES grammar's own always-decodable alphabet, which
#: is what STONED draws from; it reaches elements the parent does not have.
#: ``parent`` draws only from the tokens the parent molecule is written
#: with, which keeps the element set and still rearranges the skeleton.
#: Neither is safe by itself (see the module docstring).
ALPHABET_KINDS = {
    "robust": "every token the SELFIES grammar can always decode",
    "parent": "only the tokens the parent molecule is written with",
}


def selfies_importable() -> bool:
    """Whether the guarded ``import selfies`` works in this environment."""
    try:
        return importlib.util.find_spec("selfies") is not None
    except (ImportError, ValueError):
        return False


def selfies_version() -> str:
    """The installed package's version, for the record, or the empty string.

    Read from the installed distribution's metadata, not from the module's
    ``__version__`` attribute: selfies 2.2.0 still reports 2.1.1 there, and a
    record that names the wrong version is worse than one that names none.
    """
    try:
        from importlib.metadata import PackageNotFoundError, version
        return version("selfies")
    except PackageNotFoundError:
        return ""
    except Exception:
        return ""


def tokens_of(smiles: str) -> tuple[str, ...]:
    """The SELFIES tokens of *smiles*, in order.

    Raises:
        ValueError: the molecule cannot be written as SELFIES, with the
            upstream reason. A seed that cannot be encoded is a refusal
            this source names, not an empty proposal.
    """
    import selfies as sf

    try:
        return tuple(sf.split_selfies(sf.encoder(smiles)))
    except Exception as exc:  # selfies raises its own EncoderError
        raise ValueError(f"{smiles!r} cannot be written as SELFIES: "
                         f"{exc}") from exc


def alphabet_for(kind: str, tokens: Sequence[str]) -> tuple[str, ...]:
    """The tokens an edit may introduce, sorted so a seed is reproducible.

    Raises:
        KeyError: a kind that is not in :data:``ALPHABET_KINDS``.
    """
    import selfies as sf

    if kind not in ALPHABET_KINDS:
        raise KeyError(f"no SELFIES alphabet {kind!r}; available: "
                       f"{sorted(ALPHABET_KINDS)}")
    if kind == "parent":
        return tuple(sorted(set(tokens)))
    return tuple(sorted(sf.get_semantic_robust_alphabet()))


def mutate(smiles: str, rng: random.Random, *, alphabet_kind: str = "parent",
           edits: int = 1) -> tuple[str | None, str]:
    """One mutant of *smiles*, and the edits that made it.

    Returns the decoded SMILES and a rule naming every edit, or None and
    the reason. The rule names the POSITION and the tokens, which is what a
    reader needs to repeat the edit by hand, as in
    "selfies: replace @7 [C] -> [N]".

    Deletion is refused on a one-token string (there would be no molecule
    left), and a mutant that decodes back to the parent is returned as the
    parent -- the caller counts it as nothing new, which is the same
    reading the other levels have for an identity edit.
    """
    import selfies as sf

    tokens = list(tokens_of(smiles))
    alphabet = alphabet_for(alphabet_kind, tokens)
    if not alphabet:
        return None, f"{smiles!r} has no tokens to draw from"
    notes: list[str] = []
    for _ in range(max(1, int(edits))):
        kinds = [k for k in EDIT_KINDS
                 if not (k == "delete" and len(tokens) < 2)]
        kind = rng.choice(kinds)
        if kind == "delete":
            index = rng.randrange(len(tokens))
            notes.append(f"delete @{index} {tokens[index]}")
            tokens.pop(index)
        elif kind == "insert":
            index = rng.randrange(len(tokens) + 1)
            token = rng.choice(alphabet)
            notes.append(f"insert @{index} {token}")
            tokens.insert(index, token)
        else:
            index = rng.randrange(len(tokens))
            token = rng.choice(alphabet)
            notes.append(f"replace @{index} {tokens[index]} -> {token}")
            tokens[index] = token
    rule = "selfies: " + "; ".join(notes)
    try:
        product = sf.decoder("".join(tokens))
    except Exception as exc:  # selfies raises its own DecoderError
        return None, f"{rule} does not decode: {exc}"
    if not product:
        return None, f"{rule} decodes to nothing"
    return product, rule
