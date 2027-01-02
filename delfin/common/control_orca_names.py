"""CONTROL values ORCA 6.1 would not know: notes, never refusals.

DELFIN writes the values of these CONTROL keys into its ORCA inputs as
they stand: ``functional`` and ``qmmm_option`` as one word of the ``!``
line, ``geom_opt``, ``geom_opt_OCCUPIER``, ``deltaSCF_keywords``,
``phosp_keywords`` and ``fluor_keywords`` as words of it (delfin/xyz_io.py
_build_bang_line, delfin/esd_input_generator.py), ``addition_S0`` as input
text after the blocks, and ``TDDFT_additions`` as options of ``%tddft``
(delfin/common/tddft_settings.py).  The pre-start input check
(delfin/common/orca_input_precheck.py) reads the finished input; these
notes ask the same catalog (delfin.common.orca_input_checks: the OPI
keyword and block catalog, ORCA's parser words, the manual's gap lists)
about the CONTROL before an input is written, and name the key that holds
the word.  One more note is measured rather than catalogued: a solvent
ORCA 6.1.1 refuses (with CPCM and SMD) although the catalog lists it.

The keys with a closed value list (disp_corr, ri_jkx, aux_jk, the basis
keys, relativity, initial_guess, freq_type, solvent, ...) are not asked
here: the validator refuses what is not on its list, and every entry on
those lists is a name the catalog knows, but for the solvents ORCA 6.1.1
refuses (noted below; tests/test_control_validator_reads_the_orca_catalog.py
holds both sides together).

A note is a warning only.  A word the catalog does not know may still be
one ORCA reads (the catalog lists what OPI 2.0.0 models plus what ORCA's
parser was measured to accept), so a job is never refused over it -- the
same policy that has always let any functional name through.
"""
from __future__ import annotations

from typing import Any, List, Mapping

#: Keys whose value is one word of the ``!`` line, written as given.
ONE_WORD_KEYS = ("functional", "qmmm_option")

#: Keys whose value is a run of ``!``-line words, written as given.  The
#: first word of geom_opt is checked by the validator (OPT, OPTTS, ...);
#: the words after it are the user's.
WORD_RUN_KEYS = ("geom_opt", "geom_opt_OCCUPIER", "deltaSCF_keywords",
                 "phosp_keywords", "fluor_keywords")

#: Keys whose value is ORCA input text written into the input as it stands.
INPUT_TEXT_KEYS = ("addition_S0",)

#: Most notes one CONTROL gets "Did you mean" suggestions for (each is a
#: fuzzy match against ~1,400 catalog words).
_MAX_SUGGESTIONS = 5


def _as_written(value: Any) -> str:
    """A CONTROL value as the input writers see it: a comma-split list joined back."""
    if isinstance(value, (list, tuple)):
        return ",".join(str(v).strip() for v in value)
    return "" if value is None else str(value).strip()


#: Functionals of DELFIN's list that ORCA 6.1.1 reads only in the LibXC form
#: (the manual's Table 3.12; each one run through ORCA 6.1.1 both ways: the
#: bare keyword stops it, LibXC(<name>) runs).
LIBXC_ONLY_FUNCTIONALS = frozenset({"scan", "mn15", "mn15l"})


def _closest_functional(word: str) -> str:
    """The catalog functional of DELFIN's list closest to ``word``, in the catalog's spelling."""
    from delfin.common.control_validator import ORCA_FUNCTIONALS
    from delfin.common.orca_input_checks import _closest
    from delfin.orca_knowledge import _keywords

    kws, _solvents, aliases, _blocks = _keywords()
    pool = sorted({f.lower() for f in ORCA_FUNCTIONALS} & (kws | set(aliases)))
    return _closest(pool, word)


def _unknown_word_note(key: str, value: str, word: str, suggest: bool) -> str:
    """One note on a word the catalog does not know; suggestions in the catalog's spelling."""
    from delfin.common.orca_input_checks import closest_orca_keyword

    low = word.lower()
    head = (f"{key}={value}: {word} is not a keyword ORCA 6.1 knows (the catalog of the "
            f"pre-start input check); ORCA stops on an unknown keyword.")
    if key == "functional":
        if low in LIBXC_ONLY_FUNCTIONALS:
            return (f"{key}={value}: ORCA 6.1.1 does not read {word} as a keyword and stops; "
                    f"write functional=LibXC({word}), which it reads (manual Table 3.12).")
        from delfin.common.control_validator import _FUNCTIONALS_LOWER
        if low in _FUNCTIONALS_LOWER:
            return (f"{key}={value}: ORCA 6.1.1 does not read {word} as a keyword and stops; "
                    f"the manual names no simple keyword for it: define it in the %method "
                    f"block (manual section 3.3.6, LibXC Functional Library) or choose "
                    f"another functional.")
        close = _closest_functional(word) if suggest else ""
    else:
        close = closest_orca_keyword(word) if suggest else ""
    hint = f" Did you mean {close}?" if close and close.lower() != low else ""
    return head + hint


def orca_name_notes(config: Mapping[str, Any]) -> List[str]:
    """Every word a CONTROL would hand ORCA that the catalog does not know, one note each.

    Empty when the catalog cannot be read: nothing can be called unknown then.
    """
    from delfin.common import orca_input_checks as checks
    from delfin.common.control_advisory_keys import inert_keys

    if not checks.catalog_is_readable():
        return []
    inert = inert_keys(config)
    config = {k: v for k, v in config.items() if k not in inert}
    notes: List[str] = []
    suggestions = _MAX_SUGGESTIONS

    def _note_unknown(key: str, value: str, word: str) -> None:
        nonlocal suggestions
        if checks.known_orca_keyword(word):
            return
        notes.append(_unknown_word_note(key, value, word, suggestions > 0))
        suggestions -= 1

    for key in ONE_WORD_KEYS:
        value = _as_written(config.get(key))
        if value and value.lower() not in ("none", "no"):
            _note_unknown(key, value, value)
    for key in WORD_RUN_KEYS:
        value = _as_written(config.get(key))
        words = value.split()
        if key.startswith("geom_opt"):
            words = words[1:]
        for word in words:
            _note_unknown(key, value, word)
    for key in INPUT_TEXT_KEYS:
        value = _as_written(config.get(key))
        if value:
            for issue in checks.check_keyword_line(value) + checks.check_blocks(value):
                notes.append(f"{key}: {issue.message} {issue.suggestion}".strip())
    notes.extend(_tddft_addition_notes(config.get("TDDFT_additions")))
    notes.extend(_refused_solvent_notes(config))
    return list(dict.fromkeys(notes))


def _refused_solvent_notes(config: Mapping[str, Any]) -> List[str]:
    """A solvent of DELFIN's list that ORCA 6.1.1 was measured to refuse, with CPCM and with SMD.

    DELFIN's list (and the catalog) carry a few names ORCA 6.1.1 stops on
    ("UNRECOGNIZED OR DUPLICATED KEYWORD"): orca_input_checks.
    ORCA_REFUSED_SOLVENTS.  The validator keeps accepting them -- a CONTROL
    that validated still validates -- and says the run would stop at its
    first ORCA job.
    """
    from delfin.common.orca_input_checks import ORCA_REFUSED_SOLVENTS

    model = _as_written(config.get("implicit_solvation_model")).upper()
    solvent = _as_written(config.get("solvent"))
    if model not in ("CPCM", "C-PCM", "SMD") or not solvent:
        return []
    if solvent.strip().lower() not in ORCA_REFUSED_SOLVENTS:
        return []
    shown = "CPCM" if model == "C-PCM" else model
    return [f"solvent={solvent} with implicit_solvation_model={shown}: ORCA 6.1.1 does not know "
            f"{solvent} as a solvent (measured, with CPCM and with SMD) and the run would stop "
            f"at its first ORCA job; write another spelling of it from the ORCA 6.1 manual's "
            f"Table 2.56."]


def _tddft_addition_notes(value: Any) -> List[str]:
    """TDDFT_additions options the catalog's %tddft model does not list."""
    from delfin.common.orca_input_checks import known_block_options

    text = _as_written(value)
    known = known_block_options("tddft") if text else None
    if not known:
        return []
    notes = []
    for line in text.replace("\n", ";").split(";"):
        option = line.strip().split("=", 1)[0].split()
        if option and option[0].split("[", 1)[0].lower() not in known:
            notes.append(f"TDDFT_additions: {option[0]} is not a %tddft option ORCA 6.1 lists "
                         "(the catalog of the pre-start input check); check Table 5.8 of the "
                         "ORCA 6.1 manual.")
    return notes


__all__ = ["orca_name_notes", "ONE_WORD_KEYS", "WORD_RUN_KEYS", "INPUT_TEXT_KEYS",
           "LIBXC_ONLY_FUNCTIONALS"]
