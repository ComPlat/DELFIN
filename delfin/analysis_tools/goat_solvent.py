"""Which solvent a GOAT conformer ensemble ran in, and its ORCA CPCM name.

Reads the ORCA input belonging to ``<base>.finalensemble.xyz`` and reports
the solvent the GOAT/MLIP step used, translated to a spelling ORCA's CPCM
really accepts.  No solvent named at all means gas phase -- the reader never
falls back to a default liquid.
"""
from __future__ import annotations

import json
import re
import shlex
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from delfin.common.control_validator import ORCA_SOLVENTS
from delfin.dashboard.mlip_preopt import (
    _ALPB_STAND_INS,
    _squash,
    alpb_stand_in,
    xtb_solvent,
)

__all__ = ["GoatSolvent", "GoatSolventError", "find_goat_input", "read_goat_solvent"]

#: Names of ORCA_SOLVENTS that ORCA 6.1.1 refuses as CPCM solvents.  Measured
#: on job 9443670 (ORCA 6.1.1, every name of ORCA_SOLVENTS).  Everything
#: else in ORCA_SOLVENTS is accepted.
_CPCM_REJECTED = frozenset(n.lower() for n in (
    "conductor", "ethyl acetate", "ethanoate", "furan", "furane",
    "octanol(wet)", "wetoctanol", "woctanol", "dce",
))

_MODELS = ("DDCOSMO", "CPCMX", "CPCMC", "ALPB", "CPCM", "SMD")
_KEYWORD_RE = re.compile(
    r"\b(" + "|".join(_MODELS) + r")\b", re.IGNORECASE)
_BLOCK_RE = re.compile(r"^%\s*(\w+)(.*)$")
_ENSEMBLE_RE = re.compile(
    r"^(?P<base>.+?)(?:\.goat\.\d+\.\d+)?\.finalensemble\.xyz$", re.IGNORECASE)
_TRUE = {"true", "yes", "on", "1"}

#: xtb input-string flags that name a solvation model.
_XTB_ARG_MODELS = {
    "--alpb": "ALPB", "--gbsa": "ALPB", "-g": "ALPB",
    "--cosmo": "COSMO", "--cpcmx": "CPCMX",
}
_MLIP_MODELS = {"alpb": "ALPB", "cpcmx": "CPCMX"}


class GoatSolventError(ValueError):
    """The GOAT input names no readable, usable solvent, or is missing."""


@dataclass(frozen=True)
class GoatSolvent:
    """The GOAT solvent decision for one conformer ensemble."""

    input_path: Path
    #: The CPCM name ORCA accepts, or None for gas phase.
    orca_solvent: Optional[str]
    #: 'ALPB(ch2cl2)', 'SMD(water)', 'gas phase' -- as the input spells it.
    goat_solvation: str
    #: 'GOAT input' | 'MLIP provenance record'.
    source: str
    source_file: Path
    #: Why the record was ignored, or a stand-in/GOAT note.  Empty if none.
    note: str = ""


def find_goat_input(ensemble: Path) -> Path:
    """The ORCA input ``<base>.inp`` next to a GOAT ensemble.

    ``X.finalensemble.xyz`` and worker ensembles
    ``X.goat.N.M.finalensemble.xyz`` both belong to ``X.inp`` in the same
    folder -- the base name is matched exactly, never truncated.
    """
    path = Path(ensemble)
    match = _ENSEMBLE_RE.match(path.name)
    if match is None:
        raise GoatSolventError(
            f"{path} is not a GOAT finalensemble file")
    expected = path.parent / f"{match.group('base')}.inp"
    if not expected.is_file():
        raise GoatSolventError(
            f"GOAT input {expected} not found for {path.name}")
    return expected


def _strip_comments(text: str) -> list[str]:
    """Lines with ORCA comments (``#`` to the next ``#`` or line end) dropped."""
    lines = []
    for raw in text.replace("\r\n", "\n").replace("\r", "\n").split("\n"):
        lines.append(re.sub(r"#[^#]*#?", "", raw))
    return lines


def _split_text(text: str) -> tuple[str, dict[str, str]]:
    """(joined ``!`` text, bodies of the ``%xtb``/``%cpcm``/``%method`` blocks).

    A block runs from the ``%name`` line (including what follows the name)
    to a line whose last word is ``end``; one-line blocks are handled.
    """
    lines = _strip_comments(text)
    keywords: list[str] = []
    blocks: dict[str, list[str]] = {}
    index = 0
    while index < len(lines):
        stripped = lines[index].strip()
        index += 1
        if not stripped:
            continue
        if stripped.startswith("!"):
            keywords.append(stripped.lstrip("!").strip())
            continue
        match = _BLOCK_RE.match(stripped)
        if match is None or match.group(1).lower() not in (
                "xtb", "cpcm", "method"):
            continue
        body: list[str] = []
        rest = match.group(2)
        while True:
            words = rest.split()
            if words and words[-1].lower() == "end":
                body.append(" ".join(words[:-1]))
                break
            body.append(rest)
            if index >= len(lines):
                break
            rest = lines[index]
            index += 1
        blocks.setdefault(match.group(1).lower(), []).extend(body)
    return " ".join(keywords), {k: "\n".join(v) for k, v in blocks.items()}


_PAIR_RE = re.compile(r"([A-Za-z_]\w*)(?:\s+(\"[^\"]*\"|'[^']*'|\S+))?")


def _pairs(body: str) -> dict[str, str]:
    """``key value`` pairs of a block body, keys lowercased, values unquoted."""
    out: dict[str, str] = {}
    for m in _PAIR_RE.finditer(body or ""):
        out[m.group(1).lower()] = (m.group(2) or "").strip().strip("\"'")
    return out


def _keyword_findings(keywords: str) -> list[tuple[str, Optional[str]]]:
    """``(model, name or None)`` from the joined ``!`` line text."""
    out: list[tuple[str, Optional[str]]] = []
    i = 0
    while True:
        m = _KEYWORD_RE.search(keywords, i)
        if m is None:
            return out
        model = m.group(1).upper()
        j = m.end()
        while j < len(keywords) and keywords[j].isspace():
            j += 1
        if j < len(keywords) and keywords[j] == "(":
            depth, k = 0, j
            while k < len(keywords):
                if keywords[k] == "(":
                    depth += 1
                elif keywords[k] == ")":
                    depth -= 1
                    if depth == 0:
                        break
                k += 1
            name = keywords[j + 1:k].strip().strip("\"'")
            out.append((model, name or None))
            i = k + 1
        else:
            if model in ("CPCM", "CPCMC"):
                out.append((model, None))
            i = m.end()


def _xtb_findings(body: str) -> list[tuple[str, Optional[str]]]:
    """Findings from a ``%xtb`` block: the switches and ``XTBINPUTSTRING``."""
    pairs = _pairs(body)
    out: list[tuple[str, Optional[str]]] = []
    for switch, key, model in (("doalpb", "alpbsolvent", "ALPB"),
                               ("doddcosmo", "ddcosmosolvent", "DDCOSMO"),
                               ("docpcmx", "cpcmxsolvent", "CPCMX")):
        state = pairs.get(switch)
        if state is not None and state.lower() not in _TRUE:
            continue                      # this model is switched off
        name = pairs.get(key, "")
        if name:
            out.append((model, name))
        elif state is not None:
            out.append((model, None))
        elif key in pairs and not name:
            out.append((model, None))
    cmd = pairs.get("xtbinputstring", "")
    if cmd:
        try:
            tokens = shlex.split(cmd)
        except ValueError:
            tokens = cmd.split()
        for idx, tok in enumerate(tokens):
            flag, sep, value = tok.partition("=")
            model = _XTB_ARG_MODELS.get(flag.lower())
            if model is None:
                continue
            if not sep and idx + 1 < len(tokens):
                value = tokens[idx + 1]
            out.append((model, value.strip().strip("\"'") or None))
    return out


def _cpcm_findings(body: str) -> list[tuple[str, Optional[str]]]:
    """Findings from a ``%cpcm`` block."""
    pairs = _pairs(body)
    out: list[tuple[str, Optional[str]]] = []
    smd_on = pairs.get("smd", "").lower() in _TRUE
    name = pairs.get("smdsolvent", "")
    solvent = pairs.get("solvent", "")
    if smd_on:
        out.append(("SMD", name or solvent or None))
    elif solvent:
        out.append(("CPCM", solvent))
    elif "epsilon" in pairs:
        out.append(("CPCM", None))
    return out


def _mlip_findings(body: str) -> tuple[list[tuple[str, Optional[str]]], Optional[str]]:
    """Findings from ``%method``'s ``Ext_Params --solvent``, and the raw liquid."""
    raw = _pairs(body).get("ext_params")
    if not raw:
        return [], None
    try:
        tokens = shlex.split(raw)
    except ValueError:
        tokens = raw.split()
    liquid: Optional[str] = None
    model = "ALPB"
    for idx, tok in enumerate(tokens):
        if tok == "--solvent" and idx + 1 < len(tokens):
            liquid = tokens[idx + 1]
        elif tok.startswith("--solvent="):
            liquid = tok.split("=", 1)[1]
        elif tok == "--solvent-model" and idx + 1 < len(tokens):
            v = tokens[idx + 1].lower()
            model = _MLIP_MODELS.get(v, v.upper())
        elif tok.startswith("--solvent-model="):
            v = tok.split("=", 1)[1].lower()
            model = _MLIP_MODELS.get(v, v.upper())
    if liquid is not None:
        liquid = liquid.strip().strip("\"'")
        if liquid.lower() in ("", "none"):
            liquid = None
    if not liquid:
        return [], None
    return [(model, liquid)], liquid


_ORCA_INDEX: Optional[dict[str, list[str]]] = None
_REJECTED_SQUASHED = frozenset(_squash(n) for n in _CPCM_REJECTED)
#: The blank-free readable spelling preferred when ORCA accepts it.
_PREFERRED = {
    "ch2cl2": "dichloromethane",
    "chcl3": "chloroform",
    "ether": "diethylether",
    "cs2": "carbondisulfide",
}


def _orca_index() -> dict[str, list[str]]:
    """Squashed name -> the accepted ORCA_SOLVENTS spellings with it."""
    global _ORCA_INDEX
    if _ORCA_INDEX is None:
        idx: dict[str, list[str]] = {}
        for name in ORCA_SOLVENTS:
            if name.lower() in _CPCM_REJECTED:
                continue
            idx.setdefault(_squash(name), []).append(name)
        _ORCA_INDEX = idx
    return _ORCA_INDEX


def _rejected_squashed() -> set[str]:
    """Squashed ORCA_SOLVENTS names that ORCA refuses as CPCM solvents."""
    return {_squash(n) for n in ORCA_SOLVENTS
            if n.lower() in _CPCM_REJECTED or _squash(n) in _REJECTED_SQUASHED}


def _cpcm_name(liquid: str) -> str:
    """The ORCA CPCM name for a liquid name as the input spells it.

    Normalised through :func:`alpb_stand_in`, :func:`xtb_solvent` and
    ``ORCA_SOLVENTS`` (squashed comparison).  Raises
    :class:`GoatSolventError` when no spelling ORCA accepts exists.
    """
    name = str(liquid or "").strip()
    original = name
    pair = alpb_stand_in(name)
    if pair is not None:
        # A stand-in spelling (dce, ...) names the liquid it stands for;
        # that liquid's own ORCA spelling is what CPCM needs.
        name = pair[0]
        keys = {_squash(name)}
        xtb = None
    else:
        keys = {_squash(name)}
        xtb = xtb_solvent(name)
    if xtb:
        keys.add(_squash(xtb))
        from delfin.dashboard import solvents
        label = (solvents.SOLVENTS.get(xtb) or {}).get("label")
        if label:
            keys.add(_squash(label))
    index = _orca_index()
    candidates: list[str] = []
    for key in keys:
        candidates.extend(index.get(key, ()))
    if xtb and _squash(xtb) in _PREFERRED:
        pref = _PREFERRED[_squash(xtb)]
        for cand in candidates:
            if cand.lower() == pref.lower():
                return cand
    if not candidates:
        if keys & _rejected_squashed():
            raise GoatSolventError(
                f"ORCA CPCM has no parameters for solvent {original!r}; "
                f"ORCA's CPCM has no such liquid")
        raise GoatSolventError(f"unknown solvent {original!r}")
    # Prefer a spelling without blanks, then one written as in the input.
    blank_free = [c for c in candidates if " " not in c]
    if blank_free:
        return blank_free[0]
    exact = [c for c in candidates if c.lower() == name.lower()]
    return exact[0] if exact else candidates[0]


def _findings_of(text: str) -> tuple[list[tuple[str, Optional[str]]],
                                      Optional[str], bool]:
    """All findings, the MLIP raw ``--solvent`` liquid, and the ExtOpt flag."""
    keywords, blocks = _split_text(text)
    findings = _keyword_findings(keywords)
    findings.extend(_xtb_findings(blocks.get("xtb", "")))
    findings.extend(_cpcm_findings(blocks.get("cpcm", "")))
    mlip, mlip_liquid = _mlip_findings(blocks.get("method", ""))
    findings.extend(mlip)
    ext = bool(re.search(r"\bextopt\b", keywords, re.IGNORECASE))
    if not ext:
        ext = "progext" in _pairs(blocks.get("method", ""))
    return findings, mlip_liquid, ext


def _read_provenance(record: Path) -> Optional[dict]:
    """The ``solvent`` mapping of a provenance record, or None if unreadable."""
    try:
        data = json.loads(record.read_text())
    except (OSError, ValueError):
        return None
    if not isinstance(data, dict):
        return None
    solvent = data.get("solvent")
    return solvent if isinstance(solvent, dict) else None


def read_goat_solvent(ensemble: Path) -> GoatSolvent:
    """The solvent a GOAT conformer ensemble ran in, with provenance."""
    inp = find_goat_input(ensemble)
    text = inp.read_text(encoding="utf-8", errors="replace")
    findings, mlip_liquid, is_mlip = _findings_of(text)
    named = [(m, n) for m, n in findings if n]
    unnamed = [m for m, n in findings if not n]

    resolved: list[tuple[str, str, str]] = []     # (model, spelled name, cpcm)
    for model, name in named:
        resolved.append((model, name, _cpcm_name(name)))
    if not resolved:
        if unnamed:
            raise GoatSolventError(
                f"{inp}: solvent switched on ({unnamed[0]}) but no solvent "
                f"name could be read")
        winner, note = _mlip_record(inp, is_mlip, mlip_liquid, "gas phase")
        if winner is not None:
            return winner
        return GoatSolvent(inp, None, "gas phase", "GOAT input", inp, note)

    distinct = sorted({cpcm for _, _, cpcm in resolved}, key=str.lower)
    if len(distinct) > 1:
        raise GoatSolventError(
            f"{inp}: two different solvents named: {', '.join(distinct)}")
    model, spelled, cpcm = resolved[0]
    goat_solvation = f"{model}({spelled})"

    winner, note = _mlip_record(inp, is_mlip, mlip_liquid, goat_solvation)
    if winner is not None:
        return winner
    if not note and is_mlip:
        note = _stand_in_note(spelled, cpcm)
    return GoatSolvent(inp, cpcm, goat_solvation, "GOAT input", inp, note)


def _mlip_record(inp: Path, is_mlip: bool, mlip_liquid: Optional[str],
                 goat_solvation: str) -> tuple[Optional[GoatSolvent], str]:
    """``(winner, note)`` from ``mlip_method_provenance.json``, if it applies.

    The record wins only for an MLIP (ExtOpt) input and only when its
    ``xtb_solvent`` equals the input's ``--solvent`` (both None counts as
    equal); then its ``orca`` solvent is the single points' solvent.  When
    it does not match, or cannot be read, ``winner`` is None and ``note``
    says the record was ignored.
    """
    if not is_mlip:
        return None, ""
    record = inp.parent / "mlip_method_provenance.json"
    if not record.is_file():
        return None, ""
    rec = _read_provenance(record)
    if rec is None:
        return None, (f"MLIP provenance record {record.name} unreadable; the "
                      f"input's solvent {goat_solvation} is used")
    rec_xtb = rec.get("xtb_solvent")
    same = (rec_xtb is None and mlip_liquid is None) or (
        _squash(rec_xtb or "") == _squash(mlip_liquid or ""))
    if not same:
        return None, (
            f"MLIP provenance record ignored: it names xtb solvent "
            f"{rec_xtb!r}, the input's --solvent is {mlip_liquid!r}; the "
            f"input's solvent {goat_solvation} is used")
    rec_orca = rec.get("orca")
    orca = _cpcm_name(rec_orca) if rec_orca else None
    stand = rec.get("stand_in")
    really = (f"GOAT ran {goat_solvation}"
              + (f" ({stand})" if stand else ""))
    lead = (f"MLIP provenance record: {really}; the single points use "
            f"CPCM({orca})" if orca else
            f"MLIP provenance record: {really}")
    return GoatSolvent(inp, orca, goat_solvation,
                       "MLIP provenance record", record, lead), ""


def _stand_in_note(spelled: str, cpcm: str) -> str:
    """Note when the input names the stand-in ALPB uses for another liquid."""
    values = {_squash(v[1]): v[0] for v in _ALPB_STAND_INS.values()}
    key = _squash(spelled)
    if key not in values:
        return ""
    return (
        f"the input names {spelled}; DELFIN also uses it in place of "
        f"{values[key]}, which ALPB lacks; the single points use {cpcm} as "
        f"the input says")
