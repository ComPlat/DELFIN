"""Where OCCUPIER_sequence_source=dcount gets the parent d count, and how its candidates are kept.

OCCUPIER_sequence_source=fixed (the default) never reaches this module: every
caller asks :func:`dcount_mode` first, so a run without the key writes the same
inputs, names and OCCUPIER.txt as before.

The parent d count is read once per run, from the SMILES only -- the CONTROL
``SMILES=`` or a SMILES in the input file -- by DELFIN's bond cut
(``delfin/manta/_oxidation_state._ox_cut_full``) with the CONTROL charge as the
total charge, or from ``OCCUPIER_metal_oxidation_state`` when the user states
it.  Start coordinates alone never give a d count: DELFIN's xyz-to-SMILES
assigned the ligand charges so that the d count from coordinates agreed with
the SMILES in 57 of 158 archived runs.  The result is recorded in the run
folder (``.delfin_occ_dcount_parent.json``) so that every stage, also one run
from its own folder, reads the same parent.

Every way this can fail ends in today's fixed sequence with the reason in the
log and in OCCUPIER.txt: no SMILES, several metals, a bond cut that cannot
read the SMILES, an oxidation state outside the window of
``PLAUSIBLE_OXIDATION_STATES``, an electron parity the d count cannot give.

Smart recalc: d-count candidates carry indices that name the configuration
(``candidate_index``), so their files never shift and never meet the fixed
sequence's ``input<1..99>``.  :func:`adopt_finished_candidate` takes over a
calculation the fixed sequence already finished when its input says the same,
and :func:`keep_output_aside` moves a finished output out of the way before a
configuration is computed again, so nothing finished is overwritten.
"""
from __future__ import annotations

import json
import logging
import os
import re
import shutil
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from delfin.occupier_dcount import (
    DCOUNT_INDEX_MIN,
    dcount_candidates,
    is_dcount_sequence,
    parse_oxidation_state,
    plausible_oxidation_state,
)

logger = logging.getLogger(__name__)

SOURCE_KEY = "OCCUPIER_sequence_source"
OXIDATION_STATE_KEY = "OCCUPIER_metal_oxidation_state"
RECORD_NAME = ".delfin_occ_dcount_parent.json"
_CONFIG_KEY = "_occupier_dcount_parent"
_ROMAN = ["0", "I", "II", "III", "IV", "V", "VI", "VII", "VIII"]
_NOTED: set = set()


def dcount_mode(config: Optional[Dict[str, Any]]) -> bool:
    """Whether the CONTROL asks for d-count candidates (OCCUPIER_sequence_source=dcount)."""
    return str((config or {}).get(SOURCE_KEY, "fixed") or "fixed").strip().lower() == "dcount"


# ----------------------------------------------------------------- the parent

def _one_smiles_in_file(path: Path) -> str:
    """The SMILES a geometry input file holds (one token on one line), else ""."""
    try:
        text = path.read_text(encoding="utf-8", errors="ignore")
    except OSError:
        return ""
    lines = [x.strip() for x in text.splitlines() if x.strip() and not x.strip().startswith("#")]
    if len(lines) != 1 or len(lines[0].split()) != 1 or len(lines[0]) < 2:
        return ""
    return lines[0]


def parent_smiles(config: Dict[str, Any], root: Optional[Path] = None) -> Tuple[str, str]:
    """(SMILES, where it came from) of the parent structure, or ("", "")."""
    smiles = str(config.get("SMILES") or "").strip()
    if smiles and not (smiles.startswith("[") and smiles.endswith("]") and "|" in smiles):
        return smiles, "CONTROL SMILES"
    for key in ("input_file_original", "input_file"):
        entry = str(config.get(key) or "").strip()
        if not entry:
            continue
        path = Path(entry)
        if not path.is_absolute() and root is not None:
            path = Path(root) / path
        found = _one_smiles_in_file(path)
        if found:
            return found, "SMILES in the input file"
    return "", ""


def _parent_mol(smiles: str):
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        mol = Chem.MolFromSmiles(smiles, sanitize=False)
        if mol is not None:
            try:
                Chem.SanitizeMol(mol, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
            except Exception:  # noqa: BLE001 - the cut works on the graph as written
                pass
    return mol


def parent_from_smiles(smiles: str, charge: Optional[int], oxidation_state: Any = None,
                       smiles_source: str = "SMILES") -> Dict[str, Any]:
    """The parent metal, its oxidation state and d count, or a status saying why not.

    ``oxidation_state`` (OCCUPIER_metal_oxidation_state) replaces the bond cut
    and is not filtered by the plausibility window.
    """
    from delfin.manta._oxidation_state import _OX_GROUP, _ox_cut_full

    def _no(status: str, reason: str, **extra) -> Dict[str, Any]:
        return {"status": status, "reason": reason, **extra}

    try:
        stated = parse_oxidation_state(oxidation_state)
    except ValueError as exc:
        return _no("override_invalid", f"{OXIDATION_STATE_KEY}={oxidation_state!r} is not {exc}")
    if not smiles:
        return _no("no_smiles", "no SMILES (CONTROL SMILES= or a SMILES in the input file); "
                                "the d count is not read from coordinates")
    try:
        mol = _parent_mol(smiles)
    except Exception:  # noqa: BLE001
        mol = None
    if mol is None:
        return _no("smiles_unreadable", "the SMILES could not be read")
    metals = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() in _OX_GROUP]
    if not metals:
        return _no("no_d_metal", "no d-block metal in the SMILES")
    metal = mol.GetAtomWithIdx(metals[0]).GetSymbol()
    if len(metals) > 1:
        return _no("multinuclear", f"{len(metals)} d-block metals: multinuclear complexes keep the "
                                   "fixed sequence", metal=metal, n_metals=len(metals))
    group = _OX_GROUP[metal]
    if stated is not None:
        d = group - stated
        if not 0 <= d <= 10:
            return _no("override_invalid", f"{metal}({_ROMAN[stated]}) gives d{d}", metal=metal, n_metals=1)
        return {"status": "ok", "reason": "", "metal": metal, "n_metals": 1, "os": stated, "d": d,
                "source": OXIDATION_STATE_KEY}
    try:
        cut = _ox_cut_full(mol, metals[0])
    except Exception:  # noqa: BLE001
        cut = None
    if cut is None:
        return _no("cut_none", f"the oxidation state of {metal} cannot be read from the SMILES "
                               "(hapto, nitrosyl or an unreadable valence)", metal=metal, n_metals=1)
    total = int(sum(a.GetFormalCharge() for a in mol.GetAtoms()))
    os_ = int(cut[0]) + ((int(charge) - total) if charge is not None else 0)
    d = group - os_
    if not 0 <= os_ <= 8 or not 0 <= d <= 10:
        return _no("os_out_of_range", f"{metal} at oxidation state {os_:+d} is impossible",
                   metal=metal, n_metals=1)
    if not plausible_oxidation_state(metal, os_):
        return _no("implausible", f"{metal}({_ROMAN[os_]}) d{d} read from the {smiles_source} lies outside "
                                  f"the plausible window; set {OXIDATION_STATE_KEY} if it is meant",
                   metal=metal, n_metals=1, os=os_, d=d)
    return {"status": "ok", "reason": "", "metal": metal, "n_metals": 1, "os": os_, "d": d,
            "source": smiles_source}


def record_parent(config: Dict[str, Any], root: Path) -> Optional[Dict[str, Any]]:
    """Read the parent d count of this run once and record it in the run folder (dcount mode only)."""
    if not dcount_mode(config):
        return None
    root = Path(root)
    smiles, where = parent_smiles(config, root)
    try:
        charge = int(str(config.get("charge", 0)).strip() or 0)
    except ValueError:
        charge = None
    try:
        info = parent_from_smiles(smiles, charge, config.get(OXIDATION_STATE_KEY), where or "SMILES")
    except Exception as exc:  # noqa: BLE001 - RDKit missing or broken: the fixed sequence
        info = {"status": "error", "reason": f"the d count could not be read ({exc})"}
    config[_CONFIG_KEY] = info
    try:
        (root / RECORD_NAME).write_text(json.dumps(info, sort_keys=True, indent=1) + "\n", encoding="utf-8")
    except OSError as exc:
        logger.warning("OCCUPIER d count: could not record the parent in %s: %s", root, exc)
    if info.get("status") == "ok":
        logger.info("OCCUPIER sequence source dcount: parent %s(%s) d%s (%s)", info["metal"],
                    _ROMAN[info["os"]], info["d"], info["source"])
    else:
        logger.warning("OCCUPIER sequence source dcount: fixed sequence for every stage: %s", info.get("reason"))
    return info


def attach_parent_record(config: Dict[str, Any], folder: Path) -> None:
    """Give a stage's config the parent recorded in its folder or the run folder above (dcount mode only)."""
    if not dcount_mode(config) or isinstance(config.get(_CONFIG_KEY), dict):
        return
    for place in (Path(folder), Path(folder).parent):
        record = place / RECORD_NAME
        if record.is_file():
            try:
                config[_CONFIG_KEY] = json.loads(record.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                pass
            return


def load_parent(config: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """The recorded parent: from the run's config, else from the record in this folder or the one above."""
    info = config.get(_CONFIG_KEY)
    if isinstance(info, dict):
        return info
    places: List[Path] = [Path.cwd(), Path.cwd().parent]
    root = os.environ.get("DELFIN_OCC_ROOT")
    if root:
        places.insert(0, Path(root))
    for place in places:
        record = place / RECORD_NAME
        if record.is_file():
            try:
                return json.loads(record.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                return None
    return None


# ---------------------------------------------------------------- the sequence

def dcount_resolution(config: Dict[str, Any], delta: int,
                      parity_hint: Optional[str] = None) -> Tuple[Optional[List[Dict[str, Any]]], str]:
    """(d-count sequence, note) for the stage ``delta`` electrons from the parent, or (None, reason)."""
    info = load_parent(config)
    if info is None:
        return None, "the parent d count was not recorded (OCCUPIER started outside the pipeline)"
    if info.get("status") != "ok":
        return None, str(info.get("reason") or info.get("status"))
    electrons_even = None
    if parity_hint:
        electrons_even = str(parity_hint).lower().startswith("even")
    result = dcount_candidates(d_parent=int(info["d"]), delta=int(delta), metal=str(info["metal"]),
                               n_metals=int(info.get("n_metals", 1)), electrons_even=electrons_even,
                               ligand_radical_pairs=True)
    if result.sequence is None:
        return None, result.reason
    note = (f"d count: parent {info['metal']}({_ROMAN[int(info['os'])]}) d{info['d']} from the "
            f"{info['source']}; charge {int(delta):+d}; {len(result.sequence)} candidates, metal- "
            f"and ligand-centred")
    return result.sequence, note


def dcount_bundle(config: Dict[str, Any], delta: int, fixed_bundle: Dict[str, Any],
                  parity_hint: Optional[str] = None) -> Tuple[Optional[Dict[str, Any]], str]:
    """The fixed bundle with the d-count sequence in place of its parity's list, or (None, reason)."""
    sequence, note = dcount_resolution(config, delta, parity_hint)
    if sequence is None:
        key = (delta, note)
        if key not in _NOTED:
            _NOTED.add(key)
            logger.warning("OCCUPIER sequence source dcount, charge %+d: fixed sequence (%s)", delta, note)
        return None, note
    if parity_hint:
        seq_key = "even_seq" if str(parity_hint).lower().startswith("even") else "odd_seq"
    else:
        info = load_parent(config) or {}
        seq_key = "even_seq" if (int(info.get("d", 0)) + int(delta)) % 2 == 0 else "odd_seq"
    bundle = {k: v for k, v in (fixed_bundle or {}).items() if k != "initial_sequence"}
    bundle[seq_key] = sequence
    return bundle, note


def sequence_note(config: Dict[str, Any], delta: int, sequence, is_even: Optional[bool]) -> str:
    """The OCCUPIER.txt line naming the sequence source; "" outside dcount mode."""
    if not dcount_mode(config):
        return ""
    parity = None if is_even is None else ("even" if is_even else "odd")
    found, text = dcount_resolution(config, delta, parity)
    if is_dcount_sequence(sequence) and found is not None:
        return f"Sequence source: {text}"
    return f"Sequence source: fixed sequence (OCCUPIER_sequence_source=dcount fell back: {text})"


# --------------------------------------------------------------- smart recalc

def _candidate_files(idx: int) -> Tuple[str, str, str, str]:
    stem = "input" if idx == 1 else f"input{idx}"
    return f"{stem}.inp", ("output.out" if idx == 1 else f"output{idx}.out"), f"{stem}.xyz", f"{stem}.gbw"


_GBW_NAME = re.compile(r"input\d*\.gbw")


def _input_as_compared(inp: Path) -> Optional[List[str]]:
    """The job text of an input without cores, memory and the orbital file's own name."""
    from delfin.smart_recalc import _job_text
    try:
        text = inp.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    return [_GBW_NAME.sub("input<i>.gbw", line) for line in _job_text(text)]


def keep_output_aside(inp_path: Path, out_path: Path) -> Optional[Path]:
    """Move a finished output aside (``<out>.before-rerun``) before its configuration runs again."""
    from delfin.cli_recalc import _keep_output_before_rerun
    return _keep_output_before_rerun(Path(inp_path), Path(out_path), None)


def adopt_finished_candidate(folder: Path, idx: int) -> Optional[int]:
    """Take over a finished calculation of the same input that another index already holds.

    ``input<idx>.inp`` has just been written for d-count candidate ``idx``.
    Another finished ``input<j>.inp`` (the fixed sequence's, typically) whose
    output was produced by it and whose input says the same (cores, memory and
    the orbital file's name aside) is the same calculation: its output,
    geometry and orbitals are linked (copied where a link is impossible) to
    the names of ``idx`` and the fingerprint is written.  Nothing of ``j`` is
    changed.  Returns ``j``, or None when no calculation matches.
    """
    from delfin import smart_recalc

    folder = Path(folder)
    inp_name, out_name, xyz_name, gbw_name = _candidate_files(idx)
    inp = folder / inp_name
    wanted = _input_as_compared(inp)
    if not wanted:
        return None
    out = folder / out_name
    if smart_recalc.outputs_complete(inp, out):
        return None  # its own finished output; the fingerprint decides
    for other in sorted(folder.glob("input*.inp")):
        match = re.fullmatch(r"input(\d*)\.inp", other.name)
        if not match:
            continue
        j = int(match.group(1) or 1)
        if j == idx:
            continue
        o_inp, o_out, o_xyz, o_gbw = (folder / n for n in _candidate_files(j))
        if not smart_recalc.outputs_complete(o_inp, o_out):
            continue
        if smart_recalc.output_matches_input(o_inp, o_out) is False:
            continue
        if _input_as_compared(o_inp) != wanted:
            continue
        for src, dst in ((o_out, out), (o_xyz, folder / xyz_name), (o_gbw, folder / gbw_name)):
            if not src.exists():
                continue
            if dst.exists():  # left by an unfinished attempt of this candidate: kept, not overwritten
                dst.replace(dst.with_name(dst.name + ".before-adopt"))
            try:
                os.link(src, dst)
            except OSError:
                shutil.copy2(src, dst)
        smart_recalc.store_fingerprint(inp)
        logger.info("[%s] d-count candidate %d: the finished calculation %s says the same; taken over",
                    folder.name, idx, o_inp.name)
        return j
    return None


__all__ = [
    "DCOUNT_INDEX_MIN", "OXIDATION_STATE_KEY", "RECORD_NAME", "SOURCE_KEY", "adopt_finished_candidate",
    "dcount_bundle", "dcount_mode", "dcount_resolution", "keep_output_aside", "load_parent",
    "parent_from_smiles", "parent_smiles", "record_parent", "sequence_note",
]
