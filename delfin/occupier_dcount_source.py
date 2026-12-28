"""Where OCCUPIER_candidates=dcount gets the parent d count, and how its candidates are kept.

OCCUPIER_candidates=auto or manually (auto is the default) never reaches this module: every
caller asks :func:`dcount_mode` first, so a run without the key writes the same
inputs, names and OCCUPIER.txt as before.

The parent d count is read once per run, from the SMILES only -- the CONTROL
``SMILES=`` or a SMILES in the input file -- by DELFIN's bond cut
(``delfin/manta/_oxidation_state._ox_cut_full``) with the CONTROL charge as the
total charge, or from ``metal_oxidation_state`` when the user states
it.  Start coordinates alone never give a d count: DELFIN's xyz-to-SMILES
assigned the ligand charges so that the d count from coordinates agreed with
the SMILES in 57 of 158 archived runs.  With a stated oxidation state and no
SMILES the metal is taken from the start geometry's element list.  The result
is recorded in the run folder (``.delfin_occ_dcount_parent.json``) together
with what it was read from (SMILES, charge, stated oxidation state) and the
folder it belongs to: a stage uses it only in that run and only while its
CONTROL still says the same; a caller whose record cannot be written keeps
the fixed sequence (and never removes a record another stage wrote).

Every way this can fail ends in today's fixed sequence with the reason in the
log and in OCCUPIER.txt: no SMILES, several metals, a bond cut that cannot
read the SMILES, an oxidation state outside the window of
``PLAUSIBLE_OXIDATION_STATES``, an electron parity the d count cannot give.

Smart recalc: d-count candidates carry indices that name the configuration
(``candidate_index``), so their files never shift and never meet the fixed
sequence's ``input<1..99>``.  :func:`adopt_finished_candidate` takes over a
calculation the fixed sequence already finished when its input says the same
(by copying it -- never a hard link ORCA could truncate through),
and :func:`keep_output_aside` moves a finished output out of the way before a
configuration is computed again, so nothing finished is overwritten.
"""
from __future__ import annotations

import json
import logging
import os
import re
import shutil
import threading
import uuid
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

SOURCE_KEY = "OCCUPIER_candidates"
OXIDATION_STATE_KEY = "metal_oxidation_state"
RECORD_NAME = ".delfin_occ_dcount_parent.json"
_CONFIG_KEY = "_occupier_dcount_parent"
_ROMAN = ["0", "I", "II", "III", "IV", "V", "VI", "VII", "VIII"]
_NOTED: set = set()


def dcount_mode(config: Optional[Dict[str, Any]]) -> bool:
    """Whether the CONTROL asks for d-count candidates (OCCUPIER_candidates=dcount)."""
    if not config:
        return False
    from delfin.common.control_validator import resolve_occupier_candidates
    return resolve_occupier_candidates(config) == "dcount"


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


_XYZ_ATOM = re.compile(r"^\s*([A-Z][a-z]?)\s+[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?\s+[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?"
                       r"\s+[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?\s*$")


def start_geometry_elements(config: Dict[str, Any], root: Optional[Path] = None) -> List[str]:
    """The element symbols of the start geometry (xyz lines of the input file), or []."""
    names = [str(config.get(k) or "").strip() for k in ("input_file", "input_file_original")]
    for entry in [n for n in names if n] + ["start.txt", "input.txt"]:
        path = Path(entry)
        if not path.is_absolute() and root is not None:
            path = Path(root) / path
        try:
            text = path.read_text(encoding="utf-8", errors="ignore")
        except OSError:
            continue
        elements = [m.group(1) for m in map(_XYZ_ATOM.match, text.splitlines()) if m]
        if elements:
            return elements
    return []


def parent_from_smiles(smiles: str, charge: Optional[int], oxidation_state: Any = None,
                       smiles_source: str = "SMILES",
                       xyz_elements: Optional[List[str]] = None) -> Dict[str, Any]:
    """The parent metal, its oxidation state and d count, or a status saying why not.

    ``oxidation_state`` (metal_oxidation_state) replaces the bond cut
    and is not filtered by the plausibility window.  Without a SMILES the
    start geometry's elements (``xyz_elements``) give the metal, and only
    with a stated oxidation state: the d count is never read from coordinates.
    """
    from delfin.manta._oxidation_state import _OX_GROUP, _ox_cut_full

    def _no(status: str, reason: str, **extra) -> Dict[str, Any]:
        return {"status": status, "reason": reason, **extra}

    try:
        stated = parse_oxidation_state(oxidation_state)
    except ValueError as exc:
        return _no("override_invalid", f"{OXIDATION_STATE_KEY}={oxidation_state!r} is not {exc}")
    if not smiles:
        if stated is None:
            return _no("no_smiles", "no SMILES (CONTROL SMILES= or a SMILES in the input file) and no "
                                    f"{OXIDATION_STATE_KEY}; the d count is not read from coordinates")
        metals = [e for e in (xyz_elements or []) if e in _OX_GROUP]
        if not xyz_elements:
            return _no("no_structure", "no SMILES and no start geometry to take the metal from")
        if not metals:
            return _no("no_d_metal", "no d-block metal in the start geometry")
        if len(metals) > 1:
            return _no("multinuclear", f"{len(metals)} d-block metals in the start geometry: multinuclear "
                                       "complexes keep the fixed sequence", metal=metals[0], n_metals=len(metals))
        metal = metals[0]
        d = _OX_GROUP[metal] - stated
        if not 0 <= d <= 10:
            return _no("override_invalid", f"{metal}({_ROMAN[stated]}) gives d{d}", metal=metal, n_metals=1)
        return {"status": "ok", "reason": "", "metal": metal, "n_metals": 1, "os": stated, "d": d,
                "source": f"{OXIDATION_STATE_KEY} (metal from the start geometry)"}
    try:
        mol = _parent_mol(smiles)
    except Exception:  # noqa: BLE001
        mol = None
    if mol is None:
        return _no("smiles_unreadable", "the SMILES could not be read")
    metals_idx = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() in _OX_GROUP]
    if not metals_idx:
        return _no("no_d_metal", "no d-block metal in the SMILES")
    metal = mol.GetAtomWithIdx(metals_idx[0]).GetSymbol()
    if len(metals_idx) > 1:
        return _no("multinuclear", f"{len(metals_idx)} d-block metals: multinuclear complexes keep the "
                                   "fixed sequence", metal=metal, n_metals=len(metals_idx))
    group = _OX_GROUP[metal]
    if stated is not None:
        d = group - stated
        if not 0 <= d <= 10:
            return _no("override_invalid", f"{metal}({_ROMAN[stated]}) gives d{d}", metal=metal, n_metals=1)
        return {"status": "ok", "reason": "", "metal": metal, "n_metals": 1, "os": stated, "d": d,
                "source": OXIDATION_STATE_KEY}
    try:
        cut = _ox_cut_full(mol, metals_idx[0])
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


def _control_charge(config: Dict[str, Any]) -> Optional[int]:
    try:
        return int(str(config.get("charge", 0)).strip() or 0)
    except ValueError:
        return None


def _control_smiles(config: Dict[str, Any]) -> str:
    smiles = str(config.get("SMILES") or "").strip()
    return "" if (smiles.startswith("[") and smiles.endswith("]") and "|" in smiles) else smiles


def record_parent(config: Dict[str, Any], root: Path) -> Optional[Dict[str, Any]]:
    """Read the parent d count of this run and record it in the run folder (dcount mode only).

    The record holds what it was read from -- the SMILES, the CONTROL charge,
    the stated oxidation state -- and the run folder it belongs to; a stage
    uses it only while its own CONTROL says the same (:func:`load_parent`).
    When it cannot be written, this caller keeps the fixed sequence with that
    reason; a record another writer put there is left alone.
    """
    if not dcount_mode(config):
        return None
    root = Path(root)
    smiles, where = parent_smiles(config, root)
    charge = _control_charge(config)
    override = str(config.get(OXIDATION_STATE_KEY) or "").strip()
    try:
        elements = [] if smiles else start_geometry_elements(config, root)
        info = parent_from_smiles(smiles, charge, override, where or "SMILES", elements)
    except Exception as exc:  # noqa: BLE001 - RDKit missing or broken: the fixed sequence
        info = {"status": "error", "reason": f"the d count could not be read ({exc})"}
    record = {**info, "record_version": 1, "root": str(root.resolve()), "smiles": smiles,
              "smiles_source": where, "charge": charge, "override": override}
    target = root / RECORD_NAME
    # A name of its own per writer (stages set up in parallel record at once);
    # on failure only this caller keeps the fixed sequence -- the record
    # another writer put there is never removed.
    tmp = target.with_name(f"{target.name}.{os.getpid()}.{threading.get_ident()}.{uuid.uuid4().hex}.tmp")
    try:
        tmp.write_text(json.dumps(record, sort_keys=True, indent=1) + "\n", encoding="utf-8")
        os.replace(tmp, target)
    except OSError as exc:
        record = {**record, "status": "record_failed",
                  "reason": f"the parent record could not be written in the run folder ({exc})"}
        try:
            tmp.unlink()
        except OSError:
            pass
    config[_CONFIG_KEY] = record
    if record.get("status") == "ok":
        logger.info("OCCUPIER sequence source dcount: parent %s(%s) d%s (%s)", record["metal"],
                    _ROMAN[record["os"]], record["d"], record["source"])
    else:
        logger.warning("OCCUPIER sequence source dcount: fixed sequence for every stage: %s", record.get("reason"))
    return record


def ensure_parent_record(config: Dict[str, Any], root: Path) -> None:
    """Record the parent unless the run folder holds a record that still matches its CONTROL."""
    if not dcount_mode(config):
        return
    found, _why = _record_at(Path(root), config, None)
    if found is None:
        record_parent(config, root)
    else:
        config[_CONFIG_KEY] = found


def _record_mismatch(record: Dict[str, Any], config: Dict[str, Any], delta: Optional[int]) -> str:
    """Why the record does not belong to this CONTROL, or "" when it does."""
    smiles = _control_smiles(config)
    if record.get("smiles_source") == "CONTROL SMILES":
        if smiles != record.get("smiles", ""):
            return "the CONTROL SMILES is not the one the parent d count was read from"
    elif smiles and smiles != record.get("smiles", ""):
        return "the CONTROL SMILES is not the one the parent d count was read from"
    if str(config.get(OXIDATION_STATE_KEY) or "").strip() != str(record.get("override") or ""):
        return f"{OXIDATION_STATE_KEY} changed since the parent d count was read"
    rec_charge = record.get("charge")
    if "charge" in config and rec_charge is not None:
        charge = _control_charge(config)
        allowed = {int(rec_charge)} | ({int(rec_charge) + int(delta)} if delta is not None else set())
        if charge not in allowed:
            return "the CONTROL charge does not fit the charge the parent d count was read with"
    return ""


def _record_at(place: Path, config: Dict[str, Any], delta: Optional[int]) -> Tuple[Optional[Dict[str, Any]], str]:
    """The record in ``place`` if it is that run folder's and fits the CONTROL, else (None, why)."""
    path = place / RECORD_NAME
    if not path.is_file():
        return None, ""
    try:
        record = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None, "the parent record could not be read"
    try:
        own = record.get("root") == str(place.resolve())
    except OSError:
        own = False
    if not own:
        return None, "the parent record belongs to another run folder"
    why = _record_mismatch(record, config, delta)
    return (None, why) if why else (record, "")


def attach_parent_record(config: Dict[str, Any], folder: Path) -> None:
    """Give a stage's config the record of its run folder (the folder itself or the one above)."""
    if not dcount_mode(config) or isinstance(config.get(_CONFIG_KEY), dict):
        return
    for place in (Path(folder), Path(folder).parent):
        path = place / RECORD_NAME
        if not path.is_file():
            continue
        try:
            record = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return
        if record.get("root") == str(place.resolve()):
            config[_CONFIG_KEY] = record
        return


def load_parent(config: Dict[str, Any], delta: Optional[int] = None) -> Tuple[Optional[Dict[str, Any]], str]:
    """(record, "") for this run, or (None, why not).

    From the run's config first, else from the record of the run folder
    (DELFIN_OCC_ROOT, this folder, the one above).  A record is used only in
    the folder it was written for and only while the CONTROL still has its
    SMILES, oxidation state and charge (the stage's charge is the parent's
    plus ``delta``).
    """
    info = config.get(_CONFIG_KEY)
    if isinstance(info, dict):
        why = _record_mismatch(info, config, delta)
        return (None, why) if why else (info, "")
    places: List[Path] = [Path.cwd(), Path.cwd().parent]
    root = os.environ.get("DELFIN_OCC_ROOT")
    if root:
        places.insert(0, Path(root))
    first_why = ""
    for place in places:
        found, why = _record_at(place, config, delta)
        if found is not None:
            return found, ""
        first_why = first_why or why
    return None, first_why or "the parent d count was not recorded (OCCUPIER started outside the pipeline)"


# ---------------------------------------------------------------- the sequence

def dcount_resolution(config: Dict[str, Any], delta: int,
                      parity_hint: Optional[str] = None) -> Tuple[Optional[List[Dict[str, Any]]], str]:
    """(d-count sequence, note) for the stage ``delta`` electrons from the parent, or (None, reason)."""
    info, why = load_parent(config, delta)
    if info is None:
        return None, why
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
        info = load_parent(config, delta)[0] or {}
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
    return f"Sequence source: fixed sequence (OCCUPIER_candidates=dcount fell back: {text})"


# --------------------------------------------------------------- smart recalc

def _candidate_files(idx: int) -> Tuple[str, str, str, str]:
    stem = "input" if idx == 1 else f"input{idx}"
    return f"{stem}.inp", ("output.out" if idx == 1 else f"output{idx}.out"), f"{stem}.xyz", f"{stem}.gbw"


#: The orbital file a FoB input names (%moinp "input<j>.gbw", the source
#: candidate's orbitals with pass_wavefunction).  Masked when two inputs are
#: compared: the same calculation read from a fixed-list index and from a
#: d-count index names its source by a different number.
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
    """Make the output path safe for ORCA's "w" before a d-count configuration runs again.

    An output whose file has more than one name (a hard link -- to another
    candidate's output, or from a backup made with cp -al / rsync
    --link-dest) is renamed to a reserved ``<out>.before-rerun[-n]`` first:
    the file and every other name keep their data, and ORCA truncating a
    shared inode cannot reach them.  Otherwise a finished output is moved
    aside the same way; an unfinished one is left for ORCA to replace.
    """
    from delfin.cli_recalc import _keep_output_before_rerun, _reserve_kept_path
    out_path = Path(out_path)
    try:
        shared = out_path.is_file() and out_path.stat().st_nlink > 1
    except OSError:
        shared = False
    if shared:
        kept = _reserve_kept_path(out_path)
        if kept is not None:
            try:
                os.replace(out_path, kept)
                logger.info("[%s] %s shares its file with another name; kept as %s before the rerun",
                            out_path.parent.name, out_path.name, kept.name)
                return kept
            except OSError:
                try:
                    kept.unlink()
                except OSError:
                    pass
        # no free name: give the path a file of its own, so ORCA's "w" cannot
        # truncate the shared one
        tmp = out_path.with_name(f"{out_path.name}.{uuid.uuid4().hex}.unshare")
        try:
            shutil.copy2(out_path, tmp)
            os.replace(tmp, out_path)
        except OSError:
            logger.warning("[%s] %s shares its file with another name and could not be separated",
                           out_path.parent.name, out_path.name)
    return _keep_output_before_rerun(Path(inp_path), out_path, None)


def _keep_aside_before_adopt(dst: Path) -> bool:
    """Move a file left by an unfinished attempt to a free ``<name>.before-adopt[-n]``; False if it cannot."""
    from delfin.cli_recalc import _reserve_kept_path
    kept = _reserve_kept_path(dst, suffix=".before-adopt")
    if kept is None:
        return False
    try:
        os.replace(dst, kept)
    except OSError:
        try:
            kept.unlink()
        except OSError:
            pass
        return False
    return True


def adopt_finished_candidate(folder: Path, idx: int) -> Optional[int]:
    """Take over a finished calculation of the same input that another index already holds.

    ``input<idx>.inp`` has just been written for d-count candidate ``idx``.
    Another finished ``input<j>.inp`` (the fixed sequence's, typically) whose
    output was produced by it and whose input says the same (cores, memory and
    the orbital file's name aside) is the same calculation: its output,
    geometry and orbitals are COPIED to the names of ``idx`` and the
    fingerprint is written.  Never linked: ORCA opens its output with "w", so
    a later rerun of ``idx`` on a shared inode would truncate ``j``'s output.
    Nothing of ``j`` is changed.  Returns ``j``, or None when no calculation
    matches.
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
        pairs = [(s, d) for s, d in ((o_out, out), (o_xyz, folder / xyz_name), (o_gbw, folder / gbw_name))
                 if s.exists()]
        # left by an unfinished attempt of this candidate: kept, never overwritten
        if not all(_keep_aside_before_adopt(d) for _s, d in pairs if d.exists() or d.is_symlink()):
            logger.warning("[%s] d-count candidate %d: could not keep its earlier files; computed instead",
                           folder.name, idx)
            return None
        try:
            for src, dst in pairs:
                tmp = dst.with_name(dst.name + ".adopting")
                shutil.copy2(src, tmp)
                os.replace(tmp, dst)
        except OSError as exc:
            logger.warning("[%s] d-count candidate %d: taking over %s failed (%s); computed instead",
                           folder.name, idx, o_inp.name, exc)
            return None
        smart_recalc.store_fingerprint(inp)
        logger.info("[%s] d-count candidate %d: the finished calculation %s says the same; taken over",
                    folder.name, idx, o_inp.name)
        return j
    return None


__all__ = [
    "DCOUNT_INDEX_MIN", "OXIDATION_STATE_KEY", "RECORD_NAME", "SOURCE_KEY", "adopt_finished_candidate",
    "attach_parent_record", "dcount_bundle", "dcount_mode", "dcount_resolution", "ensure_parent_record",
    "keep_output_aside", "load_parent", "start_geometry_elements",
    "parent_from_smiles", "parent_smiles", "record_parent", "sequence_note",
]
