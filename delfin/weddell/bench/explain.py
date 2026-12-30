"""One structured explanation per finding, behind ``WEDDELL2_EXPLAIN=1``.

A chemist reading a WEDDELL report wants, for every flagged frame: what is
wrong, where (which atoms), by how much, compared with what -- in plain words.
The detectors already HOLD the numbers (``find_ml_bond_length`` emits
``build``/``expected``/``delta``; ``find_angle_realism`` emits ``ang``/``ideal``/
``excess``; the H-anomaly adapters emit ``oop``/``min_angle_to_neigh``/``sum_hch``
inside ``detail``); this module collects them where each detector computed them
and turns them into one record per finding::

    {sentence, observed, expected (low+high or one reference), unit,
     deviation (the detector's own measure), basis, atoms}

and one ``why`` per frame: the hard findings' sentences first, then at most
three soft ones, and one sentence for a clean frame.  A detector that cannot
give a number says so in the sentence ("cannot give a number").

No verdict changes here: the judge's scores, ordering and finding set are
untouched -- this only ADDS fields the reader reads.  Nothing reads crystal
tables and nothing writes.
"""
from __future__ import annotations

import os
import re
from typing import Any, Dict, List, Optional

__all__ = ["explain_enabled", "explain_finding", "why_summary"]

#: The switch, read once per call (never cached at import: the judge child
#: inherits the environment, and tests set it per subprocess).
_ENV = "WEDDELL2_EXPLAIN"

#: Plain words per detector source.  The dashboard's ``_PLAIN`` maps finding
#: TYPE -> phrase; this maps the detector's own numeric fields -> the sentence.
#: Each entry names where the observed value and the comparison band live.
_BONDS = ("ml-too-long", "ml-too-short")

#: find_ml_bond_length's detail: "<M>-<D> <kind> bond <build>A vs <crystal|prior> ..."
_ML_DETAIL = re.compile(r"^\s*\S+-\S+\s+(\S+)\s+bond\s+[-\d.]+A\s+vs\s+(crystal|prior)\b")

#: The band sources find_ml_bond_length writes into 'source' ("crystal",
#: "pair-floor", or prior_band's "pair"/"row"/"dk"/"radii").  Any other
#: value (the battery's detector key, e.g. "ml_bond_length") is not a band
#: source and is ignored in favour of the detail text.
_BAND_SOURCES = frozenset({"crystal", "prior", "pair", "row", "dk", "radii",
                           "pair-floor"})


def explain_enabled() -> bool:
    return os.environ.get(_ENV, "") == "1"


def _f(v: Any) -> Optional[float]:
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return f


def _fmt(v: float, unit: str) -> str:
    return f"{v:.2f} {unit}"


def explain_finding(f: Dict[str, Any], names: List[str]) -> Optional[Dict[str, Any]]:
    """The structured explanation for one raw finding, or None for no numbers.

    Reads only fields the detector itself computed -- no recomputation, no
    table look-up here.  ``basis`` names the rule or table the comparison
    stands on; ``atoms`` carries the finding's own atom indices.
    """
    typ = f.get("type") or ""
    atoms = [int(a) for a in (f.get("atoms") or []) if isinstance(a, int)]
    where = f.get("where") or ""
    detail = f.get("detail") or ""

    # --- M-L bonds: build vs the detector's own band (find_ml_bond_length
    # emits build/expected/delta/band_lo/band_hi; the band is the detector's
    # own -- prior_band lo/hi or crystal reference +/- kind tol -- never
    # re-derived here).
    if typ in _BONDS and f.get("build") is not None and f.get("expected") is not None:
        build, expected = _f(f["build"]), _f(f["expected"])
        delta = _f(f.get("delta"))
        # _dedup keeps the numbers but not 'kind' and the band source (and
        # the battery renames 'source' to the detector key), so read them
        # off the detector's own detail text when the finding lacks them:
        # "Ni-N sigma bond 2.65A vs prior 2.05A ...".  An unread source stays
        # unknown -- it used to default to "crystal" and call every prior
        # band a crystal band.
        m_detail = _ML_DETAIL.match(detail)
        kind = f.get("kind") or (m_detail.group(1) if m_detail else None) or "bond"
        # 'source' is read only when it is a band source the detector
        # writes; otherwise (a detector key after the battery) the detail
        src = f.get("source")
        if src not in _BAND_SOURCES:
            src = m_detail.group(2) if m_detail else None
        band_lo, band_hi = _f(f.get("band_lo")), _f(f.get("band_hi"))
        if build is None or expected is None:
            return None
        direction = "too long" if (delta or 0) > 0 else "too short"
        m = atoms[0] if atoms else None
        l = atoms[1] if len(atoms) > 1 else None
        if m is not None and l is not None:
            pair = f"{names[m]}{m}-{names[l]}{l}" if m < len(names) else where
        else:
            pair = where
        if band_lo is None or band_hi is None:
            # no band on the finding -> say so, do not forge one
            sentence = (f"{pair} is {_fmt(build, 'A')}: {_fmt(abs(delta or 0.0), 'A')} "
                        f"{direction} (the detector does not give a band for this bond).")
            band_txt = {"reference": round(expected, 3)}
            basis = f"M-L {kind} reference from the detector ({src or 'source not named'}), no band"
            return {
                "sentence": sentence, "observed": build, "expected": band_txt,
                "unit": "A", "deviation": round(delta or 0.0, 3),
                "basis": basis, "atoms": atoms}
        if src == "crystal":
            band_words, basis = (f"{kind} bonds in crystals lie between",
                                 f"M-L crystal band, {kind}, source crystal")
        elif src:
            band_words, basis = (f"the prior band for {kind} bonds lies between",
                                 f"M-L prior band, {kind}, source {src}")
        else:
            band_words, basis = (f"the detector's band for {kind} bonds lies between",
                                 f"M-L band, {kind}, source not named")
        sentence = (f"{pair} is {_fmt(build, 'A')}; {band_words} "
                    f"{_fmt(band_lo, 'A')} and {_fmt(band_hi, 'A')}: "
                    f"{_fmt(abs(delta or 0.0), 'A')} {direction}.")
        return {
            "sentence": sentence,
            "observed": build,
            "expected": {"low": round(band_lo, 3), "high": round(band_hi, 3),
                         "reference": round(expected, 3)},
            "unit": "A",
            "deviation": round(delta or 0.0, 3),
            "basis": basis,
            "atoms": atoms,
        }

    # --- angles: excess over the ideal (find_angle_realism: ang/ideal/excess)
    excess = _f(f.get("excess"))
    if excess is not None:
        ideal = f.get("ideal")
        exp_txt = f"ideal ~{ideal}" if ideal is not None else "the ideal angle"
        ang = _f(f.get("ang"))
        sentence = (f"{where} deviates by {excess:.2f} deg from {exp_txt} "
                    f"(the angle at the metal is crushed)."
                    if "metal" in detail.lower() else
                    f"{where} deviates by {excess:.2f} deg from {exp_txt}.")
        return {
            "sentence": sentence,
            "observed": ang,
            "expected": {"reference": ideal},
            "unit": "deg",
            "deviation": excess,
            "basis": "angle-vs-ideal band (planar-3 coordination, calibrated p99)",
            "atoms": atoms,
        }

    # --- plain words per detector class (F2): the reader never sees a
    # detector name or a raw detail string; the sentence paraphrases the
    # finding class the way a chemist would describe it.
    _PLAIN = {
        "ml_asym_radial_outlier":
            "one metal bond is far longer or shorter than the others around the same metal",
        "linkage_mode_realized":
            "an ambidentate donor binds through the other atom than the SMILES draws",
        "hrealism_bisector":
            "an aromatic hydrogen sits well off the ring's outward bisector",
        "aromatic_homa_loss":
            "an aromatic ring has lost part of its ring bond regularity",
        "stereo_geom_flat_stereocenter":
            "a stereocentre is flattened towards a planar carbon",
        "chelate_oop_mer":
            "a chelate ring sits out of the plane the metal expects",
        "coordangle_rmsd":
            "the angles around the metal deviate together from the ideal polyhedron",
        "core_bond":
            "two atoms are far closer than two bonded neighbours can be",
        "pyramidal_sp2":
            "a flat sp2 carbon has been pushed towards a pyramid",
        "mddir_aromatic_face":
            "a donor sits on the wrong face of an aromatic ring",
    }

    def _plain_phrase() -> str:
        for s in ({typ} | set(f.get("sources") or [])
                  | ({f["source"]} if f.get("source") else set())):
            if s in _PLAIN:
                return _PLAIN[s]
        return "a checked geometry rule is violated"

    # --- detail-embedded numbers, keyed by detector source (F4): the same
    # detail wording cannot be trusted across detectors, so each arm fires
    # only for the source that writes it.  Through the public path the
    # compact record carries no 'sources' (full_verdict._dedup strips it),
    # so the key set is the finding's own type -- which IS the detector
    # source name for the detail-emitting detectors -- plus any sources
    # the merged record still holds.
    import re
    srcs = {typ}
    for s in (f.get("sources") or []):
        srcs.add(s)
    if f.get("source"):
        srcs.add(f["source"])
    if "hrealism_bisector" in srcs:
        m = re.search(
            r"by\s+([0-9.]+)\s*deg\s*\((?:crystal\s*<?\s*([0-9.]+))?", detail)
        if m:
            observed = float(m.group(1))
            ref = m.group(2)
            atoms_txt = where or "a hydrogen"
            sentence = (f"{atoms_txt} sits {_fmt(observed, 'deg')} off the "
                        f"ring's outward bisector; such hydrogens in crystals "
                        f"sit below {_fmt(float(ref), 'deg')}" if ref else
                        f"{atoms_txt} sits {_fmt(observed, 'deg')} off the "
                                f"ring's outward bisector.")
            return {
                "sentence": sentence,
                "observed": observed,
                "expected": {"reference": float(ref) if ref else None},
                "unit": "deg",
                "deviation": round(observed - float(ref), 3) if ref else None,
                "basis": "ring-bisector crystal band",
                "atoms": atoms,
            }
    if "linkage_mode_realized" in srcs or "ml_asym_radial_outlier" in srcs:
        # these two detectors write generic pair labels (M-N 2.03A) -- the
        # indexed element+index form (Cd1-O7) or the generic donor label,
        # both from the detector's own detail wording
        m = re.search(
            r"([A-Z][a-z]?\d+-[A-Z][a-z]?\d+|[A-Z][a-z]?-[A-Z][a-z]?)\s+([0-9.]+)\s*A",
            detail)
        if m:
            observed = float(m.group(2))
            pair = m.group(1)
            if "ml_asym_radial_outlier" in srcs:
                sentence = (f"{pair} is {_fmt(observed, 'A')}, far outside the "
                            f"spread of the other bonds around the same metal.")
                basis = "bond-length spread around one metal"
            else:
                sentence = (f"{pair} binds through {pair.split('-')[1]} at "
                            f"{_fmt(observed, 'A')}, the other coordination "
                            f"mode of this donor.")
                basis = "donor coordination mode"
            return {
                "sentence": sentence,
                "observed": observed,
                "expected": None,
                "unit": "A",
                "deviation": None,
                "basis": basis,
                "atoms": atoms,
            }
    # detail markers the H-anomaly adapters write (oop/min_angle_to_neigh/sum_hch)
    for needle, unit, what in (("oop", "A", "out-of-plane distance"),
                               ("angle", "deg", "angle"),
                               ("sum", "deg", "angle sum")):
        if needle in detail:
            break
    else:
        # --- no numeric field the detector emits -> say so in plain words,
        # naming the finding CLASS, never the detector name or raw detail
        phrase = _plain_phrase()
        return {
            "sentence": (f"{where}: {phrase}, but the finding carries no "
                         f"number to compare."),
            "observed": None,
            "expected": None,
            "unit": None,
            "deviation": None,
            "basis": f"plain-word class for {', '.join(sorted(srcs))}",
            "atoms": atoms,
        }
    return {
        "sentence": (f"{where}: {_plain_phrase()}, but the finding carries "
                     f"no number to compare."),
        "observed": None, "expected": None, "unit": unit,
        "deviation": None,
        "basis": f"detector {f.get('source') or typ} band",
        "atoms": atoms,
    }


def why_summary(findings: List[Dict[str, Any]], names: List[str],
                max_soft: int = 3) -> Dict[str, Any]:
    """The per-frame summary: hard sentences first, <=3 soft, or the clean line."""
    hard = [f for f in findings if f.get("hard")]
    soft = [f for f in findings if not f.get("hard")]
    if not findings:
        return {
            "clean": True,
            "n_hard": 0, "n_soft": 0,
            "sentences": ["no finding: every checked bond, angle and the "
                          "polyhedron are inside the crystal ranges"],
        }
    sentences = [f["explain"]["sentence"] for f in hard
                 if f.get("explain")]
    sentences += [f["explain"]["sentence"] for f in soft[:max_soft]
                  if f.get("explain")]
    return {
        "clean": False,
        "n_hard": len(hard), "n_soft": len(soft),
        "sentences": sentences,
    }
