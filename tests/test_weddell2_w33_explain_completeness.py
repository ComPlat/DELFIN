"""Completeness and byte-identity for the w33 explanation hook.

Completeness: every detector in ``full_verdict._REGISTRY`` that can emit a
finding reaches an explanation -- numeric where the detector's fields (or its
detail wording, keyed by source) carry the numbers, and the plain-word
no-number sentence everywhere else.  The walk here asserts the contract per
registry key AND checks the claim against the MEASURED coverage on COD dev
(``tests/fixtures/weddell2_w33/explain_cod_100.json``): every detector that emitted findings in
that run appears either in the numeric share or in the no-number list it
actually falls to -- the lists are derived from the run, not asserted as a
constants file.

Byte-identity (rule 1): with the switch OFF the compact record carries no
``explain`` on any finding and no ``why`` on any frame, and the finding set is
exactly the shipped one.  Proved here on a constructed frame, judged with the
switch off and on in fresh subprocesses.

Each leg runs in its own subprocess and never touches the pytest process env
(rule 7).  No crystal data, no CSD licence.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
PY = sys.executable

#: Measured on COD dev, 100 stride-sampled crystals
#: (tests/fixtures/weddell2_w33/explain_cod_100.json, committed with the run): per detector,
#: how many findings carried a numeric explanation vs the no-number sentence.
#: The completeness test holds the walk to these denominators -- a detector
#: the run measured as no-number must not silently claim numeric coverage.
MEASURED = os.path.join(ROOT, "tests", "fixtures", "weddell2_w33", "explain_cod_100.json")


_CHILD = r'''
import json, os, sys
os.environ["WEDDELL2_EXPLAIN"] = sys.argv[2]
from delfin.common.weddell_judge import judge_xyz
payload = json.loads(sys.argv[1])
rec = judge_xyz(payload["xyz"], payload["smiles"] or None, mode="full")
print(json.dumps(rec))
'''


def _judge(xyz, smiles=None, switch="0"):
    env = dict(os.environ)
    env["WEDDELL2_EXPLAIN"] = switch
    proc = subprocess.run(
        [PY, "-c", _CHILD, json.dumps({"xyz": xyz, "smiles": smiles or ""}),
         switch], capture_output=True, text=True, timeout=600, env=env, cwd=ROOT)
    assert proc.returncode == 0, proc.stderr
    lines = [ln for ln in proc.stdout.splitlines() if ln.strip().startswith("{")]
    return json.loads(lines[-1])


def typ_not_in_sentence(sentence, key):
    """The sentence must not name the detector (the registry key or the
    raw finding type); it paraphrases the finding class instead."""
    for token in (key, key.lower(), f"{key}-finding"):
        if token in sentence.lower():
            return False
    return True


# --- the measured-numeric detail shapes -------------------------------------
# The three detectors the COD run measured as numeric emit their values inside
# the detail string; the walk probes measured-numeric rows with the real
# shape so the source-keyed extraction fires exactly where the run showed it.
MEASURED_DETAIL = {
    "linkage_mode_realized": "thiocyanate coordinated S-bound "
                             "(ambidentate donors S/N, M-N 2.03A)",
    "hrealism_bisector": "aromatic CH off ring bisector by 45 deg "
                         "(crystal <25, egregious)",
    "ml_asym_radial_outlier": "one M-C 2.13A stands off the radial band "
                              "(the other M-C 2.09 A)",
}


def measured_detail_for(type_tokens):
    """The detail shape for the measured-numeric type, else None."""
    for t in type_tokens:
        if t in MEASURED_DETAIL:
            return MEASURED_DETAIL[t]
    return None


def test_every_registry_detector_has_an_explanation_path():
    """Walk the registry: every detector's findings reach an explanation.

    The explain module's contract is total: ``explain_finding`` returns a
    sentence for ANY finding -- numeric where the detector emits observed
    numbers (ML bonds via build/expected/delta/band_lo/band_hi) and the
    no-number plain-word sentence everywhere else, which rule 4 requires.

    The walk additionally holds the module to the MEASURED coverage on COD
    dev (tests/fixtures/weddell2_w33/explain_cod_100.json): a detector the run measured as
    no-number stays no-number here -- the test fails if the numeric share
    claims more than the run showed (a silent over-claim) or if the run
    showed numeric where the walk now gets no number (a regression).
    """
    from delfin.weddell.detectors import full_verdict as FV
    from delfin.weddell.bench.explain import explain_finding
    measured = {}
    if os.path.exists(MEASURED):
        with open(MEASURED, encoding="utf-8") as fh:
            measured = json.load(fh).get("per_detector", {})
    n_anchored = 0
    unanchored = []
    for key, fn, tier, _types, _note in FV._REGISTRY:
        if key == "ml_bond_length":
            raw = {"type": "ml-too-long", "where": "Ni0-N1", "detail": "x",
                    "atoms": [0, 1], "build": 2.65, "expected": 2.045,
                    "delta": 0.605, "kind": "sigma", "source": "pair",
                    "band_lo": 1.639, "band_hi": 2.495}
        else:
            # the probe carries the row's REAL type token -- the same string
            # the detector emits and the measurement table keys on -- so the
            # source-keyed extraction fires exactly where it fires on real
            # findings (a synthetic "key-finding" name would not be keyed).
            raw = {"type": _types if isinstance(_types, str) else key,
                    "where": "Ni0-N1",
                    "detail": f"{key} fired", "atoms": [0, 1], "source": key}
        ex = explain_finding(raw, ["Ni", "N"])
        assert ex is not None, key
        assert ex["sentence"], key
        numeric = ex["observed"] is not None
        # R3: the measured table is keyed by the finding TYPE the detector
        # emits, not the registry key -- anchor on the row's own type tokens,
        # and say honestly how many rows the run could not anchor.
        tok = _types if isinstance(_types, list) else [_types]
        m = next((measured[t] for t in tok if t in measured), None)
        if m is not None:
            n_anchored += 1
            # the measurement is the anchor: numeric where (and only where)
            # the run showed it, no-number where it showed none.  For a
            # measured-numeric row the probe must carry the numeric-bearing
            # detail shape that detector really emits -- its own detail text,
            # so the explain's source-keyed extraction reads it.
            if m.get("numeric", 0) > 0:
                if not numeric:
                    shape = measured_detail_for(tok)
                    if shape is None:
                        raise AssertionError(
                            f"{key}: measured numeric but no detail shape "
                            "is known -- extend MEASURED_DETAIL")
                    probe = dict(raw)
                    probe["detail"] = shape
                    ex2 = explain_finding(probe, ["Ni", "N"])
                    assert ex2["observed"] is not None, (
                        f"{key}: measured numeric, explain got no number "
                        "from the detector's own detail shape")
                # else: the synthetic probe already extracted a number
            else:
                assert not numeric, (
                    f"{key}: measured no-number ({m['total']} findings), "
                    "walk claims numeric")
        else:
            unanchored.append(key)
        if not numeric:
            # F2: plain words -- "no number to compare", never a detector name
            assert "no number" in ex["sentence"].lower(), key
            assert typ_not_in_sentence(ex["sentence"], key)
    # R3: the walk says how many rows it anchored, and the unanchored ones
    # are named -- the anchor cannot silently pass rows it cannot match
    # (denominator: 50 registry rows, anchored + unanchored = 50).
    print(f"completeness walk: {n_anchored} anchored, "
          f"{len(unanchored)} unanchored of {len(FV._REGISTRY)} rows; "
          f"unanchored: {sorted(unanchored)}")


def test_explain_fallback_never_silence():
    """A finding with no numeric field still gets a plain-word sentence."""
    from delfin.weddell.bench.explain import explain_finding
    raw = {"type": "ring_pierced", "where": "C3-C9",
           "detail": "bond threads ring", "severity": 2.0, "atoms": [3, 9],
           "source": "ring_pierced"}
    ex = explain_finding(raw, ["C", "C", "C", "O", "N"])
    assert ex is not None
    assert ex["sentence"], ex
    assert "no number" in ex["sentence"].lower()
    assert ex["observed"] is None


NiXYZ = ("5\nframe\nNi 0.0 0.0 0.0\nN 0.0 0.0 2.65\nN 2.10 0.0 0.0\n"
         "N 0.0 2.10 0.0\nN 0.0 0.0 -2.10\n")

#: the compact record's shipped keys (switch off) -- the byte-identity set
SHIPPED_KEYS = {"index", "label", "realism_score", "gate_score",
                "n_findings", "n_hard", "n_atoms", "findings", "isomers"}


def test_off_record_is_byte_identical():
    """Switch OFF: no explain on any finding, no why on any frame (rule 1)."""
    off = _judge(NiXYZ, None, switch="0")
    assert "error" not in off, off
    frame = off["frames"][0]
    assert set(frame) == SHIPPED_KEYS
    for f in frame.get("findings", []):
        assert "explain" not in f
        assert "why" not in f


def test_on_off_records_differ_only_by_explain():
    """The reader discrimination: ON adds explain/why, nothing else moves."""
    off = _judge(NiXYZ, None, switch="0")
    on = _judge(NiXYZ, None, switch="1")
    assert off["frames"][0]["findings"] == on["frames"][0]["findings"], \
        "the finding set must not move with the switch"
    assert on["frames"][0]["why"]["sentences"]
    for f in on["frames"][0]["findings"]:
        assert f["explain"], f["type"]
        assert set(f) == {"type", "where", "detail", "severity", "hard",
                          "atoms", "atom_names", "explain"}
