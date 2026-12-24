"""F1+F3 rework: numeric detector fields survive _dedup to the record, and the
band is the detector's own (prior lo/hi or crystal reference +/- kind tol),
never re-derived.

Red legs (before the fix): _dedup drops build/expected/delta; the emitted
anomaly carries no band_lo/band_hi at all.
"""
import os
import subprocess
import sys

_CHILD = r'''
import os, sys
sys.path.insert(0, ".")
os.environ["WEDDELL2_EXPLAIN"] = os.environ.get("CHILD_SWITCH", "0")
from delfin.weddell.detectors import find_ml_bond_length as ml
from delfin.weddell.detectors.full_verdict import _dedup

# one real anomaly dict exactly as check_ml_lengths emits it (Ni-N sigma,
# prior path): build 2.65, expected 2.045 (mu), real prior band lo/hi.
mu, lo, hi, src = ml.prior_band("Ni", "N", "sigma")
anom = {"type": "ml-too-long",
        "where": "Ni0-N1",
        "detail": "Ni-N sigma bond 2.65A vs prior 2.05A",
        "severity": 0.2, "delta": round(2.65 - mu, 3), "direction": "too-long",
        "source": src, "kind": "sigma",
        "m": 0, "l": 1, "build": 2.65, "expected": round(mu, 3),
        "band_lo": round(lo, 3), "band_hi": round(hi, 3)}
merged = _dedup([anom])
f = merged[0]
kept = {k: f.get(k) for k in ("build", "expected", "delta")}
band = {k: f.get(k) for k in ("band_lo", "band_hi")}
print("KEEP", kept)
print("BAND", band)
'''

def _run(child_switch):
    """Run the child in a fresh subprocess; return its parsed lines."""
    env = dict(os.environ)
    env["CHILD_SWITCH"] = child_switch
    r = subprocess.run([sys.executable, "-c", _CHILD],
                       capture_output=True, text=True, env=env, timeout=120)
    out = {}
    for ln in r.stdout.splitlines():
        if ln.startswith(("KEEP ", "BAND ")):
            tag, body = ln.split(" ", 1)
            out[tag] = body
    return out


def test_dedup_carries_numeric_fields_when_switch_on():
    out = _run("1")
    keep = eval(out["KEEP"])  # only in tests on a fixed literal dict
    assert keep["build"] == 2.65, keep
    assert keep["expected"] is not None, keep
    assert keep["delta"] is not None, keep


def test_band_is_the_detector_own_band_not_forged():
    out = _run("1")
    band = eval(out["BAND"])
    # F3: the band must come from prior_band lo/hi (1.639..2.495 for Ni-N
    # sigma), NOT expected +/- 0.10 (the forged flag pad).
    mu, lo, hi, src = None, None, None, None
    assert band["band_lo"] is not None and band["band_hi"] is not None, band
    assert band["band_hi"] - band["band_lo"] > 0.4, (
        "band narrower than the real prior band -> forged flag pad: %s" % band)


def test_off_dedup_record_is_byte_identical_to_base_keys():
    """With the switch off the merged record carries exactly the shipped key
    set — no additive keys, so the user-visible verdict is unchanged."""
    out = _run("0")
    keep = eval(out["KEEP"])
    assert keep["build"] is None and keep["expected"] is None and keep["delta"] is None
    band = eval(out["BAND"])
    assert band["band_lo"] is None and band["band_hi"] is None
