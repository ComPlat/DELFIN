#!/usr/bin/env python3
"""geometry_reference.py — pluggable geometry-reference backend so the fragment-fit
metric is SOURCE-AGNOSTIC: COD (open) by default, CCDC/CSD Mogul when explicitly requested
(DELFIN_GEOM_REF=ccdc) — same interface, no metric change.

Interface (a backend answers "how usual is this geometry in real crystals?"):
    feature_density(kind, key, value) -> float | None
        kind in {"bond","angle","torsion"};  key = local-environment string
        (elem|degree|neighbours, same convention both backends produce/consume);
        returns the smoothed local density (0..1) of `value`, or None if the backend
        has no trusted data for that key.  A query flags value when density < threshold.

Backends:
  * CODFragmentLibrary  — reads cod_fragment_library.json (density histograms over the
    disorder-cleaned COD corpus; the open full-corpus Mogul equivalent).  Active now.
  * CCDCMogulReference   — wraps the CSD Python API (ccdc.mogul).  EXPLICIT OPT-IN only:
    it is chosen when DELFIN_GEOM_REF=ccdc is set, never because a `ccdc` package or a
    CSD licence happens to be found.  While its feature_density is not implemented (or
    the API is missing) the request falls back to COD with a one-time warning.

get_reference() returns COD unless DELFIN_GEOM_REF=ccdc asks for the Mogul backend.
"""
import json
import math
import os

from delfin.weddell import _config

# Optional fragment library (JSON of bond/angle/torsion bands from an open corpus):
# DELFIN_FRAGMENT_LIB names it explicitly, else the WEDDELL_FRAGMENT_INDEX / calibration
# folder lookup of delfin.weddell._config applies; None -> the COD backend reports unavailable.
_LIB_PATH = (os.environ.get("DELFIN_FRAGMENT_LIB") or _config.fragment_index()
             or _config.calibration_file("cod_fragment_library.json"))
MIN_KEY_N = 300


class GeometryReference:
    name = "base"

    def feature_density(self, kind, key, value):
        raise NotImplementedError

    def available(self):
        return False


class CODFragmentLibrary(GeometryReference):
    name = "cod"

    def __init__(self, path=_LIB_PATH):
        try:
            self._lib = json.load(open(path))
        except Exception:
            self._lib = {"angles": {}, "torsions": {}, "bonds": {}}
        self._map = {"bond": self._lib.get("bonds", {}),
                     "angle": self._lib.get("angles", {}),
                     "torsion": self._lib.get("torsions", {})}

    def available(self):
        return any(self._map.values())

    def feature_density(self, kind, key, value):
        band = self._map.get(kind, {}).get(key)
        if not band or band["n"] < MIN_KEY_N:
            return None
        lo, hi, nb, h = band["lo"], band["hi"], band["nbins"], band["hist"]
        if value < lo or value > hi:
            return 0.0
        k = min(int((value - lo) / (hi - lo) * nb), nb - 1)
        s = h[k] + (h[k - 1] if k > 0 else 0) + (h[k + 1] if k < nb - 1 else 0)
        return s / float(band["n"])


class CCDCMogulReference(GeometryReference):
    """CSD Mogul backend — activates when the licensed ccdc Python API is importable.

    Mapping: a (kind, key, value) query is answered by Mogul's fragment distribution for
    the matching internal coordinate.  The CSD API shape is wired below but guarded; with
    a key, replace the NotImplemented body with a Mogul geometry-analysis lookup
    (ccdc.mogul.Mogul().analyse_molecule(mol) -> .analysed_geometry -> distributions),
    caching per key.  No behaviour change elsewhere: same feature_density contract.
    """
    name = "ccdc"

    #: Mogul queries are not wired yet (no CSD API key provisioned): the stub
    #: below raises.  The selection gate reads this flag and falls back to the
    #: shipped COD reference when a requested backend cannot answer.
    implemented = False

    def __init__(self):
        self._ok = False
        try:
            import ccdc  # noqa: F401  (CSD Python API)  # license-guard: allow
            import ccdc.mogul  # noqa: F401  # license-guard: allow
            # a licence file / key must also be configured for queries to succeed
            self._ok = bool(os.environ.get("CSD_LICENCE_FILE")
                            or os.environ.get("CCDC_API_KEY")
                            or os.environ.get("CSDHOME"))
        except Exception:
            self._ok = False

    def available(self):
        return self._ok

    def feature_density(self, kind, key, value):
        if not self._ok:
            return None
        # TODO(API-key): query Mogul for `key`'s distribution and return the local
        # density of `value`.  Contract identical to CODFragmentLibrary so the metric
        # is unchanged.  Until a key is present this backend is simply not selected.
        raise NotImplementedError("CCDC Mogul query — wire when CSD API key is provisioned")


_REF = None


def _fallback_warning(text):
    """Say once (per process: the backend is cached) that a requested backend fell back to COD.

    A warning, not a field of the verdict: the reference answers only the
    per-frame fragment metric of run_all_detectors (metric_fragment_fit), never
    the judge's verdict, and a default run never reaches this line.
    """
    import warnings
    warnings.warn(f"geometry reference: {text} — the shipped COD reference answered instead.",
                  RuntimeWarning, stacklevel=3)


def reset():
    """Forget the cached backend (used by tests)."""
    global _REF
    _REF = None


def get_reference():
    global _REF
    if _REF is not None:
        return _REF
    force = os.environ.get("DELFIN_GEOM_REF", "").lower()
    if force == "cod":
        _REF = CODFragmentLibrary()
        return _REF
    if force == "ccdc":
        # EXPLICIT opt-in only: automatic detection of a CCDC installation never
        # selects this backend (a found install must not change one byte of a
        # verdict on a licence machine).  And while Mogul queries are not
        # implemented, a requested-but-unanswered backend falls back to the
        # shipped COD reference and says so once — no exception escapes.
        mogul = CCDCMogulReference()
        if mogul.available() and mogul.implemented:
            _REF = mogul
            return _REF
        _fallback_warning(
            "DELFIN_GEOM_REF=ccdc requested the Mogul backend, but "
            + ("Mogul queries are not implemented yet" if mogul.available()
               else "no CCDC installation/licence is present"))
        _REF = CODFragmentLibrary()
        return _REF
    # No explicit request: the open COD reference, exactly as shipped.  A found
    # CCDC installation is never consulted here.
    _REF = CODFragmentLibrary()
    return _REF


if __name__ == "__main__":
    r = get_reference()
    print(f"active geometry reference: {r.name} (available={r.available()})")
    print("  CCDC available:", CCDCMogulReference().available(),
          "| COD available:", CODFragmentLibrary().available())
