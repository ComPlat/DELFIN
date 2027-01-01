#!/usr/bin/env python3
"""license_guard.py — WEDDELL ship-boundary enforcer (license architecture).

WEDDELL keeps ALL CCDC modules built in (full capability — we USE them exactly as before,
nothing about the way-of-working changes).  But CCDC-dependent code MUST NOT be shipped: the
shippable core stands alone, license-clean; anyone who wants to run the CCDC-backed parts (as
we do) must obtain their OWN CCDC API licence.  This guard makes that boundary explicit and
enforceable WITHOUT moving or altering any module (functionality stays byte-identical).

It classifies every delfin/weddell/*.py by CCDC taint, transitively:
  * DIRECT taint  = the file itself does `import ccdc` / `from ccdc ...`.
  * TRANSITIVE    = the file imports (within weddell) a tainted file.
The SHIPPABLE CORE = every file with NO taint.  The guard then proves the core imports and runs
with `ccdc` BLOCKED (simulating a machine without a CCDC licence), so shipping the core can never
pull a CCDC dependency.

Usage:
  python3 license_guard.py            # print the classification + run the blocked-import proof
  python3 license_guard.py --manifest # (re)write SHIP_EXCLUDE.txt (the never-ship list)
Exit code 0 = core is license-clean and importable without CCDC; non-zero = a violation.
"""
from __future__ import annotations
import ast, os, sys, importlib.util

WEDDELL = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _module_name(path):
    return os.path.splitext(os.path.basename(path))[0]


def _all_py():
    out = []
    for root, _dirs, files in os.walk(WEDDELL):
        if "__pycache__" in root:
            continue
        for f in files:
            if f.endswith(".py"):
                out.append(os.path.join(root, f))
    return sorted(out)


def _imports(path):
    """Top-level + function-local module names imported by this file (best-effort via AST)."""
    try:
        tree = ast.parse(open(path, encoding="utf-8", errors="ignore").read())
    except Exception:
        return set(), False
    names, ccdc_direct = set(), False
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                names.add(a.name.split(".")[0])
                if a.name == "ccdc" or a.name.startswith("ccdc."):
                    ccdc_direct = True
        elif isinstance(node, ast.ImportFrom):
            mod = (node.module or "").split(".")[0]
            names.add(mod)
            # EXACT top-level package, not a PREFIX (2026-07-28).  `startswith("ccdc")` also matched
            # `from ccdc_metric_calibration import parse_mol2` -- a LOCAL calibration helper (long
            # deleted; the import sits inside `if __name__ == "__main__":` and never runs on import),
            # which is not the CCDC package at all.  That false taint hit metric_pucker.py:374 and
            # metric_angles.py:331, and via the LIVE chain full_verdict.py -> metric_ring_conformation
            # -> metric_pucker it would have marked the WHOLE verdict battery (and eye.py) as
            # CCDC-dependent on the next `--manifest` run, i.e. never-shippable.  `mod` is already the
            # top-level name, so `mod == "ccdc"` still catches `from ccdc.mogul import ...`.
            if mod == "ccdc":
                ccdc_direct = True
    return names, ccdc_direct


def classify():
    files = _all_py()
    modmap = {_module_name(p): p for p in files}          # weddell module -> path
    imp, direct = {}, {}
    for p in files:
        names, cd = _imports(p)
        imp[p] = names
        direct[p] = cd
    tainted = {p for p in files if direct[p]}
    # transitive closure: a file importing a tainted weddell module is tainted too
    changed = True
    while changed:
        changed = False
        for p in files:
            if p in tainted:
                continue
            for name in imp[p]:
                tp = modmap.get(name)
                if tp is not None and tp in tainted:
                    tainted.add(p)
                    changed = True
                    break
    core = [p for p in files if p not in tainted]
    return files, sorted(tainted), sorted(core), direct


def _rel(p):
    return os.path.relpath(p, WEDDELL)


#: The only large non-code files cleared to ship, each by its path under delfin/weddell AND its
#: file sha256: a file of that name with other bytes is reported again, so a later swap cannot
#: hide behind the name.  Every other file above LARGE_BLOB_BYTES is still reported.
LARGE_BLOB_BYTES = 5 * 1024 * 1024
LARGE_BLOB_ALLOW = {
    # Approved by the maintainer on 2026-12-26: the COD coordinate table of cod_coord_likelihood,
    # built from COD (CC0) by delfin.crystaltables.cod_coord_build; the lockbox ids ending in 0
    # are excluded, and that was checked.  No CSD/CCDC data.
    "calibration/cod_coord_q.tsv.gz": "1291879ebb13e31121d133b6a743d5f702d3ef9cf03182afe269dacabb92bd65",
}


def _file_sha256(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_no_bundled_ccdc():
    """The REAL legal line: we may ship OUR wrapper code (it only RUNS with the user's own CCDC
    API licence), but we must bundle NO CCDC SOFTWARE or DATA.  Fail if a `ccdc` package is
    vendored, or any CSD/CCDC-derived data blob is present (.csdsql/.sqlite/grip-lib*/*.csd), or a
    suspiciously large data file that could be a redistributed CCDC library.  Returns (ok, issues)."""
    issues = []
    for root, dirs, files in os.walk(WEDDELL):
        if "__pycache__" in root:
            continue
        if os.path.basename(root) == "ccdc":
            issues.append(f"vendored ccdc package: {os.path.relpath(root, WEDDELL)}")
        for f in files:
            low = f.lower()
            if low.endswith((".csdsql", ".sqlite", ".csd")) or low.startswith("grip_lib"):  # license-guard: allow
                issues.append(f"CCDC/CSD data file: {os.path.relpath(os.path.join(root, f), WEDDELL)}")
            elif os.path.getsize(os.path.join(root, f)) > LARGE_BLOB_BYTES and not f.endswith(".py"):
                rel = os.path.relpath(os.path.join(root, f), WEDDELL).replace(os.sep, "/")
                pinned = LARGE_BLOB_ALLOW.get(rel)
                if pinned is None:
                    issues.append(f"large non-code blob (verify not CCDC-derived): {rel}")
                elif _file_sha256(os.path.join(root, f)) != pinned:
                    issues.append(f"allowlisted large blob changed (sha256 is not the cleared one): {rel}")
    return (not issues), issues


def prove_core_ccdc_free(core):
    """Import a representative slice of the core with `ccdc` blocked; the score must run."""
    import builtins
    real = builtins.__import__

    def blocked(name, *a, **k):
        if name == "ccdc" or name.startswith("ccdc."):
            raise ImportError("ccdc blocked by license_guard (no CCDC licence on this host)")
        return real(name, *a, **k)

    builtins.__import__ = blocked
    try:
        sys.path[:0] = [os.path.join(WEDDELL, "detectors"), WEDDELL]
        import numpy as np
        from delfin.weddell.detectors import whole_system_anomaly as W  # the core score
        from delfin.weddell.detectors import smiles_geometry_check  # noqa: F401  (SMILES-exact sense)
        from delfin.weddell.detectors import full_verdict  # noqa: F401  (aggregated battery)
        s = ["O", "H", "H"]
        P = np.array([[0, 0, 0], [0.96, 0, 0], [-0.24, 0.93, 0]])
        _ = W.whole_system_realism(s, P)["realism_score"]
        return True, None
    except Exception as e:  # pragma: no cover
        return False, f"{type(e).__name__}: {e}"
    finally:
        builtins.__import__ = real


def main():
    files, tainted, core, direct = classify()
    if "--manifest" in sys.argv:
        with open(os.path.join(WEDDELL, "SHIP_EXCLUDE.txt"), "w") as fh:
            fh.write("# WEDDELL never-ship list — CCDC-dependent (direct or transitive).\n")
            fh.write("# These require the user's OWN CCDC API licence.  The shippable core is\n")
            fh.write("# everything NOT listed here (proven importable with ccdc blocked).\n")
            for p in tainted:
                fh.write(_rel(p) + ("   # direct ccdc import\n" if direct[p] else "   # transitive\n"))
        print(f"wrote SHIP_EXCLUDE.txt ({len(tainted)} CCDC-dependent files)")
    print(f"weddell .py total      : {len(files)}")
    print(f"CCDC-dependent (exclude): {len(tainted)}")
    print(f"shippable core         : {len(core)}")
    print("\nCCDC-dependent files (require own CCDC licence, NEVER shipped):")
    for p in tainted:
        print(f"  {_rel(p):45s} {'[direct]' if direct[p] else '[transitive]'}")
    ok, err = prove_core_ccdc_free(core)
    print(f"\nCORE import+run with CCDC BLOCKED: {'PASS ✓' if ok else 'FAIL ✗ — ' + str(err)}")
    nb_ok, issues = check_no_bundled_ccdc()
    print(f"NO CCDC software/data bundled    : {'PASS ✓' if nb_ok else 'FAIL ✗'}")
    for it in issues:
        print(f"    ! {it}")
    # Ship model: the CCDC-dependent modules ARE shippable (our own wrapper code) but run ONLY with
    # the user's own CCDC API licence.  Legal iff (a) core needs no CCDC and (b) no CCDC software/data
    # is bundled.  Both must hold.
    return 0 if (ok and nb_ok) else 1


if __name__ == "__main__":
    sys.exit(main())
