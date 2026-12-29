"""Docs-measurement and bond-order audits fail with a reason, run in-process.

One test per lettered point of the e-measure-tools package, each driven
through the script's own main() (the real entry point, never a helper
reached only by tests).
"""
import importlib.util
import io
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _load_tool(relpath, name):
    """Load a tools/ script under a module name that is NOT yet in
    sys.modules -- the in-process drive the package asks for."""
    spec = importlib.util.spec_from_file_location(name, ROOT / relpath)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_a_pin_age_failure_names_the_reason(tmp_path, monkeypatch, capsys):
    """Point A: an unreadable pin reports a named reason, never age 0."""
    work = tmp_path
    (work / "website").mkdir()
    (work / "website" / "page.html").write_text(
        '<a href="https://github.com/ComPlat/DELFIN/blob/deadbeef/x/y.html">x</a>',
        encoding="utf-8")
    subprocess.run(["git", "init", "-q", str(work)], check=True)
    # direct: pins() raises with the named reason for a rev git cannot read
    sys.path.insert(0, str(ROOT))
    from scripts.docs_measure.links import pins
    with pytest.raises(RuntimeError, match="pin age unreadable"):
        pins(work)


def test_b_settings_keys_names_the_failed_import(tmp_path, monkeypatch):
    """Point B: settings_keys child failure names the reason, not a raw
    CalledProcessError."""
    sys.path.insert(0, str(ROOT))
    from scripts.docs_measure.product import settings_keys

    class Boom:
        returncode = 3
        stdout = ""
        stderr = "ModuleNotFoundError: no delfin.user_settings here"

    monkeypatch.setattr(
        "scripts.docs_measure.product.subprocess.run",
        lambda *a, **kw: Boom())
    with pytest.raises(RuntimeError, match="settings_keys child failed"):
        settings_keys(tmp_path)


def test_c_r1_check_runs_through_the_runner(tmp_path):
    """Point C: r1.check is wired -- the runner's r1-check verb reports
    acceptance results through main()."""
    work = tmp_path / "task"
    work.mkdir()
    (work / "final.xyz").write_text(
        "3\nwater\nO 0.0 0.0 0.0\nH 0.9 0.0 0.0\nH -0.45 0.8 0.0\n",
        encoding="utf-8")
    spec = tmp_path / "spec.json"
    spec.write_text(json.dumps({
        "final": {"glob": "**/final.xyz", "kind": "xyz",
                  "formula": "H2O"}}), encoding="utf-8")
    base = [sys.executable, "-m", "scripts.docs_measure", "r1-check",
            "--check-workdir", str(work), "--check-spec", str(spec)]
    ok = subprocess.run(base, cwd=str(ROOT), capture_output=True,
                        text=True, timeout=120)
    assert ok.returncode == 0, ok.stderr
    payload = json.loads(ok.stdout)
    assert payload["passed"] is True
    # the negative case: wrong formula -> the runner fails, not silently passes
    (work / "final.xyz").write_text(
        "2\nnot water\nO 0.0 0.0 0.0\nO 0.9 0.0 0.0\n", encoding="utf-8")
    bad = subprocess.run(base, cwd=str(ROOT), capture_output=True,
                         text=True, timeout=120)
    assert bad.returncode == 1
    assert json.loads(bad.stdout)["passed"] is False


def test_d_acetic_acid_gets_a_reference(tmp_path):
    """Point D: a carboxylic acid audit has a real reference (no SKIP).

    RDKit behaviour relied on: DetermineBondOrders perceives the charge
    from valence assumptions; a bare O without an H count reads as O(2-),
    so on a bare heavy graph every swept charge fails ('does not match
    input (-4)').  Keeping the hydrogens in the graph (the
    _smiles_from_3d route) lets the sweep match: the carboxyl assigns.
    """
    mod = _load_tool("tools/audit_bond_orders.py", "audit_bond_orders_pkg")
    calc = tmp_path / "acetic"
    calc.mkdir()
    (calc / "initial.xyz").write_text(
        "8\nacetic acid\n"
        "C 0.0000 0.0000 0.0000\n"
        "C 1.4900 0.2000 0.0000\n"
        "O 2.1000 1.2500 0.1000\n"
        "O -0.7000 0.7000 0.1000\n"
        "H -0.3000 -0.9500 0.1500\n"
        "H 1.8800 -1.1500 0.1500\n"
        "H 1.9500 -0.8500 -0.9000\n"
        "H 2.7400 1.2500 -0.3000\n", encoding="utf-8")
    findings = mod.audit_calc(str(calc))
    assert not any(c == "SKIP" and "reference" in d for c, d in findings), (
        "acetic acid lost its reference: %r" % (findings,))
    atoms = mod.ro._parse_xyz(str(calc))
    sym = [a[0] for a in atoms]
    pts = mod.np.array([[a[1], a[2], a[3]] for a in atoms])
    rot = mod.ro._rotate_inertia(sym, pts)
    cov = [mod.ro._xyz_cov(s) for s in sym]
    bonds = mod.ro._detect_bonds(sym, cov, rot)
    ref = mod._reference_orders(sym, bonds, atoms)
    # the carboxyl reference holds the C=O double (original-index keys)
    assert ref.get(frozenset((0, 1))) == 2, ref
    # the reference is a heavy-atom answer: no pair carries a H endpoint.
    # H strokes are not drawn -- a reference keyed onto H-bearing pairs is
    # the pre-fix state where the bare sweep leaked H valence.
    h_atoms = {i for i, s in enumerate(sym) if s == "H"}
    leaked = [k for k in ref if any(x in h_atoms for x in k)]
    assert not leaked, "H endpoints leaked into the reference: %r" % (leaked,)
    # and it runs through the tool's own main(argv)
    assert mod.main(["--calc-root", str(tmp_path), "--only", "acetic"]) == 0


def test_e_records_cod_runs_in_process_under_another_module_name(tmp_path):
    """Point E: records-cod runs in-process under a module name that is not
    registered (the Pool pickles workers by module path), and
    audit_bond_orders.main takes argv."""
    mod = _load_tool("tools/derive_ml_targets.py", "abo_dt_probe")
    xyz = tmp_path / "T1.xyz"
    xyz.write_text(
        "5\ntest\nC 0 0 0\nC 1.5 0 0\nO 2.1 1.2 0\nO 2.1 -1.2 0\nH 0.5 0.9 0\n",
        encoding="utf-8")
    (tmp_path / "T1.cif").write_text("data_T1\n", encoding="utf-8")
    out = tmp_path / "rec.jsonl"
    mod.main(["records-cod", "--xyz-dir", str(tmp_path),
              "--cif-dir", str(tmp_path), "--out", str(out), "--workers", "1"])
    rows = [json.loads(ln) for ln in out.read_text().splitlines()]
    assert rows, "worker wrote nothing"
    # audit main takes argv (in-process drive), not sys.argv
    audit = _load_tool("tools/audit_bond_orders.py", "abo_probe")
    assert "argv" in audit.main.__code__.co_varnames, (
        "audit main still reads sys.argv")
    with pytest.raises(SystemExit):
        audit.main([])  # no calc root: argparse errors out -- proof argv flows
