"""The MANTA2 rebuild (delfin.manta.manta2, the "MANTA2 rebuild" option, on by default).

What is pinned here:

* PARITY: ``proto_dg.rebuild()`` gives, byte for byte, what the MEASURED source gave -- the round-34
  prototype the development-set numbers were built with, run as a command line with the 23-switch
  stack (sha256 of the emitted text per system, stored in fixtures/manta2_port/rebuilt_sha256.tsv).
  The bytes depend on the RDKit / numpy / networkx release AND on the BLAS kernel numpy runs on, so
  the table holds one column per (environment, kernel): the CI fast leg (.github/ci/constraints-ci.txt)
  and the reference environment (env/reference-environment.lock, the one the development set was
  measured in), each under the OpenBLAS kernels CI runners load (see blas_tag).  In any other
  environment the parity tests skip and say why.  The inputs are MANTA ensembles stored as fixtures
  (reference_<slug>.xyz), so the parity tests do not depend on MANTA itself.
* STRUCTURE, on every machine: besides the bytes, every rebuilt frame has the atom order and the bond
  graph of a frame of the same isomer in the stored reference rebuild (rebuilt/<slug>.xyz.gz), and the
  set of isomers is the reference's.  On a kernel with no recorded column this is what is asserted;
  the bytes then only warn (see assert_parity).
* DETERMINISM: the same bytes twice in one process, in the opposite system order the second time
  (no state leaks from one system into the next), and in a fresh process under hostile DELFIN_* knobs.
* The package knobs (R-1): every DELFIN_* name in delfin.manta.ml_tables and
  delfin.manta._oxidation_state is in ``_PACKAGE_ENV``, absent while the rebuild runs, restored after.
* The setting: delfin-manta, the dashboard's MANTA button and CONTROL put ``DELFIN_MANTA2=1`` into the
  build environment by default (cli_manta.construction_env, the one definition); --no-manta2-rebuild,
  the dashboard setting Off or DELFIN_MANTA2=0 give MANTA's own frames, byte-identical to MANTA
  without the option (slow tier).

Fast tier: everything that needs no real MANTA build (small systems, seconds).  Slow tier
(``@pytest.mark.slow``): every system, the OFF byte identity against MANTA, and the end-to-end
CLI/dashboard builds.  Run directly as ``python tests/test_manta2_port.py <mode> ...`` for the
subprocess sides (that is how the tests call it), and as ``record-rebuilt`` / ``record-off`` to print
this environment's and kernel's column of the two tables (another kernel: set OPENBLAS_CORETYPE).
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import re
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
FIXTURES = HERE / "fixtures" / "manta2_port"
MANTA2_DIR = ROOT / "delfin" / "manta" / "manta2"

# The build the OFF references were recorded with (delfin.common.manta_build.run_isomers_isolated).
# The MANTA ensemble depends on the worker count (DELFIN_MAX_*_WORKERS default from the cpu count:
# [Pt](Cl)(Cl)(N)N gives a different but deterministic ensemble with 1, 4, 8 or 16 workers), so the
# references were recorded with 4 and the OFF test pins 4.
KW = {"deterministic": True, "quality_mode": "normal"}
WORKERS = {"DELFIN_MAX_PROCESS_WORKERS": "4", "DELFIN_MAX_THREAD_WORKERS": "4"}

# The 23-switch round-34 arm, independent of the module so a typo in _REBUILD_STACK cannot pass.
R34ON = {
    "PDG_MAP_HEAVY", "PDG_OWNSHELL", "PDG_MAP_PREFILTER", "PDG_SP2_NITROGEN", "PDG_OWN_ON_EMPTY",
    "PDG_RIGID_BACKBONE", "PDG_BACKBONE_PLANAR_ONLY", "PDG_DETERMINISTIC", "PDG_DCOUNT_CN4",
    "PDG_OWN_ISO_STRICT", "PDG_GATE_HYB", "PDG_OWN_UFFMETAL", "PDG_UFF_SHAPE", "PDG_HAPTO_CENTROID",
    "PDG_OCT_FEASIBLE", "PDG_HYDRIDE_COV", "PDG_POLY_FEASIBLE", "PDG_POLY_NO_PBP", "PDG_GATE_LONEPAIR",
    "PDG_ORDER_SHELLFIRST", "PDG_ORDER_TRANSINF", "PDG_ORDER_XTALFIRST", "PDG_ORDER_DCNT4",
}

# Knob values a user environment may carry that change the package tables (R-1 hostile test).
HOSTILE = {
    "DELFIN_NEW_ML_PAIRS": "1", "DELFIN_MH_TABLE_FALLBACK": "1", "DELFIN_FFFREE_METALLOID_MD_LEN": "1",
    "DELFIN_FFFREE_METALLOID_MD_BOTH": "1", "DELFIN_OXSTATE_CUT": "1", "DELFIN_FFFREE_ML_TARGETS_BV": "1",
    "DELFIN_FFFREE_MC_LEN_CRYSTAL": "1", "DELFIN_ML_ME_BANDS": "1",
}


def slug(smiles: str) -> str:
    return re.sub(r"[^A-Za-z0-9]", "_", smiles)[:60]


def read_systems():
    """fixtures/manta2_port/systems.txt: 'SMILES<TAB>tag,tag' lines; '#' comments."""
    out = []
    for line in (FIXTURES / "systems.txt").read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        smi, _, tags = line.partition("\t")
        out.append((smi.strip(), set(t.strip() for t in tags.split(",") if t.strip())))
    return out


def read_ensemble(path: Path):
    """A stored MANTA ensemble: '# header' line, then per frame '### <label>' and the xyz text."""
    ens, lab, lines = [], None, []
    for ln in path.read_text().splitlines(keepends=True):
        if ln.startswith("# ") and lab is None and not ens and not lines:
            continue
        if ln.startswith("### "):
            if lab is not None:
                ens.append(("".join(lines), lab))
            lab, lines = ln[4:].rstrip("\n"), []
        else:
            lines.append(ln)
    if lab is not None:
        ens.append(("".join(lines), lab))
    return ens


def read_expected(name: str = "rebuilt_sha256.tsv"):
    """fixtures/manta2_port/rebuilt_sha256.tsv: slug, environment|kernel, frames, sha256 of
    ''.join(rebuild(...)); off_sha256.tsv: slug, environment|kernel, sha256 of MANTA's own ensemble text.
    Returns {environment|kernel: {slug: (frames, sha256)}} (frames None for the OFF table)."""
    out = {}
    for line in (FIXTURES / name).read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        s, env, *n, sha = line.split("\t")
        out.setdefault(env, {})[s] = (int(n[0]) if n else None, sha)
    return out


def package_tag() -> str:
    """The releases the rebuilt bytes depend on (ETKDG and UFF in RDKit, numpy, the VF2 order of networkx)."""
    import networkx
    import numpy
    import rdkit

    return f"rdkit{rdkit.__version__}-numpy{numpy.__version__}-networkx{networkx.__version__}"


def blas_tag() -> str:
    """The BLAS kernel numpy's linear algebra runs on: 'openblas-<version>-<kernel>'.

    OpenBLAS picks its kernel for the CPU when it loads (an AVX-512 one, an AVX2 one, or the generic
    Prescott one for a CPU it does not know), and the kernels round the same product differently in the
    last bit.  The rebuild superposes, embeds and minimises from those numbers, so a last-bit difference
    becomes a different conformer, and the bytes are a function of the kernel: measured 2026-12-18, the
    slow-tests runs that failed got, byte for byte, what this suite gives on the recording host under
    OPENBLAS_CORETYPE=Haswell (AVX2 runners) or Prescott (one runner whose CPU this OpenBLAS does not
    know), and the green run had an AVX-512 kernel like the recording host.  Thread counts change nothing.
    'blas-unknown' when the kernel cannot be read (no threadpoolctl, or not one library numpy loaded).
    numpy is imported at the top of this module, so its BLAS is loaded when this runs."""
    try:
        from threadpoolctl import threadpool_info
    except ImportError:
        return "blas-unknown"
    libs = [d for d in threadpool_info() if d.get("user_api") == "blas"]
    own = [d for d in libs if Path(d.get("filepath") or "").parent.name.startswith("numpy")] or libs
    if len(own) != 1 or not own[0].get("architecture"):
        return "blas-unknown"
    return f"{own[0].get('internal_api')}-{own[0].get('version')}-{own[0]['architecture']}"


SYSTEMS = read_systems()
TABLES = read_expected()
OFF_TABLES = read_expected("off_sha256.tsv")
PKG_TAG = package_tag()
BLAS_TAG = blas_tag()
ENV_TAG = f"{PKG_TAG}|{BLAS_TAG}"
# The column the stored texts (rebuilt/<slug>.xyz.gz, reference_<slug>.xyz) were recorded in.
REFERENCE_COLUMN = "rdkit2026.03.5-numpy1.26.4-networkx3.6.1|openblas-0.3.23.dev-Cooperlake"
EXPECTED = TABLES.get(ENV_TAG, {})
OFF_EXPECTED = {s: sha for s, (_n, sha) in OFF_TABLES.get(ENV_TAG, {}).items()}
# Every kernel recorded for this environment: bytes that match one of them are a known kernel's.
PKG_TABLES = {k: v for k, v in TABLES.items() if k.split("|")[0] == PKG_TAG}
OFF_PKG_TABLES = {k: v for k, v in OFF_TABLES.items() if k.split("|")[0] == PKG_TAG}
needs_reference = pytest.mark.skipif(
    not PKG_TABLES, reason=f"no MANTA2 parity reference recorded for this environment ({PKG_TAG}); "
                           f"recorded: {', '.join(sorted({k.split('|')[0] for k in TABLES}))}")
needs_off_reference = pytest.mark.skipif(
    not OFF_PKG_TABLES, reason=f"no MANTA OFF reference recorded for this environment ({PKG_TAG}); "
                               f"recorded: {', '.join(sorted({k.split('|')[0] for k in OFF_TABLES}))}")
PAR = [s for s, t in SYSTEMS if "par" in t]
FAST = [s for s, t in SYSTEMS if "fast" in t]
OFF = [s for s, t in SYSTEMS if "off" in t]


def rebuilt_text(smiles: str) -> str:
    """What the recorder hashed: the rebuild of the stored MANTA ensemble, '' when rebuild() raises
    its documented RuntimeError (no frame came out)."""
    from delfin.manta.manta2 import proto_dg

    frames = proto_dg._ensemble_to_frames(read_ensemble(FIXTURES / f"reference_{slug(smiles)}.xyz"), "manta2")
    try:
        return "".join(proto_dg.rebuild(smiles, frames))
    except RuntimeError:
        return ""


def reference_rebuild(smiles: str) -> str:
    """The rebuilt text recorded in REFERENCE_COLUMN (its sha256 is that column's entry)."""
    return gzip.decompress((FIXTURES / "rebuilt" / f"{slug(smiles)}.xyz.gz").read_bytes()).decode()


_REBUILT_HEADER = re.compile(r"^\S+ frame\d+ (?P<isomer>.+?)(?:/c\d+)? tool=proto_dg$")


def rebuilt_frames(text: str):
    """[(isomer, elements, coordinates)] of a rebuilt text: xyz blocks whose comment line names the
    isomer, '/c<k>' the conformer."""
    lines, out, i = text.splitlines(), [], 0
    while i < len(lines):
        n, head = int(lines[i]), _REBUILT_HEADER.match(lines[i + 1])
        assert head, lines[i + 1]
        atoms = [ln.split() for ln in lines[i + 2:i + 2 + n]]
        out.append((head["isomer"], tuple(a[0] for a in atoms), np.array([[float(v) for v in a[1:4]] for a in atoms])))
        i += 2 + n
    return out


# A pair is BONDED below 1.15 x the sum of the covalent radii (RDKit's table) and APART above 1.35 x; in
# between it is a contact neither side is held to.  A single cut at 1.25 x is not machine-independent:
# measured 2026-12-18, a Pt...C contact of a dangling chelate arm in MANTA's own T-shaped conformers sits
# on it and falls on either side depending on the kernel.
BONDED, APART = 1.15, 1.35
# The length of a bond may differ from the same atom pair in the matching reference frame by this much.
# Measured 2026-12-18, largest difference to the best-matching reference frame of the isomer: rebuild
# 0.010 A (AVX2, Sandybridge, Nehalem kernels), 0.087 A (Prescott), 0.137 A (reference environment);
# MANTA's own ensembles 0.008 A.  The largest are metal-donor bonds of the pincer's soft path.
BOND_TOL = 0.15


def _pair_geometry(elements, xyz):
    """(distances, distances / sum of covalent radii) of every atom pair, upper triangle, flattened."""
    from rdkit import Chem

    table = Chem.GetPeriodicTable()
    r = np.array([table.GetRcovalent(e) for e in elements])
    d = np.linalg.norm(xyz[:, None] - xyz[None], axis=2)
    iu = np.triu_indices(len(elements), 1)
    return d[iu], (d / (r[:, None] + r[None]))[iu]


def _same_bonds(a, b) -> bool:
    """No bond of either frame is apart in the other, and every bond of either has the other's length
    within BOND_TOL."""
    (da, ra), (db, rb) = a, b
    bonded = (ra < BONDED) | (rb < BONDED)
    if ((ra < BONDED) & (rb > APART)).any() or ((rb < BONDED) & (ra > APART)).any():
        return False
    return bool((np.abs(da - db)[bonded] <= BOND_TOL).all())


def assert_same_structure(what: str, got, ref) -> None:
    """got, ref: [(isomer, elements, coordinates)].  The same set of isomers, and every frame has the atom
    order of a reference frame of its isomer and that frame's bonds (_same_bonds).

    This is what holds on every BLAS kernel measured (2026-12-18: the 29 rebuilt and 23 MANTA systems under
    the AVX-512, AVX2, Sandybridge, Nehalem and Prescott kernels, and the rebuild in the reference
    environment).  Not the Cartesian coordinates -- a last-bit difference in a superposition becomes
    another ligand conformer, up to several A away -- nor the frame count per isomer (the soft paths and
    MANTA keep another set of conformers), nor the donor angles (a soft-path frame of the pincer relaxes
    into another polyhedron under the Prescott kernel than under AVX-512, up to 84 deg apart); on a
    recorded kernel the bytes pin all of these exactly."""
    want = {}
    for isomer, elements, xyz in ref:
        want.setdefault(isomer, []).append((elements, _pair_geometry(elements, xyz)))
    seen = {isomer for isomer, _e, _x in got}
    assert seen == set(want), (what, "isomers differ", sorted(seen ^ set(want)))
    for isomer, elements, xyz in got:
        frames = [geometry for e, geometry in want[isomer] if e == elements]
        assert frames, (what, isomer, "atom order")
        mine = _pair_geometry(elements, xyz)
        assert any(_same_bonds(mine, f) for f in frames), (what, isomer, "no reference frame has its bonds")


def assert_parity(smiles: str, text: str) -> None:
    """The structure on every machine; the bytes of this environment's kernel where it is recorded, and a
    warning where the kernel is not recorded and the bytes match none that is."""
    s = slug(smiles)
    assert_same_structure(smiles, rebuilt_frames(text), rebuilt_frames(reference_rebuild(smiles)))
    got = (text.count(" tool=proto_dg\n"), hashlib.sha256(text.encode()).hexdigest())
    if EXPECTED:
        assert got == EXPECTED[s], (smiles, ENV_TAG)
    elif got not in {table[s] for table in PKG_TABLES.values()}:
        warnings.warn(f"MANTA2 rebuild of {smiles}: no bytes recorded for this BLAS kernel ({BLAS_TAG}) and "
                      f"none of the recorded kernels' match; the structure matches the reference", stacklevel=2)


def check(smiles: str) -> str:
    text = rebuilt_text(smiles)
    assert_parity(smiles, text)
    return text


# ------------------------------------------------------------------------------------------- fixtures
def test_every_system_has_its_input_and_its_reference():
    assert len(PAR) >= 29 and len(FAST) >= 12 and len(OFF) >= 23
    assert len({k.split("|")[0] for k in TABLES}) >= 2, "CI leg and reference environment"
    for table in (TABLES, OFF_TABLES):
        for pkg in {k.split("|")[0] for k in table}:
            kernels = {k.split("|")[1] for k in table if k.split("|")[0] == pkg}
            assert len(kernels) >= 3, (pkg, "the AVX-512, AVX2 and generic kernels CI runners load", kernels)
    for smi in PAR:
        assert (FIXTURES / f"reference_{slug(smi)}.xyz").is_file(), smi
        for table in TABLES.values():
            assert slug(smi) in table, smi
        # The stored structure reference is the text REFERENCE_COLUMN pins.
        text = reference_rebuild(smi)
        assert (text.count(" tool=proto_dg\n"), hashlib.sha256(text.encode()).hexdigest()) == \
            TABLES[REFERENCE_COLUMN][slug(smi)], smi
    for smi in OFF:
        for table in OFF_TABLES.values():
            assert slug(smi) in table, smi
        want = (FIXTURES / f"reference_{slug(smi)}.xyz").read_text().split("\n", 1)[1]
        assert hashlib.sha256(want.encode()).hexdigest() == OFF_TABLES[REFERENCE_COLUMN][slug(smi)][1], smi
    assert set(FAST) <= set(PAR) and set(OFF) <= set(PAR)


def test_the_parity_set_covers_the_hard_kinds():
    """CN 2 to 7, a hapto ligand (eta4, the hapto-centroid path), a macrocycle, a pincer, a dimetal
    and a system whose rebuild comes out empty (the fallback to MANTA's frames)."""
    must = {"CC1=CC(C)=[C]([Mo+2]([O-])([O-])[C]2=C(C)C=C(C)C=C2C)C(C)=C1",      # CN7 class
            "[Cl][Sn]([Cl])([Cl])[Ir]",                                           # dimetal
            "C1CN2CCN3CCN4CCN1[Ni-4]234",                                        # macrocycle
            "C12=C3C4=C1[Fe]234",                                                # eta4 hapto
            "[PdH](Cl)(P(C)(C)C)P(C)(C)C"}                                       # hydride
    assert must <= set(PAR)
    for table in TABLES.values():
        assert any(table[slug(s)][0] == 0 for s in PAR), "no system exercises the empty-rebuild fallback"


# ------------------------------------------------------------------------------------------- the stack
def test_the_stack_is_the_23_switch_round_34_arm_fixed_on():
    from delfin.manta.manta2 import proto_dg

    assert set(proto_dg._REBUILD_STACK) == R34ON and len(proto_dg._REBUILD_STACK) == 23
    assert all(getattr(proto_dg, n) is True for n in R34ON)
    assert not hasattr(proto_dg, "PDG_POLY_CN789") and not hasattr(proto_dg, "PDG_GATE_KEEP_ISO")


def test_the_module_reads_no_environment_and_names_no_machine_path():
    """No knob is read from the environment (the only os.environ use is the R-1 strip/restore), and
    nothing under delfin/manta/manta2 names a home directory, /tmp, expanduser or a sys.path insert."""
    for path in sorted(MANTA2_DIR.glob("*.py")):
        src = path.read_text()
        for bad in ("/home/", "/tmp", "expanduser", "sys.path", "os.getenv", "os.environ.get",
                    "os.environ[", "argparse", "__main__"):
            assert bad not in src, (path.name, bad)
        uses = re.findall(r"os\.environ\.\w+", src)
        assert set(uses) <= {"os.environ.pop", "os.environ.update"}, (path.name, uses)


# ------------------------------------------------------------------------------------- R-1 package env
def _delfin_names(module_file: str):
    return set(re.findall(r"DELFIN_[A-Z0-9_]+", (ROOT / "delfin" / "manta" / module_file).read_text()))


def test_package_env_covers_every_delfin_name_of_both_modules():
    from delfin.manta.manta2 import proto_dg

    names = _delfin_names("ml_tables.py") | _delfin_names("_oxidation_state.py")
    assert names, "the scan found nothing -- the modules moved"
    assert names <= set(proto_dg._PACKAGE_ENV), sorted(names - set(proto_dg._PACKAGE_ENV))
    assert {"DELFIN_OXSTATE_CUT", "DELFIN_FFFREE_ML_TARGETS_BV", "DELFIN_FFFREE_MC_LEN_CRYSTAL",
            "DELFIN_FFFREE_METALLOID_MD_LEN", "DELFIN_MH_TABLE_FALLBACK",
            "DELFIN_NEW_ML_PAIRS"} <= set(proto_dg._PACKAGE_ENV)


def test_the_package_env_is_absent_during_the_rebuild_and_restored_after(monkeypatch):
    from delfin.manta.manta2 import proto_dg

    for k, v in HOSTILE.items():
        monkeypatch.setenv(k, v)
    seen = {}

    def spy(*args):
        seen.update({k: os.environ.get(k) for k in proto_dg._PACKAGE_ENV})
        return ["1\nx frame0 a/c0 tool=proto_dg\nCu  0 0 0\n"], {"status": "ok"}

    monkeypatch.setattr(proto_dg, "pdg_run", spy)
    proto_dg.rebuild("[Cu]", [])
    assert seen and all(v is None for v in seen.values()), seen
    assert {k: os.environ.get(k) for k in HOSTILE} == HOSTILE


def test_ml_lengths_ignore_a_metalloid_knob_set_by_the_user(monkeypatch):
    """The champion metalloid knob changes MANTA's own Cu-Sb length; the rebuild keeps the value the
    measured arm used, and leaves the knob set for MANTA."""
    from delfin.manta import ml_tables as MT
    from delfin.manta.manta2 import proto_dg

    monkeypatch.delenv("DELFIN_FFFREE_METALLOID_MD_LEN", raising=False)
    plain = float(MT._get_ml_bond_length("Cu", "Sb"))
    monkeypatch.setenv("DELFIN_FFFREE_METALLOID_MD_LEN", "1")
    knob = float(MT._get_ml_bond_length("Cu", "Sb"))
    assert knob != plain, "the knob no longer changes the table; pick another pair"
    with proto_dg._package_env_absent():
        assert proto_dg.pdg_ml_len("Cu", "Sb") == plain
    assert os.environ["DELFIN_FFFREE_METALLOID_MD_LEN"] == "1"


def test_the_rebuild_uses_its_own_table_instance():
    """ml_tables adds optional rows at import time; the rebuild's instance is executed without them
    and never replaces MANTA's module in sys.modules."""
    from delfin.manta import ml_tables as MT
    from delfin.manta.manta2 import proto_dg

    own = proto_dg._ml_tables()
    assert own is not MT and sys.modules["delfin.manta.ml_tables"] is MT
    assert proto_dg._ml_tables() is own


def test_pdg_ml_len_values_and_the_unknown_pair_default():
    """MANTA's table values; an unknown pair gets the package's 2.0 A default (R-2), the same on
    every machine; a hydride is the sum of covalent radii (round O')."""
    from delfin.manta.manta2 import proto_dg

    with proto_dg._package_env_absent():
        assert proto_dg.pdg_ml_len("Pt", "Cl") == 2.3
        assert proto_dg.pdg_ml_len("Cu", "N") == 2.0
        assert proto_dg.pdg_ml_len("Cu", "Cl") == 2.25
        assert proto_dg.pdg_ml_len("Fe", "C", 5) == 1.65
        assert proto_dg.pdg_ml_len("Pt", "Xe") == 2.0
        MT = proto_dg._ml_tables()
        assert proto_dg.pdg_ml_len("Ru", "H") == float(MT._COVALENT_RADII["Ru"] + MT._COVALENT_RADII["H"])


# ---------------------------------------------------------------------------------- adapters and gate
def test_a_malformed_atom_line_is_skipped_whole():
    """R-3: a line whose numbers do not parse drops its symbol too, so symbols and coordinates stay
    aligned; a frame without atom lines is skipped."""
    from delfin.manta.manta2 import proto_dg

    ens = [("Cu  0.0 0.0 0.0\nCl  x 1.0 2.0\nCl  2.0 0.0 0.0\nshort line\n", "lin"),
           ("nothing here\n", "empty"),
           ("Cu 0 0 0\n", "")]
    frames = proto_dg._ensemble_to_frames(ens)
    assert [f[0] for f in frames] == ["manta2 frame0 lin", "manta2 frame2 iso"]
    assert frames[0][1] == ["Cu", "Cl"]
    assert frames[0][2].shape == (2, 3) and frames[0][2][1].tolist() == [2.0, 0.0, 0.0]


def test_blocks_to_ensemble_strips_the_conformer_suffix():
    from delfin.manta.manta2 import proto_dg

    out = proto_dg._blocks_to_ensemble(["2\nr frame0 sq-1/c2 tool=proto_dg\nCu 0 0 0\nCl 2 0 0\n", "x\n"])
    assert out == [("Cu 0 0 0\nCl 2 0 0", "sq-1")]


def test_off_returns_the_manta_frames_unchanged(monkeypatch):
    from delfin.smiles_converter import _manta2_rebuild_filter

    monkeypatch.delenv("DELFIN_MANTA2", raising=False)
    ens = [("Cu       0.000000     0.000000     0.000000\n", "Isomer 1")]
    assert _manta2_rebuild_filter(ens, "[Cu](N)(N)(N)(N)") is ens


def test_on_no_non_finite_frame_leaves_the_hook(monkeypatch):
    """The finite-coordinate contract (#36) also covers the rebuilt frames."""
    from delfin import smiles_converter as sc
    from delfin.manta.manta2 import proto_dg

    monkeypatch.setenv("DELFIN_MANTA2", "1")
    ens = [("Cu       0.000000     0.000000     0.000000\n", "Isomer 1")]
    good = ("Cu 0 0 0\nN 2 0 0", "sq-1")
    bad = ("Cu 0 0 0\nN nan 0 0", "sq-2")
    monkeypatch.setattr(proto_dg, "manta2_rebuild_gate", lambda isomers, smiles: [bad, good])
    assert sc._manta2_rebuild_filter(ens, "[Cu](N)(N)(N)(N)") == [good]
    # Only non-finite frames rebuilt: MANTA's own frames stay.
    monkeypatch.setattr(proto_dg, "manta2_rebuild_gate", lambda isomers, smiles: [bad])
    assert sc._manta2_rebuild_filter(ens, "[Cu](N)(N)(N)(N)") is ens


def test_the_gate_keeps_the_manta_frames_when_the_rebuild_fails(monkeypatch):
    from delfin.manta.manta2 import proto_dg

    ens = [("Cu       0.000000     0.000000     0.000000\n", "Isomer 1")]
    metal = "[Cu](N)(N)(N)(N)"

    def boom(*a, **k):
        raise ValueError("forced failure")

    monkeypatch.setattr(proto_dg, "rebuild", boom)
    assert proto_dg.manta2_rebuild_gate(ens, metal) is ens
    monkeypatch.setattr(proto_dg, "rebuild", lambda *a, **k: [])
    assert proto_dg.manta2_rebuild_gate(ens, metal) is ens
    calls = []
    monkeypatch.setattr(proto_dg, "rebuild", lambda *a, **k: calls.append(1) or [])
    assert proto_dg.manta2_rebuild_gate(ens, "CCO") is ens and not calls


@needs_reference
def test_an_empty_rebuild_falls_back_to_manta():
    """A real system whose rebuild emits no frame: the gate returns MANTA's ensemble as it is."""
    from delfin.manta.manta2 import proto_dg

    smi = next(s for s in FAST if not reference_rebuild(s))
    ens = read_ensemble(FIXTURES / f"reference_{slug(smi)}.xyz")
    assert proto_dg.manta2_rebuild_gate(ens, smi) is ens


# -------------------------------------------------------------------------------------------- parity
@needs_reference
def test_parity_and_determinism_fast_tier():
    """The small systems: the stored bytes, twice in one process, the second pass in reverse order and
    byte-identical to the first (on every kernel, recorded or not)."""
    first = {smi: check(smi) for smi in FAST}
    for smi in reversed(FAST):
        assert check(smi) == first[smi], smi


@needs_reference
def test_rebuild_ensemble_is_the_rebuild_in_the_delfin_shape():
    from delfin.manta.manta2 import proto_dg

    smi = next(s for s in FAST if reference_rebuild(s).count(" tool=proto_dg\n") > 3)
    ens = read_ensemble(FIXTURES / f"reference_{slug(smi)}.xyz")
    blocks = proto_dg.rebuild(smi, proto_dg._ensemble_to_frames(ens))
    assert proto_dg.rebuild_ensemble(smi, ens) == proto_dg._blocks_to_ensemble(blocks)
    assert proto_dg.manta2_rebuild_gate(ens, smi) == proto_dg._blocks_to_ensemble(blocks)


@pytest.mark.slow
@needs_reference
@pytest.mark.parametrize("smi", [s for s in PAR if s not in FAST])
def test_parity_slow_tier(smi):
    assert check(smi) == check(smi), smi


@pytest.mark.slow
@needs_reference
def test_the_rebuild_gives_the_same_bytes_in_a_worker_thread():
    """The monomorphism map (the pincer maps no other way) arms SIGALRM only on the main thread; in a
    worker thread (the dashboard's inline mode) the counted step budget alone bounds it, same bytes."""
    from concurrent.futures import ThreadPoolExecutor

    smi = "CCN1C=CN2C3=NC=CC=[N+]3[Pd-3]3([Cl])([C+]12)[C+]1N(CC)C=CN1C1=NC=CC=[N+]13"
    with ThreadPoolExecutor(1) as pool:
        pool.submit(check, smi).result()


def _child_env(tmp: Path, extra: dict | None = None) -> dict:
    from conftest import child_env

    tmp.mkdir(parents=True, exist_ok=True)
    env = {k: v for k, v in child_env(tmp).items() if not k.startswith("DELFIN_")}
    env["PYTHONHASHSEED"] = "0"
    env["PYTHONPATH"] = str(ROOT) + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    env.update(extra or {})
    return env


def _run_self(args, env, cwd, timeout=1800):
    proc = subprocess.run([sys.executable, str(Path(__file__).resolve()), *args], cwd=str(cwd), env=env,
                          capture_output=True, text=True, timeout=timeout)
    assert proc.returncode == 0, (args, proc.stdout[-2000:], proc.stderr[-4000:])
    return proc


@needs_reference
def test_parity_in_a_fresh_process_under_hostile_knobs(tmp_path):
    """A user environment with table-changing DELFIN_* knobs set before delfin is imported: MANTA's
    own ml_tables then carries the extra rows, the rebuild still gives the stored bytes -- and on every
    kernel the bytes this process gives without the knobs."""
    systems = [s for s in FAST][:6]
    out = tmp_path / "hostile.json"
    _run_self(["hostile", str(out), *systems], _child_env(tmp_path, HOSTILE), tmp_path, timeout=600)
    got = json.loads(out.read_text())
    assert got["table_rows_differ"], "the hostile knobs did not change MANTA's table; the test proves nothing"
    for smi in systems:
        assert_parity(smi, got["text"][smi])
        assert got["text"][smi] == rebuilt_text(smi), smi


# ------------------------------------------------------------------------------------------- setting
def test_construction_env_puts_the_rebuild_on_by_default():
    """MANTA2 is the default of every MANTA construction; 'default' (no construction switches) stays
    without it; True / False force it; an explicit DELFIN_MANTA2 in the environment is respected."""
    from delfin.cli_manta import construction_env

    for config in ("champion", "builder", "default"):
        assert construction_env(config, environ={}, manta2=True)["DELFIN_MANTA2"] == "1"
        assert construction_env(config, environ={}, manta2=False)["DELFIN_MANTA2"] == "0"
    assert construction_env("champion", environ={})["DELFIN_MANTA2"] == "1"
    assert construction_env("builder", environ={})["DELFIN_MANTA2"] == "1"
    assert construction_env("default", environ={})["DELFIN_MANTA2"] == "0"
    assert construction_env("champion", environ={"DELFIN_MANTA2": "0"})["DELFIN_MANTA2"] == "0"
    assert construction_env("default", environ={"DELFIN_MANTA2": "1"})["DELFIN_MANTA2"] == "1"
    assert construction_env("champion", environ={"DELFIN_MANTA2": "0"}, manta2=True)["DELFIN_MANTA2"] == "1"


def test_the_cli_default_and_flags_reach_the_build_env(monkeypatch, tmp_path):
    from delfin import cli_manta
    from delfin.common import manta_build

    seen = []

    def fake(smiles, kwargs, timeout=None, env=None):
        seen.append(dict(env or {}))
        return [("Cu       0.000000     0.000000     0.000000", "linear")], None

    monkeypatch.delenv("DELFIN_MANTA2", raising=False)
    monkeypatch.setattr(manta_build, "build_isomers_isolated", fake)
    assert cli_manta.main(["[Cu]", "-o", str(tmp_path / "default"), "-q"]) == 0
    assert cli_manta.main(["[Cu]", "-o", str(tmp_path / "on"), "-q", "--manta2-rebuild"]) == 0
    assert cli_manta.main(["[Cu]", "-o", str(tmp_path / "off"), "-q", "--no-manta2-rebuild"]) == 0
    assert seen[0].get("DELFIN_MANTA2") == "1"
    assert seen[1].get("DELFIN_MANTA2") == "1"
    assert seen[2].get("DELFIN_MANTA2") == "0"
    assert {k: v for k, v in seen[0].items() if k != "DELFIN_MANTA2"} == \
        {k: v for k, v in seen[2].items() if k != "DELFIN_MANTA2"}


def test_the_dashboard_default_and_setting_reach_the_build_env(monkeypatch):
    from delfin.dashboard import input_processing as ip
    from delfin.dashboard import structure_editor as se

    seen = []

    def fake(smiles, kwargs, timeout=None, env=None):
        seen.append(dict(env or {}))
        return [("Cu       0.000000     0.000000     0.000000", "linear")], None

    monkeypatch.setattr(ip, "_isolation_wanted", lambda: True)
    monkeypatch.setattr(ip, "_build_isomers_isolated", fake)
    # The button always builds with the rebuild (the best MANTA); the build itself
    # still takes it off, as delfin-manta --no-manta2-rebuild does.
    from delfin import cli_manta

    se._run_smiles_build("[Cu]", **se._manta_button_kwargs())
    named = dict(se._manta_button_kwargs(), **cli_manta.best_construction("[Cu]"))
    se._run_smiles_build("[Cu]", **dict(named, manta2_rebuild=False))
    assert seen[0].get("DELFIN_MANTA2") == "1"
    assert seen[1].get("DELFIN_MANTA2") == "0"
    assert {k: v for k, v in seen[0].items() if k != "DELFIN_MANTA2"} == \
        {k: v for k, v in seen[1].items() if k != "DELFIN_MANTA2"}
    assert cli_manta.best_construction("[Cu]")["manta2_rebuild"] is True


def manta_frames(path: Path):
    """[(isomer, elements, coordinates)] of a MANTA ensemble file ('### <label>' and xyz lines); the
    isomer is the label without its conformer suffix ('-conf<k>', 'conf<k>', 'conf-<k>')."""
    out = []
    for xyz, label in read_ensemble(path):
        atoms = [ln.split() for ln in xyz.splitlines() if ln.strip()]
        out.append((re.sub(r"-?conf-?\d+$", "", label), tuple(a[0] for a in atoms),
                    np.array([[float(v) for v in a[1:4]] for a in atoms])))
    return out


@pytest.mark.slow
@needs_off_reference
@pytest.mark.parametrize("smi", OFF)
def test_off_is_byte_identical_to_manta(smi, tmp_path):
    """Option off: the MANTA ensemble is the stored one, recorded on main without the rebuild -- byte
    for byte under this kernel's column (MANTA's own bytes depend on the BLAS kernel as the rebuild's
    do: the CI runs that failed here gave what OPENBLAS_CORETYPE=Haswell gives on the recording host).
    On every machine: the same labels, and every frame the atom order and bond graph of the reference
    frame with its label; on a kernel with no column the bytes only warn."""
    out = tmp_path / "off.txt"
    _run_self(["build", smi, str(out)], _child_env(tmp_path, WORKERS), tmp_path)
    ref = FIXTURES / f"reference_{slug(smi)}.xyz"
    assert_same_structure(smi, manta_frames(out), manta_frames(ref))
    sha = hashlib.sha256(out.read_text().encode()).hexdigest()
    if OFF_EXPECTED:
        assert sha == OFF_EXPECTED[slug(smi)], (smi, ENV_TAG)
    elif sha not in {table[slug(smi)][1] for table in OFF_PKG_TABLES.values()}:
        warnings.warn(f"MANTA OFF build of {smi}: no bytes recorded for this BLAS kernel ({BLAS_TAG}) and none "
                      f"of the recorded kernels' match; the structure matches the reference", stacklevel=2)


@pytest.mark.slow
def test_cli_and_dashboard_by_default_give_the_rebuild_of_the_manta_frames(tmp_path):
    """End to end: with no setting at all, delfin-manta and the dashboard's MANTA button both emit
    exactly the rebuild of the frames MANTA emits with --no-manta2-rebuild."""
    from delfin.manta.manta2 import proto_dg

    smi = "Cl[Co+3](Cl)([NH3])([NH3])([NH3])[NH3]"
    sides = {}
    for side in ("cli_off", "cli_on", "dash_on"):
        out = tmp_path / f"{side}.json"
        _run_self([side, smi, str(out)], _child_env(tmp_path / side, WORKERS), tmp_path)
        sides[side] = json.loads(out.read_text())
    off = [(xyz, lab) for lab, xyz in sides["cli_off"]]
    want = proto_dg.rebuild_ensemble(smi, off)
    assert want, "the rebuild of this system must not be empty"
    want = [[lab, [ln for ln in xyz.splitlines() if ln.strip()]] for xyz, lab in want]
    got_cli = [[lab, xyz.splitlines()] for lab, xyz in sides["cli_on"]]
    got_dash = [[lab, xyz.splitlines()] for lab, xyz in sides["dash_on"]]
    assert got_cli == want
    assert got_dash == want


# ----------------------------------------------------------------------------- subprocess sides
def _side_hostile(out: str, systems):
    import delfin.manta.ml_tables as MT                           # imported WITH the hostile knobs
    from delfin.manta.manta2 import proto_dg

    rows_differ = MT._METAL_LIGAND_BOND_LENGTHS != proto_dg._ml_tables()._METAL_LIGAND_BOND_LENGTHS
    text = {s: rebuilt_text(s) for s in systems}
    Path(out).write_text(json.dumps({"table_rows_differ": bool(rows_differ), "text": text}))


def _side_build(smi: str, out: str):
    from delfin.common.manta_build import run_isomers_isolated

    iso, err = run_isomers_isolated(smi, KW, timeout=1800)
    assert err is None and iso, err
    Path(out).write_text("".join(f"### {lab}\n{xyz}" for xyz, lab in iso))


def _side_cli(smi: str, out: str, on: bool):
    from delfin import cli_manta

    d = Path(out).with_suffix(".d")
    code = cli_manta.main([smi, "-o", str(d), "-q"] + ([] if on else ["--no-manta2-rebuild"]))
    assert code == 0
    manifest = json.loads((d / "manifest.json").read_text())
    frames = [[it["label"], "\n".join(cli_manta._atom_lines((d / it["file"]).read_text()))]
              for it in manifest["isomers"]]
    Path(out).write_text(json.dumps(frames))


def _side_dash(smi: str, out: str):
    from delfin import cli_manta
    from delfin.dashboard import structure_editor as se

    result = se._run_smiles_build(smi, **se._manta_button_kwargs())
    assert not result.get("error"), result.get("error")
    frames = [[label, "\n".join(cli_manta._atom_lines(xyz))] for xyz, _n, label in result["isomers"]]
    Path(out).write_text(json.dumps(frames))


def _print_kernel_column(table: str):
    """Print this environment's column (ENV_TAG) for fixtures/manta2_port/<table>_sha256.tsv.  Another
    kernel's column is recorded on any x86-64 host by forcing it, e.g. OPENBLAS_CORETYPE=Haswell (AVX2
    runners) or Prescott (a CPU the OpenBLAS does not know); a forced kernel gives the bytes that kernel
    gives on its own CPU (checked 2026-12-18 against the outputs of the failing CI runs)."""
    import tempfile

    if table == "rebuilt":
        for smi in PAR:
            text = rebuilt_text(smi)
            print(f"{slug(smi)}\t{ENV_TAG}\t{text.count(' tool=proto_dg' + chr(10))}\t"
                  f"{hashlib.sha256(text.encode()).hexdigest()}", flush=True)
        return
    for smi in OFF:
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "off.txt"
            _run_self(["build", smi, str(out)], _child_env(Path(tmp), WORKERS), tmp)
            print(f"{slug(smi)}\t{ENV_TAG}\t{hashlib.sha256(out.read_text().encode()).hexdigest()}", flush=True)


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode in ("record-rebuilt", "record-off"):
        _print_kernel_column(mode.split("-")[1])
    elif mode == "hostile":
        _side_hostile(sys.argv[2], sys.argv[3:])
    elif mode == "build":
        _side_build(sys.argv[2], sys.argv[3])
    elif mode in ("cli_off", "cli_on"):
        _side_cli(sys.argv[2], sys.argv[3], mode == "cli_on")
    elif mode == "dash_on":
        _side_dash(sys.argv[2], sys.argv[3])
    else:
        raise SystemExit(f"unknown mode {mode}")
