"""The recovery verdict agrees with orca_read's normal-termination reading.

The task asked to switch the normal-termination read onto delfin.orca_read
where behaviour provably does not change.  This test pins that agreement on
PUBLIC fixtures committed under tests/fixtures/orca611/<name>/<name>.out: a
run ``orca_read`` reports as TERMINATED_NORMALLY is never a recovery error,
and the SCF-not-converged fixture (not terminated) is the recovery error the
engine must answer.

The four fixtures are synthetic, written for DELFIN in the committed house
form (tests/fixtures/orca611/synth_h2o/synth_h2o.out and
tests/fixtures/orca_experience/scf_failure/run2.out): no licensed program
output, so the test runs on every machine.  The private fixture store
(DELFIN_PRIVATE_FIXTURES) stays as an EXTRA source for real-ORCA runs --
it is never the only path.
"""
from pathlib import Path

from delfin import orca_read
from delfin.orca_recovery import OrcaErrorDetector, OrcaErrorType

# The lc1 helper keeps the private store as an EXTRA source: the committed
# public path is authoritative now that the four fixtures are committed.
from tests.test_lc1_fixtures_helper import lc1_fixture_dir


#: The repository root, so the store check does not depend on the CWD.
_REPO = Path(__file__).resolve().parents[1]


def _fixture_root(name: str) -> Path:
    """The specific orca611 subfolder: the committed public path, else the
    private store (skip without the env var)."""
    return lc1_fixture_dir(f"tests/fixtures/orca611/{name}")

# name -> (orca_read TERMINATED_NORMALLY expected, analyze_output expected)
# measured once by scratch/recorder.py over the committed fixtures.
EXPECT = {
    "h2o_optfreq": (True, None),
    "h2o_tddft": (True, None),
    "o2_triplet": (True, None),
    "scf_not_converged": (False, OrcaErrorType.LEANSCF_NOT_CONVERGED),
}


def test_recovery_fixture_store_is_complete():
    """Precondition: every pinned fixture must exist on the committed
    public path, so the verdict tests below can never silently skip."""
    missing = [name for name in EXPECT
               if not (_REPO / 'tests/fixtures/orca611' / name
                       / f'{name}.out').is_file()]
    assert missing == [], (
        f'public fixtures missing (the skip would hide the claim): {missing}')


def test_recovery_verdict_matches_orca_read_termination():
    for name, (term_expected, ana_expected) in EXPECT.items():
        out = _fixture_root(name) / f"{name}.out"
        term = orca_read.read(out.parent, name, orca_read.Quantity.TERMINATED_NORMALLY)
        ana = OrcaErrorDetector.analyze_output(out)
        assert term.value is term_expected, f"{name}: orca_read term {term.value}"
        assert ana is ana_expected, f"{name}: analyze_output {ana}"


def test_a_fixture_orca_read_says_terminated_is_never_a_recovery_error():
    for name in ("h2o_optfreq", "h2o_tddft", "o2_triplet"):
        out = _fixture_root(name) / f"{name}.out"
        term = orca_read.read(out.parent, name, orca_read.Quantity.TERMINATED_NORMALLY)
        assert term.value is True
        assert OrcaErrorDetector.analyze_output(out) is None
