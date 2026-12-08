"""A settle the minimiser gave up on is not published as a settled structure.

The release settle is what a pull is for: every level of the ramp is a minimum
of the *loaded* surface, which is a real thing and not the structure anybody
wants, and the answer is that structure once the load is off.  The only thing
that makes it that answer is that the minimiser converged -- and L-BFGS-B
answers an energy at whatever geometry it stopped at either way, so its
verdict has to be carried and read.

Both are driven through ``walk_under_load`` itself with the minimiser stood in
for, because the inputs that matter are a budget and a failed reference, and
running a real settle to each of them costs a minute per case.
"""
import numpy as np
import pytest

from delfin.dashboard import climb
from delfin.dashboard import under_load as load

BUTANE = ("4\nbutane\nC 0 0 0\nC 1.5 0 0\nC 2.0 1.4 0\n"
          "C 3.5 1.4 0.3\n")

#: The two carbons of an ethane released from a hard pull the minimiser never
#: finished: 4.9 A apart, which is a wreck and not a structure.
WRECK = ("4\nwreck\nC -2.45 0 0\nC 2.45 0 0\n"
         "H -3.0 0.9 0\nH 3.0 0.9 0\n")

DONE = 'CONVERGENCE: REL_REDUCTION_OF_F_<=_FACTR*EPSMCH'
CAPPED = 'STOP: TOTAL NO. OF ITERATIONS REACHED LIMIT'


def _settle(**more):
    """One relax_under_load answer: converged unless said otherwise."""
    answer = {'ok': True, 'energy': 0.01, 'gradients': 1, 'converged': True,
              'stopped': False, 'refused': 0, 'status': DONE}
    answer.update(more)
    return answer


def _walk(monkeypatch, settles, reference=0.0):
    """walk_under_load whose relaxation answers *settles* in order.

    The last entry answers every further call, so a settle the walk retries
    gets the same verdict.  *reference* is the unloaded single point's energy,
    or a string, in which case the unloaded call raises the way a method with
    no answer for that geometry does.
    """
    from delfin.dashboard import climb as _climb

    queue = list(settles)

    class _Engine:
        def __init__(self):
            self.calls = 0

        def __call__(self, bohr):
            self.calls += 1
            if self.calls == 1 and isinstance(reference, str):
                raise RuntimeError(reference)
            return reference, np.zeros_like(np.asarray(bohr, dtype=float))

    class _FakeLoaded:
        def __init__(self, symbols, numbers, angstrom, *more):
            self.bohr = np.asarray(angstrom, dtype=float) / _climb.BOHR
            self.engine = _Engine()

        def close(self):
            pass

    def _next(loaded, bohr, forces, **_kw):
        answer = queue.pop(0) if len(queue) > 1 else queue[0]
        return dict(answer, bohr=np.asarray(bohr, dtype=float))

    monkeypatch.setattr(load, '_Loaded', _FakeLoaded)
    monkeypatch.setattr(load, 'relax_under_load', _next)
    return load.walk_under_load(
        BUTANE, [{'atom': 0, 'vector': (0.0, 0.0, -6.0)},
                 {'atom': 3, 'vector': (0.0, 0.0, 6.0)}],
        'gfn2', steps=2, force_from=3.0, force_to=90.0)


def test_a_settle_that_did_not_converge_is_not_published_as_settled(
        monkeypatch):
    """RED before the fix: the walk published the wreck under "settled".

    The engine answers at every geometry it is asked about, so ``ok`` is true;
    what is false is the minimiser's own verdict, and folded into ``ok`` it was
    dropped.  ``settled['xyz']`` was then the 4.9 A wreck, which the editor
    reads as "the load came off and this is what is left".
    """
    got = _walk(monkeypatch, [_settle(), _settle(),
                              _settle(energy=0.01, converged=False,
                                      status=CAPPED, xyz=None)])
    # The ramp itself still happened: its levels are answers about the loaded
    # surface, and the load really was taken off.
    assert got['ok'], got['status']
    assert len(got['points']) == 2, got['points']
    # But nothing is published under the word settled, and the reason is said
    # rather than swallowed.
    assert got['settled'] is None, (
        'a settle that did not converge was published as settled')
    assert CAPPED in got['settled_said'], got['settled_said']
    assert 'had not stopped moving' in got['settled_said'], got['settled_said']


def test_a_settle_that_converged_is_published(monkeypatch):
    """The control: the same walk, whose settle converged, is settled.

    Without this the refusal above would also pass for a walk that never
    settled anything -- which proves the refusal and not the fix.
    """
    got = _walk(monkeypatch, [_settle(), _settle(), _settle(energy=-0.02)])
    assert got['ok'], got['status']
    # The property, and only the property: the released structure is published
    # and its energy is quoted against the unloaded start.  Deliberately not
    # the new ``converged`` key, which is what the fix adds -- a control that
    # asserted it would be red on the base for the fix's own reason and would
    # stop being a control.
    assert got['settled'] is not None
    assert got['settled']['energy'] == pytest.approx(
        -0.02 * climb.HARTREE_IN_KCAL, abs=1e-3)


def test_a_settle_that_converged_on_the_second_try_is_published(monkeypatch):
    """A capped settle is retried once from where it got to, and then kept.

    The retry is what makes the guard a fix rather than a refusal: most runs
    that hit the cap are most of the way there, and a fresh budget from the
    geometry they reached converges.
    """
    got = _walk(monkeypatch, [_settle(), _settle(),
                              _settle(converged=False, status=CAPPED),
                              _settle(energy=-0.02)])
    assert got['ok'], got['status']
    # The retry's answer is what gets published, quoted against the start; the
    # capped first attempt left no trace in what is kept.
    assert got['settled'] is not None
    assert got['settled']['energy'] == pytest.approx(
        -0.02 * climb.HARTREE_IN_KCAL, abs=1e-3)


def test_a_reference_that_failed_does_not_take_the_settled_energy_down(
        monkeypatch):
    """RED before the fix: a TypeError out of the walk instead of a result.

    The unloaded single point is the zero every energy in the walk is quoted
    against, and it is allowed to fail -- the levels already answer 0.0 for
    that case at their own site.  The settle dereferenced the ``None``, so a
    method that had no answer about the structure as it was handed over took
    the whole pull down with an exception, after the walk had already found
    its answer.
    """
    got = _walk(monkeypatch, [_settle(), _settle(), _settle(energy=-0.02)],
                reference='the method had no answer for this geometry')
    assert got['ok'], got['status']
    assert got['settled'] is not None, got['settled_said']
    # Quoted against the zero it has, not against a reference that is not one.
    assert got['settled']['energy'] == 0.0, got['settled']['energy']
    # And the levels, which had the guard already, agree with it.
    assert [one['energy'] for one in got['points']] == [0.0, 0.0]
