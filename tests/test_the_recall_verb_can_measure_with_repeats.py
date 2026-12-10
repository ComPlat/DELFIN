"""`swarm wave recall --repeats N` reaches the repeated measurement.

``review_repeats`` exists to report the spread of a recall measurement, and a
module reached only through ``python -m`` is not a capability the product
offers: the verb a person types is ``delfin-agent swarm wave recall``. This
file pins the wire between them, in both directions:

* ``--repeats N`` given -> ``review_repeats.main`` gets the models, the repeat
  count and the corpus module, spelled as that module's own parser reads them;
* no ``--repeats`` -> the one-shot scorer is called exactly as before, so the
  verb's meaning for every existing caller is unchanged (a new flag that
  silently rerouted the old spelling would be a changed default).

Both tests drive ``cli_swarm.main`` -- the entry point -- with the scorer
stubbed, because the call is the thing under test, not a model's answers. The
stub takes ``out`` because ``review_repeats.main`` does: a stub narrower than
the product fails the caller that passes it.
"""
from __future__ import annotations

import argparse

from delfin.agent import cli_swarm


def test_the_verb_accepts_a_repeat_count():
    parser = cli_swarm.configure_parser(argparse.ArgumentParser())
    args = parser.parse_args(["wave", "recall", "--repeats", "3",
                              "alias-test-model"])
    assert args.repeats == 3
    # Absent, it is None: "not asked for" must stay distinguishable from
    # "asked for once", or the bare verb would be rerouted to the new path.
    bare = parser.parse_args(["wave", "recall", "alias-test-model"])
    assert bare.repeats is None


def test_the_dispatch_hands_repeats_to_the_repeated_measurement(monkeypatch):
    handed = {}
    from delfin.agent.swarm import review_repeats

    def fake_main(argv, out=print):
        handed["argv"] = argv
        return 0

    monkeypatch.setattr(review_repeats, "main", fake_main)
    rc = cli_swarm.main(["wave", "recall", "--repeats", "3",
                         "alias-test-model"])
    assert rc == 0
    assert handed["argv"] == ["--models", "alias-test-model",
                              "--repeats", "3"], handed


def test_the_dispatch_carries_the_corpus_module_to_it(monkeypatch):
    handed = {}
    from delfin.agent.swarm import review_repeats

    def fake_main(argv, out=print):
        handed["argv"] = argv
        return 0

    monkeypatch.setattr(review_repeats, "main", fake_main)
    cli_swarm.main(["wave", "recall", "--repeats", "2",
                    "--corpus-module", "review_defects", "alias-test-model"])
    assert handed["argv"] == ["--models", "alias-test-model", "--repeats", "2",
                              "--corpus-module", "review_defects"], handed


def test_without_the_flag_the_one_shot_scorer_is_still_the_one_called(
        monkeypatch):
    """The old spelling must not be rerouted: it is what every caller uses."""
    called = {}
    from delfin.agent.swarm import review_recall, review_repeats

    def fake_recall_main(argv, out=print):
        called["recall"] = argv
        return 0

    def fake_repeats_main(argv, out=print):
        called["repeats"] = argv
        return 0

    monkeypatch.setattr(review_recall, "main", fake_recall_main)
    monkeypatch.setattr(review_repeats, "main", fake_repeats_main)
    rc = cli_swarm.main(["wave", "recall", "alias-test-model"])
    assert rc == 0
    assert called.get("recall") == ["alias-test-model"], called
    assert "repeats" not in called, (
        "a bare `wave recall` was rerouted to the repeated measurement")


def test_a_refusal_from_the_repeated_measurement_reaches_the_caller(
        monkeypatch):
    """Exit code 2 is the module's own refusal; the verb must not swallow it."""
    from delfin.agent.swarm import review_repeats

    def refusing_main(argv, out=print):
        out("--repeats must be between 1 and 20, not 0")
        return 2

    monkeypatch.setattr(review_repeats, "main", refusing_main)
    rc = cli_swarm.main(["wave", "recall", "--repeats", "1",
                         "alias-test-model"])
    assert rc == 2
