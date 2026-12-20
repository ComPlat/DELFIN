"""The `swarm wave recall` verb reaches every flag the scorer's main accepts.

Real-run finding (scratch/realrun, probes rcal-fake-scoring and
rcal-live-permodel): the verb parsed only positional model ids and forced
--check, so the fail-closed refusal measured in the cage and the live opt-in
mode were both unreachable from the product entry point. This file pins the
dispatch: the verb's parser accepts --check and --corpus-module, and main()
hands them to review_recall.main verbatim.
"""
import argparse

from delfin.agent import cli_swarm


def test_recall_verb_parser_accepts_check_and_corpus_module():
    parser = cli_swarm.configure_parser(argparse.ArgumentParser())
    args = parser.parse_args(["wave", "recall", "--check",
                              "--corpus-module", "review_defects",
                              "alias-test-model"])
    assert args.check is True, "the verb must accept --check"
    assert args.corpus_module == "review_defects", \
        "the verb must accept --corpus-module with the module name"
    assert args.models == ["alias-test-model"]


def test_recall_dispatch_passes_flags_through_to_review_recall(monkeypatch):
    # The dispatch is the caller the flags need: an import is not a call.
    # Drive main() with a stubbed scorer and record what it was handed.
    # monkeypatch, not a bare assignment: a stub left on the module outlives
    # this file and the next test that drives review_recall.main then runs
    # against it instead of the product.
    handed = {}
    from delfin.agent.swarm import review_recall

    def fake_main(argv, out=print):
        handed["argv"] = argv
        return 0

    # monkeypatch, not assignment: a plain ``review_recall.main = fake_main``
    # outlives this test, and the next file that drove the real main() then
    # called this two-argument stub instead -- a TypeError in an unrelated
    # test whose red reason named nothing this file does.
    monkeypatch.setattr(review_recall, "main", fake_main)
    rc = cli_swarm.main(["wave", "recall", "--check",
                         "--corpus-module", "review_defects",
                         "alias-test-model"])
    assert rc == 0
    assert handed["argv"] == ["--check", "--corpus-module", "review_defects",
                              "alias-test-model"], handed


def test_recall_dispatch_without_flags_sends_only_models(monkeypatch):
    # Bare invocation stays bare: no --check was given, so none is forwarded —
    # the scorer's own fail-closed refusal (no model id / no --check) stays
    # reachable at the boundary it belongs to. The stub takes ``out`` because
    # that is the real signature (review_recall.main(argv, out=print)); a stub
    # narrower than the product fails the caller that passes it.
    handed = {}
    from delfin.agent.swarm import review_recall

    def fake_main(argv, out=print):
        handed["argv"] = argv
        return 2

    monkeypatch.setattr(review_recall, "main", fake_main)
    rc = cli_swarm.main(["wave", "recall", "alias-test-model"])
    assert rc == 2
    assert handed["argv"] == ["alias-test-model"], handed
    assert "--check" not in handed["argv"]
    # And with --check given, it IS forwarded — the flag is not lost.
    rc = cli_swarm.main(["wave", "recall", "--check", "alias-test-model"])
    assert handed["argv"] == ["--check", "alias-test-model"], handed
    assert rc == 2


def test_a_module_that_is_not_a_corpus_is_refused_not_a_traceback(capsys):
    """``--corpus-module NAME`` names a corpus, and anything importable is not one.

    Red on the base: ``--corpus-module json`` imported fine, then raised
    ``AttributeError: module 'json' has no attribute 'defects'`` out of the
    verb -- a traceback where a refusal a script can read is owed, and the
    model id beside it was never even looked at. The input that breaks it is
    exactly a module without ``defects()``/``controls()``, which is why the
    test uses one the standard library ships rather than a hand-made stand-in.
    """
    rc = cli_swarm.main(["wave", "recall", "--check", "--corpus-module", "json",
                         "alias-test-model"])
    assert rc == 2, "a module that is not a corpus must be refused, not raised"
    captured = capsys.readouterr()
    assert "not a corpus module" in captured.out + captured.err
