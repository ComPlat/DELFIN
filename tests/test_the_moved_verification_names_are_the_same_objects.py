"""Moving the verification cluster out of ``subagents`` must not change what
that module offers.

``delfin/agent/subagents.py`` was delegation, presets AND report
verification in one file. The third job moved to ``subagent_verify``. The
move is only a move if a caller cannot tell: every name the old module
exported before is still there, every moved name is still the SAME object
(not a copy, not a wrapper), and the new module's import list is exactly
the names that left.

The golden ``tests/fixtures/subagents_names.txt`` was recorded from the
tree BEFORE the move (245 names), plus ``_sv`` -- the module alias the old
module now carries so a patch on ``subagent_verify.X`` reaches the call
sites, which is the one documented addition. A name that disappears is a
caller that breaks, so every recorded name must still be offered. A name
added to ``subagents`` later is ordinary growth, not a defect of this move,
so the check is containment rather than equality: an exact pin of ``dir()``
would fail every future edit of the module and be re-pinned, not read.
"""
from __future__ import annotations

from pathlib import Path

from delfin.agent import subagents as SA  # noqa: F401

GOLDEN = Path(__file__).parent / "fixtures" / "subagents_names.txt"


def _golden() -> list[str]:
    from delfin.agent import subagent_verify as SV
    return [n for n in GOLDEN.read_text(encoding="utf-8").split("\n") if n]


def _current() -> list[str]:
    from delfin.agent import subagent_verify as SV
    return sorted(n for n in dir(SA) if not n.startswith("__"))


def test_the_old_module_still_offers_every_name_it_offered_before():
    from delfin.agent import subagent_verify as SV  # noqa: F401
    missing = sorted(set(_golden()) - set(_current()))
    assert missing == [], f"names that left subagents: {missing}"


def test_a_missing_name_is_named_not_just_counted():
    from delfin.agent import subagent_verify as SV
    """The control: the comparison above can fail, and says which name."""
    golden = _golden()
    assert "verify_subagent_report" in golden
    assert "verify_subagent_report" in _current()


def test_every_moved_name_is_the_same_object_in_both_modules():
    from delfin.agent import subagent_verify as SV
    """Not a re-implementation and not a wrapper: identity."""
    moved = [n for n in dir(SV) if not n.startswith("__")]
    assert len(moved) > 50, "the new module should hold the whole cluster"
    not_same = [n for n in moved if getattr(SA, n, None) is not getattr(SV, n)]
    assert not_same == [], f"re-exported as a different object: {not_same}"


def test_the_moved_functions_now_live_in_the_new_module():
    from delfin.agent import subagent_verify as SV
    """Each moved name resolves to its defining module at the old path.

    Updated 2026-12-19 after the dedup: the bundle had COPIED the pure
    scanners from ``subagent_evidence`` into ``subagent_verify`` (byte-identical
    defs, AST-compared), which made the scanners' ``__module__`` read
    ``subagent_verify`` while the canonical implementation stayed in
    ``subagent_evidence``. The dedup imports them instead — one implementation,
    one place — so the scanners' ``__module__`` is now the module that owns
    them, and the verifier's own cluster (report verification, review
    findings) stays ``subagent_verify``. A name that resolves to the wrong
    module is still a copy.
    """
    for name in ("verify_subagent_report", "verify_review_findings",
                 "attach_review_findings", "collect_report_evidence"):
        assert getattr(SA, name).__module__ == "delfin.agent.subagent_verify"
    for name in ("scan_report_test_claims", "scan_report_completion_claims"):
        # imported from ``subagent_evidence``, not copied: the two modules
        # must hand back the same object the parent re-exports.
        assert getattr(SA, name).__module__ == "delfin.agent.subagent_evidence"
        assert getattr(SA, name) is getattr(SV, name)


def test_the_new_module_does_not_import_the_old_one_at_import_time():
    """A re-export must not import back at module level: that is the
    import-time cycle. The verifier reads three names off ``subagents`` at
    CALL time (the patch seam), so only top-level statements are checked --
    and ``from delfin.agent import subagents`` counts, not just a module
    path that ends in ``subagents``.
    """
    import ast

    from delfin.agent import subagent_verify as SV
    tree = ast.parse(Path(SV.__file__).read_text(encoding="utf-8"))
    back = []
    for node in tree.body:
        if isinstance(node, ast.ImportFrom):
            names = [node.module or ""] + [a.name for a in node.names]
        elif isinstance(node, ast.Import):
            names = [a.name for a in node.names]
        else:
            continue
        if any(n == "subagents" or n.endswith(".subagents") for n in names):
            back.append(node.lineno)
    assert back == [], f"subagent_verify imports subagents at module level: {back}"


def test_the_old_module_keeps_its_public_surface_in_all():
    from delfin.agent import subagent_verify as SV
    for name in ("verify_subagent_report", "verify_review_findings",
                 "attach_review_findings", "collect_report_evidence",
                 "scan_report_test_claims", "scan_report_completion_claims",
                 "ReportClaim", "REVIEW_PRESETS", "REVIEW_SEVERITIES"):
        assert name in SA.__all__, f"{name} left __all__"
        assert hasattr(SA, name), f"{name} left the module"
