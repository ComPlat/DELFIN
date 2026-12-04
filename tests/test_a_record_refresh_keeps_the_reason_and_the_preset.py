"""A user preset refused by the half-built import comes back, with its reason.

Two defects in one code path, ``_LoadProblemRecord._refresh`` (the re-derive
on first read after the import graph settles):

1. ``__bool__`` called ``dict.__bool__(self)``. ``dict`` has no ``__bool__``
   slot -- it inherits ``__len__`` -- so the first ``if PRESET_LOAD_PROBLEMS:``
   anywhere raised ``AttributeError``. Measured on the base:
   ``bool(delfin.agent.subagents.PRESET_LOAD_PROBLEMS)`` ->
   ``AttributeError: type object 'dict' has no attribute '__bool__'``.

2. The refresh cleared the record and rebuilt it, but DISCARDED the rebuilt
   registry. A user preset under ``~/.delfin/subagents/`` whose tools line
   names tools the half-built vocabulary did not know yet is refused by the
   import-time pass (a user preset is refused for an unknown tool, by
   design) and recorded with its reason. The refresh re-checked it against
   the COMPLETE vocabulary -- the phantom problem disappeared from the
   record -- while the preset stayed missing from SUBAGENT_PRESETS, because
   the rebuilt registry holding it was thrown away. End state measured on
   the branch before the fix: preset missing AND the record ``{}`` -- no
   reason anywhere. Main at least kept the reason; the refresh erased it.

The fix rebuilds into a collector record and updates the LIVE
``SUBAGENT_PRESETS`` in place from the rebuilt registry (the same contract
``reload_subagent_presets`` keeps), so the preset is present and the record
says nothing false. A failed rebuild restores the old record whole instead
of leaving it cleared.

Run in subprocesses: the defect is about import order, which cannot be
variated inside one interpreter. The real entry point is the module's own
first read of ``PRESET_LOAD_PROBLEMS`` -- the same read
``if PRESET_LOAD_PROBLEMS:`` in product code performs.
"""
from __future__ import annotations

import pathlib
import subprocess
import sys
import textwrap

from conftest import child_env

REPO = pathlib.Path(__file__).resolve().parents[1]

PRESET = textwrap.dedent(
    """\
    ---
    name: mytype
    description: a user type for the import-order probe
    tools: [bash, read_file, write_file]
    ---
    Body text.
    """
)

PROBE = textwrap.dedent(
    """
    import json
    import pathlib
    import sys
    from delfin.agent import subagents as SA

    # The first read: this is what triggers the refresh on main and on the
    # branch alike, exactly as ``if PRESET_LOAD_PROBLEMS:`` would.
    try:
        record_nonempty = bool(SA.PRESET_LOAD_PROBLEMS)
        bool_error = ""
    except AttributeError as exc:
        record_nonempty = None
        bool_error = f"{type(exc).__name__}: {exc}"

    print("VERDICT " + json.dumps({
        "bool_error": bool_error,
        "record_nonempty": record_nonempty,
        "record": {pathlib.Path(k).name: list(v)
                   for k, v in SA.PRESET_LOAD_PROBLEMS.items()},
        "has_preset": "mytype" in SA.SUBAGENT_PRESETS,
    }))
    """
)


def _probe(tmp_path, first_import: str) -> dict:
    """Run the probe with *first_import* executed before the subagents read."""
    home = tmp_path / "child_home"
    (home / ".delfin" / "subagents").mkdir(parents=True, exist_ok=True)
    (home / ".delfin" / "subagents" / "mytype_subagent.md").write_text(
        PRESET, encoding="utf-8")
    src = first_import + "\n" + PROBE
    proc = subprocess.run(
        [sys.executable, "-c", src],
        cwd=str(REPO), capture_output=True, text=True,
        env={**child_env(tmp_path), "PYTHONPATH": str(REPO),
             "PATH": "/usr/bin:/bin"},
        timeout=180,
    )
    assert proc.returncode == 0, proc.stderr[-2000:]
    line = [ln for ln in proc.stdout.splitlines() if ln.startswith("VERDICT ")]
    assert line, f"the probe printed no verdict:\n{proc.stdout}\n{proc.stderr}"
    import json
    return json.loads(line[0][len("VERDICT "):])


def test_bool_of_the_record_does_not_raise(tmp_path):
    """Item 1. FALSIFIED by ``dict.__bool__(self)``: the base raises here.

    The control case below (no refresh needed is impossible to reach for
    bool(), but on the FIXED tree every order answers) keeps this honest:
    the assertion is about an answer existing, not about emptiness.
    """
    verdict = _probe(tmp_path, "import delfin.agent.api_client")
    assert verdict["bool_error"] == "", (
        "bool(PRESET_LOAD_PROBLEMS) raised through the record's own "
        f"__bool__: {verdict['bool_error']}")
    assert isinstance(verdict["record_nonempty"], bool)


def test_a_user_preset_the_import_refused_returns_after_the_refresh(tmp_path):
    """Item 2. FALSIFIED on the branch-before-fix: preset missing, record {}.

    With ``api_client`` imported first, the import-time vocabulary is
    incomplete, the user preset's ``tools`` line looks invalid, and the
    user-preset refusal rule drops it. The refresh then re-checks it
    against the complete vocabulary: the preset must be IN the live
    registry, and whatever the record says must not be a phantom.
    """
    verdict = _probe(tmp_path, "import delfin.agent.api_client")
    assert verdict["has_preset"], (
        "the user preset is missing from SUBAGENT_PRESETS although the "
        "refresh re-checked it and found nothing wrong with it: the "
        "rebuilt registry was discarded. Record says: "
        f"{verdict['record']}")


def test_the_import_time_reason_is_not_erased(tmp_path):
    """The record and the registry must agree, on every import order.

    FALSIFIED by the pre-fix state (main): preset present, and the record
    keeping a phantom 'bash' is not a tool complaint; or by the branch's
    {preset missing, record {}}. Either mismatch is the finding.
    """
    for order in ("import delfin.agent.api_client",
                  "import delfin.agent.tool_catalog",
                  "from delfin.agent import subagents"):
        verdict = _probe(tmp_path / order.replace(".", "_").replace(" ", ""),
                         order)
        phantom = [f"{k}: {v}" for k, v in verdict["record"].items()
                   if "mytype" in k and "not a known tool" in str(v)]
        assert not phantom, (
            f"order {order!r}: the record still claims a phantom unknown "
            f"tool after the refresh: {phantom}")
        if not verdict["has_preset"]:
            assert verdict["record"].get("mytype_subagent.md"), (
                f"order {order!r}: mytype is missing from the registry and "
                "the record says nowhere why")


def test_a_failed_rebuild_keeps_the_record_whole(monkeypatch):
    """A rebuild that raises leaves the import-time record as it was, the
    module still pointing at it, the live registry untouched, and a later
    read free to try again. FALSIFIED by clearing the record (or leaving
    the collector bound) when ``_build_preset_registry`` raises: the
    reason a preset was refused would then be nowhere."""
    from delfin.agent import subagents as SA

    record = SA._LoadProblemRecord({"/x/mytype_subagent.md": ["a reason"]})
    monkeypatch.setattr(SA, "PRESET_LOAD_PROBLEMS", record)
    monkeypatch.setattr(SA._LoadProblemRecord, "_refreshed", False)
    presets_before = dict(SA.SUBAGENT_PRESETS)

    def _boom():
        raise RuntimeError("rebuild failed")

    monkeypatch.setattr(SA, "_build_preset_registry", _boom)
    assert bool(record) is True
    assert dict(record) == {"/x/mytype_subagent.md": ["a reason"]}
    assert SA.PRESET_LOAD_PROBLEMS is record
    assert SA._LoadProblemRecord._refreshed is False
    assert dict(SA.SUBAGENT_PRESETS) == presets_before
