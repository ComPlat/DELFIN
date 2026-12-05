"""The contract snapshot is regenerated into a directory the caller names.

``plugin_contract.write_golden_snapshots`` is the documented answer to a
loader change that moves the contract (docs/PLUGINS.md: "the golden
comparison goes red until the snapshot is re-derived, committed AND
CONTRACT_VERSION is bumped").

It used to write into the PACKAGE directory (``delfin/agent/pack/contract``)
by default, and ``plugins snapshot`` called it that way -- so running the
command the compatibility promise names REPLACED the tracked goldens. That is
a pin that heals itself: a loader change failed the drift comparison once,
and the next run of the command made it pass with CONTRACT_VERSION
unchanged (measured on the base by adding one hook event: the golden's git
blob moved 97ec48bd -> 58d908dc and the version stayed 1).

What this file pins:

* the command writes where it is told, and its default is NOT the package
  directory -- the tracked goldens' bytes are untouched by any run;
* against the tracked directory it refuses (`exit 1`, nothing written) when
  a pin the tracked document already carries holds a different value while
  CONTRACT_VERSION stands -- so the drift comparison cannot be healed by
  the command that is supposed to gate it;
* the golden carries the loader-derived patterns too (the name patterns,
  the boolean word sets, the role loader's tool-group key), because a
  schema-only golden stayed GREEN when three of those were mutated on the
  base.

RED on origin/main: ``plugins`` is not a subcommand there, so every call
below exits 2 with argparse's "invalid choice". GREEN here.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

from delfin.agent.cli import main as cli_main


def _contract():
    """Imported lazily so this file fails at its ASSERTS on the base.

    A module-level import of a name the base does not define makes the
    whole file fail at COLLECTION with an ImportError, which is red for the
    wrong reason: it would not show the behaviour this file is about. With
    the import inside the test, the base run reaches the call and fails on
    what the call DID.
    """
    from delfin.agent import plugin_contract as pc
    return pc


def _run(argv):
    """cli.main through the real entry point; SystemExit caught."""
    try:
        return cli_main(argv)
    except SystemExit as e:
        return e.code


def _golden_bytes() -> dict[str, bytes]:
    """The tracked goldens, as they sit on disk."""
    d = _contract().schema_snapshot_path()
    return {p.name: p.read_bytes() for p in sorted(d.glob("*.json"))}


def test_the_snapshot_subcommand_exists_and_is_reached_from_cli_main(capsys):
    """The caller that makes the capability reachable (item 7: a call)."""
    code = _run(["plugins", "snapshot"])
    out = capsys.readouterr().out
    assert code == 0, out
    assert f"contract version {_contract().CONTRACT_VERSION}" in out
    # The default is a directory the caller was told about, and NOT the
    # package: the tracked goldens are only replaced by a person's commit.
    written_to = [ln for ln in out.splitlines() if "snapshots to " in ln]
    assert written_to, out
    where = written_to[0].split("snapshots to ", 1)[1].strip()
    assert Path(where).resolve() != _contract().schema_snapshot_path().resolve(), (
        f"the default target is the tracked golden directory: {where}")
    assert "delfin/agent/pack/contract" not in where
    written = Path(where)
    assert (written / "contract.schema.json").is_file(), sorted(
        p.name for p in written.iterdir())
    for kind in _contract().SCHEMAS:
        assert (written / f"{kind}.schema.json").is_file(), kind


def test_the_default_run_cannot_rewrite_the_tracked_goldens(tmp_path, capsys):
    """CONTROL on this pair: on an unchanged contract the base passed too.

    The base's ``plugins snapshot`` DID write the package directory, but it
    wrote the same bytes back (derived == committed), so a byte comparison
    alone cannot see the difference. This test therefore pins the property
    (default run leaves the tracked goldens alone) rather than the defect;
    the defect — a loader change healed by the command — is red in
    ``test_a_moved_pin_is_refused_at_the_tracked_directory`` and measured
    in ``scratch/heal_probe.py`` (base: red then green; branch: red then
    red).
    """
    before = _golden_bytes()
    assert before, "no tracked goldens found"
    assert _run(["plugins", "snapshot"]) == 0
    assert _golden_bytes() == before, (
        "`plugins snapshot` rewrote the tracked goldens; a loader change "
        "would now pass the drift comparison with CONTRACT_VERSION unchanged")


def test_snapshot_out_writes_the_derived_document_where_it_is_told(tmp_path,
                                                                  capsys):
    """What it writes is what the drift test compares against."""
    out_dir = tmp_path / "snapshots"
    assert _run(["plugins", "snapshot", "--out", str(out_dir)]) == 0
    printed = capsys.readouterr().out
    assert str(out_dir) in printed, printed
    snapshot = json.loads(
        (out_dir / "contract.schema.json").read_text(encoding="utf-8"))
    assert snapshot["contract_version"] == _contract().CONTRACT_VERSION
    assert snapshot["schemas"] == _contract().SCHEMAS
    # The loader-derived pins, which no JSON schema of the kind set carries.
    assert snapshot["loader_patterns"] == _contract().loader_patterns()
    for kind, schema in _contract().SCHEMAS.items():
        assert json.loads(
            (out_dir / f"{kind}.schema.json").read_text(encoding="utf-8")
        ) == schema


def test_the_golden_pins_the_loader_patterns_not_only_the_schemas():
    """A schema-only golden was green for three loader mutations (measured
    on the base). The tracked golden now carries them, and each value is
    the loader's own:
    """
    tracked = json.loads(
        (_contract().schema_snapshot_path() / "contract.schema.json").read_text(
            encoding="utf-8"))
    assert tracked["loader_patterns"] == _contract().loader_patterns()
    # And the derived side is the loader's, not a copy: these four ARE the
    # loaders' compiled regex sources / word tuples, by identity of value.
    from delfin.agent.role_specs import _FALSE, _ID_RE, _TRUE
    from delfin.agent.skills import _SKILL_NAME_RE
    from delfin.agent.slash_commands import _NAME_RE
    pins = _contract().loader_patterns()
    assert pins["skill_name"] == _SKILL_NAME_RE.pattern
    assert pins["slash_command_name"] == _NAME_RE.pattern
    assert pins["role_id"] == _ID_RE.pattern
    assert pins["role_bool_true_words"] == sorted(set(_TRUE))
    assert pins["role_bool_false_words"] == sorted(set(_FALSE))
    assert pins["role_tool_group_key"] == "tool_group"


def test_a_moved_pin_is_refused_at_the_tracked_directory(tmp_path, capsys,
                                                         monkeypatch):
    """The refusal that stops the heal, through cli.main.

    Input that makes this FAIL: a golden that a loader change moved while
    ``CONTRACT_VERSION`` stands — which is exactly the state the base
    healed silently. The golden is a COPY under ``tmp_path`` and the module
    is pointed at it through ``monkeypatch`` (undone automatically), so the
    checkout's goldens are never at risk; the code path is the real one,
    because ``write_golden_snapshots`` compares ``out`` against whatever
    ``schema_snapshot_path()`` returns for "this is the tracked directory".
    """
    tracked = tmp_path / "tracked"
    shutil.copytree(_contract().schema_snapshot_path(), tracked)
    document = json.loads((tracked / "contract.schema.json").read_text(
        encoding="utf-8"))
    document["schemas"]["hooks"]["properties"]["hooks"]["properties"][
        "event"]["enum"] += ["BundleHealProbe"]
    (tracked / "contract.schema.json").write_text(
        json.dumps(document, indent=2, sort_keys=True) + "\n",
        encoding="utf-8")
    before = {p.name: p.read_bytes() for p in sorted(tracked.glob("*.json"))}

    monkeypatch.setattr(_contract(), "schema_snapshot_path", lambda: tracked)
    code = _run(["plugins", "snapshot", "--out", str(tracked)])
    out = capsys.readouterr().out

    assert code == 1, out
    assert "CONTRACT_VERSION" in out
    assert "nothing was written" in out
    assert {p.name: p.read_bytes() for p in sorted(tracked.glob("*.json"))} \
        == before, "a refused run still changed the goldens"


def test_the_refusal_names_the_pin_that_moved(tmp_path, capsys, monkeypatch):
    """A refusal that does not say WHICH pin moved sends the reader hunting.

    Input that makes this FAIL: a tracked golden whose ``loader_patterns``
    still says ``tool-groups`` where the loader now reads ``tool_group`` —
    the kind of drift a rename produces.
    """
    tracked = tmp_path / "tracked"
    shutil.copytree(_contract().schema_snapshot_path(), tracked)
    document = json.loads((tracked / "contract.schema.json").read_text(
        encoding="utf-8"))
    document["loader_patterns"]["role_tool_group_key"] = "tool-groups"
    (tracked / "contract.schema.json").write_text(
        json.dumps(document, indent=2, sort_keys=True) + "\n",
        encoding="utf-8")

    monkeypatch.setattr(_contract(), "schema_snapshot_path", lambda: tracked)
    code = _run(["plugins", "snapshot", "--out", str(tracked)])
    out = capsys.readouterr().out
    assert code == 1, out
    assert "loader_patterns.role_tool_group_key" in out, out


def test_a_first_install_of_a_new_pin_is_not_a_move(tmp_path, capsys):
    """The control for the refusal: installing a pin is not moving one.

    A tracked document that does NOT carry ``loader_patterns`` cannot be
    comparing it -- so writing its first value changes no meaning the
    version promises, and refusing that would block the very commit that
    puts the pin in place. Passes on both sides of this package's change in
    spirit (it is the negative control for the refusal above).
    """
    tracked = tmp_path / "tracked"
    shutil.copytree(_contract().schema_snapshot_path(), tracked)
    document = json.loads((tracked / "contract.schema.json").read_text(
        encoding="utf-8"))
    document.pop("loader_patterns", None)      # a pre-pin golden
    (tracked / "contract.schema.json").write_text(
        json.dumps(document, indent=2, sort_keys=True) + "\n",
        encoding="utf-8")

    import delfin.agent.plugin_contract as pc
    original = pc.schema_snapshot_path
    try:
        pc.schema_snapshot_path = lambda: tracked
        code = _run(["plugins", "snapshot", "--out", str(tracked)])
        out = capsys.readouterr().out
    finally:
        pc.schema_snapshot_path = original

    assert code == 0, out
    assert "did not carry" in out, out
    written = json.loads((tracked / "contract.schema.json").read_text(
        encoding="utf-8"))
    assert written["loader_patterns"] == _contract().loader_patterns()


def test_a_document_that_already_matches_is_rewritten_unchanged(tmp_path):
    """The control case that passes on the base: writing the real bytes
    back to an unchanged contract does nothing visible."""
    out_dir = tmp_path / "snapshots"
    assert _run(["plugins", "snapshot", "--out", str(out_dir)]) == 0
    first = {p.name: p.read_bytes() for p in sorted(out_dir.glob("*.json"))}
    assert _run(["plugins", "snapshot", "--out", str(out_dir)]) == 0
    assert {p.name: p.read_bytes() for p in sorted(out_dir.glob("*.json"))} \
        == first


def test_an_unknown_action_names_the_three_that_exist(capsys):
    """The negative case: a typo does not silently succeed.

    argparse owns this refusal (exit 2, not ``main``'s 1), and its message
    names every action that does exist — so the failure tells the caller
    what to type instead.
    """
    code = _run(["plugins", "nonsense"])
    err = capsys.readouterr().err
    assert code == 2
    for action in ("validate", "list", "snapshot"):
        assert action in err
