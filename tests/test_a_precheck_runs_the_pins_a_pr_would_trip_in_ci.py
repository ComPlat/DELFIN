"""A contributor's precheck trips the project-wide pins before CI does.

A pull request can pass its own tests and still fail CI on a pin that
lives somewhere else: a tool schema without executor dispatch, the
tool-surface registry, ruff's gated selection, the entry points, the
console-script gate, child_env, the licence guard, the TUI's generated
protocol types. ``delfin-dev precheck`` picks those pins from the branch
diff and runs them locally.

Input: a set of changed paths (as ``git diff --name-only origin/main...HEAD``
would list them). Output: the pin test files to run, plus the protocol
regeneration check. The mapping is a table in delfin/dev_precheck.py;
these tests pin the table with sample diffs, and pin the Python protocol
generator against the committed tui/src/protocol/generated.ts.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import delfin.dev_precheck as dev_precheck
from delfin.dev_precheck import (
    PROTOCOL_PIN,
    changed_files,
    generate_protocol_text,
    load_protocol_schema,
    select_pins,
)

REPO = Path(__file__).resolve().parents[1]


def _assert_pins_exist(pins: set[str]) -> None:
    for pin in pins:
        assert (REPO / pin).is_file(), f"pin {pin} does not exist in the repo"


def test_a_tool_schema_change_picks_the_two_tool_pins():
    pins = select_pins(["delfin/agent/api_client.py"])
    assert "tests/test_a_tool_reaches_the_function_behind_it.py" in pins
    assert "tests/test_the_tool_surface_is_exercised.py" in pins
    _assert_pins_exist(pins)


def test_the_pyproject_entry_points_pick_the_entry_point_pins():
    pins = select_pins(["pyproject.toml"])
    assert "tests/test_functional_contracts.py" in pins
    assert "tests/test_an_acting_delfin_command_is_asked.py" in pins
    _assert_pins_exist(pins)


def test_a_protocol_change_picks_the_tui_protocol_pin():
    pins = select_pins(["delfin/agent/service/protocol.py"])
    assert PROTOCOL_PIN in pins


def test_an_agent_user_state_change_picks_the_child_env_pin():
    pins = select_pins(["delfin/agent/terminal_confirm.py"])
    assert "tests/test_a_child_process_writes_into_no_real_home.py" in pins
    _assert_pins_exist(pins)


def test_a_licence_table_change_picks_the_licence_guard():
    pins = select_pins(["REUSE.toml", "LICENSES/MIT.txt"])
    assert "tests/test_every_file_has_a_licence_by_reuse.py" in pins
    assert "tests/test_license_guard.py" in pins
    _assert_pins_exist(pins)


def test_a_launcher_change_picks_the_launcher_checksum_pin():
    pins = select_pins(["tools/windows-launcher/build_package.py"])
    assert "tests/test_windows_launcher.py" in pins
    _assert_pins_exist(pins)


def test_a_changed_test_file_runs_itself():
    pins = select_pins(["tests/test_something_new.py"])
    assert "tests/test_something_new.py" in pins


def test_an_unrelated_change_picks_no_pin():
    assert select_pins(["delfin/xyz_io.py"]) == set()


def test_select_pins_is_a_union_over_several_changed_paths():
    pins = select_pins(["delfin/agent/api_client.py", "pyproject.toml"])
    assert "tests/test_a_tool_reaches_the_function_behind_it.py" in pins
    assert "tests/test_functional_contracts.py" in pins
    _assert_pins_exist(pins)


def test_changed_files_reads_the_branch_diff():
    files = changed_files("HEAD")
    assert isinstance(files, list)


def test_a_deleted_test_file_does_not_fail_the_precheck(tmp_path):
    """A branch may legitimately remove a test file.

    ``git diff --name-only`` lists the deleted path, and ``select_pins`` adds
    every ``tests/*.py`` it sees, so precheck used to hand pytest a file that
    no longer exists and report "file or directory not found" as a pin
    failure. Nothing was measured by that; the branch is failed for editing
    the test suite, which is the one thing a change must be free to do.

    Driven through ``precheck`` itself, not ``select_pins``: the pure function
    still reports what the diff named, which is the useful answer for a
    caller. The filter belongs where the file is about to be run.
    """
    deleted = "tests/test_a_file_this_branch_deleted.py"
    surviving = "tests/test_cm1_public_entry_parity.py"
    assert not (REPO / deleted).exists()
    assert (REPO / surviving).is_file()

    calls: list[list[str]] = []

    def _fake_run(argv, **kwargs):
        calls.append(argv)

        class _Done:
            returncode = 0
            stdout = ""
            stderr = ""

        return _Done()

    real_changed, real_run = dev_precheck.changed_files, dev_precheck.subprocess.run
    dev_precheck.changed_files = lambda *a, **k: [deleted, surviving]
    dev_precheck.subprocess.run = _fake_run
    try:
        # The invariant and collection steps are separate checks with their
        # own tests; they also start their own processes, which this fake
        # replaces with an empty-output stub. Skipped so the pin argument is
        # what this test measures -- the fake's empty stdout is not a
        # collection result and must not be read as one.
        code = dev_precheck.precheck(
            ["--skip-ruff", "--skip-invariants", "--skip-collection"])
    finally:
        dev_precheck.changed_files, dev_precheck.subprocess.run = real_changed, real_run

    assert code == 0, "a deleted test file must not fail the precheck"
    assert calls, "precheck ran no pytest at all"
    pytest_args = [arg for argv in calls if "pytest" in argv for arg in argv]
    assert surviving in pytest_args, (
        f"the file that still exists must still be run: {calls}"
    )
    assert not any(deleted in arg for arg in pytest_args), (
        f"precheck handed pytest the deleted file: {calls}"
    )


def test_the_python_protocol_generator_matches_the_committed_generated_ts():
    schema = load_protocol_schema()
    text = generate_protocol_text(schema)
    committed = (REPO / "tui" / "src" / "protocol" / "generated.ts").read_text(
        encoding="utf-8"
    )
    assert text == committed


def test_the_schema_loader_runs_this_interpreter():
    out = subprocess.run(
        [sys.executable, "-m", "delfin.agent.service.protocol"],
        cwd=REPO,
        capture_output=True,
        text=True,
    )
    assert out.returncode == 0, out.stderr
    assert "protocolVersion" in out.stdout


def test_a_stale_generated_ts_message_names_a_route_that_runs(tmp_path, monkeypatch):
    """The stale-``generated.ts`` message must name a route a contributor can take.

    ``precheck`` used to print "regenerate with delfin-dev precheck
    --write-protocol" and fail. ``precheck``'s parser defines ``--diff``,
    ``--python`` and ``--skip-ruff`` and no other, so the message named a flag
    that does not exist: a contributor following it was sent to an
    ``unrecognized arguments`` error, and the one line that explains a red
    precheck explained nothing. The regeneration that exists is
    ``bun scripts/gen-protocol.ts`` from ``tui`` -- the command the file's own
    header and tui.yml use.

    Driven through ``precheck`` -- the entry point ``delfin-dev precheck``
    forwards to -- with only the diff and the interpreter faked, so the real
    parser, the real generator and the real message are what run.
    """
    repo = tmp_path / "repo"
    (repo / "tui" / "src" / "protocol").mkdir(parents=True)
    stale = "// stale: not what the Python definition generates\n"
    (repo / "tui" / "src" / "protocol" / "generated.ts").write_text(
        stale, encoding="utf-8")

    schema = load_protocol_schema()
    printed: list[str] = []

    def _stderr(text, *args, **kwargs):
        printed.append(str(text))

    def _stdout(text, *args, **kwargs):
        printed.append(str(text))

    monkeypatch.setattr(dev_precheck, "REPO", repo)
    monkeypatch.setattr(dev_precheck, "changed_files",
                        lambda *a, **k: ["delfin/agent/service/protocol.py"])
    monkeypatch.setattr(dev_precheck, "load_protocol_schema", lambda: schema)
    monkeypatch.setattr(sys, "stderr",
                        type("E", (), {"write": staticmethod(_stderr)})())
    monkeypatch.setattr(sys, "stdout",
                        type("O", (), {"write": staticmethod(_stdout)})())

    code = dev_precheck.precheck(
        ["--skip-ruff", "--skip-invariants", "--skip-collection"])

    reported = "".join(printed)
    assert code == 1, f"a stale generated.ts must fail the precheck: {reported!r}"
    assert "generated.ts is stale" in reported, reported
    # The route that exists, named the way its own header names it.
    assert "bun scripts/gen-protocol.ts" in reported, (
        f"the message must name the regeneration that exists: {reported!r}")
    # The route that did not exist, named as if it did.
    assert "--write-protocol" not in reported, (
        f"precheck advertised a flag its parser does not define: {reported!r}")

    # The named route is real: the script is in the tree and is the one
    # tui.yml runs. A message pointing at a script nobody ships is the same
    # defect one path over.
    gen = REPO / "tui" / "scripts" / "gen-protocol.ts"
    assert gen.is_file(), f"{gen} is named but not committed"
    workflow = (REPO / ".github" / "workflows" / "tui.yml").read_text(
        encoding="utf-8")
    assert "bun scripts/gen-protocol.ts" in workflow, (
        "the route in the message is not the step CI runs")


def test_a_protocol_change_does_not_fail_the_precheck_on_a_typescript_pin():
    """A protocol change must not hand pytest a ``.test.ts``.

    ``PIN_MAP`` maps a ``protocol.py`` change to both sides of the wire:
    ``tui/test/protocol/generated.test.ts`` (run by ``bun test`` in tui.yml)
    and the Python pin. ``select_pins`` is right to report both -- that is the
    useful answer for a caller. But ``precheck`` passed the whole set to
    ``python -m pytest``, which cannot collect a ``.test.ts``: it answered
    ``ERROR: not found: ...generated.test.ts`` and ``precheck FAILED: pytest
    pins``. So *every* change to ``protocol.py`` -- exactly the change this
    pin exists to guard -- made the contributor's precheck red, and the pin
    the branch adds never got the chance to be the reason.

    The filter belongs where the files are about to be run, as for a deleted
    test file: ``select_pins`` still names both, ``precheck`` runs the one
    pytest can collect. Driven through ``precheck`` itself with the diff and
    the interpreter faked, so the real filter and the real argv are measured.
    """
    calls: list[list[str]] = []
    real_run = dev_precheck.subprocess.run

    def _fake_run(argv, **kwargs):
        # Fake only the pytest invocation; the schema loader also shells out
        # (`python -m delfin.agent.service.protocol`) and must really run, or
        # the check under test is measured on a mocked interpreter.
        if "pytest" in argv:
            calls.append(list(argv))

            class _Done:
                returncode = 0
                stdout = ""
                stderr = ""

            return _Done()
        return real_run(argv, **kwargs)

    real_changed = dev_precheck.changed_files
    dev_precheck.changed_files = lambda *a, **k: [
        "delfin/agent/service/protocol.py"]
    dev_precheck.subprocess.run = _fake_run
    try:
        code = dev_precheck.precheck(
            ["--skip-ruff", "--skip-invariants", "--skip-collection"])
    finally:
        dev_precheck.changed_files = real_changed
        dev_precheck.subprocess.run = real_run

    assert code == 0, (
        "a protocol change must not fail the precheck on a pin pytest "
        "cannot collect")
    pytest_args = [a for argv in calls if "pytest" in argv for a in argv]
    assert any(a.endswith(".py") for a in pytest_args), (
        f"the Python protocol pin must still be run: {calls}")
    assert not any(a.endswith(".test.ts") for a in pytest_args), (
        f"precheck handed pytest a TypeScript test it cannot collect: {calls}")


def test_the_protocol_pin_set_names_both_pins_and_says_what_it_leaves(
        capsys):
    """The protocol pin set and the skip line are each pinned exactly.

    Three mutations of the wiring this branch landed survive the test above,
    so each is asserted here on its own terms:

    - ``PROTOCOL_PINS`` losing ``PROTOCOL_PIN``: the argv assertions above
      still pass, because pytest would run only the Python pin and precheck
      still exits 0. ``select_pins`` is the function a caller reads, so the
      set membership is asserted on it directly, both names exact.
    - the ``PIN_MAP`` row reverting to ``{PROTOCOL_PIN}``: the Python pin
      would disappear from the same call. The equality below kills it --
      a subset assertion would not.
    - the skip print deleted or reworded: precheck would leave the TS pin
      silently, and a contributor reading the run could not tell why pytest
      did not collect it. The exact line is asserted through ``precheck``
      itself, the entry point that prints it.
    """
    # Mutations 1 and 2: the pin set, through the mapping a change reads.
    pins = select_pins(["delfin/agent/service/protocol.py"])
    assert pins == dev_precheck.PROTOCOL_PINS, (
        "select_pins for a protocol.py change must be exactly "
        f"PROTOCOL_PINS, got {sorted(pins)}")
    assert PROTOCOL_PIN in pins, (
        "the TypeScript pin must stay in PROTOCOL_PINS")
    assert ("tests/test_the_protocol_schema_is_pinned_and_a_breaking_change_"
            "bumps_the_version.py") in pins, (
        "the Python pin must stay in PROTOCOL_PINS")
    _assert_pins_exist(pins)

    # Mutation 3: the skip line, through precheck's own output.
    calls: list[list[str]] = []
    real_run = dev_precheck.subprocess.run

    def _fake_run(argv, **kwargs):
        if "pytest" in argv:
            calls.append(list(argv))

            class _Done:
                returncode = 0
                stdout = ""
                stderr = ""

            return _Done()
        return real_run(argv, **kwargs)

    real_changed = dev_precheck.changed_files
    dev_precheck.changed_files = lambda *a, **k: [
        "delfin/agent/service/protocol.py"]
    dev_precheck.subprocess.run = _fake_run
    try:
        code = dev_precheck.precheck(
            ["--skip-ruff", "--skip-invariants", "--skip-collection"])
    finally:
        dev_precheck.changed_files = real_changed
        dev_precheck.subprocess.run = real_run

    assert code == 0
    out = capsys.readouterr().out
    assert ("not a pytest file, left to its own runner: "
            "tui/test/protocol/generated.test.ts") in out, (
        "precheck must name the pin it leaves to bun, got: "
        + "\n".join(l for l in out.splitlines() if "pin" in l or "runner" in l))
