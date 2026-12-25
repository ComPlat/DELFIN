"""One reproducibility bundle per scientific result: `delfin repro`.

Red on the base for the reason each test names: ``delfin.repro_bundle``
does not exist there and ``delfin cli.main`` answers "Unknown argument(s)"
for ``repro`` with exit 2. The imports sit INSIDE each test body on
purpose — a module-level import of the missing module makes pytest abort
the file at collection, which reads as "never measured" instead of red.

The bundle's three promises are each driven through the product entry
point (``delfin.cli.main``) or the module's public function:
export holds the run's facts (from its PROVENANCE.json, not a second
recorder); run re-executes and compares within the stated tolerance;
a tampered stored output or a leak in the bundle is detected and refused.

No real ORCA/xtb is needed: the recorded command is re-executed
verbatim, so the test puts a stand-in ``orca`` on PATH that behaves like
the real one in the only aspect the bundle compares — it writes an
output file carrying the energy line. A real-run probe for the
integrator is named in scratch/PR.md.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

_FAKE_ORCA = (
    "#!/bin/bash\n"
    'printf "FINAL SINGLE POINT ENERGY      %s\\n" > output.out\n'
)


def _make_run(tmp_path: Path, energy: str = "-76.41356789") -> Path:
    """A finished single-point run folder with its provenance record."""
    from delfin.provenance_record import build_record, write_record

    run = tmp_path / "run_sp"
    run.mkdir()
    (run / "CONTROL.txt").write_text(
        "method=orca\ninput_file=input.inp\ncharge=0\nmultiplicity=1\n")
    (run / "input.inp").write_text(
        "! B3LYP def2-SVP\n* xyz 0 1\nO 0 0 0\nH 0 0 0.96\n*\n")
    (run / "output.out").write_text(
        " * O   R   C   A   *\nProgram Version 6.1.1\n"
        f"FINAL SINGLE POINT ENERGY      {energy}\n")
    (run / "run.sh").write_text("#!/bin/bash\norca input.inp > output.out\n")
    write_record(build_record(run), run)
    return run


def _crate(bundle: Path) -> dict:
    return json.loads((bundle / "ro-crate-metadata.json").read_text())


def _fake_orca(tmp_path: Path, energy: str, monkeypatch) -> None:
    """Put a stand-in ``orca`` first on PATH that prints ``energy``."""
    bindir = tmp_path / "fakebin"
    bindir.mkdir(exist_ok=True)
    fake = bindir / "orca"
    fake.write_text(_FAKE_ORCA % energy)
    fake.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bindir}{os.pathsep}{os.environ['PATH']}")


# -- export: the bundle holds the run's facts -------------------------------

def test_export_writes_one_bundle_holding_inputs_outputs_and_hashes(tmp_path):
    """`delfin repro export <result>` through the delfin CLI, on the base:
    ``delfin.repro_bundle`` is not there — the import is the red."""
    from delfin import repro_bundle
    from delfin.cli import main as delfin_main

    run = _make_run(tmp_path)
    bundle = tmp_path / "bundle"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    crate = _crate(bundle)

    # inputs, with the hash of the original from the provenance record.
    names = {Path(i["path"]).name for i in crate["inputs"]}
    assert {"CONTROL.txt", "input.inp"} <= names
    # outputs carry their sha256 — and it describes the STORED bytes.
    out = next(o for o in crate["outputs"] if o["path"].endswith("output.out"))
    stored = bundle / out["path"]
    assert out["sha256"] == hashlib.sha256(stored.read_bytes()).hexdigest()
    # the result value a re-run can compare, and its stated tolerance.
    assert out["values"]["electronic_energy_eh"] == -76.41356789
    assert crate["tolerances"]["energy_eh"] == repro_bundle.DEFAULT_TOL_EH
    assert crate["schema_version"] == repro_bundle.BUNDLE_SCHEMA
    # the DELFIN commit, the program version, the recorded command.
    assert crate["delfin"]["commit"] not in (None, "provenance_missing")
    assert crate["software"]["program_version"] == "6.1.1"
    assert crate["commands"] == ["orca input.inp > output.out"]


def test_the_manifest_is_ro_crate_json_ld(tmp_path):
    """The manifest declares itself: @context, a root CreativeWork that
    conformsTo the RO-Crate id and names the dataset, with every stored
    file as a hasPart."""
    from delfin import repro_bundle
    from delfin.cli import main as delfin_main

    run = _make_run(tmp_path)
    bundle = tmp_path / "b"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    crate = _crate(bundle)
    assert "@context" in crate
    assert crate["schema_version"] == repro_bundle.BUNDLE_SCHEMA
    graph = crate["@graph"]
    root = next(n for n in graph if n["@id"] == "ro-crate-metadata.json")
    assert root["conformsTo"]["@id"] == "https://w3id.org/ro/crate/1.1"
    dataset = next(n for n in graph if n["@id"] == "./")
    parts = {p["@id"] for p in dataset["hasPart"]}
    listed = {i["path"] for i in crate["inputs"]} | {o["path"] for o in crate["outputs"]}
    assert parts == listed


def test_export_never_touches_the_source_run_and_never_overwrites(tmp_path):
    """Source files byte-identical after export; a second export into the
    same directory is refused, leaving the first bundle untouched."""
    from delfin import repro_bundle
    from delfin.cli import main as delfin_main

    run = _make_run(tmp_path)
    before = {p.name: p.read_bytes() for p in run.iterdir()}
    bundle = tmp_path / "b"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    first_bytes = (bundle / "ro-crate-metadata.json").read_bytes()
    assert {p.name: p.read_bytes() for p in run.iterdir()} == before
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 2
    assert (bundle / "ro-crate-metadata.json").read_bytes() == first_bytes
    assert repro_bundle.scan_bundle(bundle) == []


def test_agent_model_provider_and_seed_come_from_the_run_manifest(tmp_path):
    """--manifest folds the session manifest's model/provider/seed in
    (run_manifest.read, not a second collector); without one every field
    is provenance_missing, never guessed."""
    from delfin import repro_bundle
    from delfin.cli import main as delfin_main

    run = _make_run(tmp_path)
    mm = tmp_path / "sess.manifest.json"
    mm.write_text(json.dumps({"schema": 1, "model": {
        "id": "some-model", "id_source": "session_metrics",
        "provider": "some-provider", "seed": 17,
        "sampling_source": "configured"}}))
    bundle = tmp_path / "b"
    assert delfin_main(["repro", "export", str(run), str(bundle),
                        "--manifest", str(mm)]) == 0
    agent = _crate(bundle)["agent"]
    assert agent["model_id"] == "some-model"
    assert agent["provider"] == "some-provider"
    assert agent["seed"] == 17

    plain = tmp_path / "b2"
    assert delfin_main(["repro", "export", str(run), str(plain)]) == 0
    assert _crate(plain)["agent"]["model_id"] == "provenance_missing"
    assert repro_bundle.agent_provenance(None)["model_id"] == "provenance_missing"


# -- run: re-execute and compare within the stated tolerance ----------------

def test_run_reproduces_the_stored_single_point(tmp_path, monkeypatch):
    """`delfin repro run <bundle>` re-runs the recorded command in a
    scratch copy and matches within the tolerance: exit 0, one match."""
    from delfin import repro_bundle
    from delfin.cli import main as delfin_main

    run = _make_run(tmp_path, energy="-76.41356789")
    bundle = tmp_path / "b"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    # The stand-in answers 1e-7 apart — inside 1e-5, outside exact equality.
    _fake_orca(tmp_path, "-76.4135679", monkeypatch)
    assert delfin_main(["repro", "run", str(bundle),
                        "--work-dir", str(tmp_path / "rerun")]) == 0
    rep = repro_bundle.run_bundle(bundle, work_dir=str(tmp_path / "rerun2"))
    assert rep.reproduced()
    assert all(c["verdict"] == "match" for c in rep.checks) and rep.checks


def test_run_detects_a_value_outside_the_tolerance(tmp_path, monkeypatch):
    """The same bundle, a re-run 0.01 Eh away: exit 1, verdict differs."""
    from delfin import repro_bundle
    from delfin.cli import main as delfin_main

    run = _make_run(tmp_path)
    bundle = tmp_path / "b"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    _fake_orca(tmp_path, "-76.4000000", monkeypatch)
    assert delfin_main(["repro", "run", str(bundle),
                        "--work-dir", str(tmp_path / "rerun")]) == 1
    rep = repro_bundle.run_bundle(bundle, work_dir=str(tmp_path / "rerun2"))
    assert not rep.reproduced()
    assert [c["verdict"] for c in rep.checks] == ["differs"]


def test_a_tampered_output_is_detected(tmp_path, monkeypatch):
    """Edit one digit of a stored output after export: the bundle's sha256
    no longer describes it, run refuses (exit 1) even though the re-run
    value still matches — the reference itself is untrustworthy."""
    from delfin import repro_bundle
    from delfin.cli import main as delfin_main

    run = _make_run(tmp_path)
    bundle = tmp_path / "b"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    stored = bundle / "outputs" / "output.out"
    stored.write_text(stored.read_text().replace("-76.41356789", "-76.41356790"))
    _fake_orca(tmp_path, "-76.41356789", monkeypatch)
    assert delfin_main(["repro", "run", str(bundle),
                        "--work-dir", str(tmp_path / "rerun")]) == 1
    rep = repro_bundle.run_bundle(bundle, work_dir=str(tmp_path / "rerun2"))
    assert not rep.reproduced()
    assert any("tamper" in c["note"] and c["verdict"] == "differs"
               for c in rep.checks)


def test_a_claimed_output_that_cannot_be_verified_blocks(tmp_path, monkeypatch):
    """A stored output file deleted from the bundle: its check is
    UNAVAILABLE with a recorded sha256 — a claim that cannot be checked.
    run_replay's rule says that blocks reproduction (exit 1), even
    though the re-run value itself matches; absence is never agreement."""
    from delfin import repro_bundle
    from delfin.cli import main as delfin_main

    run = _make_run(tmp_path)
    bundle = tmp_path / "b"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    # Two stored outputs carry the value; delete one of their FILES,
    # leaving its manifest entry (the claim) behind.
    stored = bundle / "outputs" / "run.sh"
    assert stored.is_file()
    stored.unlink()
    _fake_orca(tmp_path, "-76.41356789", monkeypatch)
    assert delfin_main(["repro", "run", str(bundle),
                        "--work-dir", str(tmp_path / "rerun")]) == 1
    rep = repro_bundle.run_bundle(bundle, work_dir=str(tmp_path / "rerun2"))
    assert not rep.reproduced()
    assert any(c["verdict"] == "unavailable" and c["stored"] is not None
               for c in rep.checks)


def test_an_xtb_single_point_exported_and_rerun_reproduces(tmp_path, monkeypatch):
    """The package's proof, xtb half: TOTAL ENERGY ... Eh is stored from
    out.log (not only ORCA's output.out), the recorded command is
    re-executed, and the new value lands within the stated tolerance."""
    from delfin import repro_bundle
    from delfin.cli import main as delfin_main

    run = tmp_path / "run_xtb"
    run.mkdir()
    (run / "CONTROL.txt").write_text("method=xtb\n")
    (run / "mol.xyz").write_text("1\nwater\nO 0 0 0\n")
    (run / "out.log").write_text(
        " TOTAL ENERGY    -5.05655591 Eh\n")
    (run / "run.sh").write_text("#!/bin/bash\nxtb mol.xyz > out.log\n")
    from delfin.provenance_record import build_record, write_record
    write_record(build_record(run), run)

    bundle = tmp_path / "b"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    entry = next(o for o in _crate(bundle)["outputs"]
                 if o["path"].endswith("out.log"))
    assert entry["values"] == {"xtb_total_energy_eh": -5.05655591}

    fake = tmp_path / "fakebin"
    fake.mkdir()
    xtb = fake / "xtb"
    xtb.write_text('#!/bin/bash\nprintf " TOTAL ENERGY    %s Eh\\n" > out.log\n'
                   % "-5.0565559")  # 1e-8 apart: inside, not identical
    xtb.chmod(0o755)
    monkeypatch.setenv("PATH", f"{fake}{os.pathsep}{os.environ['PATH']}")
    rep = repro_bundle.run_bundle(bundle, work_dir=str(tmp_path / "rerun"))
    assert rep.reproduced()
    assert rep.checks and all(c["verdict"] == "match" for c in rep.checks)


def test_a_rerun_writing_none_of_the_recorded_outputs_does_not_reproduce(
        tmp_path, monkeypatch):
    """The re-run's command writes a file the bundle never stored: the
    claim cannot be checked against anything — unavailable, blocks, exit
    1. A match needs the recorded file to actually be written again."""
    from delfin.cli import main as delfin_main

    run = _make_run(tmp_path)
    bundle = tmp_path / "b"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    fake = tmp_path / "fakebin"
    fake.mkdir()
    other = fake / "orca"
    other.write_text("#!/bin/bash\nprintf 'FINAL SINGLE POINT ENERGY  "
                     "-76.41356789\\n' > elsewhere.out\n")
    other.chmod(0o755)
    monkeypatch.setenv("PATH", f"{fake}{os.pathsep}{os.environ['PATH']}")
    assert delfin_main(["repro", "run", str(bundle),
                        "--work-dir", str(tmp_path / "rerun")]) == 1


def test_run_refuses_a_bundle_that_fails_its_redaction_scan(tmp_path):
    """A hand-added credential in a stored file: scan exits 1, and run
    refuses outright (exit 2) — comparing against unchecked evidence is
    not offered as a mode."""
    from delfin import repro_bundle
    from delfin.cli import main as delfin_main

    run = _make_run(tmp_path)
    bundle = tmp_path / "b"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    leak = bundle / "inputs" / "input.inp"
    leak.write_text(leak.read_text()
                    + "\napi_key = Sup3rSecretValueABCDEF\n")
    findings = repro_bundle.scan_bundle(bundle)
    assert any("credential" in f for f in findings)
    assert delfin_main(["repro", "scan", str(bundle)]) == 1
    assert delfin_main(["repro", "run", str(bundle)]) == 2


# -- redaction: the one redactor, enforced on the product path ---------------

def test_exported_bundle_carries_no_home_path(tmp_path):
    """An output naming this machine's home directory: the stored copy
    carries the placeholder instead, its manifest hash describes the
    STORED (redacted) bytes, and the finished bundle passes the scan."""
    from delfin import repro_bundle
    from delfin.cli import main as delfin_main

    run = _make_run(tmp_path)
    out = run / "output.out"
    out.write_text(out.read_text() + f"\nworkspace: {Path.home()}/secret_dir\n")
    from delfin.provenance_record import build_record
    from delfin.provenance_record import write_record
    write_record(build_record(run), run)  # re-record over the edited output

    bundle = tmp_path / "b"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    stored = (bundle / "outputs" / "output.out").read_text()
    assert str(Path.home()) not in stored
    assert "[redacted:identity]" in stored
    crate = _crate(bundle)
    entry = next(o for o in crate["outputs"] if o["path"].endswith("output.out"))
    assert entry["sha256"] == hashlib.sha256(
        (bundle / entry["path"]).read_bytes()).hexdigest()
    assert delfin_main(["repro", "scan", str(bundle)]) == 0
    # the detector still finds a raw home path when one is present again
    assert repro_bundle.bundle_identity_hits(f"here {Path.home()}/x")


def test_export_refuses_a_leak_a_redactor_cannot_clean(tmp_path):
    """A credential shape inside a BINARY output (no textual redaction
    there): export fails closed, removes the half-built bundle, and the
    source run stays untouched."""
    from delfin import repro_bundle
    from delfin.cli import main as delfin_main

    run = _make_run(tmp_path)
    (run / "scratch.gbw").write_bytes(b"password Sup3rSecretValue123\n")
    # the reason export must refuse: the scan sees the credential shape
    assert repro_bundle.scan_text("password Sup3rSecretValue123\n")
    bundle = tmp_path / "b"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 2
    assert not bundle.exists()
    assert (run / "scratch.gbw").is_file()


def test_a_failing_redactor_is_a_finding_never_a_pass(tmp_path, monkeypatch):
    """Fail closed: when the redactor itself raises, scan_text reports a
    finding instead of the empty list that would read as clean."""
    from delfin import repro_bundle as rb

    def _boom(text):
        raise RuntimeError("redactor exploded")

    monkeypatch.setattr("delfin.agent.bug_report.redact_for_report", _boom)
    findings = rb.scan_text("harmless text")
    assert findings and "redactor failed" in findings[0]


def test_run_without_a_comparable_value_says_so(tmp_path, monkeypatch):
    """A run whose output carries no parseable energy: run reproduces
    NOTHING — no silent hash-only pass; exit 1 with the reason noted."""
    from delfin import repro_bundle
    from delfin.cli import main as delfin_main

    assert repro_bundle.key_values("nothing comparable here") == {}
    run = tmp_path / "run_x"
    run.mkdir()
    (run / "CONTROL.txt").write_text("method=xtb\n")
    (run / "out.log").write_text("nothing comparable here\n")
    (run / "run.sh").write_text("xtb mol.xyz > out.log\n")
    from delfin.provenance_record import build_record, write_record
    write_record(build_record(run), run)
    bundle = tmp_path / "b"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    _fake_orca(tmp_path, "-1.0", monkeypatch)
    assert delfin_main(["repro", "run", str(bundle),
                        "--work-dir", str(tmp_path / "rerun")]) == 1


def test_a_home_path_in_shell_spellings_is_a_finding():
    """alias, bash -c, env and exec spellings of the same act — carrying a
    /home-style path into the bundle — are each a finding, never a pass.

    Red on the base for the reason it names: ``delfin.repro_bundle`` does
    not exist on main, so the import fails there. Control case: a line
    with no path at all is clean on both sides (and on the base the whole
    module is absent, so the control cannot even run — which is the red
    reason, not a skip bound to this machine).
    """
    from delfin import repro_bundle as rb

    spellings = [
        "alias ll='/home/alice/bin/ls'",
        'bash -c "OUT=/home/alice/res"',
        "env SETTING=/home/alice/res",
        "exec --root=/home/alice/res",
    ]
    for line in spellings:
        findings = rb.scan_text(line)
        assert findings, f"{line}: no finding — the spelling slipped through"
    # Control: no path, no identity, no finding.
    assert rb.scan_text("harmless text with no path") == []


# -- review findings: each test below was red on the unfixed tree ----------
# (scratch/probe_confirm_findings.py measured each behaviour on HEAD before
# the fix; the tests pin the fix at the same layer the reviewers named.)

def test_a_control_character_in_a_stored_name_never_reaches_the_report(tmp_path):
    """F1 (blocks): ESC/CR in a manifest path is printed raw by Report.format.

    A manifest is untrusted input; a name carrying ESC (terminal escape)
    or CR (line forging) must come out of ``format`` stripped, whatever
    the verdict the check carries. Red on the unfixed tree: the ESC and
    the CR reached the printed report verbatim (measured,
    scratch/probe_confirm_findings.py P1).
    """
    from delfin.repro_bundle import Report

    rep = Report(str(tmp_path))
    rep.check(f"stored:out\x1b[2Kfake\r.out", "differs", stored="x", now="y")
    text = rep.format()
    assert "\x1b" not in text, "ESC reached the printed report"
    assert "\r" not in text, "CR reached the printed report"


def test_a_control_character_in_a_scan_finding_never_reaches_the_terminal(tmp_path):
    """F1 (blocks): scan FINDING prints a name holding ESC/OSC 52 verbatim.

    scan_bundle builds finding strings from ``f.name``; main() prints them.
    Red on the unfixed tree: the ESC reached the finding text verbatim
    (probe P2), so a victim scanning a hostile bundle got the escape.
    """
    from delfin import repro_bundle as rb

    out = tmp_path / "outputs"
    out.mkdir()
    (out / "evil\x1b]52;c;x.out").write_text(
        "workspace: /home/someone/secret\n")
    (tmp_path / "inputs").mkdir()
    (tmp_path / rb.ROCRATE_ID).write_text(
        json.dumps({"schema_version": rb.BUNDLE_SCHEMA}))
    findings = rb.scan_bundle(tmp_path)
    assert findings, "the leak must still be a finding"
    for f in findings:
        assert "\x1b" not in f, f"ESC reached the finding text: {f!r}"
        assert "\r" not in f, f"CR reached the finding text: {f!r}"


def test_export_refuses_a_control_character_in_a_stored_name(tmp_path):
    """F1 (blocks): export stores an escape-named file verbatim (probe P2c).

    Single choke point at export: a stored name carrying ESC, OSC 52 or
    CR is refused there — the manifest entry, the directory name and the
    printed finding all derive from it. Red on the unfixed tree: export
    returned 0 and stored the escape in the manifest.
    """
    from delfin.provenance_record import build_record, write_record
    from delfin.repro_bundle import export_bundle

    run = tmp_path / "run_esc"
    run.mkdir()
    (run / "CONTROL.txt").write_text("method=orca\n")
    (run / "output.out").write_text("FINAL SINGLE POINT ENERGY -76.41356789\n")
    (run / "evil\x1b]52;c;x.out").write_text("harmless content\n")
    write_record(build_record(run), run)
    try:
        export_bundle(run, tmp_path / "bundle_esc")
    except RuntimeError as exc:
        assert "control character" in str(exc) or "escape" in str(exc), (
            f"refused, but not for the control-character reason: {exc}")
        return
    raise AssertionError("export stored an escape-named file: refused never")


def test_a_tampered_stored_input_is_reported(tmp_path, monkeypatch):
    """F2 (should fix): the input sha256 is recorded but never verified.

    The manifest records sha256 for every input; run_bundle's integrity
    loop reads only ``crate["outputs"]``, so a stored input tampered
    after export is never reported and the bundle answers
    ``reproduced: True`` on evidence that changed. Red on the unfixed
    tree: reproduced was True with no check naming the input (probe P3).
    """
    from delfin.repro_bundle import export_bundle, run_bundle
    from delfin.provenance_record import build_record, write_record

    run = tmp_path / "run_sp"
    run.mkdir()
    (run / "CONTROL.txt").write_text("method=orca\n")
    (run / "input.inp").write_text("! B3LYP\n* xyz 0 1\nO 0 0 0\nH 0 0 0.96\n*\n")
    (run / "output.out").write_text("FINAL SINGLE POINT ENERGY -76.41356789\n")
    write_record(build_record(run), run)
    bundle = export_bundle(run, tmp_path / "bundle_in")

    # tamper: replace the stored input after export, no manifest update
    (bundle / "inputs" / "input.inp").write_text(
        "! tampered by a decoy after export\n*\n")

    _fake_orca(tmp_path, "-76.41356789", monkeypatch)
    rep = run_bundle(bundle)
    named = [c for c in rep.checks if "input" in c["name"].lower()]
    assert named, "no check names the tampered input: the seal is not enforced"
    assert any(c["verdict"] in ("differs", "unavailable") for c in named), \
        f"tampered input did not block: {named}"
    assert not rep.reproduced(), \
        "a tampered stored input must block reproduced, never agree"


def test_a_stale_work_dir_output_cannot_be_read_as_the_rerun(tmp_path, monkeypatch):
    """F3 (should fix): a --work-dir holding a stale output lies.

    A work-dir pre-planted with the stored energy and a command that
    writes nothing answered ``reproduced: True``, exit 0 (probe P4) — the
    tool's central promise inverted. The fix: the bundle clears its
    claimed output files from the work-dir before the command runs, so
    a stale file can never be read as the re-run's.
    """
    from delfin.repro_bundle import export_bundle, run_bundle
    from delfin.provenance_record import build_record, write_record

    run = tmp_path / "run_sp"
    run.mkdir()
    (run / "CONTROL.txt").write_text("method=orca\n")
    (run / "output.out").write_text("FINAL SINGLE POINT ENERGY -76.41356789\n")
    write_record(build_record(run), run)
    bundle = export_bundle(run, tmp_path / "bundle_wd")

    wd = tmp_path / "stale"
    wd.mkdir()
    (wd / "output.out").write_text("FINAL SINGLE POINT ENERGY -76.41356789\n")
    # The reviewers' trigger: a bundle whose recorded command produces
    # nothing (a hand-edited manifest is the module's declared trust
    # model — "a hand-edited bundle runs what it says").
    crate = json.loads((bundle / "ro-crate-metadata.json").read_text())
    crate["commands"] = [{"command": "true"}]
    (bundle / "ro-crate-metadata.json").write_text(json.dumps(crate))

    rep = run_bundle(bundle, work_dir=wd)
    assert not rep.reproduced(), \
        "a command that wrote nothing cannot be 'reproduced' from a stale file"
    verdicts = {c["name"]: c["verdict"] for c in rep.checks}
    assert verdicts.get("output.out") == "unavailable", \
        f"stale file was read as the re-run's: {verdicts}"


def test_a_nested_subdirectory_leak_is_a_finding(tmp_path):
    """F4 (should fix): scan_bundle walks only the top level.

    ``outputs/subdir/leak.txt`` holding a home path passed scan_bundle on
    the unfixed tree (probe P5): the loop skips subdirectories. A bundle
    the product itself produces can lay files flat, but a bundle received
    from elsewhere is not trusted to be flat.
    """
    from delfin import repro_bundle as rb

    sub = tmp_path / "outputs" / "subdir"
    sub.mkdir(parents=True)
    (sub / "leak.txt").write_text("workspace: /home/someone/secret\n")
    (tmp_path / "inputs").mkdir()
    (tmp_path / rb.ROCRATE_ID).write_text(
        json.dumps({"schema_version": rb.BUNDLE_SCHEMA}))
    findings = rb.scan_bundle(tmp_path)
    assert findings, "nested leak passed the scan"
    assert any("leak.txt" in f for f in findings), \
        f"finding does not name the nested file: {findings}"
