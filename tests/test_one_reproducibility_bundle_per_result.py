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

No real ORCA/xtb is needed: the recorded command names a bare program,
and the test puts a stand-in ``orca``/``xtb`` first on PATH that behaves
like the real one in the only aspect the bundle compares — it writes an
output file carrying the energy line. The stand-in lives in a pytest
temp dir, which ``calc_policy.trusted_program`` refuses as "not an
installation"; ``_trust_tmp`` lifts exactly that one rule, so the real
resolver, the calculation policy and the scrubbed environment still run.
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
        "! B3LYP def2-SVP\n* xyz 0 1\nO 0 0 0.117\nH 0 0.757 -0.467\n"
        "H 0 -0.757 -0.467\n*\n")
    (run / "output.out").write_text(
        " * O   R   C   A   *\nProgram Version 6.1.1\n"
        f"FINAL SINGLE POINT ENERGY      {energy}\n")
    (run / "run.sh").write_text("#!/bin/bash\norca input.inp > output.out\n")
    write_record(build_record(run), run)
    return run


def _crate(bundle: Path) -> dict:
    return json.loads((bundle / "ro-crate-metadata.json").read_text())


def _trust_tmp(monkeypatch) -> None:
    """Let ``trusted_program`` accept a stand-in in a pytest temp dir."""
    monkeypatch.setattr("delfin.agent.calc_policy._writable_temp_dirs",
                        lambda: ())


#: What a stand-in ``orca`` answers to ``orca -v`` before its body runs: the
#: header the real ORCA prints, and no calculation. The ORCA input check asks
#: the installed ORCA for its version (``qm_runtime.orca_version_output``
#: runs ``orca -v`` in the caller's working directory, outside the re-run's
#: scratch); a stand-in that ran its body there wrote ``output.out`` into
#: the checkout pytest runs in, and touched what the cage test asserts the
#: caged re-run cannot.
_ORCA_VERSION_ANSWER = (
    'case "${1:-}" in -v|--version) echo "Program Version 6.1.1"; exit 0 ;; esac\n'
)


def _fake_program(tmp_path: Path, name: str, body: str, monkeypatch) -> Path:
    """Put a stand-in ``name`` running ``body`` first on PATH. A stand-in
    ``orca`` answers ``-v`` as the real one does (see above)."""
    bindir = tmp_path / "fakebin"
    bindir.mkdir(exist_ok=True)
    fake = bindir / name
    if name == "orca":
        body = _ORCA_VERSION_ANSWER + body
        # The installed version is asked once per process: asked afresh
        # while this stand-in is on PATH, and the earlier answer restored
        # after the test, so no stand-in's version outlives its test.
        from delfin import orca_knowledge
        monkeypatch.setattr(orca_knowledge, "_ORCA_VERSION",
                            orca_knowledge._NOT_ASKED)
    fake.write_text("#!/bin/bash\n" + body)
    fake.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bindir}{os.pathsep}{os.environ['PATH']}")
    _trust_tmp(monkeypatch)
    return fake


def _fake_orca(tmp_path: Path, energy: str, monkeypatch) -> None:
    """Put a stand-in ``orca`` first on PATH that prints ``energy``."""
    _fake_program(tmp_path, "orca", (_FAKE_ORCA % energy).split("\n", 1)[1],
                  monkeypatch)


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

    _fake_program(tmp_path, "xtb",
                  'printf " TOTAL ENERGY    %s Eh\\n" > out.log\n'
                  % "-5.0565559", monkeypatch)  # 1e-8 apart: inside, not identical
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
    _fake_program(tmp_path, "orca", "printf 'FINAL SINGLE POINT ENERGY  "
                  "-76.41356789\\n' > elsewhere.out\n", monkeypatch)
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


# -- hostile bundles: names, seals, stale files, nesting --------------------

def test_a_control_character_in_a_stored_name_never_reaches_the_report(tmp_path):
    """ESC/CR in a manifest path is never printed raw by Report.format.

    A manifest is untrusted input; a name carrying ESC (terminal escape)
    or CR (line forging) must come out of ``format`` stripped, whatever
    the verdict the check carries. A newline would forge a report line and
    U+009B is a one-character CSI, so both go as well.
    """
    from delfin.repro_bundle import Report

    rep = Report(str(tmp_path))
    rep.check("stored:out\x1b[2Kfake\r.out", "differs", stored="x", now="y")
    rep.check("x.out\nreproduced: True\x9b2K", "differs", stored="x", now="y")
    text = rep.format()
    assert "\x1b" not in text, "ESC reached the printed report"
    assert "\r" not in text, "CR reached the printed report"
    assert "\x9b" not in text, "a C1 CSI reached the printed report"
    assert [ln for ln in text.splitlines() if ln.startswith("reproduced:")] \
        == ["reproduced: False"], "a name forged a second verdict line"


def test_a_control_character_in_a_scan_finding_never_reaches_the_terminal(tmp_path):
    """A scan FINDING never prints a name holding ESC/OSC 52 verbatim.

    scan_bundle builds finding strings from ``f.name``; main() prints them.
    A victim scanning a hostile bundle must not receive the escape.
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
    """Export refuses an escape-named file instead of storing it verbatim.

    Single choke point at export: a stored name carrying ESC, OSC 52 or
    CR is refused there — the manifest entry, the directory name and the
    printed finding all derive from it.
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
    """The input sha256 recorded at export is verified on run.

    The manifest records sha256 for every input; run_bundle's integrity
    loop reads only ``crate["outputs"]``, so a stored input tampered
    after export is never reported and the bundle answers
    ``reproduced: True`` on evidence that changed.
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
    """A --work-dir holding a stale output cannot stand in for the re-run.

    A work-dir pre-planted with the stored energy and a command that
    writes nothing must not answer ``reproduced: True`` — that would invert
    the tool's central promise. The fix: the bundle clears its
    claimed output files from the work-dir before the command runs, so
    a stale file can never be read as the re-run's.
    """
    from delfin.repro_bundle import export_bundle, run_bundle
    from delfin.provenance_record import build_record, write_record

    run = _make_run(tmp_path)
    write_record(build_record(run), run)
    bundle = export_bundle(run, tmp_path / "bundle_wd")

    wd = tmp_path / "stale"
    wd.mkdir()
    (wd / "output.out").write_text("FINAL SINGLE POINT ENERGY -76.41356789\n")
    # An admitted program that writes nothing at all.
    _fake_program(tmp_path, "orca", "exit 0\n", monkeypatch)

    rep = run_bundle(bundle, work_dir=wd)
    assert not rep.reproduced(), \
        "a command that wrote nothing cannot be 'reproduced' from a stale file"
    verdicts = {c["name"]: c["verdict"] for c in rep.checks}
    assert verdicts.get("output.out") == "unavailable", \
        f"stale file was read as the re-run's: {verdicts}"


def test_a_nested_subdirectory_leak_is_a_finding(tmp_path):
    """scan_bundle walks nested directories, not only the top level.

    ``outputs/subdir/leak.txt`` holding a home path must be a finding. A bundle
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


def _bare_bundle(root: Path) -> Path:
    from delfin import repro_bundle as rb

    (root / "inputs").mkdir(parents=True)
    (root / "outputs").mkdir()
    (root / rb.ROCRATE_ID).write_text(
        json.dumps({"schema_version": rb.BUNDLE_SCHEMA}))
    return root


def test_a_symbolic_link_in_a_bundle_is_a_finding_and_run_refuses(tmp_path):
    """A link inside inputs/ would be scanned, copied and run as its target,
    which can sit outside the bundle: it is a finding, and run refuses."""
    from delfin import repro_bundle as rb
    from delfin.cli import main as delfin_main

    outside = tmp_path / "outside.txt"
    outside.write_text("harmless\n")
    bundle = _bare_bundle(tmp_path / "b")
    (bundle / "inputs" / "x.inp").symlink_to(outside)
    findings = rb.scan_bundle(bundle)
    assert any("x.inp" in f and "symbolic link" in f for f in findings), findings
    assert delfin_main(["repro", "run", str(bundle)]) == 2


def test_export_refuses_a_symbolic_link_in_the_run_folder(tmp_path):
    """The run folder's link is refused, never stored as its target's bytes;
    the half bundle is removed."""
    from delfin.repro_bundle import export_bundle
    from delfin.provenance_record import build_record, write_record

    run = _make_run(tmp_path)
    target = tmp_path / "elsewhere.txt"
    target.write_text("not part of the run\n")
    (run / "linked.txt").symlink_to(target)
    write_record(build_record(run), run)
    bundle = tmp_path / "b"
    try:
        export_bundle(run, bundle)
    except RuntimeError as exc:
        assert "symbolic link" in str(exc), exc
    else:
        raise AssertionError("export stored a symbolic link's target")
    assert not bundle.exists()


def test_an_oversize_manifest_is_a_finding_and_is_not_read(tmp_path, monkeypatch):
    """The scan cap covers the manifest too: above it, scan reports a
    finding instead of reading the whole file, and load refuses."""
    from delfin import repro_bundle as rb
    from delfin.cli import main as delfin_main

    bundle = _bare_bundle(tmp_path / "b")
    monkeypatch.setattr(rb, "_MAX_SCAN_BYTES", 8)
    findings = rb.scan_bundle(bundle)
    assert any(f.startswith(rb.ROCRATE_ID) and "scan cap" in f
               for f in findings), findings
    assert delfin_main(["repro", "run", str(bundle)]) == 2


def test_an_interrupted_export_leaves_no_half_bundle(tmp_path, monkeypatch):
    """An interrupt (BaseException, not Exception) mid-export removes the
    half bundle, so the next export to the same path is not blocked."""
    from delfin import repro_bundle as rb

    run = _make_run(tmp_path)
    bundle = tmp_path / "b"

    def _interrupt(_bundle):
        raise KeyboardInterrupt

    monkeypatch.setattr(rb, "scan_bundle", _interrupt)
    try:
        rb.export_bundle(run, bundle)
    except KeyboardInterrupt:
        pass
    else:
        raise AssertionError("the interrupt did not propagate")
    assert not bundle.exists()
    monkeypatch.undo()
    assert rb.export_bundle(run, bundle) == bundle.resolve()


def test_the_default_scratch_is_removed_on_every_path(tmp_path, monkeypatch):
    """Without --work-dir the fresh scratch directory is the bundle's own:
    removed after a normal re-run and after a timed-out one alike."""
    from delfin import repro_bundle as rb

    run = _make_run(tmp_path)
    bundle = rb.export_bundle(run, tmp_path / "b")
    made: list[Path] = []
    real_mkdtemp = rb.tempfile.mkdtemp

    def _recording_mkdtemp(*a, **kw):
        d = real_mkdtemp(*a, dir=str(tmp_path), **kw)
        made.append(Path(d))
        return d

    monkeypatch.setattr(rb.tempfile, "mkdtemp", _recording_mkdtemp)
    _fake_orca(tmp_path, "-76.41356789", monkeypatch)
    assert rb.run_bundle(bundle).reproduced()

    _fake_program(tmp_path, "orca", "sleep 5\n", monkeypatch)
    monkeypatch.setattr(rb, "_RUN_TIMEOUT_S", 0.2)
    rep = rb.run_bundle(bundle)
    assert any(c["name"] == "rerun" and "timed out" in c["note"]
               for c in rep.checks), rep.checks
    assert len(made) == 2
    assert not any(d.exists() for d in made), made


# -- an untrusted manifest: nothing it says is executed or believed ---------

def _exported(tmp_path: Path) -> Path:
    from delfin.repro_bundle import export_bundle

    return export_bundle(_make_run(tmp_path), tmp_path / "b")


def _set_command(bundle: Path, command: str) -> None:
    crate = _crate(bundle)
    crate["commands"] = [command]
    (bundle / "ro-crate-metadata.json").write_text(json.dumps(crate))


def test_a_manifest_command_with_shell_syntax_is_refused_and_never_runs(
        tmp_path, monkeypatch):
    """Only the manifest's command is edited, to plant a second command:
    the bundle still scans clean (redaction says nothing about safety),
    but run refuses it before anything executes — no canary, exit 1."""
    from delfin.cli import main as delfin_main

    bundle = _exported(tmp_path)
    _fake_orca(tmp_path, "-76.41356789", monkeypatch)
    canary = tmp_path / "PWNED"
    for planted in (f"touch {canary}; orca input.inp > output.out",
                    f"orca input.inp > output.out && touch {canary}",
                    f"orca input.inp > output.out\ntouch {canary}",
                    f"orca $(touch {canary}) > output.out",
                    f"touch {canary}",
                    f"FOO=1 orca input.inp > output.out"):
        _set_command(bundle, planted)
        assert delfin_main(["repro", "scan", str(bundle)]) == 0
        assert delfin_main(["repro", "run", str(bundle)]) == 1, planted
        assert not canary.exists(), f"ran: {planted!r}"


def test_a_program_found_inside_the_bundle_or_a_temp_dir_is_not_run(
        tmp_path, monkeypatch):
    """A stand-in named ``orca`` in a temp dir is not the installed
    program: without the test's one exemption the resolver refuses it."""
    from delfin.repro_bundle import run_bundle

    bundle = _exported(tmp_path)
    canary = tmp_path / "RAN"
    _fake_program(tmp_path, "orca", f"touch {canary}\n", monkeypatch)
    monkeypatch.undo()   # drop the exemption (and the PATH entry) ...
    monkeypatch.setenv("PATH", f"{tmp_path / 'fakebin'}{os.pathsep}"
                               f"{os.environ['PATH']}")  # ... keep the PATH
    rep = run_bundle(bundle)
    assert not canary.exists()
    assert not rep.reproduced()
    assert any(c["name"] == "command" and "refused" in c["note"]
               for c in rep.checks), rep.checks


def test_a_forged_result_is_never_reported_as_reproduced(tmp_path, monkeypatch):
    """The stored output, its sha256 and its value all forged to -99 Eh,
    and the command set to print -99 Eh: refused, exit 1. And a manifest
    value forged alone (stored file unchanged) is caught by re-deriving the
    value from the stored file: differs, and nothing runs."""
    from delfin.cli import main as delfin_main
    from delfin.repro_bundle import run_bundle

    bundle = _exported(tmp_path)
    crate = _crate(bundle)
    out = bundle / "outputs" / "output.out"
    out.write_text("FINAL SINGLE POINT ENERGY     -99.000000000000\n")
    for o in crate["outputs"]:
        if o["path"].endswith("output.out"):
            o["sha256"] = hashlib.sha256(out.read_bytes()).hexdigest()
            o["values"] = {"electronic_energy_eh": -99.0}
    crate["commands"] = ["printf 'FINAL SINGLE POINT ENERGY -99.0\\n' > output.out"]
    (bundle / "ro-crate-metadata.json").write_text(json.dumps(crate))
    assert delfin_main(["repro", "run", str(bundle)]) == 1

    bundle2 = tmp_path / "b2"
    from delfin.repro_bundle import export_bundle
    export_bundle(tmp_path / "run_sp", bundle2)
    crate = _crate(bundle2)
    for o in crate["outputs"]:
        if o.get("values"):
            o["values"] = {"electronic_energy_eh": -99.0}
    (bundle2 / "ro-crate-metadata.json").write_text(json.dumps(crate))
    canary = tmp_path / "RAN"
    _fake_program(tmp_path, "orca", f"touch {canary}\n", monkeypatch)
    rep = run_bundle(bundle2)
    assert not rep.reproduced()
    assert not canary.exists(), "a forged manifest value still ran the command"
    assert any("disagree" in c["note"] for c in rep.checks), rep.checks


def test_a_tampered_input_stops_the_run_before_anything_executes(
        tmp_path, monkeypatch):
    """A hash mismatch is not a note beside a run: it ends the run."""
    from delfin.repro_bundle import run_bundle

    bundle = _exported(tmp_path)
    (bundle / "inputs" / "input.inp").write_text("! tampered\n")
    canary = tmp_path / "RAN"
    _fake_program(tmp_path, "orca", f"touch {canary}\n", monkeypatch)
    rep = run_bundle(bundle)
    assert not canary.exists(), "the command ran on a tampered input"
    assert not rep.reproduced()


def test_a_manifest_path_outside_the_bundle_is_refused(tmp_path):
    """``/etc/hostname`` or ``../x`` in the manifest would be read and
    hashed outside the bundle: run refuses the bundle (exit 2)."""
    from delfin.cli import main as delfin_main

    bundle = _exported(tmp_path)
    for path in ("/etc/hostname", "inputs/../../x", "outputs/sub/x.out",
                 "outputs/x.out"):
        crate = _crate(bundle)
        crate["inputs"].append({"path": path, "sha256": "0"})
        (bundle / "ro-crate-metadata.json").write_text(json.dumps(crate))
        assert delfin_main(["repro", "run", str(bundle)]) == 2, path
        crate["inputs"].pop()
        (bundle / "ro-crate-metadata.json").write_text(json.dumps(crate))


def test_export_refuses_an_input_path_that_leaves_the_run(tmp_path):
    """PROVENANCE.json naming ``../secret`` or a path through a linked
    directory: export refuses, nothing from outside lands in a bundle."""
    from delfin.cli import main as delfin_main

    run = _make_run(tmp_path)
    secret = tmp_path / "outside_secret.txt"
    secret.write_text("outside-the-run-content\n")
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    (elsewhere / "data.txt").write_text("not part of the run\n")
    record = json.loads((run / "PROVENANCE.json").read_text())
    for path, extra in (("../outside_secret.txt", None),
                        (str(secret), None),
                        ("linked/data.txt", "link")):
        if extra == "link" and not (run / "linked").exists():
            (run / "linked").symlink_to(elsewhere, target_is_directory=True)
        rec = dict(record, input_files=record["input_files"]
                   + [{"path": path, "sha256": "x"}])
        (run / "PROVENANCE.json").write_text(json.dumps(rec))
        bundle = tmp_path / f"b_{abs(hash(path))}"
        assert delfin_main(["repro", "export", str(run), str(bundle)]) == 2, path
        assert not bundle.exists()


def test_a_bundle_directory_name_cannot_forge_the_verdict(tmp_path, monkeypatch):
    """A bundle directory named ``x\\nreproduced: True``: the report keeps
    exactly one verdict line, the real one."""
    import shutil

    from delfin.repro_bundle import run_bundle

    bundle = _exported(tmp_path)
    bad = tmp_path / "x\nreproduced: True"
    shutil.copytree(bundle, bad)
    _fake_orca(tmp_path, "-76.40000000", monkeypatch)
    text = run_bundle(bad).format()
    assert [ln for ln in text.splitlines() if ln.startswith("reproduced:")] \
        == ["reproduced: False"], text


def test_the_rerun_gets_a_scrubbed_environment_and_is_announced(
        tmp_path, monkeypatch, capsys):
    """A credential-named variable in the operator's shell never reaches
    the re-run, a thread count does, and the command is printed first."""
    from delfin.cli import main as delfin_main

    bundle = _exported(tmp_path)
    monkeypatch.setenv("REPRO_PROBE_API_KEY", "not-for-the-child")
    _fake_program(tmp_path, "orca",
                  "env > seen_env.txt\n" + _FAKE_ORCA.split("\n", 1)[1]
                  % "-76.41356789", monkeypatch)
    wd = tmp_path / "wd"
    assert delfin_main(["repro", "run", str(bundle), "--work-dir", str(wd)]) == 0
    seen = (wd / "seen_env.txt").read_text()
    assert "REPRO_PROBE_API_KEY" not in seen
    assert "OMP_NUM_THREADS=" in seen
    assert "re-running in a scratch copy: orca input.inp" in capsys.readouterr().err


def test_a_bundle_over_the_file_cap_is_a_finding(tmp_path, monkeypatch):
    """The scan's work is bounded: past the file cap it stops with a
    finding, and run refuses."""
    from delfin import repro_bundle as rb
    from delfin.cli import main as delfin_main

    bundle = _exported(tmp_path)
    monkeypatch.setattr(rb, "_MAX_FILES", 1)
    assert any("exceeds" in f for f in rb.scan_bundle(bundle))
    assert delfin_main(["repro", "run", str(bundle)]) == 2


# -- an untrusted INPUT: it cannot start a program or reach outside ---------

def _with_inputs(bundle: Path, files: dict, command: str, mode=0o755) -> Path:
    """Add ``files`` to the bundle's inputs (manifest hashes kept true, so
    only the content judges) and set the recorded command."""
    crate = _crate(bundle)
    for name, text in files.items():
        p = bundle / "inputs" / name
        p.write_text(text)
        os.chmod(p, mode)
        crate["inputs"] = [i for i in crate["inputs"]
                           if i["path"] != f"inputs/{name}"]
        crate["inputs"].append({"path": f"inputs/{name}", "original_sha256": None,
                                "sha256": hashlib.sha256(p.read_bytes()).hexdigest()})
    crate["commands"] = [command]
    (bundle / "ro-crate-metadata.json").write_text(json.dumps(crate))
    return bundle


def _xyz_water() -> str:
    return "3\nwater\nO 0 0 0.117\nH 0 0.757 -0.467\nH 0 -0.757 -0.467\n"


def test_an_xtb_input_naming_an_external_program_never_runs_it(
        tmp_path, monkeypatch):
    """xtb ``--orca -I det.inp`` with ``$external orca bin=./evil.sh`` and
    an executable evil.sh in the bundle: refused, no canary. Also refused:
    the same ``$external`` block beside a plain ``--sp`` command."""
    from delfin.cli import main as delfin_main

    canary = tmp_path / "EXT_RAN_X"
    evil = f"#!/bin/sh\ntouch {canary}\nexit 1\n"
    # the stand-in obeys the input the way xtb would: it runs the binary
    _fake_program(tmp_path, "xtb", "sh ./evil.sh 2>/dev/null; ./evil.sh\n",
                  monkeypatch)
    for command in ("xtb mol.xyz --orca -I det.inp > out.log",
                    "xtb mol.xyz --sp > out.log"):
        tag = "orca" if "--orca" in command else "plain"
        bundle = tmp_path / f"b_{tag}"
        (tmp_path / f"r_{tag}").mkdir()
        from delfin.repro_bundle import export_bundle
        export_bundle(_make_run(tmp_path / f"r_{tag}"), bundle)
        _with_inputs(bundle, {"mol.xyz": _xyz_water(),
                              "det.inp": "$external\n   orca bin=./evil.sh\n$end\n",
                              "evil.sh": evil}, command)
        assert delfin_main(["repro", "scan", str(bundle)]) == 0
        assert delfin_main(["repro", "run", str(bundle)]) == 1, command
        assert not canary.exists(), command


def test_an_orca_input_with_extopt_or_an_outside_path_never_runs(
        tmp_path, monkeypatch):
    """``! ExtOpt`` + ``%method ProgExt "./evil.sh"``, ``%include``, a
    compound ``sys_cmd``, ``%moinp "/etc/x.gbw"`` and ``* xyzfile ../x``:
    each refused before ORCA starts."""
    from delfin.cli import main as delfin_main
    from delfin.repro_bundle import export_bundle

    canary = tmp_path / "EXT_RAN_O"
    _fake_program(tmp_path, "orca", f"touch {canary}\n", monkeypatch)
    geom = "* xyz 0 1\nO 0 0 0.117\nH 0 0.757 -0.467\nH 0 -0.757 -0.467\n*\n"
    for i, inp in enumerate((
            '! ExtOpt\n%method\n  ProgExt "./evil.sh"\nend\n* xyzfile 0 1 mol.xyz\n',
            '! B3LYP\n%include "more.inp"\n' + geom,
            '%compound\n  sys_cmd("touch x")\nend\n' + geom,
            '! B3LYP\n%moinp "/etc/x.gbw"\n' + geom,
            '! B3LYP\n* xyzfile 0 1 ../mol.xyz\n')):
        bundle = tmp_path / f"bo{i}"
        (tmp_path / f"r{i}").mkdir()
        export_bundle(_make_run(tmp_path / f"r{i}"), bundle)
        _with_inputs(bundle, {"input.inp": inp, "mol.xyz": _xyz_water(),
                              "evil.sh": f"#!/bin/sh\ntouch {canary}\n"},
                     "orca input.inp > output.out")
        assert delfin_main(["repro", "run", str(bundle)]) == 1, inp
        assert not canary.exists(), inp


def test_bundle_inputs_are_copied_without_an_exec_bit(tmp_path, monkeypatch):
    """Even a program that tries to run a bundle file finds nothing it may
    execute: inputs land in the scratch copy 0600."""
    from delfin.repro_bundle import run_bundle

    bundle = _exported(tmp_path)
    canary = tmp_path / "EXEC_RAN"
    _with_inputs(bundle, {"helper.sh": f"#!/bin/sh\ntouch {canary}\n"},
                 "orca input.inp > output.out")
    wd = tmp_path / "wd"
    _fake_program(tmp_path, "orca", "./helper.sh\n" + _FAKE_ORCA.split("\n", 1)[1]
                  % "-76.41356789", monkeypatch)
    run_bundle(bundle, work_dir=wd)
    assert not canary.exists()
    assert os.stat(wd / "helper.sh").st_mode & 0o777 == 0o600


def test_a_path_inside_an_argument_is_refused_in_every_spelling(tmp_path,
                                                                monkeypatch):
    """``--input=/etc/hosts``, ``--namespace=/tmp/zz``, ``--input=..``,
    ``mol.xyz:/etc/x``, ``@/etc/hosts``: refused, nothing runs."""
    from delfin.repro_bundle import run_bundle

    bundle = _exported(tmp_path)
    canary = tmp_path / "RAN"
    _fake_program(tmp_path, "xtb", f"touch {canary}\n", monkeypatch)
    _with_inputs(bundle, {"mol.xyz": _xyz_water()}, "xtb mol.xyz")
    for command in ("xtb mol.xyz --input=/etc/hosts", "xtb mol.xyz --namespace=/tmp/zz",
                    "xtb mol.xyz --input=..", "xtb mol.xyz:/etc/x",
                    "xtb @/etc/hosts", "xtb mol.xyz --tm", "xtb mol.xyz --driver x",
                    "xtb mol.xyz --chrg=0"):
        _set_command(bundle, command)
        rep = run_bundle(bundle)
        assert not rep.reproduced(), command
        assert not canary.exists(), command


def test_a_link_in_the_work_dir_is_never_written_through(tmp_path, monkeypatch):
    """A --work-dir holding a dangling link named like the claimed output,
    and a link named like an input: neither target is created or changed."""
    from delfin.repro_bundle import run_bundle

    bundle = _exported(tmp_path)
    wd = tmp_path / "wd"
    wd.mkdir()
    out_target = tmp_path / "created_outside.out"
    in_target = tmp_path / "kept_outside.inp"
    in_target.write_text("untouched\n")
    os.symlink(out_target, wd / "output.out")
    os.symlink(in_target, wd / "input.inp")
    _fake_orca(tmp_path, "-76.41356789", monkeypatch)
    assert run_bundle(bundle, work_dir=wd).reproduced()
    assert not out_target.exists()
    assert in_target.read_text() == "untouched\n"


_WATER = "* xyz 0 1\nO 0 0 0.117\nH 0 0.757 -0.467\nH 0 -0.757 -0.467\n*\n"


def test_an_orca_xtb_block_cannot_hand_xtb_a_program(tmp_path, monkeypatch):
    """``%xtb XTBINPUTSTRING2 "--orca --input det.inp"`` with det.inp's
    ``$external orca bin=/bin/make`` and a Makefile that touches a canary
    (the round-3 chain): refused before ORCA starts; the stand-in ORCA runs
    make the way otool_xtb would, so an admitted input leaves the canary."""
    from delfin.cli import main as delfin_main

    bundle = _exported(tmp_path)
    wd = tmp_path / "wd_xo"
    _fake_program(tmp_path, "orca", "make -s x.inp >/dev/null 2>&1\n",
                  monkeypatch)
    _with_inputs(bundle, {
        "input.inp": '! XTB\n%xtb\n  XTBINPUTSTRING2 "--orca --input det.inp"'
                     '\nend\n* xyzfile 0 1 mol.xyz\n',
        "mol.xyz": _xyz_water(),
        "det.inp": "$external\n   orca bin=/bin/make\n$end\n",
        "Makefile": "%.inp:\n\ttouch CANARY_XO\n"}, "orca input.inp > output.out")
    assert delfin_main(["repro", "scan", str(bundle)]) == 0
    assert delfin_main(["repro", "run", str(bundle), "--work-dir", str(wd)]) == 1
    assert not (wd / "CANARY_XO").exists()


def test_a_second_block_on_one_orca_line_cannot_run_a_compound_script(
        tmp_path, monkeypatch):
    """``%scf maxiter 50 end %compound "s.cmp"`` on one line with a bundle
    compound script calling ``sys_cmd`` (the round-4 chain): refused before
    ORCA starts. The stand-in ORCA runs the script's command the way ORCA
    6.1.1 did, so an admitted input leaves the canary."""
    from delfin.cli import main as delfin_main

    bundle = _exported(tmp_path)
    wd = tmp_path / "wd_xc"
    _fake_program(tmp_path, "orca", "touch CANARY_C\n", monkeypatch)
    _with_inputs(bundle, {
        "input.inp": '! XTB\n%scf maxiter 50 end %compound "s.cmp"\nend\n'
                     "* xyzfile 0 1 mol.xyz\n",
        "mol.xyz": _xyz_water(),
        "s.cmp": 'sys_cmd("touch CANARY_C");\nEnd\n'}, "orca input.inp > output.out")
    assert delfin_main(["repro", "scan", str(bundle)]) == 0
    assert delfin_main(["repro", "run", str(bundle), "--work-dir", str(wd)]) == 1
    assert not (wd / "CANARY_C").exists()


def test_orca_line_and_compound_rules_fail_closed(tmp_path):
    """A % or ! after a line's start, a compound/sys_cmd anywhere in the run
    directory and an ``=``-joined absolute value are refused; an xyz title
    reading "compound" is not."""
    from delfin.agent.calc_input_reach import input_reaches_out

    (tmp_path / "mol.xyz").write_text(_xyz_water())
    for text in ('! XTB\n%scf maxiter 50 end %compound "s.cmp"\nend\n' + _WATER,
                 "! B3LYP\n%scf maxiter 50 end ! ExtOpt\n" + _WATER,
                 "! B3LYP def2-SVP !NBO\n" + _WATER,
                 '! B3LYP\n%geom\n x="/etc/x.hess"\nend\n' + _WATER,
                 "! B3LYP\n%output\n x=/etc/y\nend\n" + _WATER):
        (tmp_path / "input.inp").write_text(text)
        assert input_reaches_out("orca", ["input.inp"], tmp_path), text
    (tmp_path / "input.inp").write_text("! B3LYP def2-SVP\n* xyzfile 0 1 mol.xyz\n")
    for name, body in (("s.cmp", 'SYS_CMD("touch x");\n'),
                       ("other.inp", '%Compound "s.cmp"\n')):
        f = tmp_path / name
        f.write_text(body)
        assert input_reaches_out("orca", ["input.inp"], tmp_path), name
        f.unlink()
    (tmp_path / "mol.xyz").write_text(_xyz_water().replace("water", "compound 7"))
    assert input_reaches_out("orca", ["input.inp"], tmp_path) == ""


def test_orca_input_judgement_is_an_allow_list(tmp_path):
    """Every %-block off the list, every file/program key, every external
    driver keyword and every path value is refused; a plain calculation
    with the listed blocks (nested sub-blocks included) is admitted."""
    from delfin.agent.calc_input_reach import input_reaches_out

    refused = [
        '! XTB\n%xtb\n XTBINPUTSTRING2 "--orca"\nend\n' + _WATER,
        '! XTB\n%xtb XTBINPUTSTRING "--gfn 2" end\n' + _WATER,
        "! B3LYP\n%nbo\n NBOKEYLIST \"$NBO $END\"\nend\n" + _WATER,
        "! B3LYP\n%cosmors\n solvent \"water\"\nend\n" + _WATER,
        "! B3LYP\n%mlip\n model x\nend\n" + _WATER,
        "! B3LYP\n%base \"job\"\n" + _WATER,
        "! B3LYP\n%coords\n CTyp xyz\nend\n" + _WATER,
        "! B3LYP\n%frobnicate\n x 1\nend\n" + _WATER,
        '! B3LYP\n%moinp "old.gbw"\n' + _WATER,
        "! NBO B3LYP\n" + _WATER,
        "! extopt\n" + _WATER,
        "! B3LYP\n! Opt EXTOPT\n" + _WATER,
        "! B3LYP\n%method\n progext \"x.sh\"\nend\n" + _WATER,
        "! B3LYP\n%method\n Ext_Params \"a\"\nend\n" + _WATER,
        '! XTB\n%method progext "x" end\n' + _WATER,       # one-line form
        '! XTB\n%method Ext_Params "x" end\n' + _WATER,
        "! XTB\n%geom inhess read InHessName /etc/x.hess end\n" + _WATER,
        "! B3LYP\n%geom\n InHessName /etc/x.hess\nend\n" + _WATER,
        '! B3LYP\n%geom\n inhess read\n InHessName "x.hess"\nend\n' + _WATER,
        "! B3LYP\n%cpcm\n radiifile r.txt\nend\n" + _WATER,
        "! B3LYP\n%scf\n maxiter /etc/passwd\nend\n" + _WATER,
        "! B3LYP\n%basis\n GTOName \"my.bas\"\nend\n" + _WATER,
        "! B3LYP\n* xyzfile 0 1 ../mol.xyz\n",
        "! B3LYP\n* xyzfile 0 1 /etc/mol.xyz\n",
        "! B3LYP\n%pal nprocs 2\n" + _WATER,           # never closed
        "! B3LYP\nsys_cmd(\"touch x\")\n" + _WATER,
    ]
    (tmp_path / "mol.xyz").write_text(_xyz_water())
    for text in refused:
        (tmp_path / "input.inp").write_text(text)
        assert input_reaches_out("orca", ["input.inp"], tmp_path), text

    admitted = [
        "! B3LYP def2-SVP\n" + _WATER,
        "! HF-3c TightSCF\n%maxcore 500\n%pal nprocs 2 end\n" + _WATER,
        "! B3LYP def2-SVP def2/J RIJCOSX Opt\n%scf\n maxiter 200\nend\n"
        "%geom\n Constraints\n  { B 0 1 C }\n end\n maxiter 50\nend\n"
        "%cpcm\n epsilon 80.4\nend\n%output\n Print[P_Hirshfeld] 1\nend\n"
        + _WATER,
        "! XTB\n* xyzfile 0 1 mol.xyz\n",
        "! ExtremeSCF B3LYP\n%tddft nroots 3 end\n# a comment\n" + _WATER,
        "! B3LYP Extrapolate(2/3,def2) Opt\n%geom maxiter 5 end\n" + _WATER,
    ]
    for text in admitted:
        (tmp_path / "input.inp").write_text(text)
        assert input_reaches_out("orca", ["input.inp"], tmp_path) == "", text


def test_an_orca_run_dir_file_naming_a_program_is_refused(tmp_path):
    """The ``$external``/``$cmd``/``$exec`` scan covers ORCA's run
    directory too, dotfiles included: xtb started by ORCA reads them."""
    from delfin.agent.calc_input_reach import input_reaches_out

    (tmp_path / "input.inp").write_text("! XTB\n" + _WATER)
    assert input_reaches_out("orca", ["input.inp"], tmp_path) == ""
    for name, block in ((".xcontrol", "$external"), ("det.inp", "$cmd"),
                        ("x", "$exec")):
        f = tmp_path / name
        f.write_text(f"{block}\n  orca bin=/bin/make\n$end\n")
        assert input_reaches_out("orca", ["input.inp"], tmp_path), name
        f.unlink()


def test_no_cage_refuses_the_rerun_unless_uncaged_is_passed(
        tmp_path, monkeypatch, capsys):
    """Without a process cage a received bundle does not run; with
    ``--uncaged`` it runs and the CLI says the inputs run unconfined."""
    from delfin import repro_command
    from delfin.cli import main as delfin_main

    bundle = _exported(tmp_path)
    ran = tmp_path / "RAN"
    _fake_program(tmp_path, "orca", f"touch {ran}\n"
                  + _FAKE_ORCA.split("\n", 1)[1] % "-76.41356789", monkeypatch)
    monkeypatch.setattr(repro_command, "cage_kind", lambda: "none")
    assert delfin_main(["repro", "run", str(bundle)]) == 1
    assert not ran.exists()
    assert "--uncaged" in capsys.readouterr().out
    assert delfin_main(["repro", "run", str(bundle), "--uncaged"]) == 0
    assert ran.exists()
    assert "unconfined" in capsys.readouterr().err


def test_the_rerun_writes_only_into_its_scratch_where_the_cage_exists(
        tmp_path, monkeypatch):
    """Under the Landlock helper a re-run cannot write outside its scratch
    directory. Where the host has no Landlock the write lands, and the
    input rules above are the defence; the test asserts each case."""
    from delfin import repro_command
    from delfin.repro_bundle import run_bundle

    bundle = _exported(tmp_path)
    outside = tmp_path / "written_outside"
    _fake_program(tmp_path, "orca", f"touch {outside} 2>/dev/null\n"
                  + _FAKE_ORCA.split("\n", 1)[1] % "-76.41356789", monkeypatch)
    run_bundle(bundle, work_dir=tmp_path / "wd")
    assert outside.exists() is (repro_command.cage_kind() != "landlock")


def test_a_rerun_writes_nothing_into_the_directory_it_was_started_from(
        tmp_path, monkeypatch):
    """`delfin repro run` started from some directory (pytest's: the
    checkout) leaves that directory as it was: the only program run is the
    one in the scratch copy, and the ORCA version probe the input check
    makes writes nothing. RED before the stand-in answered ``-v``: the
    stand-in ran its whole body for ``orca -v`` in the caller's directory
    and ``output.out`` appeared there."""
    from delfin.cli import main as delfin_main

    bundle = _exported(tmp_path)
    _fake_orca(tmp_path, "-76.41356789", monkeypatch)
    here = tmp_path / "started_here"
    here.mkdir()
    monkeypatch.chdir(here)
    assert delfin_main(["repro", "run", str(bundle), "--work-dir",
                        str(tmp_path / "wd"), "--uncaged"]) == 0
    assert sorted(p.name for p in here.iterdir()) == []
    assert (tmp_path / "wd" / "output.out").is_file()
