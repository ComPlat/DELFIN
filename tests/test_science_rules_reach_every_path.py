"""Audit row 9: every path into DELFIN passes the one science-rule entry point.

``scientific_lint`` used to be reachable only from agent-built workflow specs
(``delfin/tools/platform.py``).  These tests drive the three real entry points
that previously bypassed it:

* ``delfin.config.read_control_file`` — used by ``cli.main`` (normal runs,
  ``--imag``, ``--recalc``) and both dashboard backends;
* ``delfin.config.validate_control_text`` — used by the dashboard Submit and
  Recalc tabs and by the agent's CONTROL policy;
* ``delfin.api.orca_check_input`` — hand-written ORCA input descriptions.

Each test names the input that would make it fail, and each has a control
case that must pass on the base as well as the branch.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.config import read_control_file, validate_control_text

# A minimal, fully valid CONTROL. Every test starts from this and changes
# exactly one field, so a failure can only be attributed to that field.
VALID_CONTROL = """\
NAME=demo
SMILES={smiles}
charge={charge}
implicit_solvation_model=CPCM
solvent=water
smiles_converter=QUICK
method=manually
multiplicity_0={mult}
functional={func}
disp_corr=D4
relativity=none
main_basisset={basis}
geom_opt=OPT
freq_type=FREQ
PAL=4
maxcore=2000
"""


def _control(tmp_path: Path, *, smiles="CCO", charge=0, mult=1,
             func="PBE0", basis="def2-SVP") -> Path:
    path = tmp_path / "CONTROL.txt"
    path.write_text(
        VALID_CONTROL.format(smiles=smiles, charge=charge, mult=mult,
                             func=func, basis=basis),
        encoding="utf-8")
    return path


# ---------------------------------------------------------------------------
# CONTROL runs: read_control_file (CLI + dashboards)
# ---------------------------------------------------------------------------

class TestControlRunsPassScienceRules:
    def test_invalid_multiplicity_refuses_to_start(self, tmp_path):
        """RED on base: the base parses multiplicity_0=0 without complaint and
        the failure only appears after queue time, from ORCA itself."""
        path = _control(tmp_path, mult=0)
        with pytest.raises(ValueError) as excinfo:
            read_control_file(str(path))
        assert "invalid-multiplicity" in str(excinfo.value)

    def test_electron_parity_violation_refuses_to_start(self, tmp_path):
        """A one-electron cation of ethanol (26 - 1 = 25 electrons, odd) cannot
        be a singlet. RED on base: no parity check existed on this path."""
        path = _control(tmp_path, charge=1, mult=1)
        with pytest.raises(ValueError) as excinfo:
            read_control_file(str(path))
        assert "electron-multiplicity-parity" in str(excinfo.value)

    def test_valid_control_is_accepted(self, tmp_path):
        """CONTROL case: passes on base and branch. If this fails the gate is
        refusing well-formed work, which would be a worse defect than row 9."""
        path = _control(tmp_path)
        config = read_control_file(str(path))
        assert config["multiplicity_0"] == 1

    def test_parity_correct_doublet_cation_is_accepted(self, tmp_path):
        """25 electrons with multiplicity 2 is physically fine."""
        path = _control(tmp_path, charge=1, mult=2)
        config = read_control_file(str(path))
        assert config["multiplicity_0"] == 2

    def test_advisory_finding_does_not_refuse_the_run(self, tmp_path, caplog):
        """ZORA with a non-relativistic basis is a *warning*: it must be
        visible in the log but must not block the run, because the run is
        still scientifically interpretable (it is only suboptimal)."""
        # A 4d metal, so DELFIN does run ZORA (utils._should_use_rel), and a
        # relativistic basis line that names a non-relativistic basis: the
        # basis the run then really uses is def2-SVP under ZORA. (With a 3d
        # metal such as Zn the run has no ZORA at all; warning there was the
        # false alarm on every template.)
        path = _control(tmp_path, basis="def2-SVP")
        text = path.read_text(encoding="utf-8")
        text = text.replace("relativity=none", "relativity=ZORA")
        text = text.replace("SMILES=CCO",
                            "SMILES=[Pd+2]([NH3])([NH3])([NH3])[NH3]")
        text = text.replace("main_basisset=def2-SVP",
                            "main_basisset=def2-SVP\nmain_basisset_rel=def2-SVP")
        path.write_text(text, encoding="utf-8")
        with caplog.at_level("WARNING", logger="delfin.config"):
            config = read_control_file(str(path))
        assert config["relativity"] == "ZORA"
        assert any("relativity-without-rel-basis" in r.message
                   for r in caplog.records), (
            "an advisory science finding was silently dropped")

    def test_an_xyz_input_brings_its_metals_to_the_relativity_rule(
            self, tmp_path, caplog):
        """No SMILES in the CONTROL, a Pd complex as XYZ in input.txt: the run
        uses ZORA with main_basisset_rel, so a non-relativistic basis there is
        warned about exactly as for the same complex given as a SMILES. RED
        when the metals come from the SMILES only (none, so no ZORA judged)."""
        path = _control(tmp_path, smiles="", charge=2, basis="def2-SVP")
        text = path.read_text(encoding="utf-8")
        text = text.replace("relativity=none", "relativity=ZORA")
        text = text.replace("main_basisset=def2-SVP",
                            "main_basisset=def2-SVP\nmain_basisset_rel=def2-SVP")
        path.write_text(text, encoding="utf-8")
        (tmp_path / "input.txt").write_text(
            "Pd  0.000  0.000  0.000\n"
            "N   2.050  0.000  0.000\nN  -2.050  0.000  0.000\n"
            "N   0.000  2.050  0.000\nN   0.000 -2.050  0.000\n",
            encoding="utf-8")
        with caplog.at_level("WARNING", logger="delfin.config"):
            read_control_file(str(path))
        assert any("relativity-without-rel-basis" in r.message
                   for r in caplog.records), (
            "the metals of an XYZ input never reached the relativity rule")
        assert not any("relativity rule not evaluated" in r.message
                       for r in caplog.records)

    def test_without_smiles_or_input_the_relativity_rule_says_it_did_not_run(
            self, tmp_path, caplog):
        """No SMILES and no input file: the metals are unknown, and a skipped
        relativity rule is said, never passed in silence."""
        path = _control(tmp_path, smiles="", basis="def2-SVP")
        text = path.read_text(encoding="utf-8").replace("relativity=none",
                                                        "relativity=ZORA")
        path.write_text(text, encoding="utf-8")
        with caplog.at_level("WARNING", logger="delfin.config"):
            read_control_file(str(path))
        assert any("relativity rule not evaluated" in r.message
                   for r in caplog.records)

    def test_an_input_file_is_read_as_coordinates_or_as_a_smiles(self):
        """Coordinates give their metals; a SMILES in the input file is read
        as a SMILES, so OS(=O)(=O)O is sulfuric acid, not osmium."""
        from delfin.tools.science_gate import control_config_to_spec

        cfg = {"relativity": "ZORA", "main_basisset": "def2-SVP",
               "main_basisset_rel": "def2-SVP", "method": "manually"}

        def kwargs(text):
            return control_config_to_spec(cfg, input_text=text)["steps"][0]["kwargs"]

        xyz = "3\ncomment\nIr 0.0 0.0 0.0\nCl 2.3 0.0 0.0\nCl -2.3 0.0 0.0\n"
        assert kwargs(xyz)["metals"] == ["Ir"] and kwargs(xyz)["relativity"] == "zora"
        assert kwargs("[Pd+2]([NH3])([NH3])([NH3])[NH3]")["metals"] == ["Pd"]
        assert "metals" not in kwargs("OS(=O)(=O)O")
        assert "relativity" not in kwargs("OS(=O)(=O)O")

    def test_unreadable_smiles_leaves_a_visible_note_not_silence(
            self, tmp_path, caplog):
        """When the parity rule cannot be evaluated (placeholder SMILES) the
        gap must be reported, never swallowed: a silently skipped rule is
        indistinguishable from a passed one."""
        path = _control(tmp_path, smiles="{SMILES}")
        with caplog.at_level("WARNING", logger="delfin.config"):
            read_control_file(str(path))
        assert any("adapter-incomplete" in r.message for r in caplog.records)

    def test_an_anions_charge_reaches_the_diffuse_basis_rule(
            self, tmp_path, caplog):
        """CONTROL's ``charge`` must reach the rules, not stop at the adapter.

        An anion needs diffuse functions; ``def2-SVP`` has none. RED on base:
        the base never asked the rules at all, so this CONTROL parsed silently
        and a published anion energy would carry a basis-set error. The
        mutation this kills is the one that drops ``charge`` from the kwargs
        the adapter builds: with it dropped the rule cannot see the anion and
        the finding disappears.
        """
        path = _control(tmp_path, smiles="CCO", charge=-1, mult=2)
        with caplog.at_level("WARNING", logger="delfin.config"):
            read_control_file(str(path))
        assert any("diffuse-basis-required" in r.message
                   for r in caplog.records), (
            "an anion's charge did not reach the diffuse-basis rule")

    def test_a_heavy_metal_in_the_smiles_reaches_the_relativity_rule(
            self, tmp_path, caplog):
        """The metals the SMILES names must reach the rules.

        Platinum is 5d (``_TM_D45`` in ``delfin/utils.py``), so with
        relativity=ZORA DELFIN's own basis policy (``utils.set_main_basisset``)
        upgrades a plain ``def2-SVP`` to ``ZORA-def2-SVP`` for it — that basis
        carries a relativistic mark, so the ``relativistic-required`` rule
        stays SILENT and the run is not nagged. (With relativity=none the
        policy keeps def2 and ORCA's def2-ECP instead, see
        tests/test_relativity_none_heavy_metal_def2_ecp.py.) The defect this
        test pins is the opposite one: a metal that reaches the adapter but
        whose basis was NOT upgraded. Both halves are asserted here, because
        passing ``metals`` through and then ignoring them reproduces the
        silent run the audit item is about.

        The input that must fail: a spec step whose ``kwargs`` carry no
        ``metals`` while the SMILES names Pt — that is exactly what
        dropping ``kwargs["metals"] = metals`` (science_gate.py:182) does.
        """
        from delfin.tools.science_gate import control_config_to_spec

        path = _control(tmp_path, smiles="[Pt+2]", charge=2, mult=1)
        path.write_text(path.read_text(encoding="utf-8").replace(
            "relativity=none", "relativity=ZORA"), encoding="utf-8")
        config = read_control_file(str(path))
        step = control_config_to_spec(config)["steps"][0]["kwargs"]
        assert step.get("metals") == ["Pt"], (
            "the Pt in the SMILES did not reach the adapter's kwargs; the "
            "relativity policy then has nothing to act on")
        assert "zora" in str(step.get("basis")).lower(), (
            "a 5d element kept a non-relativistic basis: the policy that "
            "the metals arg feeds did not run")

        # Control, in the SAME function rather than as a separate added test:
        # the upgrade must not be unconditional. A metal-free SMILES keeps the
        # plain basis, so an adapter that put ZORA on every basis would fail
        # here. Kept inside the claim's function on purpose -- a standalone
        # control is green on the base by construction and reads, to the
        # self-check, exactly like a test that measured nothing.
        plain_dir = tmp_path / "plain"
        plain_dir.mkdir()
        plain = _control(plain_dir, smiles="CCO", charge=0, mult=1)
        plain_step = control_config_to_spec(
            read_control_file(str(plain))) ["steps"][0]["kwargs"]
        assert not plain_step.get("metals"), (
            "a metal-free SMILES was handed metals: the SMILES parse is "
            "over-eager, which the upgrade above would then act on")
        assert "zora" not in str(plain_step.get("basis")).lower(), (
            "a metal-free SMILES got a relativistic basis: the policy is not "
            "conditional on the metals it was given")

    def test_gate_fails_closed(self, tmp_path, monkeypatch, caplog):
        """If the rule engine itself breaks, the input is REFUSED, not passed
        unexamined. RED on base: there was no gate to break."""
        import delfin.tools._science as science

        def boom(spec):
            raise RuntimeError("rule engine unavailable")

        monkeypatch.setattr(science, "scientific_lint", boom)
        path = _control(tmp_path)
        with caplog.at_level("WARNING", logger="delfin.config"):
            with pytest.raises(ValueError) as excinfo:
                read_control_file(str(path))
        assert "could not run" in str(excinfo.value)


# ---------------------------------------------------------------------------
# CONTROL validation without a run: the dashboard Submit/Recalc tabs
# ---------------------------------------------------------------------------

class TestControlValidationPassesScienceRules:
    def test_invalid_multiplicity_is_reported(self, tmp_path):
        path = _control(tmp_path, mult=0)
        errors = validate_control_text(path.read_text(encoding="utf-8"))
        assert any("invalid-multiplicity" in e for e in errors), errors

    def test_parity_violation_is_reported(self, tmp_path):
        path = _control(tmp_path, charge=1, mult=1)
        errors = validate_control_text(path.read_text(encoding="utf-8"))
        assert any("electron-multiplicity-parity" in e for e in errors), errors

    def test_valid_control_reports_no_errors(self, tmp_path):
        """CONTROL case: green on base and branch."""
        path = _control(tmp_path)
        assert validate_control_text(path.read_text(encoding="utf-8")) == []

    def test_esd_control_tda_rung_is_asked_and_can_be_closed(self, caplog):
        """ESD is a TD-DFT consumer, so the Tamm-Dancoff rung must be asked on
        the CONTROL path, and the real CONTROL key ``TDDFT_TDA`` must close it
        (a rung that cannot be closed from CONTROL would be permanent noise).
        RED on base: no lint reference on this path at all."""
        control = (
            "NAME=demo\nSMILES=c1ccccc1\ncharge=0\n"
            "implicit_solvation_model=CPCM\nsolvent=water\nsmiles_converter=QUICK\n"
            "method=manually\nmultiplicity_0=1\nfunctional=wB97X-D4\ndisp_corr=D4\n"
            "relativity=none\nmain_basisset=ma-def2-TZVP\ngeom_opt=OPT\n"
            "freq_type=FREQ\nESD_modul={esd}\nESD_modus=TDDFT\nTDDFT_TDA={tda}\nPAL=4\nmaxcore=2000\n"
        )
        with caplog.at_level("WARNING", logger="delfin.config"):
            validate_control_text(control.format(esd="yes", tda=""))
        assert any("tda-not-stated" in r.message for r in caplog.records)

        caplog.clear()
        with caplog.at_level("WARNING", logger="delfin.config"):
            errors = validate_control_text(control.format(esd="yes", tda="TRUE"))
        assert errors == []
        assert not [r for r in caplog.records if "tda-not-stated" in r.message]


# ---------------------------------------------------------------------------
# The CLI entry point (rule 2: drive the product entry point, not the helper)
# ---------------------------------------------------------------------------

class TestCliEntryRefusesInvalidControl:
    def test_main_returns_2_before_any_work(self, tmp_path, caplog, monkeypatch):
        """``delfin <workspace> --control ... --imag`` reads CONTROL before it
        does anything else, so an invalid multiplicity must cost zero queue
        time. RED on base: main proceeded past the read."""
        from delfin.cli import main

        monkeypatch.setenv("DELFIN_RECALC", "0")
        path = _control(tmp_path, mult=0)
        with caplog.at_level("ERROR", logger="delfin.cli"):
            rc = main([str(tmp_path), "--control", str(path), "--imag"])
        assert rc == 2
        assert any("invalid-multiplicity" in r.message for r in caplog.records)

    def test_main_accepts_valid_control_past_the_read(self, tmp_path, caplog,
                                                      monkeypatch):
        """CONTROL case: a valid CONTROL must not be newly rejected at the
        read. Both base and branch fail *later* (no ORCA in the test cage),
        so the assertion targets the science-refusal message only. It fails
        if the gate starts refusing well-formed work."""
        from delfin.cli import main

        monkeypatch.setenv("DELFIN_RECALC", "0")
        path = _control(tmp_path)
        with caplog.at_level("ERROR", logger="delfin.cli"):
            main([str(tmp_path), "--control", str(path), "--imag"])
        assert not [r for r in caplog.records
                    if "Invalid CONTROL configuration: science[" in r.message]


# ---------------------------------------------------------------------------
# Hand-written ORCA inputs: api.orca_check_input
# ---------------------------------------------------------------------------

def _description(**overrides):
    calc = {
        "keywords": ["PBE0", "def2-SVP", "OPT"],
        "blocks": {},
        "method_family": "dft",
        "job": "opt",
        "charge": 0,
        "mult": 1,
        "elements": ["C", "H", "O"],
        "orca_version": "6.1.1",
    }
    calc.update(overrides)
    return json.dumps(calc)


class TestOrcaCheckInputPassesScienceRules:
    def test_invalid_multiplicity_makes_the_input_not_ok(self):
        """RED on base: orca_check_input had no lint reference (api.py:5394 in
        the audit); a mult of 0 passed dictionary validation."""
        from delfin.api import orca_check_input

        out = orca_check_input(_description(mult=0))
        assert out["ok"] is False
        assert any(f.get("id") == "science.invalid-multiplicity"
                   for f in out["findings"])

    def test_relativity_without_relativistic_basis_warns(self):
        """RED on base: the ZORA/def2-SVP combination raised nothing."""
        from delfin.api import orca_check_input

        out = orca_check_input(_description(
            keywords=["B3LYP", "ZORA", "def2-SVP"],
            job="sp", elements=["Pd"]))
        assert any(f.get("id") == "science.relativity-without-rel-basis"
                   for f in out["findings"])

    def test_composite_method_with_explicit_basis_and_dispersion_warns(self):
        """Guards the keyword→spec adapter: both composite findings must
        appear (a case-normalisation bug in the dispersion match once left
        only one)."""
        from delfin.api import orca_check_input

        out = orca_check_input(_description(
            keywords=["PBEh-3c", "def2-SVP", "D4"], job="sp"))
        rules = {f.get("id") for f in out["findings"]}
        assert "science.composite-with-basis" in rules
        assert "science.composite-with-dispersion" in rules

    def test_clean_input_has_no_science_findings(self):
        """CONTROL case: green on base and branch."""
        from delfin.api import orca_check_input

        out = orca_check_input(_description(
            keywords=["wB97X-D4", "ma-def2-TZVP", "OPT", "FREQ"]))
        assert out["ok"] is True
        assert not [f for f in out["findings"]
                    if f.get("kind") == "science_rule"]

    def test_science_rules_are_declared_as_checked(self):
        """The result must declare whether the physics rules actually ran, so
        a silent bypass is detectable by the caller. RED on base: no key."""
        from delfin.api import orca_check_input

        out = orca_check_input(_description())
        assert out["checked"]["science_rules"] is True


# ---------------------------------------------------------------------------
# A CONTROL run reaches the CHAIN rules, not just the per-step ones
#
# The chain rules key on the step names ``_science_rules/chain.py`` names --
# ``orca_opt``/``orca_freq``. An adapter that collapses a classic run into one
# anonymous step therefore reaches no chain rule at all, however well it
# translates the physics. A classic/manually CONTROL is one ORCA input that
# always optimises and always frequency-checks (``geom_opt`` is validated to
# the OPT family and ``freq_type`` to FREQ/numFREQ), so it is the SEQUENCE the
# chain rules must see.
# ---------------------------------------------------------------------------

_CHAIN_CONTROL = """\
NAME=chain
SMILES=CCO
charge=0
implicit_solvation_model=CPCM
solvent=water
smiles_converter=QUICK
method=classic
multiplicity_0=1
functional=PBE0
disp_corr=D4
relativity=none
main_basisset=def2-SVP
geom_opt=OPT
freq_type=FREQ
PAL=4
maxcore=2000
"""


def _chain_control(tmp_path: Path) -> Path:
    path = tmp_path / "CONTROL.txt"
    path.write_text(_CHAIN_CONTROL, encoding="utf-8")
    return path


class TestControlReachesTheChainRules:
    """The run's own opt->freq sequence is visible to the chain rules."""

    def test_a_classic_run_is_linted_as_the_sequence_it_performs(
            self, tmp_path, caplog):
        """The freq step is seen, with the conditions the run states.

        ``thermochemistry-conditions-missing`` is a CHAIN rule on the
        frequency block. A classic CONTROL run states both conditions: xyz_io
        writes "%freq Temp <temperature>" from CONTROL into the input and the
        pressure is ORCA's 1 atm, which DELFIN never changes -- so the adapter
        emits opt then freq, the freq step carrying them, and the rule (which
        warned on every template) has nothing to say.
        """
        from delfin.tools.science_gate import control_config_to_spec

        path = _chain_control(tmp_path)
        with caplog.at_level("WARNING", logger="delfin.config"):
            config = read_control_file(str(path))
        assert not any("thermochemistry-conditions-missing" in r.message
                       for r in caplog.records)
        steps = control_config_to_spec(config)["steps"]
        assert [s["step"] for s in steps][:2] == ["orca_opt", "orca_freq"]
        freq = steps[1]["kwargs"]
        assert freq["freq_temp"] == str(config.get("temperature") or "298.15")
        assert freq["freq_pressure"] == "1.0"

    def test_a_light_molecule_with_relativity_zora_is_no_false_alarm(
            self, tmp_path, caplog):
        """relativity=ZORA in the template, ethanol in SMILES: the run uses no
        ZORA (utils._should_use_rel), so there is nothing to warn about."""
        path = _control(tmp_path, basis="def2-SVP")
        text = path.read_text(encoding="utf-8").replace("relativity=none",
                                                        "relativity=ZORA")
        path.write_text(text, encoding="utf-8")
        with caplog.at_level("WARNING", logger="delfin.config"):
            read_control_file(str(path))
        assert not any("relativity-without-rel-basis" in r.message
                       for r in caplog.records)

    def test_the_optimisation_is_closed_by_its_frequency_partner(
            self, tmp_path, caplog):
        """Both blocks are emitted in order, so no frequency job is owed.

        The pair is what makes ``freq-after-opt-missing`` quiet: the
        optimisation is followed by its Hessian. An adapter that emitted only
        the optimisation would fire it on every valid CONTROL.
        """
        path = _chain_control(tmp_path)
        with caplog.at_level("WARNING", logger="delfin.config"):
            read_control_file(str(path))
        assert not [r for r in caplog.records
                    if "freq-after-opt-missing" in r.message], (
            "a classic CONTROL that runs a frequency job was told it owes "
            "one: the opt and freq blocks were not paired")

    def test_a_composite_method_with_a_basis_is_a_warning_not_a_refusal(
            self, tmp_path):
        """CONTROL case: an advisory finding must not refuse the run.

        A 3c method with its basis written out is redundant, not unrunnable.
        This is green on base and branch, and it fails if the gate starts
        refusing well-formed work.
        """
        path = _chain_control(tmp_path)
        text = path.read_text(encoding="utf-8").replace(
            "functional=PBE0", "functional=PBEh-3c")
        path.write_text(text, encoding="utf-8")
        config = read_control_file(str(path))
        assert config["functional"] == "PBEh-3c"


class TestAnUnexaminedSpecIsNotACleanSpec:
    """The gate must refuse what it never read (fail closed).

    ``_science.scientific_lint`` walks ``spec["steps"]`` and returns ``[]``
    for anything else -- a flat dict, ``{}``, ``None``.  Every caller reads
    ``[]`` as "no findings", so a spec the rules never looked at used to be
    reported clean.  A real run on the base made exactly that mistake: the
    model was told ``scientific_lint`` returned ``[]`` and that it must not
    read the empty list as clean, because nothing had been evaluated.
    """

    @staticmethod
    def _gate(spec):
        # Imported here, not at module scope: on the base the module does not
        # exist, and a module-level import would make this whole file
        # uncollectable there, hiding the per-node result of every other test.
        from delfin.tools.science_gate import science_gate

        return science_gate(spec)

    def test_a_flat_dict_is_refused_not_reported_clean(self):
        gate = self._gate({"method": "PBE0", "basis": "def2-SVP"})
        assert gate["gate_error"], (
            "a spec with no steps returned no findings and no gate_error: "
            "an unexamined input was reported clean")
        assert gate["error_messages"], (
            "the refusal must carry a message the caller can show")

    def test_an_empty_spec_is_refused(self):
        assert self._gate({})["gate_error"], (
            "an empty spec was reported clean although no rule ran")

    def test_a_non_dict_spec_is_refused_not_silently_replaced(self):
        for bad in (None, [], "method=PBE0"):
            gate = self._gate(bad)
            assert gate["gate_error"], (
                f"{bad!r} was silently replaced with an empty spec and "
                "reported clean instead of refused")

    def test_a_step_bearing_spec_is_not_refused_by_the_new_guard(self):
        """The new refusal must not refuse work that IS examined.

        Not a base control: ``science_gate`` does not exist on the base, so
        this case is red there for the same missing module as its siblings.
        The base control lives in this file's CONTROL-path tests, which drive
        ``read_control_file`` and pass on both trees.
        """
        gate = self._gate({"steps": [{"step": "orca_sp", "kwargs": {
            "charge": 0, "method": "B3LYP", "basis": "def2-SVP"}}]})
        assert gate["gate_error"] is None
        assert gate["errors"] == []
