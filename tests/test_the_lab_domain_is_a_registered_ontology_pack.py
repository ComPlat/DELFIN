"""The lab is a registered domain pack of the ontology, listed and sealed.

The acceptance this file measures, item by item:

* ``delfin.ontology.domains.registered()`` lists ``"lab"`` (next to
  ``"chemistry"``) WITHOUT importing either pack -- the listing is the
  domain registry's, and a list that drags in a pack's unit registration is
  a side effect, not a listing;
* ``delfin.ontology.domains.registry("lab")`` builds, through the CORE's
  public API only, a sealed registry with the four kinds the package names:
  Device, Channel, Sample, Measurement;
* the pack's units are a faithful MIRROR of the kernel's closed table: every
  same-dimension pair of symbols both tables know converts to the same float
  the kernel gives (the kernel stays the one source; the mirror re-anchors
  onto the core's bases -- see the pack's units.py);
* ``au`` is still refused by the core after the lab pack registered, and the
  core's ``C`` is still the coulomb -- the mirror adds codes, it does not
  move meanings;
* the pack's rules run through the core's rule runner and fail closed.

RED on the base, on its own terms: ``delfin/ontology/domains/lab`` and the
listing functions do not exist there -- copy this file into a
``git archive origin/main`` extraction and the module-level import of the
listing already fails with ImportError, and every test below fails on its
own terms. Every test here drives the pack through the listing's public
functions, not by calling the adapters inside.

State discipline: registering the lab codes mutates the core's ONE global
table for the process (that is the design -- chemistry does the same at
import). Each test here therefore snapshots the three core tables, lets the
pack register, and restores; without this, tests that assert the core alone
knows no ``degC`` (tests/test_the_units_share_one_conversion_mechanism.py)
would pass or fail on test ORDER, which is the machine-bound-test defect
shape.
"""

from __future__ import annotations

import copy
import subprocess
import sys
from pathlib import Path

import pytest
from conftest import child_env

from delfin.ontology import domains
from delfin.ontology.core import rules as core_rules
from delfin.ontology.core import units as core_units
from delfin.ontology.core.quantity import Quantity

ROOT = Path(__file__).resolve().parents[1]

#: Values that exercise offsets (a temperature scale), prefixes, negatives.
VALUES = (0.0, 1.0, 25.0, -40.0, 100.0, 1234.5, 273.15)


@pytest.fixture()
def lab_registered():
    """The lab codes registered, and the core's tables restored afterwards.

    Snapshot-and-restore by value, the pattern
    tests/test_the_registries_refuse_a_second_definition.py uses: the pack's
    registration is real for the duration of the test and invisible after.

    Every listed pack MODULE is imported before the snapshot. Chemistry
    registers its units once, at import, for the life of the process; a
    first import inside the test (``domains.registry("chemistry")``) would
    register them after the snapshot, the restore would drop them, and the
    module, already in ``sys.modules``, would never register them again --
    measured: every later test needing '[Eh]', 'eV' or 'kcal/mol' failed
    with "unknown unit code". Importing registers nothing of the lab's (its
    registration is a call), so the snapshot still excludes exactly that.
    """
    for name in domains.registered():
        domains.load(name)
    names = ("_TABLE", "_BASE", "_ALIASES")
    saved = [(n, copy.copy(getattr(core_units, n))) for n in names]
    from delfin.ontology.domains.lab import units as lab_units
    lab_units.register()
    yield
    for name, items in saved:
        table = getattr(core_units, name)
        table.clear()
        table.update(items)


# -- the listing (the domain registry) ---------------------------------------

def test_the_domain_registry_lists_the_lab_next_to_chemistry():
    """The acceptance sentence, measured: the lab domain is LISTED. A
    registry whose answer was hardcoded ``["lab"]`` would also pass this, so
    the next test proves the listing is the tree's."""
    assert domains.registered() == ["chemistry", "lab"]


def test_the_listing_does_not_import_a_pack_or_the_kernel(tmp_path):
    """A caller asking "which domains exist?" pays no registration side
    effect. Measured in a fresh interpreter, because inside a test process
    other tests may have imported anything: the child imports ONLY the
    listing and reports which heavy modules crept into sys.modules.

    Input that would fail it: a module-level ``from . import chemistry`` in
    domains/__init__.py, or a PACKAGES value eagerly imported."""
    prog = (
        "import sys\n"
        "import delfin.ontology.domains as d\n"
        "names = d.registered()\n"
        "leaked = [m for m in ('delfin.lab', 'delfin.lab.units',\n"
        "  'delfin.ontology.domains.chemistry', 'delfin.ontology.domains.lab')\n"
        "  if m in sys.modules]\n"
        "print(names, leaked)\n")
    proc = subprocess.run([sys.executable, "-c", prog], cwd=str(ROOT),
                          env=child_env(tmp_path),
                          capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, proc.stderr[-800:]
    assert proc.stdout.strip() == "['chemistry', 'lab'] []", proc.stdout


def test_an_undeclared_domain_is_refused_by_name():
    """Named input: registry("biology"). The listing must refuse an undeclared
    name loudly and name what IS declared -- a silent None here is how a
    typo becomes a missing domain nobody notices."""
    with pytest.raises(KeyError, match="biology"):
        domains.registry("biology")


def test_every_listed_pack_builds_a_sealed_registry(lab_registered):
    """The listing is not fictional: every listed module imports, declares
    registry(), and the registry it seals carries the listing's name. Both
    packs, not just the new one -- this test consumes the listing change for
    chemistry too. The fixture is here because the lab half of the loop
    registers the kernel's codes into the core's one table, and an unscoped
    registration would leak into every later test of the core alone (the
    units-share test asserts the core knows NO degC; a leak makes correctness
    depend on test order, which is the machine-bound shape rule 6 refuses)."""
    for name in domains.registered():
        reg = domains.registry(name)
        assert reg.name == name
        assert reg._sealed, f"{name}: a declared pack must seal its own"


# -- the lab registry's classes -----------------------------------------------

def test_the_lab_registry_seals_the_four_kinds_with_schemas(lab_registered):
    """Device, Channel, Sample, Measurement -- the acceptance's four kinds --
    each with a derived JSON Schema whose required list carries the id.

    Input that would fail it: dropping Sample from CLASSES, or a class that
    is not a dataclass (registry refuses it at registration, which this
    would surface as an ImportError-free failure on the missing kind)."""
    reg = domains.registry("lab")
    assert set(reg.classes) == {"Device", "Channel", "Sample", "Measurement"}
    for kind, cls in reg.classes.items():
        schema = reg.schema(kind)
        assert schema["title"] == kind
        assert "id" in schema.get("required", []), (kind, schema)
        # The PROV trail fields are on every Entity subclass.
        assert "generated_by" in schema["properties"], kind


def test_the_lab_kinds_derive_their_dimension_from_the_kernel_units(
        lab_registered):
    """A PropertyKind's dimension comes from its unit code -- so these
    assertions are also proof the pack's codes really entered the core's
    table under the kernel's dimensions, not invented ones."""
    reg = domains.registry("lab")
    kinds = reg.property_kinds
    assert kinds["temperature"].dimension == "temperature"
    assert kinds["flow_rate"].dimension == "flow"
    assert kinds["duration"].unit == "min"
    assert kinds["fraction"].unit == "%"


# -- the mirrored units: same numbers, both tables ----------------------------

def test_every_mirrored_conversion_matches_the_kernel(lab_registered):
    """The mirror holds: for every same-dimension pair of symbols that BOTH
    tables carry, ``core.convert`` gives the float ``lab.convert`` gives, to
    ``rel=1e-12``.

    Not ``==`` bit-for-bit on purpose: the mirror re-anchors a kernel row
    onto the core's base (adding a constant to a float), and the pack's whole
    claim is the MEANING carries, not the last bit of an expression the core
    never wrote. It is still a real constraint: hand-copied or drifted
    factors fail it, and the population is asserted, so a scan that saw no
    pair is a failure, not a pass.
    """
    from delfin.lab import units as kernel
    checked = 0
    for a in kernel._TABLE.values():
        for b in kernel._TABLE.values():
            if a.dimension != b.dimension or a.symbol == "au" or b.symbol == "au":
                continue
            if a.symbol not in core_units.known() or b.symbol not in core_units.known():
                continue
            for v in VALUES:
                want = kernel.convert(v, a.symbol, b.symbol)
                got = core_units.convert(v, a.symbol, b.symbol)
                assert got == pytest.approx(want, rel=1e-12, abs=1e-9), \
                    (a.symbol, b.symbol, v, got, want)
                checked += 1
    assert checked >= 300, f"only {checked} mirrored conversions exercised"


def test_au_and_the_bare_C_keep_their_core_meanings_after_the_lab_registers(
        lab_registered):
    """The two refusals the mirror must not have moved.

    Named inputs that make it fail: a registered ``au`` code (the core's
    docstring states why ``au`` is the one refused spelling -- atomic units
    in a result, detector reading in the lab), or a lab alias that pointed
    ``C`` at Celsius -- the core's ``C`` is the coulomb and stays it."""
    assert "au" not in core_units.known()
    with pytest.raises(core_units.UnitError):
        Quantity(value=1.0, unit="au")
    assert core_units.dimension("C") == "charge"


def test_the_temperature_mirror_survives_a_round_trip_and_a_spellings_check(
        lab_registered):
    """degC<->K round-trips, degF reads as the textbook scale, and the
    kernel's spellings work through the core: ``°C``, ``celsius`` resolve,
    ``0 °C`` is 273.15 K.

    Input that would fail it: anchoring degC on the kernel's own row instead
    of inverting the kernel's K row -- degC would register with offset 0 and
    0 degC would come out as 0 K."""
    assert core_units.convert(core_units.convert(25.0, "degC", "K"),
                              "K", "degC") == pytest.approx(25.0, rel=1e-12)
    assert core_units.convert(212.0, "degF", "degC") == pytest.approx(
        100.0, rel=1e-12)
    assert core_units.canonical("°C") == "degC"
    assert core_units.canonical("celsius") == "degC"
    assert core_units.convert(0.0, "°C", "K") == pytest.approx(273.15)


# -- the model and the rules ---------------------------------------------------

def test_a_measurement_reading_converts_like_a_quantity(lab_registered):
    """A 25 degC reading reaches the core's Quantity and converts; the same
    reading in ``au`` refuses to (no conversion can be stated -- the honest
    refusal, see the pack's units.py)."""
    from delfin.ontology.domains.lab.model import Measurement
    m = Measurement(id="m-1", channel="bath.temperature", value=25.0,
                    unit="degC", taken_at="2026-12-15T07:00:00Z")
    assert m.quantity().to("K").value == pytest.approx(298.15, rel=1e-12)
    with pytest.raises(core_units.UnitError):
        Measurement(id="m-2", value=1.0, unit="au").quantity()


def test_the_lab_rules_run_through_the_core_runner_and_fail_closed(
        lab_registered):
    """Driven through ``core_rules.run_rule`` (the entry point a check layer
    uses), not by calling the check functions:

    * a timed measurement inside its envelope passes;
    * a measurement with no time is an ERROR -- the reason names taken_at;
    * a measurement naming a channel the context does not hold is an ERROR
      ("could not look" is not a pass);
    * a reading outside its channel's envelope while claiming ok=True is an
      ERROR; the same reading with the kernel's ok=False is a consistent
      record (the rule reports the kernel, it does not overrule it).
    """
    from delfin.ontology.domains.lab.model import Channel, Measurement
    from delfin.ontology.domains.lab.rules import LAB_RULES
    timed, envelope = LAB_RULES

    good = Measurement(id="m-1", channel="bath.setpoint", value=80.0,
                       unit="degC", taken_at="2026-12-15T07:00:00Z")
    ctx = {"bath.setpoint": Channel(id="bath.setpoint", device="bath",
                                    unit="degC", min=20.0, max=150.0)}
    assert core_rules.run_rule(timed, good).severity == core_rules.OK
    within = core_rules.Rule(name=envelope.name, applies_to=envelope.applies_to,
                             check=lambda m: envelope.check(m, ctx))
    assert core_rules.run_rule(within, good).severity == core_rules.OK

    untimed = Measurement(id="m-2", channel="bath.setpoint", value=80.0,
                          unit="degC")
    finding = core_rules.run_rule(timed, untimed)
    assert finding.severity == core_rules.ERROR
    assert "taken_at" in finding.reason

    orphan = Measurement(id="m-3", channel="pump.flow", value=1.0,
                         unit="mL/min", taken_at="2026-12-15T07:00:00Z")
    finding = core_rules.run_rule(envelope, orphan)   # context NOT handed over
    assert finding.severity == core_rules.ERROR
    assert "could not look" in finding.reason

    runaway = Measurement(id="m-4", channel="bath.setpoint", value=400.0,
                          unit="degC", taken_at="2026-12-15T07:00:00Z")
    finding = core_rules.run_rule(within, runaway)
    assert finding.severity == core_rules.ERROR
    assert "envelope" in finding.reason
    # The kernel's own refusal is a CONSISTENT record: ok=False states the
    # disagreement instead of hiding it, and the rule says so.
    flagged = Measurement(id="m-5", channel="bath.setpoint", value=400.0,
                          unit="degC", taken_at="2026-12-15T07:00:00Z",
                          ok=False)
    assert core_rules.run_rule(within, flagged).severity == core_rules.OK


def test_no_core_module_names_the_lab_domain(lab_registered):
    """The static half of "declared, not hardcoded": every file under
    ``delfin/ontology/core/`` read as TEXT names neither domain pack. The
    registry above proves the pack BUILDS through the public API; this proves
    the API needed no ``if name == "lab"`` line to let it. Read from disk,
    like the vocabulary test does, so it answers for the committed tree.

    Input that would fail it: a ``_DOMAIN_PACKS = {"lab": ...}`` added to
    core/registry.py. (The import half is in
    tests/test_the_ontology_core_imports_no_domain_package.py.) Docstrings
    are EXCLUDED from the scan, and measured to be excludable: they explain
    the core/domain split and legitimately point at the packs (units.py's
    "What this table does NOT do" section names the lab's second table --
    prose about what core does NOT hold, which the vocabulary test's rule
    tolerates because it scans for domain VOCABULARY, not domain names). A
    name OUTSIDE a docstring is code or a string literal a module actually
    uses -- that is what this refuses. Comments are excluded on the same
    grounds as docstrings."""
    import ast
    import io
    import re
    import tokenize
    core = ROOT / "delfin" / "ontology" / "core"
    sources = sorted(core.rglob("*.py"))
    assert len(sources) >= 5, sources
    word = re.compile(r"[A-Za-z][A-Za-z0-9_.\-]*")
    for path in sources:
        text = path.read_text(encoding="utf-8")
        tree = ast.parse(text)
        lines = text.splitlines()
        for node in ast.walk(tree):
            if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef,
                                 ast.AsyncFunctionDef)):
                body = getattr(node, "body", None)
                if (body and isinstance(body[0], ast.Expr)
                        and isinstance(body[0].value, ast.Constant)
                        and isinstance(body[0].value.value, str)):
                    start, end = body[0].lineno, body[0].end_lineno
                    for i in range(start - 1, end):
                        lines[i] = ""
        # Blank COMMENT tokens the same way (they carry the same kind of
        # prose; tokenize reports them by exact position, so a "#" inside a
        # string is not mistaken for one).
        positions = {tok.start[0] for tok in
                     tokenize.generate_tokens(io.StringIO(text).readline)
                     if tok.type == tokenize.COMMENT}
        for row in positions:
            lines[row - 1] = ""
        code = "\n".join(lines)
        tokens = {t.lower() for t in word.findall(code)}
        assert "lab" not in tokens, (path, "core code names the lab domain")
        assert "chemistry" not in tokens, (
            path, "core code names the chemistry domain")


# -- the listing's fail-closed refusal and the mirror's one-meaning rule -------

def test_a_declared_domain_without_a_registry_is_refused_by_name(monkeypatch):
    """A name in PACKAGES whose module declares no registry() is a refusal
    naming the domain, not a silent None and not a TypeError from calling it.

    Named input that would fail it: ``PACKAGES`` holds a name whose module
    is ``delfin.ontology.core.units`` (no ``registry`` attribute); the
    mutation that removes the ``raise AttributeError`` reaches ``build()``
    with ``None`` and raises TypeError instead.
    """
    monkeypatch.setitem(domains.PACKAGES, "noregistry",
                        "delfin.ontology.core.units")
    with pytest.raises(AttributeError, match="noregistry"):
        domains.registry("noregistry")


def test_a_lab_alias_that_means_another_core_code_is_refused(monkeypatch):
    """One spelling, one meaning: a kernel alias the core already resolves to
    a DIFFERENT code is refused, never silently registered or skipped.

    Named input that would fail it: the kernel's ``joule`` mapped to
    ``degC`` while the core's ``joule`` is ``J``; the mutation that removes
    the ``raise core_units.UnitError`` lets register() succeed silently.
    """
    from delfin.lab import units as kernel
    from delfin.ontology.domains.lab import units as lab_units

    names = ("_TABLE", "_BASE", "_ALIASES")
    saved = [(n, copy.copy(getattr(core_units, n))) for n in names]
    core_units._TABLE.pop("degC", None)
    monkeypatch.setitem(kernel._ALIASES, "joule", "degC")
    try:
        with pytest.raises(core_units.UnitError, match="one spelling"):
            lab_units.register()
    finally:
        for name, items in saved:
            table = getattr(core_units, name)
            table.clear()
            table.update(items)
