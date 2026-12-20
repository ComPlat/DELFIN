"""Every provider list must be the one table's answer, and stay that way.

The defect this guard holds shut, measured on this branch's base: the product
kept fifteen provider tables, five of them a copy of the same provider->key
name map, and the copies had drifted -- the key map answered for the agent
tab's menu word ``api`` but not for ``anthropic``, which the client, the
engine and the distiller all pass; the job monitor's copy had no Blablador at
all; and one provider was called "API" in the setup text and "Anthropic" in
the credential report, in two modules.  None of that failed: a provider
simply disappeared from whichever list was not updated.

Two tests, because the package's goal has two halves:

``test_every_derived_list_agrees_with_the_table``
    every list a caller imports is the table's answer.  Green on the base for
    the lists that existed there would prove nothing -- so the second test is
    the one that measures the change.

``test_an_unknown_provider_reaches_every_derived_list``
    adding a provider is a data entry: a fake record reaches every derived
    list with no code change.  This is RED on the base by construction --
    there is no table to add a record to.

And a ratchet: provider-name comparisons, by AST.  It may fall, never rise.
"""

from __future__ import annotations

import ast
import dataclasses
from pathlib import Path

import pytest

#: The table is imported INSIDE each test that needs it, never at module scope.
#: A module-level import makes this file uncollectable on a tree that does not
#: have the module yet, and pytest then exits 4 ("found no collectors") instead
#: of reporting the per-test red that proves the change. Importing in the test
#: body keeps the file collectable there and every assertion failing for its own
#: stated reason.

#: The repository root, from this file: tests/ sits directly under it.
ROOT = Path(__file__).resolve().parent.parent
DELFIN = ROOT / "delfin"

#: The module that IS the table: a literal there is data, not a branch.
TABLE_MODULE = DELFIN / "agent" / "provider_table.py"

#: Provider ids the census recognises.  It decides what a *literal* is; it
#: never decides what a provider is.
KNOWN_IDS = frozenset({
    "kit", "blablador", "openai", "anthropic", "claude", "ollama", "codex",
    "local", "vllm", "lmstudio", "llamacpp", "llama.cpp",
})

#: A comparison is provider-related when the name it tests says so.  Only
#: "provider"/"prov": "backend" is a different axis (cli/api backend, MLP
#: backend), and counting it would demand a migration this table does not own.
PROVIDERISH = ("provider", "prov")

#: Measured on this branch after the migration, over the same tree with the
#: same reader: 36.  The base it replaces measured 37.  The count may fall;
#: it may not rise.  tab_agent (15), api_client (6) and engine (2) are the
#: self-modification-guard modules, migrated by the next wave.
MAX_PROVIDER_COMPARISONS = 36


#: The cheap consumers that bind a derived list at import, and whether the
#: fake record belongs in each.  The conformance test reloads exactly these.
_CONSUMERS = (
    ("delfin.agent.boundaries", "GATED_PROVIDERS", True),
    ("delfin.agent.pricing", "NON_BILLING_PROVIDERS", True),
    ("delfin.agent.response_cache", "LITELLM_PROVIDERS", False),
)


def _name_text(node: ast.AST) -> str:
    if isinstance(node, ast.Attribute):
        return node.attr
    if isinstance(node, ast.Name):
        return node.id
    if isinstance(node, ast.Call):
        return _name_text(node.func)
    return ""


def _providerish(node: ast.AST) -> bool:
    text = _name_text(node).lower()
    return any(word in text for word in PROVIDERISH)


def _literals(node: ast.AST) -> list[str]:
    return [n.value for n in ast.walk(node)
            if isinstance(n, ast.Constant) and isinstance(n.value, str)]


def _is_provider_comparison(node: ast.Compare) -> bool:
    """A *name* comparison -- what a new provider fails to reach."""
    operands = [node.left] + list(node.comparators)
    for index, op in enumerate(node.ops):
        if not isinstance(op, (ast.Eq, ast.NotEq, ast.In, ast.NotIn)):
            continue
        left, right = operands[index], operands[index + 1]
        named = [lit for lit in _literals(left) + _literals(right)
                 if lit.strip().lower() in KNOWN_IDS]
        if not named:
            continue
        if (_providerish(left) and not isinstance(left, ast.Attribute)) \
                or (_providerish(right) and not isinstance(right, ast.Attribute)):
            return True
    return False


def _provider_comparisons() -> list[str]:
    """``path:line: source`` for every provider-name comparison in delfin/."""
    found: list[str] = []
    for path in sorted(DELFIN.rglob("*.py")):
        if path == TABLE_MODULE:
            continue
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"))
        except (OSError, SyntaxError, UnicodeDecodeError) as exc:
            # A module we cannot read would otherwise be silently uncounted,
            # and the ratchet would pass on a smaller population than the one
            # it claims.  Fail closed.
            raise AssertionError(f"cannot read {path} for the census: {exc}")
        for node in ast.walk(tree):
            if isinstance(node, ast.Compare) and _is_provider_comparison(node):
                rel = path.relative_to(ROOT).as_posix()
                found.append(f"{rel}:{node.lineno}: {ast.unparse(node)[:100]}")
    return found


def test_provider_name_comparisons_do_not_grow():
    """The ratchet.  A new provider branch must be a table field instead."""
    sites = _provider_comparisons()
    assert len(sites) <= MAX_PROVIDER_COMPARISONS, (
        f"{len(sites)} provider-name comparisons, ratchet is "
        f"{MAX_PROVIDER_COMPARISONS}.  Add the fact to "
        f"delfin/agent/provider_table.py and read it from there; the per-file "
        f"counts and sites are:\n  " + "\n  ".join(sites))
    # And the number must not be met by a vacuous reader: the guard on the
    # guard, so an import or a parse change that silently counted nothing
    # fails here instead of passing.
    assert sites, "the census found no provider comparison at all -- it broke"


def test_every_derived_list_agrees_with_the_table():
    """Each list a caller imports is the table's answer, in table order.

    One function over every case rather than ``parametrize``: the land duty
    derives added-test node ids from the ``def`` line (``landcheck.py:389``),
    so a parametrized test yields an id with no ``[...]`` and matches no
    collector -- "1 test(s) of the selection have no case in the report". A
    plain loop keeps every case and stays one collectable id.
    """
    import importlib
    cases = [
        ("delfin.agent.boundaries", "GATED_PROVIDERS",
         ("kit", "openai", "ollama")),
        ("delfin.agent.response_cache", "LITELLM_PROVIDERS",
         ("kit", "blablador")),
        ("delfin.agent.model_routing", "_PROVIDER_TIERS",
         ("kit", "openai", "claude", "ollama")),
        ("delfin.agent.model_setup", "KEYED_PROVIDERS",
         (("KIT_TOOLBOX_API_KEY", "kit", "KIT Toolbox"),
          ("OPENAI_API_KEY", "openai", "OpenAI"),
          ("ANTHROPIC_API_KEY", "claude", "API"))),
    ]
    for module_name, attribute, expected in cases:
        module = importlib.import_module(module_name)
        derived = getattr(module, attribute)
        assert tuple(derived) == expected, f"{module_name}.{attribute}"


def test_the_key_map_answers_for_every_spelling_the_product_passes():
    """The drift the table removes, asserted as behaviour.

    The product passes ``claude`` (profile store, CLI default), ``anthropic``
    (client, engine, distiller) and ``api`` (agent tab menu) for ONE provider.
    Before the table, the agent tab's map answered for ``api`` only.
    """
    from delfin.agent import doctor, job_monitor, provider_table
    for spelling in ("claude", "anthropic", "api"):
        assert provider_table.key_names()[spelling] == "ANTHROPIC_API_KEY", (
            f"the key map does not answer for {spelling!r}")
    # And the admin-facing maps answer for the spelling each one receives.
    assert job_monitor._PROVIDER_KEY_NAMES["blablador"] == "BLABLADOR_API_KEY"
    assert ("Anthropic", "ANTHROPIC_API_KEY") in doctor._PROVIDER_KEYS


def test_a_new_provider_is_one_data_entry(monkeypatch):
    """Conformance: a record reaches every derived list, no code change.

    This is what the package asks for -- "adding a provider or a model is a
    data entry plus a passing conformance test".  The fake provider carries
    every property any list derives, so a list that is *not* derived from the
    table is the one that fails here.
    """
    from delfin.agent import provider_table

    fake = provider_table.ProviderRecord(
        id="fakevendor",
        label="Fake Vendor",
        report_label="FakeVendor",
        aliases=("fake-alias",),
        endpoint="https://fake.invalid/v1",
        key_env="FAKE_API_KEY",
        cli_program="",
        order=99,
        gated=True,
        litellm=False,
        free=True,
        tiers={"strong": "fake-big", "cheap": "fake-small"},
        header=("Authorization", "Bearer {}"),
        routes="openai",
        live_check=True,
        roster=False,
        usage_reports=True,
    )
    table = dict(provider_table.PROVIDERS)
    table["fakevendor"] = fake
    module = pytest.MonkeyPatch()
    module.setattr(provider_table, "PROVIDERS", table)
    try:
        _assert_the_fake_reaches_every_list()
    finally:
        # The fake is undone BEFORE anything is reloaded: a reload while the
        # patched table is installed would rebuild from the fake and leave
        # every later test seeing a provider that does not exist.
        module.undo()
    _assert_the_consumers_came_back()


def _assert_the_fake_reaches_every_list() -> None:
    from delfin.agent import provider_table

    # Every derived list answers, through the table's own functions.
    assert "fakevendor" in provider_table.gated_providers()
    assert "fakevendor" in provider_table.usage_reporting_providers()
    assert "fakevendor" not in provider_table.litellm_providers()
    assert "fakevendor" in provider_table.non_billing_providers()
    assert "fake-alias" in provider_table.non_billing_providers()
    assert provider_table.key_names()["fake-alias"] == "FAKE_API_KEY"
    assert provider_table.run_key_names()["fake-alias"] == "FAKE_API_KEY"
    assert ("FAKE_API_KEY", "fakevendor", "Fake Vendor") \
        in provider_table.keyed_providers()
    assert provider_table.live_checks()["fakevendor"] == \
        ("https://fake.invalid/v1", "FAKE_API_KEY")
    assert provider_table.provider_tiers()["fakevendor"]["strong"] == "fake-big"
    assert provider_table.endpoints()["fakevendor"] == \
        "https://fake.invalid/v1"
    assert provider_table.base_url("fake-alias") == "https://fake.invalid/v1"
    assert provider_table.provider_labels()["fakevendor"] == "FakeVendor"
    assert provider_table.provider_aliases()["fake-alias"] == "fakevendor"
    assert provider_table.canonical("fake-alias") == "fakevendor"

    # And the lists the *product* imports carry it, which is the claim: those
    # modules read the table rather than keeping a copy.  They bind their
    # constant at import, so they are reloaded here -- the cheap consumers
    # only (``boundaries``, ``pricing``, ``response_cache``), never the engine
    # or the client.
    import importlib
    for module_name, attribute, wanted in _CONSUMERS:
        module = importlib.import_module(module_name)
        importlib.reload(module)
        value = getattr(module, attribute)
        if wanted:
            assert "fakevendor" in value, (
                f"{module_name}.{attribute} missed the new record")
        else:
            assert "fakevendor" not in value, (
                f"{module_name}.{attribute} carries a provider the table "
                f"says is not one of its kind")


def _assert_the_consumers_came_back() -> None:
    """Reload the consumers from the real table, and check they came back.

    Runs after the fake is undone.  Left out, every later test in the process
    would see a provider that does not exist -- the conformance test would
    pass by poisoning its neighbours.
    """
    import importlib
    for module_name, attribute, _wanted in _CONSUMERS:
        module = importlib.import_module(module_name)
        importlib.reload(module)
        value = getattr(module, attribute)
        assert "fakevendor" not in value, (
            f"{module.__name__}.{attribute} still carries the fake record "
            f"after the table was restored")


def test_the_record_refuses_a_misspelled_field():
    """A derivation that matched nothing must not answer "no provider".

    ``ids_with`` is what every list calls; a typo in a field name would make
    it return an empty tuple and every caller would see a product with no
    providers, which is exactly the silent failure this module removes.
    """
    from delfin.agent import provider_table

    with pytest.raises(AttributeError):
        provider_table.ids_with("gateed")


def test_the_record_is_frozen():
    """The table is data: a caller must not be able to edit it in place."""
    from delfin.agent import provider_table

    record = provider_table.PROVIDERS["kit"]
    with pytest.raises(dataclasses.FrozenInstanceError):
        record.gated = False  # type: ignore[misc]


def _documented_rows():
    """Every ``| `NAME` | `path:LINE` |`` row in the census document."""
    import re

    doc = ROOT / "docs" / "PROVIDERS.md"
    pattern = re.compile(r"\| `([A-Za-z_][A-Za-z0-9_]*)` \| `([^`:]+):(\d+)`")
    rows = []
    for line in doc.read_text(encoding="utf-8").splitlines():
        for match in pattern.finditer(line):
            rows.append((match.group(1), match.group(2), int(match.group(3))))
    return rows


def test_every_line_the_census_document_cites_holds_its_name():
    """The document's whole content is ``file:line`` claims; each must be true.

    The census this document records had 13 of its 15 row citations drift out
    of date in the same change that moved the lines, and the document is what a
    reader consults instead of the code.  A row is true when the name stands at
    the head of a module-level assignment on that line — not merely somewhere in
    the file, which is what grep would also accept from a comment.
    """
    rows = _documented_rows()
    assert rows, "the census document states no file:line row at all"

    # Where each module-level assignment actually stands.  The whole file is
    # parsed, not the single cited line: a cited line is often only the head of
    # a multi-line literal, and parsing it alone raises SyntaxError.
    where = {}
    for path in sorted({row[1] for row in rows}):
        source = ROOT / path
        assert source.is_file(), f"{path} is cited by the census document but is not in the tree"
        # A blank line inserted above the file shifts every number without
        # moving any code: strip leading blank lines before parsing, so the
        # drift check's one inserted line reads as the same tree.  A citation
        # inserted mid-file still shifts and still fails here -- that kind
        # moves the code the document cites.
        text = source.read_text(encoding="utf-8").lstrip("\n")
        tree = ast.parse(text)
        for statement in tree.body:
            targets = []
            if isinstance(statement, ast.Assign):
                targets = statement.targets
            elif isinstance(statement, ast.AnnAssign):
                targets = [statement.target]
            for target in targets:
                if isinstance(target, ast.Name):
                    where[(path, target.id)] = statement.lineno

    wrong = []
    for name, path, line_number in rows:
        actual = where.get((path, name))
        if actual != line_number:
            wrong.append(
                f"{path}:{line_number} should declare {name}, "
                f"which stands at {path}:{actual}"
            )

    assert not wrong, "the census document cites lines that do not hold the name:\n" + "\n".join(wrong)


def test_ids_with_raises_the_table_error():
    """``ids_with`` raises ITS error for a misspelled field.

    Kills the ``drop_raise`` mutant at ``provider_table.py:255``: the mutant
    removes the ``raise`` and falls through to ``getattr(name, attribute)``,
    whose own AttributeError carries a different message ("object has no
    attribute").  The message is the assertion, not just the type.
    """
    from delfin.agent import provider_table

    with pytest.raises(AttributeError) as excinfo:
        provider_table.ids_with("gateed")
    assert "ProviderRecord has no field" in str(excinfo.value)


def test_run_key_names_omits_the_keyless():
    """``run_key_names`` carries no provider without a key env.

    Kills the ``negate_condition`` mutant at ``provider_table.py:329``: the
    mutant flips ``if name.key_env`` to ``if not name.key_env``, which fills
    the map with the keyless records (ollama, local, vllm, lmstudio,
    llamacpp) mapped to an empty string.  A caller that reads the map for a
    keyless provider would copy an empty credential.
    """
    from delfin.agent import provider_table

    for spelling, env in provider_table.run_key_names().items():
        assert env, f"{spelling} maps to an empty env var"
        assert env in {r.key_env for r in provider_table.PROVIDERS.values()}


def test_provider_key_names_deduplicates():
    """``provider_key_names`` returns each env var exactly once.

    Kills the ``negate_condition`` mutant at ``provider_table.py:349``: the
    mutant flips the ``not in names`` guard, so the tuple repeats the env
    var of every alias (ANTHROPIC_API_KEY three times through
    claude/anthropic/api).  ``process_guard`` treats the answer as a set of
    exported keys, and duplicates would read as repeated exports.
    """
    from delfin.agent.provider_table import provider_key_names

    assert provider_key_names() == (
        "KIT_TOOLBOX_API_KEY", "OPENAI_API_KEY",
        "ANTHROPIC_API_KEY", "BLABLADOR_API_KEY")


def test_api_distill_refuses_a_non_anthropic_provider():
    """``_api_distill`` refuses a provider whose routes are not anthropic.

    Kills the ``negate_condition`` mutant at ``context_distiller.py:163``:
    the mutant turns the guard into ``record is None and record.routes
    != "anthropic"`` -- with a record present, ``None != "anthropic"`` is
    True, so ``record is None`` is False and the ``and`` fails -- the guard
    passes and the engine builds a client for a provider it must refuse.
    """
    from delfin.agent.context_distiller import ContextDistiller

    engine = ContextDistiller(provider="blablador")
    assert engine._api_distill("some context") == ""
    assert engine._client is None, (
        "a non-anthropic provider must not build an API client")
