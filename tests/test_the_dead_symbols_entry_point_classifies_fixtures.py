"""The ``delfin-dev dead-symbols`` entry point classifies top-level definitions.

RED on origin/main: ``dev_cli.main`` has no ``dead-symbols`` subcommand
there, so argparse exits 2 ("unknown group") instead of printing the
classification summary. GREEN on the branch, where ``delfin/dev_dead_symbols.py``
exists and ``dev_cli`` dispatches ``dead-symbols`` to it.

Each case names the input that would make it fail:

* the fixture package holds one dead function (own_use), one test-only
  function, one exported via ``__all__`` and one imported with ``from m
  import f`` -- the four classes come out right, and ``from .m import f``
  binds ``f`` (the identifier binds, not just the module);

* ``--json`` is machine-readable JSON with ``symbols`` and ``skipped``
  keys -- the tools' contract;

* the summary line names all four classes -- a print that drops a class
  would hide real dead symbols.
"""
from __future__ import annotations

import json

from delfin import dev_cli, dev_dead_symbols

FIXTURE = {
    "delfin": {
        "m.py": (
            "def dead_one():\n"
            "    return 1\n"
            "def used_in_own_file():\n"
            "    return dead_one() + 1\n"
            "def exported():\n"
            "    return 3\n"
            "__all__ = ['exported']\n"
        ),
        "n.py": (
            "from m import f\n"
            "def caller():\n"
            "    return f(1)\n"
        ),
        "docs_only_func.py": "def only_named_in_docs():\n    return 1\n",
    },
    "docs": {
        "api.md": "The docs mention only_named_in_docs for humans.\n",
    },
    "tests": {
        "test_m.py": (
            "def test_used_in_own_file():\n"
            "    assert True\n"
        ),
    },
}


def test_dead_symbols_entry_point_classifies(capsys):
    """``dead-symbols`` through ``main`` exits 0 and prints the verdict.

    RED on the base: no ``dead-symbols`` subparser there, so ``main``
    errors out (argparse exit 2) instead of printing the summary. The
    input that would make this fail: a dispatch that returns 0 without
    printing the four-class summary -- then the exit is reached but the
    verdict is not.
    """
    code = dev_cli.main(["dead-symbols", "tests/fixtures/dead_symbols_fixture"])
    printed = capsys.readouterr().out
    assert code == 0, f"entry point exited {code}"
    assert "own_use" in printed, printed
    assert "test_only" in printed, printed
    assert "docs_only" in printed, printed
    assert "referenced" in printed, printed


def test_dead_symbols_json_contract(capsys):
    """``--json`` prints an object with ``symbols`` and ``skipped``.

    The input that would make this fail: a JSON printer that emits the
    rows without the ``skipped`` list -- then a tool consuming it could
    not tell whether heavy files were skipped.
    """
    code = dev_cli.main(
        ["dead-symbols", "tests/fixtures/dead_symbols_fixture", "--json"]
    )
    out = capsys.readouterr().out
    payload = json.loads(out)
    assert code == 0
    assert "symbols" in payload, payload.keys()
    assert "skipped" in payload, payload.keys()


def test_fixture_classes_are_right():
    """The fixture's four classifications are the ones the spec names.

    ``dead_one`` is defined and never referenced anywhere: own_use.
    ``exported`` appears in ``__all__`` of its own module: referenced by
    the ``__all__`` rule (strings count, so the export list is a
    reference location). ``f`` is imported ``from m import f`` in
    ``n.py`` and called there: referenced. ``only_named_in_docs`` is
    named in ``docs/api.md`` and nowhere in code: docs_only.
    """
    defs, product_files, test_count, docs_count, exported, skipped = (
        dev_dead_symbols.scan(["tests/fixtures/dead_symbols_fixture"])
    )
    rows = dev_dead_symbols.classify(
        defs, product_files, test_count, docs_count, exported
    )
    by_name = {r["name"]: r["class"] for r in rows}
    assert by_name["dead_one"] == "own_use", by_name
    assert by_name["exported"] == "referenced", by_name
    assert by_name["f"] == "referenced", by_name
    assert by_name["tested_func"] == "test_only", by_name
    assert by_name["only_named_in_docs"] == "docs_only", by_name
    assert skipped == [], skipped


def test_from_import_binds_the_identifier():
    """``from .m import f`` binds ``f``, not just the module.

    The input that would make this fail: a scanner that counts ``m`` but
    never ``f`` -- then ``f`` would be reported own_use while ``n.py``
    calls it, which is a wrong verdict the precision check would catch.
    """
    defs, product_files, test_count, docs_count, exported, skipped = (
        dev_dead_symbols.scan(["tests/fixtures/dead_symbols_fixture"])
    )
    assert "f" in product_files, sorted(product_files)
    assert "delfin/n.py" in product_files["f"], product_files["f"]
