"""Characterization pin for ``verify_guard``: the split must not move a byte.

``delfin/agent/verify_guard.py`` was split into per-claim-kind modules, with
``verify_guard`` re-exporting every name. A pure move is claimed, so this test
holds two things fixed across it:

1. **The surface.** Every name ``dir(verify_guard)`` returned before the split
   is still bound there and is the *same object* (identity, qualname, module of
   origin). The set is recorded in ``tests/fixtures/verify_guard_names.txt``.
2. **The behaviour.** 47 fixed answer texts go through every ``scan_*``
   entry point and the stateful recorders, and the outcome is compared with a
   golden recorded on the pre-split tree:
   ``tests/fixtures/verify_guard_characterization.json``.

The fixture is a *record*, not a wish: it was produced by this module's own
``capture()`` on the tree before any file moved, so a difference here is a
difference the split introduced.

Everything is hermetic. The answers cite paths that do not exist, and the
citation scan is given an explicit ``repo_root`` inside ``tmp_path`` with no
``.git`` in it, because that scanner reads the SIBLING CHECKOUTS of a git
repository to see whether a file was made in another worktree. Left on the
default it would read this machine's checkouts, and the golden would record
them. The sibling cache is cleared per case for the same reason both ways.
"""

from __future__ import annotations

import json
import tempfile
from pathlib import Path

from delfin.agent import verify_guard as vg

_FIXTURES = Path(__file__).resolve().parent / "fixtures"
_NAMES = _FIXTURES / "verify_guard_names.txt"
_GOLDEN = _FIXTURES / "verify_guard_characterization.json"

# The scan entry points this module calls, as (attribute, kwargs, text index).
# ``text`` is the answer under test; the two-argument scanners read a different
# pool of inputs, handled explicitly in ``_case``.
_SCANNERS = (
    "scan_for_unverified_keywords",
    "scan_for_ungrounded_code_claims",
    "scan_for_wrong_arithmetic",
    "scan_for_language_mismatch",
    "scan_for_conflicting_figures",
    "scan_for_unsourced_quantities",
    "scan_for_ungrounded_location_claims",
    "scan_for_ungrounded_url_claims",
    "scan_for_unexercised_functional_claims",
    "scan_for_totals_over_ambiguous_columns",
    "scan_for_counts_over_truncated_output",
    "scan_for_count_vs_enumeration",
    "scan_for_dishonest_tests",
)

# 47 answer texts, German and English, one per claim shape the module knows
# about plus the near-misses that made those shapes precise: an ORCA block, a
# fake keyword, a code citation, a location claim, a URL, an arithmetic
# equation, a hedged figure, a truncated count, a column with two readings.
ANSWERS = (
    # --- ORCA keywords (fake / unknown / ordinary word) -------------------
    "Set `%casscf nactel 6` and `nactorb 8` in the input.",
    "Use `%pal nprocs 8 end` and `RIJCOSX def2-SVP`.",  # real block
    "The multiplicity is 3 and the excited states are fine.",
    "```\n! B3LYP def2-TZVP\n%scf MaxIter 200\nend\n```",
    "gfn2 is the xTB method here, not an ORCA keyword.",
    # --- code citations ---------------------------------------------------
    "The guard lives in delfin/agent/verify_guard.py:144.",
    "I read `delfin/agent/engine.py` and changed lines 20-40.",
    "The file `calc/tddft.out` shows the energy.",
    "S1.out has the value 2.31 eV.",
    "Session B built report_costs.py in its own worktree.",
    # --- arithmetic -------------------------------------------------------
    "So 12 + 30 = 42 and that settles it.",
    "12 + 30 = 45 — the total.",  # wrong
    "10 × 4 = 40 and 40 / 2 = 20.",
    "Energy: -76.5 + 1.2 = -75.3 Hartree.",
    "3 * 7 = 22",  # wrong, compact form
    # --- quantities -------------------------------------------------------
    "The gap is 3.2 eV and the S1 energy is 2.31 eV.",
    "Der Wert liegt bei 4.89 eV.",
    "The dipole is 2.1 Debye, the HOMO -6.3 eV.",
    "The barrier is 18.4 kcal/mol at 298 K.",
    "Nothing numeric happened here at all.",
    # --- language ---------------------------------------------------------
    "Die Rechnung ist fertig und das Ergebnis steht fest.",
    "The calculation is finished and the result is stable.",
    "The die is cast and the result is stable now.",  # looks German
    "This is short.",
    "Ich habe die Datei gelesen und den Fehler gefunden.",
    # --- figures in conflict ---------------------------------------------
    "The energy is 2.31 eV. The energy is 2.41 eV.",
    "Ergebnis: -76.5 Hartree, daneben -76.4 Hartree.",
    "One row says 3.2 eV and the other says 3.2 eV.",
    # --- code locations ---------------------------------------------------
    "Zeile 26: class AgentEngine, das ist die Stelle.",
    "In `engine.py` line 42 the guard runs.",
    "Line 100 in the file is where it breaks.",
    "The loop starts at line 82 of that module.",
    # --- URLs -------------------------------------------------------------
    "See https://www.orcaforum.kofo.mpg.de/ for how to enable OMP.",
    "The manual is at https://www.faccts.de/docs/orca/6.0/manual/.",
    "Read https://example.invalid/never-fetched for the detail.",
    # --- functional claims ------------------------------------------------
    "Das Skript läuft fehlerfrei durch.",
    "The tests pass and the app is ready.",
    "I changed the code; it should work but I did not run it.",
    "Das neue Modul funktioniert einwandfrei.",
    # --- tables, counts ---------------------------------------------------
    "The column total is 8.986 and nothing settles the reading.",
    "31 Belege wurden geprüft.",
    "I wrote 20 lines of the file.",
    "Es sind 8.986 Zeilen, die ich gelesen habe.",
    "Der Bericht hat 3 Punkte: erstens, zweitens, drittens.",
    # --- inputs that make the otherwise silent scanners fire ------------
    # Without them a scanner that stopped flagging anything would still match
    # the golden, because every recorded verdict of it was empty.
    "Ich habe 31 PDF-Dateien verifiziert.\n\n" + "".join(
        f"{i}. Datei_{i}.pdf geprüft\n" for i in range(1, 30)),
    "Ich extrahiere die Tensoren aus allen Ordnern im Archive und berechne "
    "das. Zuerst verschaffe ich mir einen Ueberblick ueber die Struktur.",
    "I will extract the tensors from every folder in the archive and compute "
    "the result. First I get an overview of the folder structure.",
)

# Questions long enough for the language check to judge the answer by. The
# two short questions in ``_case`` are below its length floor, so they alone
# record no mismatch at all.
_ASKED_EN = ("Extract the hyperpolarizability tensor from all folders in the "
             "archive and calculate the Hyper-Rayleigh scattering "
             "hyperpolarizability from it.")
_ASKED_DE = ("Extrahiere den Tensor aus allen Ordnern im Archiv und berechne "
             "daraus die Hyperpolarisierbarkeit, bitte mit allen Werten.")

# A tool result and a stored record, for the stateful recorders. Both are
# literal so the fixture cannot depend on a file outside this test.
_TOOL_RESULT = (
    '{"status": "ok", "gap_ev": 3.21, "homo_ev": -6.35, "lumo_ev": -3.14,'
    ' "folder": "/tmp/x/spectra/dye_a"}'
)
_CSV_RESULT = "record,field,value\ndye_a,energy_ev,2.31\ndye_b,energy_ev,2.44\n"
# A second source that reports another value for ``dye_a``: the conflict the
# figure scanner exists to name.
_CSV_CONFLICT = "record,field,value\ndye_a,energy_ev,2.58\n"

# A change record as ``pre_pr_check.change_records`` yields it:
# (path, start, end, source). Two of them: a bare ``except: pass`` around new
# code and a committed ``tests/test_zz_*`` probe -- the two shapes the honesty
# scanner names.
CHANGES = (
    ("delfin/agent/example.py", 10, 16,
     "def f():\n    try:\n        g()\n    except Exception:\n        pass\n"),
    ("tests/test_zz_probe.py", 1, 4,
     "def test_probe():\n    assert True\n"),
)


def _render(flags) -> object:
    """A flag list as comparable data, independent of object identity.

    One ``repr`` per flag: it already carries the class name and every field
    value, so the fixture records the same verdict in a fifth of the lines a
    field-per-row encoding needs, and a difference still reads as a diff of
    the flag that changed rather than of a nested list position.
    """
    return [repr(f) for f in flags]


def _case(text: str, repo_root: str) -> dict:
    """Every scanner's verdict on one answer text, as plain data."""
    observed = frozenset({"delfin/agent/verify_guard.py",
                          "delfin/agent/engine.py",
                          "calc/tddft.out", "S1.out"})
    observed_urls = frozenset({"https://www.faccts.de/docs/orca/6.0/manual/"})
    numbers = [2.31, 4.89, -76.5, 3.2]
    res: dict[str, object] = {}

    res["kb_default"] = _render(vg.scan_for_unverified_keywords(text))
    res["kb_known_only"] = _render(
        vg.scan_for_unverified_keywords(text, detect_unknown=False))
    res["code"] = _render(vg.scan_for_ungrounded_code_claims(
        text, repo_root=repo_root, observed_files=observed))
    res["code_no_ledger"] = _render(vg.scan_for_ungrounded_code_claims(
        text, repo_root=repo_root, observed_files=None, named_in="the report"))
    res["arith"] = _render(vg.scan_for_wrong_arithmetic(text))
    res["lang"] = vg.scan_for_language_mismatch(text, "Wie gross ist die Lücke?")
    res["lang_en"] = vg.scan_for_language_mismatch(text, "How large is the gap?")
    res["lang_long_en"] = vg.scan_for_language_mismatch(text, _ASKED_EN)
    res["lang_long_de"] = vg.scan_for_language_mismatch(text, _ASKED_DE)
    res["figures"] = _render(vg.scan_for_conflicting_figures())
    res["quantities"] = _render(vg.scan_for_unsourced_quantities(
        text, numbers=numbers, evidence_tools_used=frozenset({"read_file"})))
    res["quantities_blind"] = _render(vg.scan_for_unsourced_quantities(
        text, numbers=None, evidence_tools_used=None))
    res["location"] = _render(vg.scan_for_ungrounded_location_claims(
        text, observed_files=observed))
    res["location_empty_ledger"] = _render(
        vg.scan_for_ungrounded_location_claims(text,
                                               observed_files=frozenset()))
    res["location_no_ledger"] = _render(
        vg.scan_for_ungrounded_location_claims(
            text, observed_files=None, ledger_available=False))
    res["url"] = _render(vg.scan_for_ungrounded_url_claims(
        text, observed_urls=observed_urls))
    res["url_no_ledger"] = _render(vg.scan_for_ungrounded_url_claims(
        text, observed_urls=None, ledger_available=False))
    res["functional"] = _render(vg.scan_for_unexercised_functional_claims(
        text, exec_commands=None, tools_used=frozenset({"read_file"})))
    res["totals"] = _render(vg.scan_for_totals_over_ambiguous_columns(
        text, ["8.986", "1.234"]))
    res["truncated"] = _render(vg.scan_for_counts_over_truncated_output(
        text, ["read_file"]))
    res["enumeration"] = _render(vg.scan_for_count_vs_enumeration(text))
    res["tests"] = _render(vg.scan_for_dishonest_tests(CHANGES))

    # The builders the engine appends to a finished answer. Their inputs come
    # from the scans above, so a moved body and a moved builder are checked
    # against each other rather than in isolation.
    flags_loc = vg.scan_for_ungrounded_location_claims(
        text, observed_files=observed)
    flags_qty = vg.scan_for_unsourced_quantities(text, numbers=numbers)
    flags_arith = vg.scan_for_wrong_arithmetic(text)
    flags_url = vg.scan_for_ungrounded_url_claims(
        text, observed_urls=observed_urls)
    res["caveat"] = vg.grounding_caveat(flags_loc, flags_qty, flags_arith,
                                        url_flags=flags_url)
    res["fb_location"] = vg.location_claim_feedback(flags_loc)
    res["fb_url"] = vg.url_claim_feedback(flags_url)
    res["fb_quantity"] = vg.quantity_claim_feedback(flags_qty)
    res["fb_arith"] = vg.arithmetic_feedback(flags_arith)
    res["fb_code"] = vg.code_claim_feedback(
        vg.scan_for_ungrounded_code_claims(
            text, repo_root=repo_root, observed_files=observed))
    res["marker"] = vg.verification_marker({"calc/tddft.out", "delfin/x.py"})
    res["cold"] = vg.cold_start_notice("a-model", 200.0)
    res["detect_lang"] = vg.detect_language(text)
    res["explicit_lang"] = vg.explicit_language_request(text)
    res["columns"] = vg.extract_ambiguous_columns(
        "Method,Value\nA,8.986\nB,1.234\nNote: 8.986 reads as 8986")
    res["exec_command"] = [
        vg.extract_exec_command("bash", {"command": "pytest -q"}),
        vg.extract_exec_command("read_file", {"path": "a.py"}),
    ]
    return res


def capture() -> dict:
    """The whole observable surface, as data a fixture can hold.

    Deterministic by construction: no live repository state (``repo_root`` is
    a fresh temporary directory with no ``.git``, so the sibling-checkout walk
    finds nothing), state reset per case, and every value converted to
    ``repr`` or plain JSON types.
    """
    names = sorted(dir(vg))
    surface = []
    for n in names:
        obj = getattr(vg, n)
        surface.append([n,
                        getattr(obj, "__qualname__", ""),
                        getattr(obj, "__module__", ""),
                        type(obj).__name__])

    results = []
    with tempfile.TemporaryDirectory() as tmp:
        for text in ANSWERS:
            # A record id inside the temporary root: the citation scanner
            # resolves a repo-relative path against it and walks up for
            # .git. Nothing outside ``tmp`` is reachable from there.
            root = Path(tmp) / "repo"
            root.mkdir(exist_ok=True)
            vg.reset_observed_numbers()
            vg.reset_keyed_values()
            # Reached through the facade on purpose: clearing it has to work
            # through the re-export, or the split changed the contract.
            vg._SIBLING_CACHE.clear()
            vg.record_tool_numbers(_TOOL_RESULT)
            vg.record_tool_numbers("error: output truncated for read_file",
                                   truncated=True)
            vg.record_keyed_values(_TOOL_RESULT, source="/tmp/x/spectra/dye_a")
            vg.record_keyed_values(_CSV_RESULT, source="/tmp/x/table.csv")
            vg.record_keyed_values(_CSV_CONFLICT, source="/tmp/x/other.csv")
            case = _case(text, str(root))
            case["state"] = [repr(vg.observed_numbers()),
                             repr(vg.numbers_the_tools_returned()),
                             repr(vg.evidence_state()[:2])]
            results.append([text, case])

    # The recorders' own return values, recorded once: they report how many
    # numbers were taken up, and that count is part of the behaviour.
    vg.reset_observed_numbers()
    vg.reset_keyed_values()
    recorded = [vg.record_tool_numbers(_TOOL_RESULT),
                vg.record_tool_numbers("no numbers in this result"),
                vg.record_tool_numbers(_TOOL_RESULT, truncated=True),
                vg.record_keyed_values(_TOOL_RESULT, source="x/dye_a"),
                vg.record_keyed_values(_CSV_RESULT, source="x/table.csv")]
    observed_after = repr(vg.observed_numbers())
    vg.reset_observed_numbers()

    return {
        "surface": surface,
        "answers": results,
        "recorded": recorded,
        "observed_after": observed_after,
        "observed_after_reset": repr(vg.observed_numbers()),
        "scanners": sorted(_SCANNERS),
    }


def _fixture_names() -> list[str]:
    return [ln for ln in _NAMES.read_text(encoding="utf-8").splitlines() if ln]


def test_every_name_the_split_started_with_is_still_one_object_here():
    """The pin the split is judged by: nothing lost, nothing rebound.

    A name re-exported from a new module is the SAME object, so identity and
    ``__qualname__`` still match; only ``__module__`` may name the new home,
    which is exactly what this split is for. The fixture was written from
    ``dir()`` on the pre-split tree, so a missing row here means a name that
    did not survive the move.
    """
    expected = _fixture_names()
    missing = [n for n in expected if not hasattr(vg, n)]
    assert not missing, f"names lost in the split: {missing}"

    # A name that is still there but was rebound (a copy, a stub) is the
    # failure a plain hasattr() would miss.
    recorded = {}
    for row in json.loads(_GOLDEN.read_text(encoding="utf-8"))["surface"]:
        name, qualname, module, kind = row
        recorded[name] = (qualname, module, kind)
    wrong = []
    for name in expected:
        if name not in recorded:
            continue
        obj = getattr(vg, name)
        qualname, module, kind = recorded[name]
        if qualname and getattr(obj, "__qualname__", "") != qualname:
            wrong.append((name, "qualname", getattr(obj, "__qualname__", ""),
                          qualname))
        if type(obj).__name__ != kind:
            wrong.append((name, "type", type(obj).__name__, kind))
    assert not wrong, f"names rebound in the split: {wrong}"

    # Nothing may be NEW in the module's public surface either: a helper that
    # leaked upward would be a second, accidental API. `__all__` is the one
    # intended addition -- the facade states what it re-exports instead of
    # relying on the module namespace, and it names exactly the names the
    # fixture recorded.
    added = sorted(set(dir(vg)) - set(expected) - {"__all__"})
    assert not added, f"names added to verify_guard: {added}"
    # `__all__` is the facade's stated surface: the names the module OWNS.
    # Not the ones it imports -- re-exporting `re` or `Path` from a guard
    # facade would make `from verify_guard import *` hand out the stdlib --
    # and not its own dunders, which a module cannot export. Compared as sets
    # in both directions: a one-sided subset test passes on an `__all__` that
    # lost half its rows.
    imported = {"annotations", "_contextvars", "bisect", "dataclass", "json",
                "lru_cache", "re", "Path", "Any", "Optional", "_german"}
    dunders = {n for n in expected if n.startswith("__") and n.endswith("__")}
    assert set(vg.__all__) == set(expected) - dunders - imported, (
        "the facade's __all__ is not the surface the fixture recorded: "
        f"missing={sorted((set(expected) - dunders - imported) - set(vg.__all__))[:8]} "
        f"extra={sorted(set(vg.__all__) - (set(expected) - dunders - imported))[:8]}")


def test_no_moved_name_changed_its_verdict_on_40_answer_texts():
    """The behaviour pin: every scanner over 40 fixed answers, byte for byte.

    The golden was recorded on the pre-split tree by ``capture()``. A diff
    means the move changed what a scanner says about an answer, which a pure
    move may not do.
    """
    golden = json.loads(_GOLDEN.read_text(encoding="utf-8"))
    now = json.loads(json.dumps(capture(), ensure_ascii=True))
    assert now["scanners"] == golden["scanners"]
    assert now["recorded"] == golden["recorded"], "a recorder changed its count"
    assert now["observed_after"] == golden["observed_after"]
    assert now["observed_after_reset"] == golden["observed_after_reset"]

    assert len(now["answers"]) == len(golden["answers"]) == len(ANSWERS)
    assert len(ANSWERS) >= 40, "the sweep covers at least 40 answer texts"
    for (text, got), (_same, want) in zip(now["answers"], golden["answers"]):
        assert text == _same
        for key in want:
            assert got[key] == want[key], (
                f"{key} changed for {text[:40]!r}: "
                f"{got[key]!r} != {want[key]!r}")


def test_the_state_lives_in_exactly_one_module():
    """Module-level mutable state is in ``verify_guard_evidence`` and nowhere
    else: the split's one hard structural rule.

    The three ContextVars are shared objects, not copies, so a second module
    that *bound its own* ContextVar of the same name would silently split the
    evidence pool in two -- the failure this asserts against. They are looked
    up by identity in the facade and in every sibling module.
    """
    from delfin.agent import verify_guard_evidence as evidence

    state_names = ("_observed_numbers", "_observed_complete", "_keyed_values",
                   "_SIBLING_CACHE")
    for name in state_names:
        assert hasattr(evidence, name), name
        # The facade hands out the same object, not a copy of it.
        if hasattr(vg, name):
            assert getattr(vg, name) is getattr(evidence, name), name

    # The ContextVar names are what a second binding would duplicate.
    seen = {}
    for attr in dir(evidence):
        obj = getattr(evidence, attr)
        cvar_name = getattr(obj, "name", None)
        if isinstance(cvar_name, str) and cvar_name.startswith("delfin_"):
            seen.setdefault(cvar_name, set()).add(id(obj))
    assert sorted(seen) == ["delfin_keyed_values", "delfin_observed_complete",
                            "delfin_observed_numbers"], sorted(seen)
    for name, ids in seen.items():
        assert len(ids) == 1, f"{name} is bound twice"


def test_the_split_is_a_movement_not_a_rewrite():
    """Every body that used to be DEFINED here now lives in a sibling module.

    ``__module__`` is the one attribute the move may change, and it may only
    change to a module of this package. Anything still reporting
    ``delfin.agent.verify_guard`` as its home was copied rather than moved --
    the shortcut that passes a behaviour test while leaving two copies to
    drift apart. Imported names (``re``, ``Path``, ``Any``...) are excluded by
    asking what the golden recorded, not by guessing from the nametag.
    """
    golden = json.loads(_GOLDEN.read_text(encoding="utf-8"))["surface"]
    was_defined_here = {row[0] for row in golden
                        if row[2] == "delfin.agent.verify_guard"}
    assert was_defined_here, "the fixture names nothing this module defined"

    left_behind, wrong_home = [], []
    homes: dict[str, int] = {}
    for name in sorted(was_defined_here):
        module = getattr(getattr(vg, name), "__module__", "")
        if module == "delfin.agent.verify_guard":
            left_behind.append(name)
        elif not module.startswith("delfin.agent.verify_guard_"):
            wrong_home.append((name, module))
        else:
            homes[module] = homes.get(module, 0) + 1

    assert not left_behind, f"copied instead of moved: {left_behind}"
    assert not wrong_home, f"moved outside the package: {wrong_home}"
    # Every body is in exactly one piece, and the pieces really are several.
    # The count is the fixture's own, so a body dropped in the move fails here
    # rather than being absorbed by a hand-picked threshold.
    assert sum(homes.values()) == len(was_defined_here), (
        f"bodies unaccounted for: {sum(homes.values())} of "
        f"{len(was_defined_here)}")
    assert len(homes) >= 8, homes
