#!/usr/bin/env python3
"""Write the specialists' acceptance report into docs/ from the shipped registry.

    python3 scripts/specialist_acceptance.py            # write docs/
    python3 scripts/specialist_acceptance.py --check    # fail if docs/ is stale
    python3 scripts/specialist_acceptance.py --stdout    # print, write nothing
    python3 scripts/specialist_acceptance.py --measure   # print the volatile
                                                         # measurements

The checked file is the report; ``--measure`` is the instrument. Which number
belongs where is decided by ONE question: does adding something this report
does not describe change it? A checked file that goes red when a catalogue
tool, an MCP tool or a routing row is added is a gate that fails for the wrong
reason, and it stops being read. So the checked file holds only what states a
fact about the shipped specialists, and the surfaces and routing scores are
printed on demand by ``--measure``.

``--file PATH`` lets ``--check`` compare a copy, which is how a test checks
this file without rewriting the tracked one.

WHY A COMMAND AND NOT A TABLE SOMEONE EDITS. The report used to be prose, and
prose drifts: a preset renamed, a tool surface narrowed, an id that stops
resolving as a role -- none of it shows up in a hand-maintained table.
``--check`` is what CI runs, so a change that makes a row worse either updates
the file in the same commit or fails.

WHAT EACH COLUMN IS, AND WHAT IT IS NOT. Every column is derived from the
product's own functions, and each one states a fact about a shipped
specialist -- not about the catalogue, the MCP servers or the labelled set:

* **prompt role** -- ``PromptLoader.role_exists`` for the id (the entrance
  ``delfin-agent prompt-size --role`` uses). A preset that is in the registry
  but cannot compose a prompt is NOT reachable, which is how
  ``metal-smiles-builder`` was found.
* **resume** -- whether the ``subagent`` tool's OWN argument gates accept a
  call carrying only ``resume_id`` + ``prompt``, asked through
  ``_missing_required_argument`` and ``_malformed_arguments`` -- the two
  functions that refused such a call on the base. Not a source-text search:
  the first version of this column grepped ``_execute_subagent`` for
  ``"if not resume_id:"``, which was true even while both gates rejected the
  call, so it could not fail (an assertion that cannot fail is not a test).
  When the gate fix in ``scratch/api_client.patch`` is applied, this column
  turns yes; until then it says no, because that is what the product does.
* **load** -- the product's own ``subagents.validate_preset`` run over that
  preset's SHIPPED file. A preset whose filename stem equals its id is
  checked like every other one; the previous version skipped exactly those,
  so an injected bad tool on ``chemistry-reviewer`` printed ``ok``.
* **department** -- the frontmatter field of the shipped file, so a file in a
  home directory that shadows a shipped id cannot change the row.

WHY ``native``/``mcp`` AND THE P/R TABLES ARE NOT HERE. Every one of them
moves when something this report does not describe changes: a catalogue tool,
an MCP registration, a routing row. Checked, they turned the file red on
changes that left every specialist exactly as capable as before -- measured
on the base, where a single added file in ``accept/``, a single added ops tool
and a single added routing row each made ``--check`` exit 1. They are printed
by ``--measure`` instead, from the same adapters (``slash_commands.
builtin_subagent_command`` and ``subagents.suggest_specialist``, reused from
``scripts/routing_matrix_w43s1.py`` rather than written again). Recall's
denominator there is the row's LABEL POPULATION; ``n/a`` means no labelled
row exists for that specialist -- a coverage hole in the labelled set, not a
measured failure, and the row says so rather than printing 0.00.

The population of the checked table is the presets the PRODUCT ships on this
tree (the built-ins plus ``delfin/agent/pack/agents/*_subagent.md``), never a
preset in ``~/.delfin/subagents/``; nothing here is a statement about how
often users ask for any specialist.
"""
from __future__ import annotations

import argparse
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "docs" / "SPECIALIST_ACCEPTANCE.md"

# THE TREE THIS SCRIPT SITS IN, not whichever `delfin` the environment
# resolves. A script's own directory -- not the repository root -- is
# ``sys.path[0]``, so ``python3 scripts/specialist_acceptance.py`` imported
# ``delfin`` from wherever the search path pointed. Measured 2026-12-04 on a
# copy of the tree with a second checkout ahead of it on ``PYTHONPATH``:
# the sibling's ``validate_preset`` supplied the marker it returned and the
# report printed it, so every `load` cell was another tree's opinion while
# the rows were read from this one. That is the machine-binding this report
# exists to remove, at its root -- so ROOT is moved to the FRONT, not merely
# added when absent (it is normally present already, because the tests and
# contributors put it on ``PYTHONPATH``, and "present" is not "first").
# After this line the report, its `--check` and its own test can only agree
# about ONE tree: the one the file sits in.
_here = str(ROOT)
while _here in sys.path:
    sys.path.remove(_here)
sys.path.insert(0, _here)

_HEADER = """# Specialist acceptance report

Generated by `python3 scripts/specialist_acceptance.py`. Do not edit by hand:
`--check` fails CI when this file disagrees with the registry, so a change that
makes a row worse updates the file in the same commit or fails.

Population: the {n} shipped presets on the tree this command ran against (the
Python built-ins and `delfin/agent/pack/agents/*_subagent.md`). A preset in
`~/.delfin/subagents/` is not part of it. Each column states a fact about a
shipped specialist, so this file does not change when a catalogue tool, an
MCP tool or a routing row is added; those are printed by `--measure`.

## What each column is

| column | question | how it is read |
|---|---|---|
| `department` | which department the preset belongs to | the shipped file's frontmatter |
| `prompt role` | can the prompt loader compose this role? | `PromptLoader.role_exists` — the entrance `delfin-agent prompt-size --role` uses |
| `resume` | can a follow-up reach it with its context | the `subagent` gate accepts `resume_id` + `prompt` alone |
| `load` | does its shipped file record a load problem | `subagents.validate_preset` over that file |

A row with `prompt role = no` is a specialist the product offers for delegation and
cannot compose a prompt for: the delegate path would run it while every
role-scoped entrance refuses it. That was the state of five presets before
this report existed.

"""


def _tool_surfaces(role: str) -> "tuple[object, object]":
    """(native, mcp) tool counts the delegation tool offers this preset.

    ``native`` is the string "all" when the preset has no allowlist
    (``_role_allowlist`` returns None): ``general-purpose`` is deliberately
    unrestricted, and printing its 98-and-134 surface as a count would read
    as a narrowing every other row has and it does not.
    """
    from delfin.agent import commit_metrics as CM
    try:
        from delfin.agent.api_client import _role_allowlist
        unrestricted = _role_allowlist(role) is None
    except Exception:                                   # noqa: BLE001
        unrestricted = False
    try:
        report = CM.offered_tools(role, ROOT)
    except Exception:                                   # noqa: BLE001
        return (0, 0)
    native = "all" if unrestricted else int(report.get("catalogue_count") or 0)
    return (native, int(report.get("mcp_count") or 0))


def _role_ok(role: str) -> bool:
    from delfin.agent.prompt_loader import PromptLoader
    try:
        return bool(PromptLoader().role_exists(role))
    except Exception:                                   # noqa: BLE001
        return False


def _resume_ok() -> bool:
    """Whether a resume-only call passes the tool's own argument gates.

    Asked THROUGH the two functions that decide it --
    ``_missing_required_argument`` and ``_malformed_arguments`` -- not by
    searching source text. The previous version grepped ``_execute_subagent``
    for ``"if not resume_id:"`` and returned True on a tree where both gates
    still refused ``{resume_id, prompt}`` before dispatch ever ran: an
    assertion that cannot fail. This one fails exactly when the gates refuse,
    which is how the wave-62 resume defect shows in the table. When the gate
    fix (``scratch/api_client.patch``, the file is self-mod-guarded) lands,
    this flips to yes with it.
    """
    call = {"resume_id": "sa0000000000", "prompt": "and which file reads it?"}
    try:
        from delfin.agent.api_client import (_malformed_arguments,
                                             _missing_required_argument)
    except Exception:                                   # noqa: BLE001
        return False
    return (_missing_required_argument("subagent", call) is None
            and _malformed_arguments("subagent", call) is None)


def _chosen_per_specialist() -> "dict[str, dict[str, dict]]":
    """Chosen correctly: precision/recall per specialist, over both entries.

    Reuses the wave-43 matrix's own adapters (``_via_slash`` drives
    ``slash_commands.builtin_subagent_command``, ``_via_suggest`` the
    scorer) -- one mechanism, not a second. ``general-purpose`` picks fold
    into ``none``, the generalist's keep, so a specialist reached on a
    ``none`` row is a precision error in ITS row. Recall's denominator is
    the label population (rows labelled for the specialist); with zero
    labelled rows there is no recall to print, and the row says n/a.
    """
    import collections
    import importlib.util
    import yaml

    spec = importlib.util.spec_from_file_location(
        "_routing_matrix", ROOT / "scripts" / "routing_matrix_w43s1.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    rows = yaml.safe_load(
        (ROOT / "tests" / "fixtures"
         / "specialist_routing_w43s1.yaml").read_text(encoding="utf-8")
    )["requests"]
    out: dict[str, dict[str, dict]] = {}
    for entry_name, chooser in (("slash", mod._via_slash),
                                ("suggest", mod._via_suggest)):
        labels = collections.Counter(r["expect"] for r in rows)
        per: dict[str, dict[str, int]] = {
            name: {"picked_for": 0, "reached": 0, "labelled": n}
            for name, n in labels.items()}
        for row in rows:
            want = row["expect"]
            also = set(row.get("also_ok") or [])
            got, outcome, _note = chooser(row)
            if outcome != "picked":
                continue
            # A general-purpose pick on a row labelled for a SPECIALIST is
            # the generalist keeping the work ("none"). A row whose OWN
            # label is general-purpose is the one specialist that asked to
            # be general — folding that too would score a correct pick as
            # a miss in both rows.
            got_named = ("none" if got == "general-purpose"
                         and want != "general-purpose" else got)
            cell = per.setdefault(got_named, {"picked_for": 0, "reached": 0,
                                              "labelled": 0})
            cell["reached"] += 1
            if want == got_named or got_named in also:
                cell["picked_for"] += 1
        out[entry_name] = per
    return out


def _useful_coverage() -> "dict[str, object]":
    """Wave-52 harness coverage -- what objective checks exist, per rule 9.

    Counts the objective-check accept wrappers that exist at all, and names
    which specialists the LABELLED set gives own-domain rows. A guessed
    file-prefix -> specialist mapping was tried here and removed: no wrapper
    names a ``subagent_type``, so any such mapping would be an invented one.
    Usefulness WITH a model is not measurable in the cage (no key) and is
    never printed as a pass; the real-run probes in scratch/PR.md carry it.
    """
    accept = ROOT / "delfin" / "agent" / "pack" / "benchmark" / "accept"
    import yaml
    wrappers = sorted(p.name for p in accept.glob("*.py")
                      if not p.name.startswith("_")) if accept.is_dir() else []
    rows = yaml.safe_load(
        (ROOT / "tests" / "fixtures"
         / "specialist_routing_w43s1.yaml").read_text(encoding="utf-8")
    )["requests"]
    covered = {r["expect"] for r in rows} - {"none"}
    from delfin.agent import subagents as SA
    return {
        "accept_wrappers": len(wrappers),
        "labelled_specialists": sorted(covered),
        "without_labelled_rows": sorted(
            set(SA.SUBAGENT_PRESETS) - covered),
    }


def _pack_agents_dir() -> pathlib.Path:
    """The shipped specialist files, located from the measured TREE.

    ``ROOT/delfin/agent/pack/agents`` for this checkout, falling back to the
    imported package's directory only when the tree has no pack (a wheel
    install, where ROOT is a zip-safe path). Both are the product's own
    files; the tree wins so that a measurement is a statement about the
    tree the command ran against, exactly as ``commit_metrics`` reads its
    MCP surfaces from ``tree_root`` rather than from the import.

    Measured 2026-12-04: reading the import's directory while the rest of
    the command read ROOT made a fault injected into a copy of the tree
    invisible, and the copy then agreed with a report it should have
    contradicted -- the same "installed copy, not your tree" failure the
    MCP half of this file already documents.
    """
    from delfin.agent import subagents as SA
    in_tree = (ROOT / "delfin" / "agent" / "pack" / "agents")
    if in_tree.is_dir():
        return in_tree
    return pathlib.Path(SA.__file__).resolve().parent / "pack" / "agents"


def _shipped_presets() -> "dict[str, dict]":
    """The presets the PRODUCT ships, and their shipped fields.

    Built from the two shipped sources only, so no field in the checked
    report can follow a file in ``~/.delfin/subagents/``: the Python
    built-ins, and the packaged ``pack/agents/*_subagent.md`` frontmatter
    (read through the product's own ``_parse_frontmatter``).

    Why not ``subagents.SUBAGENT_PRESETS``: that registry is the LIVE one,
    and a user directory is allowed to shadow a shipped id. A shadowing
    ``irc-checker_subagent.md`` in a home directory replaced the row's
    department, and the doc then differed between two machines with the
    same tree -- which is what made ``--check`` useless as a gate. Measured
    on the base: a shadowing ``explore`` preset turned ``--check`` red.
    """
    from delfin.agent import subagents as SA
    out: dict[str, dict] = {}
    for name, preset in SA._BUILTIN_PRESETS.items():
        out[name] = {
            "department": preset.department or "-",
            "filename": "",
        }
    pack_dir = _pack_agents_dir()
    for path in sorted(pack_dir.glob("*_subagent.md")):
        try:
            from delfin.agent.skills import _parse_frontmatter
            meta, _body = _parse_frontmatter(path.read_text(encoding="utf-8"))
        except Exception:                               # noqa: BLE001
            continue
        name = (meta.get("name") or "").strip()
        if not name:
            name = path.stem.replace("_subagent", "")
        if not name or name.startswith("_"):
            continue
        # A pack preset may not override a built-in; if a name is declared
        # by two files the built-in stands, as it does in the registry.
        out.setdefault(name, {
            "department": (meta.get("department") or "").strip() or "-",
            "filename": path.name,
        })
    return out


def _shipped_load_problems(filename: str) -> "list[str] | None":
    """A shipped file's OWN load problems, by the product's own rule.

    ``subagents.validate_preset`` over the file, with the product's
    ``_OVERRIDE_PROBLEMS`` removed -- and that removal is not a suppression.
    It is the same classification ``_build_preset_registry`` makes: a pack
    preset is loaded with ``allow_override=False``, so an "overrides" verdict
    can never keep one out of the registry; and since ``validate_preset``
    judges "overrides" against the LIVE registry and the INSTALLED package's
    pack directory, that verdict is an artifact of the process, not of the
    file being read. Measured: run against a copy of the tree, the shipped
    ``smiles-builder_subagent.md`` (whose declared id is
    ``metal-smiles-builder``) reported "overrides an existing pack preset",
    because the registry already held its own id.

    Everything else ``validate_preset`` reports is kept, including its
    advisory problems: a shipped preset with an empty description is a real
    defect of that file and deserves the row.
    """
    from delfin.agent import subagents as SA
    try:
        problems = SA.validate_preset(str(_pack_agents_dir() / filename))
    except Exception:                                   # noqa: BLE001
        return None
    skip = tuple(getattr(SA, "_OVERRIDE_PROBLEMS", ()))
    return [p for p in problems if not any(s in p for s in skip)]


def _load_cell(problems: "list[str] | tuple[str, ...] | None") -> str:
    """The ``load`` cell for one shipped preset: its own problems, or ``ok``.

    The problems come from the product's own ``validate_preset`` run over
    that preset's SHIPPED file, found by the id its frontmatter declares.
    Two properties follow, and both were broken before:

    * a preset whose filename stem equals its id is checked like every other
      one. The previous version read the live registry's
      ``PRESET_LOAD_PROBLEMS`` and skipped any file whose stem matched the
      id it was looking for (``if stem == name ...: continue``, inverted), so
      the one row a person most likely looks at was the one row never
      looked at: an injected bad tool on ``chemistry-reviewer`` printed
      ``ok``. Measured on the base; this version prints the problem.
    * the answer does not depend on this machine. ``PRESET_LOAD_PROBLEMS``
      is the LIVE registry's record, which includes a preset a person
      dropped into ``~/.delfin/subagents/`` -- and it is replaced by a
      rebuild whose keys are the same either way. Derived from the shipped
      file, the cell is the same on two machines with the same tree.
    """
    if not problems:
        return "ok"
    return "**" + "; ".join(problems)[:60] + "**"


def build_rows() -> "list[dict]":
    """One row per SHIPPED preset, with the stable fields only.

    Iterating the shipped map rather than the live registry is what keeps a
    preset in a home directory out of the checked file, and reading the
    department from the shipped source is what keeps a home file from
    shadowing a shipped row's field.

    ``native``/``mcp`` are deliberately NOT here: both move when a catalogue
    tool, an MCP tool or a routing row is added anywhere in the product, and
    a checked file that goes red on an unrelated change stops being a gate
    and starts being noise. They are printed by :func:`render_measure`.
    """
    shipped = _shipped_presets()
    rows = []
    for name, fields in sorted(shipped.items()):
        problems: "list[str] | None" = None
        if fields.get("filename"):
            problems = _shipped_load_problems(fields["filename"])
        rows.append({
            "name": name,
            "department": fields["department"],
            "role": _role_ok(name),
            "resume": _resume_ok(),
            "load": _load_cell(problems),
        })
    return rows


def render() -> str:
    """The CHECKED report: shipped content only, nothing that drifts.

    Every value here is a statement about the specialists the product
    ships: can a prompt be composed for it, can a follow-up reach it, does
    its own file record a load problem, which department it belongs to.
    Adding a catalogue tool, an MCP tool or a routing row changes none of
    them, so an unrelated change cannot turn this file red.

    The measurements that DO move with those surfaces are in
    :func:`render_measure` and are not checked.
    """
    rows = build_rows()

    lines = [_HEADER.format(n=len(rows))]
    lines.append("| specialist | department | prompt role | resume | load |")
    lines.append("|---|---|---|---|---|")
    for r in rows:
        lines.append(
            f"| `{r['name']}` | {r['department']} | "
            f"{'yes' if r['role'] else '**no**'} | "
            f"{'yes' if r['resume'] else '**no**'} | {r['load']} |")
    unreachable = [r["name"] for r in rows if not r["role"]]
    loaded_bad = [r["name"] for r in rows if r["load"] != "ok"]
    lines.append("")
    lines.append("## Reading the table")
    lines.append("")
    lines.append(f"- `{len(rows)}` presets, "
                 f"`{sum(1 for r in rows if r['role'])}` resolvable as a role, "
                 f"`{len(unreachable)}` not.")
    if unreachable:
        lines.append(f"- Not resolvable as a role: {', '.join(unreachable)}. "
                     "A delegate can run these while a role-scoped entrance "
                     "refuses them; that is a defect, not a design.")
    lines.append(f"- `{len(loaded_bad)}` preset(s) whose own shipped file "
                 "records a load problem"
                 + (f": {', '.join(loaded_bad)}." if loaded_bad else "."))
    lines.append("- A department switch that is off removes its presets from "
                 "the registry entirely, so they are absent from this table "
                 "rather than shown as unreachable.")
    lines.append("- The tool-surface counts and the labelled-set routing "
                 "precision/recall move with every catalogue tool, MCP tool "
                 "and routing row the product gains, so they are measured "
                 "on demand (`--measure`) instead of being checked here: "
                 "a gate that goes red on an unrelated change is noise.")
    lines.append("")
    return "\n".join(lines)


def render_measure() -> str:
    """The VOLATILE measurements: printed, never checked.

    These answer real questions -- how much surface a specialist is offered,
    how the two product entries score against the labelled set, how many
    objective-check wrappers exist -- and every one of them moves when
    something unrelated to this report changes. That is exactly why they
    cannot be part of the file ``--check`` compares: a value that must be
    regenerated by a change it does not describe is a gate that fails for
    the wrong reason, which is how a checked report stops being read.

    Nothing here is a statement about a machine: the surfaces are read from
    the tree's own catalogue and the two MCP server sources, and the routing
    rows from the tree's fixture.
    """
    rows = build_rows()
    lines = ["# Specialist measurements (not checked)", "",
             "Generated by `python3 scripts/specialist_acceptance.py "
             "--measure`. Nothing here is compared by `--check`: these "
             "numbers move with the catalogue, the MCP servers and the "
             "labelled set, on purpose and often.", "",
             "| specialist | native | mcp |", "|---|---|---|"]
    for r in rows:
        native, mcp = _tool_surfaces(r["name"])
        lines.append(f"| `{r['name']}` | {native} | {mcp} |")
    lines.append("")

    # --- chosen correctly: per specialist, per entry (the wave-43 set) ---
    chosen = _chosen_per_specialist()
    lines.append("## Chosen correctly (labelled set, both product entries)")
    lines.append("")
    lines.append("Over `tests/fixtures/specialist_routing_w43s1.yaml` "
                 f"({sum(c['labelled'] for c in chosen['slash'].values())} "
                 "labelled rows, German and English). Precision = rows "
                 "reached that were right; recall = labelled rows reached "
                 "(denominator = the label population, `n`). `n/a` = that "
                 "entry never reached the specialist (no precision exists) "
                 "or the labelled set has no row for it (no recall exists) "
                 "- a population gap, not a pass.")
    lines.append("")
    for entry_name in sorted(chosen):
        per = chosen[entry_name]
        lines.append(f"### Entry: {entry_name}")
        lines.append("")
        lines.append("| specialist | n labelled | recall | precision |")
        lines.append("|---|---|---|---|")
        for name in sorted(per):
            c = per[name]
            recall = (f"{c['picked_for'] / c['labelled']:.2f}"
                      if c["labelled"] else "n/a")
            prec = (f"{c['picked_for'] / c['reached']:.2f}"
                    if c["reached"] else "n/a")
            label = ("none (the generalist's keep)" if name == "none"
                     else f"`{name}`")
            lines.append(f"| {label} | {c['labelled']} | {recall} | {prec} |")
        lines.append("")

    # --- useful: harness coverage, never a fabricated pass rate ---
    useful = _useful_coverage()
    lines.append("## Useful (harness coverage)")
    lines.append("")
    lines.append(
        f"- {useful['accept_wrappers']} objective-check accept wrappers "
        "exist in `delfin/agent/pack/benchmark/accept/`.")
    lines.append(
        "- Specialists the labelled set gives own-domain rows: "
        f"{', '.join(f'`{s}`' for s in useful['labelled_specialists'])}.")
    lines.append(
        "- Without a labelled row (coverage hole in the labelled set, not "
        "a measured failure): "
        f"{', '.join(f'`{s}`' for s in useful['without_labelled_rows'])}.")
    lines.append(
        "- Usefulness WITH a model is not measurable in the cage (no key) "
        "and is never printed as a pass; the real-run probes in "
        "`scratch/PR.md` carry that measurement.")
    lines.append("")
    return "\n".join(lines)


def main(argv: "list[str] | None" = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true",
                    help="exit 1 if the file on disk differs from the registry")
    ap.add_argument("--stdout", action="store_true",
                    help="print the report, write nothing")
    ap.add_argument("--measure", action="store_true",
                    help="print the volatile measurements (surfaces, "
                         "routing precision/recall, harness coverage), "
                         "write nothing; never checked")
    ap.add_argument("--file", metavar="PATH", default=None,
                    help="compare against this file instead of docs/ "
                         "(with --check), so a test can check a COPY")
    args = ap.parse_args(argv)

    if args.measure:
        sys.stdout.write(render_measure())
        return 0

    text = render()
    target = pathlib.Path(args.file) if args.file else OUT
    if args.stdout:
        sys.stdout.write(text)
        return 0
    if args.check:
        if not target.is_file():
            print(f"{target} is missing; run without --check to write it",
                  file=sys.stderr)
            return 1
        if target.read_text(encoding="utf-8") != text:
            print(f"{target} is stale; run without --check to regenerate it",
                  file=sys.stderr)
            return 1
        print(f"{target} matches the registry")
        return 0
    if args.file:
        ap.error("--file is only meaningful with --check")
    OUT.write_text(text, encoding="utf-8")
    print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
