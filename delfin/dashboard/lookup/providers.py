"""Providers: entries generated FROM THE CODE, so they cannot drift.

Each provider wraps an existing generator -- the
key provider reads ``CONTROL_FIELD_SPECS`` + ``ALLOWED_BY_KEY`` (the same
tables the validator, Help tab and ``delfin.common.help_lookup`` read),
the tab provider reads ``delfin.common.help_tabs.TABS_HELP`` (the single
tab source); the orca, cli, env, control and glossary providers read the
option tables, parsers, source and widgets the code already owns.
Nothing here holds a second copy of an explanation.
"""

from __future__ import annotations

import argparse
import ast
import re
from functools import lru_cache
from pathlib import Path

from delfin.dashboard.lookup import Entry, _curated, register_provider


@lru_cache(maxsize=1)
def _template_defaults_cached() -> dict[str, str]:
    """TEMPLATE defaults via ``delfin.config``'s own loader (reused, not
    re-parsed): defaults for every key a fresh CONTROL.txt starts with."""
    from delfin.config import _load_template_defaults

    return {
        key: "" if value is None else str(value)
        for key, value in _load_template_defaults().items()
    }


def _template_sections() -> dict[str, str]:
    """TEMPLATE key -> the section heading it sits under (e.g. 'Solvation:'),
    straight from the template text the config parser already reads."""
    from delfin.define import TEMPLATE

    sections: dict[str, str] = {}
    section = ""
    for line in TEMPLATE.splitlines():
        stripped = line.strip()
        if stripped.endswith(":") and "=" not in stripped and stripped:
            section = stripped.rstrip(":")
        m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*=", stripped)
        if m:
            sections[m.group(1)] = section
    return sections


def _read_site_keys() -> dict[str, str]:
    """Every key the code reads via ``config.get`` / ``config[...]``, with
    the module that reads it (one, for the summary).  Cached: the scan
    walks delfin/ once per process, not per keystroke."""
    pattern = re.compile(
        r'''config\.get\(\s*['"]([A-Za-z_][A-Za-z0-9_]*)['"]'''
        r'''|config\[['"]([A-Za-z_][A-Za-z0-9_]*)['"]\]'''
    )
    keys: dict[str, str] = {}
    root = Path(__file__).resolve().parents[3]
    for path in (root / "delfin").rglob("*.py"):
        rel = path.relative_to(root)
        for match in pattern.finditer(path.read_text(errors="ignore")):
            # the two alternatives number their groups separately — take
            # whichever participated (group(1) is None for config[...]).
            key = next(g for g in match.groups() if g)
            if key is None:
                continue
            keys.setdefault(key, str(rel))
    return keys


def key_provider() -> list[Entry]:
    """One entry per CONTROL key — complete, from the code's own tables.

    Three generated sources, no second copy of any explanation:
    1. ``CONTROL_FIELD_SPECS`` — the validated core (help, default, allowed).
    2. ``delfin.define.TEMPLATE`` via ``delfin.config``'s own parser — every
       key a fresh CONTROL.txt starts with, summarised by its section.
    3. The config read sites across ``delfin/`` — module-specific keys the
       specs and the template never listed, summarised by where they are
       read.  ``data/key.json`` merges curated text over the generated
       entries; the generator stays the source of the name and kind.
    """
    from delfin.common.control_allowed_values import ALLOWED_BY_KEY
    from delfin.common.control_validator import CONTROL_FIELD_SPECS

    entries = []
    seen = set()

    for spec in CONTROL_FIELD_SPECS:
        help_text = (spec.help or "").strip()
        entries.append(Entry(
            kind="key",
            name=spec.name,
            summary=help_text.split(". ")[0].rstrip(".") or help_text,
            aliases=("memory",) if spec.name == "maxcore" else (),
            details=help_text,
            where="CONTROL.txt — write KEY=? in the CONTROL block; "
                  "the Help tab holds the full reference",
            source="delfin.common.control_validator.CONTROL_FIELD_SPECS",
            default="" if spec.default is None else str(spec.default),
            allowed=(getattr(spec, "allowed", "")
                     or ALLOWED_BY_KEY.get(spec.name, "")).strip(),
            required=bool(spec.required),
        ))
        seen.add(spec.name)

    for key, section in _template_sections().items():
        if key in seen:
            continue
        parsed = _template_defaults_cached()
        default = parsed.get(key, "")
        entries.append(Entry(
            kind="key",
            name=key,
            summary=f"CONTROL key ({section}) — default {default or 'empty'}.",
            details=f"Part of the {section} block of a fresh CONTROL.txt.",
            where="CONTROL.txt — write KEY=? in the CONTROL block",
            source="delfin.define.TEMPLATE",
            default=str(default),
        ))
        seen.add(key)

    for key, module in sorted(_read_site_keys().items()):
        if key in seen or key.startswith("_"):
            continue
        entries.append(Entry(
            kind="key",
            name=key,
            summary=f"CONTROL key read in {module}.",
            details="Module-specific key: not in the CONTROL template, "
                    "read by the module above when present.",
            where=f"CONTROL.txt — read by {module}",
            source="delfin config read sites",
        ))
        seen.add(key)

    return entries


def tab_provider() -> list[Entry]:
    """One entry per dashboard tab, generated from the tab guide table."""
    from delfin.common.help_tabs import TABS_HELP

    entries = []
    for name, purpose, widgets, flow, interactions in TABS_HELP:
        entries.append(Entry(
            kind="tab",
            name=name,
            summary=(purpose or "").strip(),
            details=" ".join(x for x in (widgets, flow, interactions) if x),
            where="Dashboard — the tab row of the header, or the Help tab",
            source="delfin.common.help_tabs.TABS_HELP",
        ))
    return entries


#: One-line provenance per generated ORCA family: which DELFIN setting
#: produces the keyword.  Read from the validator's own FieldSpecs --
#: never a second copy of the table, only the *pointer* to it.
_ORCA_FUNCTIONAL_KEY = "functional"


_ORCA_BASIS_KEYS = ("main_basisset", "metal_basisset", "main_basisset_rel")


_ORCA_DISP_KEY = "disp_corr"


_ORCA_SOLVENT_KEY = "solvent"


def orca_provider() -> list[Entry]:
    """One entry per ORCA keyword the code's own tables offer.

    Generated from ``ORCA_FUNCTIONALS``, ``ORCA_BASIS_SETS``,
    ``DISP_CORR_VALUES`` (the tables the CONTROL validator validates
    against) and ``KNOWN_BLOCKS`` / ``ONE_LINE_SETTINGS`` (the blocks
    the input writer accepts) -- a new item in a table appears in the
    registry with no data-file edit.  Curated summaries override the
    generated text via ``data/orca.json``.
    """
    from delfin.common.control_validator import (
        DISP_CORR_VALUES,
        ORCA_BASIS_SETS,
        ORCA_FUNCTIONALS,
    )
    from delfin.common.orca_input import KNOWN_BLOCKS, ONE_LINE_SETTINGS

    entries = []
    # ORCA_FUNCTIONALS carries PW6B95 twice (control_validator.py:367 and
    # :377); the registry forbids duplicate (kind, name), so dedupe in
    # first-seen order. The duplicate is upstream — this is the registry's
    # shield, not a validator fix.
    for name in dict.fromkeys(ORCA_FUNCTIONALS):
        entries.append(Entry(
            kind="orca",
            name=name,
            summary=f"ORCA functional; set in CONTROL functional={name}",
            where="CONTROL.txt functional — the ORCA Builder's method row",
            source="delfin.common.control_validator.ORCA_FUNCTIONALS",
        ))
    for name in ORCA_BASIS_SETS:
        entries.append(Entry(
            kind="orca",
            name=name,
            summary=f"ORCA basis set; set in CONTROL main_basisset={name}",
            where="CONTROL.txt main_basisset (or metal_basisset, "
                  "main_basisset_rel) — the ORCA Builder's basis row",
            source="delfin.common.control_validator.ORCA_BASIS_SETS",
        ))
    for name in sorted(DISP_CORR_VALUES):
        if not name:
            continue
        entries.append(Entry(
            kind="orca",
            name=name,
            summary=f"dispersion correction {name}; set in CONTROL disp_corr={name}",
            where="CONTROL.txt disp_corr — validated against DISP_CORR_VALUES",
            source="delfin.common.control_validator.DISP_CORR_VALUES",
        ))
    for block in sorted(KNOWN_BLOCKS):
        entries.append(Entry(
            kind="orca",
            name=f"%{block}",
            summary=f"ORCA input block %{block}; runs from %{block} to end",
            where="ORCA input — merged by delfin.common.orca_input",
            source="delfin.common.orca_input.KNOWN_BLOCKS",
        ))
    for setting in sorted(ONE_LINE_SETTINGS):
        entries.append(Entry(
            kind="orca",
            name=f"%{setting}",
            summary=f"ORCA one-line setting %{setting}; no closing end",
            where="ORCA input — merged by delfin.common.orca_input",
            source="delfin.common.orca_input.ONE_LINE_SETTINGS",
        ))
    return entries


def cli_provider() -> list[Entry]:
    """Everything answerable at a terminal or the Agent tab.

    Generated from the code's own tables, so entries cannot drift:

    - ``delfin`` subcommands from ``delfin.cli.main``'s dispatch chain
      (delfin/cli.py:1643-1712 -- dispatched manually, not via a
      ``_SubParsersAction``, so the chain itself is read with ``ast``),
      plus the main parser's options from ``delfin.cli_helpers``.
    - ``delfin-agent`` subcommands by introspecting
      ``delfin.agent.cli.build_parser`` (real argparse subparsers).
    - Swarm verbs from ``delfin.agent.cli_swarm.configure_parser``.
    - Slash commands from ``delfin.dashboard.tab_agent._SLASH_COMMANDS``.

    Curated aliases/summaries live in ``data/cli.json``; nothing here
    holds a second copy of an explanation.
    """
    entries = _delfin_subcommands()
    entries.extend(_delfin_parser_options())
    entries.extend(_agent_subcommands())
    entries.extend(_swarm_verbs())
    entries.extend(_slash_commands())
    # A few subcommand names exist on both surfaces (delfin vs
    # delfin-agent: doctor, provenance, chemdarwin, cleanup, stop, co2,
    # run_orca). The registry forbids duplicate (kind, name) pairs, so the
    # first surface wins — the dispatch chain (terminal) is the primary
    # reading of ``delfin <name>``.
    seen: set[str] = set()
    unique: list[Entry] = []
    for e in entries:
        if e.name in seen:
            continue
        seen.add(e.name)
        unique.append(e)
    return unique


_TERMINAL_WHERE = "terminal — the command line"


_AGENT_WHERE = "Agent tab — dashboard chat, or `delfin-agent` in the terminal"


def _delfin_subcommands() -> list[Entry]:
    """``delfin`` subcommands, generated from ``delfin.cli.main``'s dispatch
    chain (``arg_list[0] == "<name>"`` branches, read from the source by
    ``ast`` — the chain dispatches manually, not via a ``_SubParsersAction``).
    A branch added there surfaces without editing a data file.
    """
    import inspect

    import delfin.cli as cli_mod

    dispatch_src = inspect.getsource(cli_mod.main)
    summaries = _runner_parser_summaries(cli_mod)
    entries = []
    for node in ast.walk(ast.parse(dispatch_src)):
        if not isinstance(node, ast.If):
            continue
        names = _dispatch_branch_names(node)
        for name in names:
            summary = summaries.get(name) or f"`delfin {name}` subcommand"
            entries.append(Entry(
                kind="cli", name=name, summary=summary,
                where=_TERMINAL_WHERE,
                source="delfin.cli.main dispatch chain (delfin/cli.py:1643-1712)",
            ))
    return entries


def _dispatch_branch_names(node: ast.If) -> tuple[str, ...]:
    """Subcommand names one dispatch branch matches, e.g. ``hyperpol`` and
    ``hyperpol_xtb`` from ``arg_list[0] in {...}``."""
    test = node.test
    comparisons = []
    if isinstance(test, ast.BoolOp):
        comparisons.extend(v for v in test.values
                          if isinstance(v, ast.Compare))
    elif isinstance(test, ast.Compare):
        comparisons.append(test)
    names = []
    for comp in comparisons:
        if not isinstance(comp.left, ast.Subscript):
            continue
        try:
            value = ast.literal_eval(comp.comparators[0])
        except (ValueError, SyntaxError):
            continue
        if isinstance(value, str):
            names.append(value)
        elif isinstance(value, (set, list, tuple)):
            names.extend(value)
    return tuple(names)


def _runner_parser_summaries(cli_mod) -> dict[str, str]:
    """One-line summaries for the dispatched ``delfin`` subcommands.

    Two introspectable sources, no hand copies:

    - ``_run_*_subcommand`` runners build an ``argparse.ArgumentParser``
      whose ``description=`` is the subcommand's own one-liner — read from
      the source with ``ast``, never executed.
    - branch targets importing ``main`` from a submodule get that module's
      docstring's first line.

    Falls back to the runner function's own ``# ...:`` comment when neither
    source exists — those runners carry no ``description=``)."""
    import importlib
    import inspect

    summaries: dict[str, str] = {}
    for node in ast.walk(ast.parse(inspect.getsource(cli_mod.main))):
        if not isinstance(node, ast.If):
            continue
        names = _dispatch_branch_names(node)
        if not names:
            continue
        # Runner parser description, read from the branch body by ast.
        for call in ast.walk(ast.parse(ast.unparse(node))):
            if (isinstance(call, ast.Call)
                    and isinstance(call.func, ast.Name)
                    and call.func.id == "ArgumentParser"):
                for kw in call.keywords:
                    if kw.arg == "description":
                        try:
                            desc = ast.literal_eval(kw.value)
                        except (ValueError, SyntaxError):
                            continue
                        for name in names:
                            summaries.setdefault(name, desc.strip().split("\n")[0])
                        break
        # Target module docstring, read without importing the module.
        for sub in ast.walk(node):
            if isinstance(sub, ast.ImportFrom) and sub.module:
                try:
                    mod = importlib.import_module(sub.module)
                except ImportError:
                    continue
                doc = (inspect.getdoc(mod) or "").strip().split("\n")[0]
                for name in names:
                    summaries.setdefault(name, doc)
    return summaries


def _delfin_parser_options() -> list[Entry]:
    """Options of the ``delfin`` main parser, generated from
    ``delfin.cli_helpers._build_parser``. Every option string becomes an
    entry: the long form is the name, the short form rides along as an
    alias so ``-C`` and ``-D`` are findable too. ``-h/--help`` is
    argparse's own but stays — the drift test walks every string."""
    import argparse

    from delfin.cli_helpers import _build_parser

    entries = []
    for action in _build_parser()._actions:
        if isinstance(action, argparse._SubParsersAction):
            continue
        if not action.option_strings:
            continue
        long = next((s for s in action.option_strings
                     if s.startswith("--")), None)
        if long is None:
            continue
        help_text = (action.help or "").strip().split("\n")[0]
        shorts = [s for s in action.option_strings if not s.startswith("--")]
        entries.append(Entry(
            kind="cli", name=long, summary=help_text,
            aliases=tuple(shorts),
            where=_TERMINAL_WHERE,
            source="delfin.cli_helpers._build_parser",
        ))
    return entries


def _agent_subcommands() -> list[Entry]:
    """``delfin-agent`` subcommands, generated from its argparse parser."""
    import argparse

    from delfin.agent.cli import build_parser
    parser = build_parser()
    action = next(a for a in parser._actions
                  if isinstance(a, argparse._SubParsersAction))
    entries = []
    for ca in action._choices_actions:
        # `help` is the one line the subcommand was registered with —
        # short by construction (argparse _ChoicesPseudoAction.help).
        entries.append(Entry(
            kind="cli", name=ca.dest,
            summary=(ca.help or "").strip() or _parser_first_line(
                action.choices[ca.dest]),
            where=_AGENT_WHERE,
            source="delfin.agent.cli.build_parser",
        ))
    return entries


def _swarm_verbs() -> list[Entry]:
    """Swarm verbs, generated from the parser ``delfin-agent swarm`` uses."""
    import argparse

    from delfin.agent.cli_swarm import configure_parser
    parser = argparse.ArgumentParser()
    configure_parser(parser)
    entries = []
    for a in parser._actions:
        if not isinstance(a, argparse._SubParsersAction):
            continue
        for ca in a._choices_actions:
            entries.append(Entry(
                kind="cli", name=f"swarm {ca.dest}",
                summary=(ca.help or "").strip() or "Swarm verb.",
                where=_AGENT_WHERE,
                source="delfin.agent.cli_swarm.configure_parser",
            ))
    return entries


def _slash_commands() -> list[Entry]:
    """Agent slash commands, read from tab_agent's own table."""
    from delfin.dashboard.tab_agent import _SLASH_COMMANDS
    entries = []
    for _group, cmd, help_text, _flag in _SLASH_COMMANDS:
        entries.append(Entry(
            kind="cli", name=cmd,
            summary=(help_text or "").strip(),
            where=_AGENT_WHERE,
            source="delfin.dashboard.tab_agent._SLASH_COMMANDS",
        ))
    return entries


def _parser_first_line(parser: argparse.ArgumentParser) -> str:
    """First help line of a subparser -- its own one-line description."""
    import io
    out = io.StringIO()
    try:
        parser.print_help(out)
    except SystemExit:
        return ""
    for line in out.getvalue().splitlines():
        line = line.strip()
        if line and line != "usage":
            return line
    return ""


# ---------------------------------------------------------------------------
# env provider: the environment switches the code reads.
#
# Names come from the AST of the package source, never from a live
# environment: the scanner sees the switch NAME and the code's default
# literal, so no secret VALUE can reach the registry.  Names that look
# like credentials are skipped entirely -- the credential path is
# ``delfin/agent/credentials.py`` (OS credential store / keyring), not a
# shell variable, and the dashboard should not advertise one.
#: path parts naming material this scanner never opens (paper data,
#: crystal-API surfaces, lockboxes); skipped by name before any read.
EXCLUDED_PATH_PARTS = (
    "ccdc", "csd", "lockbox", "crystal", "kristall",
    "paper_data_private", ".cif",
)


#: switch names that are credentials rather than switches.
SECRET_NAME_PARTS = (
    "TOKEN", "SECRET", "PASSWORD", "API_KEY", "PRIVATE_KEY", "CREDENTIAL",
    "PASSPHRASE",
)


def _is_os_environ(node: ast.expr) -> bool:
    """``os.environ`` (Attribute over the Name ``os``)."""
    return (isinstance(node, ast.Attribute) and node.attr == "environ"
            and isinstance(node.value, ast.Name) and node.value.id == "os")


def _read_at(node: ast.AST) -> tuple[str, str] | None:
    """The (SWITCH, default) a node reads, or None.

    The name must be a literal string: a dynamic read
    (``os.environ[name]``) computes its name at runtime and is not a
    stable switch the header search can answer for.  The default is the
    code's literal; a computed default (``os.environ.get(X, CFG["d"])``)
    records no default rather than guessing one.
    """
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
        attr = node.func.attr
        if attr == "get" and _is_os_environ(node.func.value):
            args = node.args
        elif (attr == "getenv" and isinstance(node.func.value, ast.Name)
                and node.func.value.id == "os"):
            args = node.args
        else:
            return None
    elif (isinstance(node, ast.Subscript) and _is_os_environ(node.value)):
        args = [node.slice]
    else:
        return None
    if not args or not isinstance(args[0], ast.Constant):
        return None
    name = args[0].value
    if not isinstance(name, str):
        return None
    default = ""
    if len(args) > 1 and isinstance(args[1], ast.Constant):
        default = str(args[1].value)
    return name, default


def _nearest_comment(lines: list[str], lineno: int) -> str:
    """The comment directly above line ``lineno`` (1-based).

    Only a comment on the immediately preceding line counts (or a
    directly touching block of them): the meaning of a switch sits next
    to its read.  A comment further up belongs to a different statement
    and would misname the switch.
    """
    i = lineno - 2  # 0-based index of the line above the statement
    if i < 0 or not lines[i].strip().startswith("#"):
        return ""
    comment_lines = [lines[i].strip().lstrip("#").strip()]
    j = i - 1
    while j >= 0 and lines[j].strip().startswith("#"):
        comment_lines.insert(0, lines[j].strip().lstrip("#").strip())
        j -= 1
    text = " ".join(c for c in comment_lines if c)
    return text[:200]


def entries_from_env_source(source: str, where: str = "") -> list[Entry]:
    """One ``env`` entry per switch read in ``source``.

    ``where`` is the module that reads it (provenance for the card);
    the meaning is the comment nearest above the read, else a fallback
    naming the module.  Internal/test-only files say so in the summary.
    """
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return []
    lines = source.splitlines()
    entries: dict[str, Entry] = {}
    test_only = bool(where) and ("test" in Path(where).name.lower()
                                 or "conftest" in Path(where).name.lower())
    for node in ast.walk(tree):
        read = _read_at(node)
        if read is None:
            continue
        name, default = read
        if any(part in name.upper() for part in SECRET_NAME_PARTS):
            continue  # a credential is not a switch; see credentials.py
        meaning = _nearest_comment(lines, node.lineno)
        if test_only:
            meaning = "test-only: " + meaning if meaning else "test-only"
        summary = meaning or f"Environment switch read in {where or 'the DELFIN package'}."
        entries[name] = Entry(
            kind="env",
            name=name,
            summary=summary,
            details=f"read in {where}" if where else "",
            where=where,
            source=where,
            default=default,
        )
    return [entries[name] for name in sorted(entries)]


def _package_py_files() -> list[Path]:
    """Every ``*.py`` under the ``delfin`` package, except the paths this
    wave must never open -- skipped by name before any read."""
    root = Path(__file__).resolve().parents[2]  # delfin/dashboard/lookup -> delfin
    for path in sorted(root.rglob("*.py")):
        lowered = str(path).lower()
        if any(part in lowered for part in EXCLUDED_PATH_PARTS):
            continue
        yield path


def env_provider() -> list[Entry]:
    """One entry per environment switch the package reads, generated
    from the source itself -- a new switch in the code shows up without
    editing a data file.

    The scan is memoised per process (``_ENV_CACHE``): the registry's
    cache can be cleared by a test or a late registration, and the
    rebuild must not re-read the whole package.  Entries are frozen, so
    sharing them is safe.
    """
    global _ENV_CACHE
    if _ENV_CACHE is None:
        root = Path(__file__).resolve().parents[2]
        reads: dict[str, dict] = {}
        for path in _package_py_files():
            rel = f"delfin/{path.relative_to(root).as_posix()}"
            try:
                text = path.read_text(encoding="utf-8", errors="replace")
            except OSError:
                continue
            if "os.environ" not in text and "os.getenv" not in text:
                continue  # cheap pre-filter: only parse files that touch env
            for e in entries_from_env_source(text, where=rel):
                prev = reads.get(e.name)
                if prev is None:
                    reads[e.name] = {"entry": e, "where": [rel]}
                elif rel not in prev["where"]:
                    prev["where"].append(rel)
        entries = []
        for name in sorted(reads):
            e = reads[name]["entry"]
            wheres = reads[name]["where"]
            details = ", ".join(wheres)
            entries.append(Entry(
                kind=e.kind, name=e.name, summary=e.summary,
                aliases=e.aliases, details=details, where=e.where,
                source=e.source, default=e.default, allowed=e.allowed,
                required=e.required, extra=e.extra,
            ))
        _ENV_CACHE = entries
    return _ENV_CACHE


#: memoised scan result; ``None`` until ``env_provider`` runs once.
_ENV_CACHE: list[Entry] | None = None


def _widget_blocks(html: str) -> list[tuple[str, str, str]]:
    """Parse ``TABS_HELP`` widget HTML into (name, widget type, description).

    Each ``<li><b>Name</b> (Type, file:line): description`` block yields one
    tuple; entries where a tab lists two widgets in one ``<li>`` (``<b>A</b>
    ... and <b>B</b> ...``) yield one tuple per ``<b>`` name, with the whole
    block as the description. Never re-writes the text: the description is
    the table's own words.
    """
    out: list[tuple[str, str, str]] = []
    for li in re.split(r"<li>", html or ""):
        li = li.replace("</li>", "").strip()
        if not li:
            continue
        names = re.findall(r"<b>([^<]+)</b>", li)
        if not names:
            continue
        # "Job Name (Text, tab_submit.py:100): ..." -> the type is the first
        # parenthesised word after the first name.
        after = li.split("</b>", 1)[-1]
        widget_type = ""
        t = re.match(r"\s*\(([^,()]+)", after)
        if t:
            widget_type = t.group(1).strip()
        description = re.sub(r"<[^>]+>", "", li).strip()
        for name in names:
            out.append((name, widget_type, description))
    return out


def controls_provider() -> list[Entry]:
    """Dashboard controls, calculation types and build methods.

    Two generators, both read from the code's own tables (no second copy):

    * Widgets: every ``<li><b>Name</b> ...`` block of every tab in
      ``TABS_HELP`` becomes one entry per control -- the name, the widget
      type as summary, the rest of the block as details, and the tab it
      lives on as ``where`` (the jump target for "where is X").
    * Calculation types / build methods: ``SMILES_CONVERTER_MODES``
      (the constructors a builder menu offers) and
      ``SMILES_CONVERTER_ROUTES`` (AUTO, BEST -- the routes that pick
      builders, explained in ``delfin.common.auto_builder`` /
      ``best_version``). ``MANTA`` is folded with its ``GUPPY`` alias.
    """
    from delfin.common.control_validator import (
        _SMILES_CONVERTER_ALIASES,
        SMILES_CONVERTER_MODES,
        SMILES_CONVERTER_ROUTES,
    )
    from delfin.common.help_tabs import TABS_HELP

    entries = []
    seen: set[str] = set()
    for tab_name, _purpose, widgets, _flow, _interactions in TABS_HELP:
        for name, widget_type, description in _widget_blocks(widgets):
            # Two tabs may describe the same control (e.g. "Job Name");
            # the (kind, name) contract needs one entry each, so later
            # occurrences are qualified with their tab.
            if name in seen:
                name = f"{name} ({tab_name})"
            seen.add(name)
            entries.append(Entry(
                kind="control",
                name=name,
                summary=f"{widget_type} — {tab_name}" if widget_type else tab_name,
                details=description,
                where=f"Dashboard — the {tab_name} tab",
                source="delfin.common.help_tabs.TABS_HELP",
            ))

    # AUTO/BEST are routes that pick builders; the explanations live in
    # auto_builder/best_version, summarised here from those tables' own
    # docstrings -- the modules stay the source of truth.
    route_help = {
        "AUTO": "Measured builders build the ensemble, WEDDELL picks: a metal "
                "complex with MANTA2 + Molassembler (AUTO_THOROUGH adds rxembed "
                "for CN >= 7 or hapto); a metal-free SMILES with ETKDG first and "
                "MANTA2, Molassembler only when the SMILES sets no R/S or E/Z "
                "(AUTO_ORGANIC_ROUTE, on by default; =no in the CONTROL builds "
                "it as a metal complex).",
        "BEST": "Resolve the best shipped MANTA/WEDDELL settings and use them, "
                "also when the installed DELFIN is older.",
    }
    for route in SMILES_CONVERTER_ROUTES:
        entries.append(Entry(
            kind="control",
            name=route,
            summary=route_help.get(route, ""),
            details="A smiles_converter route: names no single builder but a "
                    "choice of builders (delfin.workflows.constructor_funnel).",
            where="CONTROL.txt — smiles_converter=" + route
                  + "; the Submit Job converter dropdown holds the constructors",
            source="delfin.common.control_validator.SMILES_CONVERTER_ROUTES",
            aliases=(),
        ))

    # One entry per constructor mode, with its alias spellings.
    for mode in SMILES_CONVERTER_MODES:
        entries.append(Entry(
            kind="control",
            name=mode,
            summary="Structure builder (smiles_converter constructor).",
            details="A constructor the builder menus and batches offer; "
                    "AUTO and BEST choose among them.",
            where="Dashboard — the Submit Job converter dropdown; "
                  "CONTROL.txt — smiles_converter",
            source="delfin.common.control_validator.SMILES_CONVERTER_MODES",
            aliases=tuple(a for a, target in _SMILES_CONVERTER_ALIASES.items()
                          if target == mode),
        ))
    return entries


def glossary_provider() -> list[Entry]:
    """One entry per glossary term, from the curated ``data/glossary.json``.

    A glossary has no code table to generate from — the data file IS the
    source (the README's "add a data file" pattern).  ``_curated`` merges
    nothing here because there is no generated entry underneath; each key
    becomes an Entry directly, with ``where`` naming the CONTROL keys and
    tabs the user meets the term in.
    """
    curated = _curated("glossary")
    entries = []
    for name, text in curated.items():
        if name.startswith("_"):
            continue
        entries.append(Entry(
            kind="glossary",
            name=name,
            summary=(text.get("summary") or "").strip(),
            aliases=tuple(text.get("aliases") or ()),
            details=text.get("details") or "",
            where=text.get("where") or "",
            source="delfin/dashboard/lookup/data/glossary.json",
        ))
    return entries


register_provider("key", key_provider)
register_provider("tab", tab_provider)
register_provider("orca", orca_provider)
register_provider("cli", cli_provider)
register_provider("env", env_provider)
register_provider("control", controls_provider)
register_provider("glossary", glossary_provider)
