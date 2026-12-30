#!/usr/bin/env python3
"""One-shot syntax + allowed-completeness check for the help feature.

Usage: python scripts/check_help_lookup.py
Verifies in-process (login-node-safe, no pytest):
  1. syntax of the modules named in FILES
  2. every CONTROL key resolves allowed values (spec.allowed or table)
  3. lookup finds every key and tab; misses are explicit
Takes no options. Exit code 0 = all good; 1 = named gaps.
"""
import ast
import sys
from pathlib import Path

# The tree this script sits in, not the cwd: PATH relative to here, so the
# checker works from any directory (the same reason scripts/claims.py sets ROOT).
ROOT = Path(__file__).resolve().parent.parent

# The modules this feature is made of. A hand-kept list of paths rots the
# moment one of them moves -- help_lookup went from delfin/dashboard/ to
# delfin/common/ on 2026-11-19 and this script then stopped at a
# FileNotFoundError on its first file, which nobody noticed because
# nothing runs it. tests/test_help_lookup_is_complete.py now asserts that
# every path here exists, so the list fails loudly in CI instead.
FILES = [
    "delfin/common/control_allowed_values.py",
    "delfin/common/control_validator.py",
    "delfin/common/help_lookup.py",
    "delfin/common/help_tabs.py",
    "delfin/dashboard/tab_help.py",
    "delfin/dashboard/header_keysearch.py",
]


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    if args:
        # A flag the script does not implement is refused, never ignored.
        print(f"usage: {sys.argv[0]}  (unexpected argument: {args[0]})",
              file=sys.stderr)
        return 2
    ok = True
    for f in FILES:
        try:
            ast.parse((ROOT / f).read_text())
        except SyntaxError as e:
            print(f"FAIL syntax {f}: {e}")
            ok = False
    if not ok:
        return 1
    print("syntax: all", len(FILES), "modules ok")

    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from delfin.common.control_allowed_values import ALLOWED_BY_KEY
    from delfin.common.control_validator import CONTROL_FIELD_SPECS
    from delfin.common.help_lookup import lookup
    from delfin.dashboard.tab_help import _TABS_HELP

    def resolved_allowed(spec) -> str:
        return (getattr(spec, "allowed", "") or "").strip() or \
            ALLOWED_BY_KEY.get(spec.name, "").strip()

    no_allowed = [s.name for s in CONTROL_FIELD_SPECS
                  if not resolved_allowed(s)]
    print(f"keys total: {len(CONTROL_FIELD_SPECS)}, "
          f"table entries: {len(ALLOWED_BY_KEY)}, "
          f"no allowed: {len(no_allowed)}")
    if no_allowed:
        print("FAIL keys without allowed:", no_allowed[:10])
        ok = False

    unfound = [s.name for s in CONTROL_FIELD_SPECS
               if not any(e["kind"] == "key" and e["name"] == s.name
                          for e in lookup(s.name)["entries"])]
    if unfound:
        print("FAIL lookup cannot find:", unfound[:8])
        ok = False
    else:
        print("lookup: every key findable")

    r = lookup("definitely_not_a_key_or_tab_xyz")
    if r["found"]:
        print("FAIL lookup claims junk exists")
        ok = False
    else:
        print("lookup: explicit miss works")

    from collections import Counter
    thin = [n for n, _p, w, f, i in _TABS_HELP
            if len(_p.strip()) < 25 and not (w or f or i)]
    if thin:
        print("FAIL thin tab entries:", thin[:5])
        ok = False
    else:
        print(f"tabs: {_TABS_HELP and len(_TABS_HELP)} entries, none thin")

    # Rich structure: every tab needs widgets or flow content.
    no_structure = [n for n, _p, w, f, _i in _TABS_HELP
                    if not (w.strip() or f.strip())]
    if no_structure:
        print("FAIL tab entries without widgets/flow structure:",
              no_structure[:5])
        ok = False
    else:
        print("tabs: all entries carry widgets/flow structure")

    # Searchability: every tab name must be in the header-search tab list.
    from delfin.dashboard.header_keysearch import _tab_entries
    tab_names = {e["name"] for e in _tab_entries()}
    unsearchable = [n for n, *_r in _TABS_HELP if n not in tab_names]
    if unsearchable:
        print("FAIL tabs not searchable in the header:", unsearchable[:5])
        ok = False
    else:
        print("tabs: all searchable in the header search")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
