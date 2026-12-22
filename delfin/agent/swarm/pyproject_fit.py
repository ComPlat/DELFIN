"""Whether a bundle's ``pyproject.toml`` change can alter a test run (P6).

``landcheck.config_paths`` holds every bundle that ships run configuration
for a person to read, because a file pytest reads can decide how the
bundle's own failures are reported (``addopts = --deselect ...``, a
``filterwarnings`` that turns errors off, a ``testpaths`` that leaves the red
file out). ``pyproject.toml`` carries that configuration in its
``[tool.pytest*]`` tables -- and also the package's dependencies and version,
which no test run reads. Before this module a dependency bump was held like
an ``addopts`` change: four runs on 2026-12-21, one of them for four rounds.

The rule. Both versions are parsed with :mod:`tomllib` and compared with the
keys in :data:`INERT` removed. Any other difference -- ``[tool.pytest*]``,
``[tool.coverage*]``, ``[project.entry-points]`` (a ``pytest11`` entry point
loads a plugin), ``[tool.setuptools]`` (data files, a ``.pth``), the build
backend, or a table this list does not name -- keeps the file a finding.
So does a version that cannot be read or parsed: not measured is never
inert. The list names what is known to be inert; it is not a list of what is
dangerous, so a table nobody thought of stays held.

A dependency change is inert for the gate because the gate does not install
the bundle: its caged runs use the environment that is already there.
"""

from __future__ import annotations

#: The keys whose change no test run can observe, as ``(table, key)`` pairs
#: (``table`` dotted, ``""`` for the top level).
INERT = frozenset({
    ("project", "dependencies"), ("project", "optional-dependencies"),
    ("project", "version"), ("project", "requires-python"),
    ("project", "description"), ("project", "readme"), ("project", "authors"),
    ("project", "maintainers"), ("project", "license"),
    ("project", "license-files"), ("project", "urls"),
    ("project", "classifiers"), ("project", "keywords"),
    ("build-system", "requires"), ("", "dependency-groups"),
    ("tool", "black"), ("tool", "ruff"), ("tool", "isort"),
})


def _without_inert(doc: dict) -> dict:
    out = {k: v for k, v in doc.items() if ("", k) not in INERT}
    for table in {t for t, _ in INERT if t}:
        if isinstance(out.get(table), dict):
            out[table] = {k: v for k, v in out[table].items()
                          if (table, k) not in INERT}
    return out


def changes_test_run(old: str | None, new: str | None) -> bool:
    """True unless the two texts differ only in :data:`INERT` keys.

    ``None`` is a file absent on that side (an empty document). A text that
    does not parse, or a Python without :mod:`tomllib`, answers True.
    """
    try:
        import tomllib
        docs = [tomllib.loads(t) if t is not None else {} for t in (old, new)]
    except Exception:  # unparsed is not inert: the person reads the file
        return True
    return _without_inert(docs[0]) != _without_inert(docs[1])


def changes_test_run_at(wt, base: str, rev: str, path: str) -> bool:
    """:func:`changes_test_run` for ``path`` between the bundle's merge base
    with ``base`` and ``rev``, read through the land gate's own ``git``.

    The merge base, not ``base``'s tip: a change main made since is not the
    bundle's. A git failure other than "absent at that revision" answers True.
    """
    from .landcheck import _git
    mb = _git(["merge-base", base, rev], wt)
    if mb.returncode != 0 or not (mb.stdout or "").strip():
        return True
    texts = []
    for at in ((mb.stdout or "").strip(), rev):
        known = _git(["cat-file", "-e", f"{at}:{path}"], wt)
        if known.returncode != 0:
            texts.append(None)
            continue
        got = _git(["show", f"{at}:{path}"], wt)
        if got.returncode != 0:
            return True
        texts.append(got.stdout or "")
    if texts == [None, None]:
        return True
    return changes_test_run(*texts)
