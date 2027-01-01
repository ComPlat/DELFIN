"""ORCA versions are read in one place (delfin.orca_knowledge.versions).

Before, eight modules read ``Program Version 6.1.1`` with eight regexes of
their own, and three read the version out of an installation's name. The
parity tests below keep the old regexes verbatim (as they stood on main
before the move) and assert that every reader answers as before, over
every text in the tree that holds a program header, and over the real
``orca --version`` header of ORCA 6.1.1 and 7.0.0
(tests/fixtures/orca_version_header).
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest

from delfin.orca_knowledge import versions as V

ROOT = Path(__file__).resolve().parents[1]
HEADERS = ROOT / "tests" / "fixtures" / "orca_version_header"

# --------------------------------------------------------------- the old readers
# Verbatim from main before the move; the oracle of the parity tests.
OLD_QM_RUNTIME = re.compile(r"Program Version\s+(\d+)\.(\d+)\.(\d+)")
OLD_RUN_RERUN = re.compile(r"Program Version\s+(\d+\.\d+\.\d+)", re.IGNORECASE)
OLD_RUN_MANIFEST = re.compile(r"[Vv]ersion\s+v?([0-9][0-9A-Za-z._+-]{0,30})")
OLD_ORCA_READ = re.compile(r"Program\s+Version\s+(\d+)\.(\d+)(?:\.(\d+))?")
OLD_EXPERIENCE = re.compile(r"Program Version\s+([\d.]+)")
OLD_QM_HEALTH = re.compile(r"Program Version\s+([0-9][0-9.]*)")
OLD_INSTALL_NAME = re.compile(r"orca[_-]?(\d+(?:[_\.-]\d+)*)", re.IGNORECASE)
OLD_PLOT_MENU = re.compile(r"orca[_-]?(\d+)(?:[_.-]\d+)*", re.IGNORECASE)


def _old_qm_runtime(text):
    m = OLD_QM_RUNTIME.search(text or "")
    return tuple(int(g) for g in m.groups()) if m else None


def _old_run_rerun(text):
    m = OLD_RUN_RERUN.search(text or "")
    return m.group(1) if m else ""


def _old_orca_read(text):
    m = OLD_ORCA_READ.search(text)
    return (int(m.group(1)), int(m.group(2)), int(m.group(3) or 0)) if m else None


def _old_provenance(text):
    m = OLD_ORCA_READ.search(text)
    return ".".join(v for v in m.groups() if v) if m else None


def _old_group1(rx, text):
    m = rx.search(text or "")
    return m.group(1) if m else None


# ---------------------------------------------------------------- the corpus

_REAL = {"6.1.1": HEADERS / "orca_6_1_1.txt", "7.0.0": HEADERS / "orca_7_0_0.txt"}

#: Header lines as recorded in fixtures and benchmark setups of the tree
#: (6.0.1, 6.1.0 and 6.1.1) and the forms a reader must not misread.
_FORMS = [
    "                         Program Version 6.0.1 -  RELEASE  -\n",
    "           Program Version 6.1.0  -  RELEASE  -\n",
    "                         Program Version 6.1.1  -  RELEASE   -\n",
    "Program Version 6.1.1 - for x86_64_linux",
    "Program Version 6.1.1, authors: F. Neese, ...\n",
    "Program Version 6.1\n",
    "Program Version 16.10.2\n",
    "  Dmytro Bykov : pre 5.0 version of the SCF Hessian\n",
    " built with support for libXC version: 7.0.0\n",
    "no header at all\n",
    "",
]


def _corpus() -> list[tuple[str, str]]:
    """(label, text): every tracked text under tests/ and delfin/ that holds
    'Program Version', whole and as a window at each later header (a reader
    takes the first one, so a window makes the later ones count too)."""
    out = [(f"real {v}", p.read_text()) for v, p in _REAL.items()]
    out += [(f"form {i}", t) for i, t in enumerate(_FORMS)]
    for base in (ROOT / "tests", ROOT / "delfin"):
        for path in sorted(base.rglob("*")):
            if not path.is_file() or path.stat().st_size > 4_000_000:
                continue
            if path.suffix not in (".out", ".txt", ".py", ".md", ".json", ".log", ""):
                continue
            try:
                text = path.read_text(encoding="utf-8", errors="replace")
            except OSError:
                continue
            if "Program" not in text or "Version" not in text:
                continue
            label = str(path.relative_to(ROOT))
            if path == Path(__file__).resolve():
                continue  # this file spells the old patterns out
            out.append((label, text))
            for n, m in enumerate(re.finditer(r"Program\s+Version", text)):
                if n:
                    out.append((f"{label}@{m.start()}", text[m.start() - 40:m.start() + 200]))
    return out


CORPUS = _corpus()

#: The only texts in the tree where a reader answers otherwise than before,
#: each a text that is no ORCA header, with the new answer.
#: INVENTORY.md names "`Program Version 6`" in prose: the readers of
#: experience, qm_health and the run manifest took "6" from it; a version
#: is now read only with its minor number, so the first real header
#: further down ("6.1.1") is read. (The run manifest prefers ORCA's header
#: and keeps its generic pattern for a text that has none.)
DIVERGES = {
    ("tests/fixtures/lc1_synthetic/INVENTORY.md", "experience"): "6.1.1",
    ("tests/fixtures/lc1_synthetic/INVENTORY.md", "qm_health"): "6.1.1",
    ("tests/fixtures/lc1_synthetic/INVENTORY.md", "run_manifest"): "6.1.1",
}


def _want(label, reader, old):
    return DIVERGES.get((label, reader), old)
IDS = [label for label, _ in CORPUS]


def test_the_corpus_holds_the_real_headers_and_many_recorded_ones():
    assert len(CORPUS) > 150
    assert "Program Version 7.0.0  -  RELEASE   -" in _REAL["7.0.0"].read_text()
    assert "Program Version 6.1.1  -  RELEASE   -" in _REAL["6.1.1"].read_text()


# --------------------------------------------------------------- parity: header

@pytest.mark.parametrize("label, text", CORPUS, ids=IDS)
def test_every_header_reader_answers_as_before(label, text, monkeypatch):
    from delfin import qm_runtime
    from delfin.agent import run_rerun
    from delfin.orca_knowledge import experience
    from delfin.orca_read import _out_header_version
    from delfin.provenance_record import MISSING, _program_from_banner
    from delfin.qm_health import PROBES

    monkeypatch.setattr(qm_runtime, "orca_version_output", lambda *a, **k: text)
    assert qm_runtime.orca_version("/x/orca") == _old_qm_runtime(text), label
    assert run_rerun.engine_version(text) == _old_run_rerun(text), label
    assert _out_header_version(text) == _old_orca_read(text), label
    want = _old_provenance(text)
    assert _program_from_banner(text)["version"] == (MISSING if want is None else want), label
    assert experience._parse_out(text)["orca_version"] == _want(
        label, "experience", _old_group1(OLD_EXPERIENCE, text)), label
    said = PROBES["orca"]["version_re"].search(text)
    assert (said.group(1) if said else None) == _want(
        label, "qm_health", _old_group1(OLD_QM_HEALTH, text)), label


@pytest.mark.parametrize("label, text", CORPUS, ids=IDS)
def test_the_run_manifest_records_the_orca_version_as_before(label, text, monkeypatch):
    from delfin import qm_runtime
    from delfin.agent import run_manifest

    monkeypatch.setattr(run_manifest.shutil, "which",
                        lambda name: "/x/orca" if name == "orca" else None)
    monkeypatch.setattr(qm_runtime, "orca_version_output", lambda *a, **k: text)
    unresolved: list[str] = []
    got = run_manifest._environment(unresolved)["engines"]["orca"]["version"]
    assert got == _want(label, "run_manifest", _old_group1(OLD_RUN_MANIFEST, text)), label


def test_no_real_header_is_among_the_divergences():
    assert not any(label.startswith("real ") for label, _reader in DIVERGES)
    assert {label for label, _ in DIVERGES} <= set(IDS)


# ------------------------------------------------------- parity: installation name

_NAMES = [
    "orca_6_1_1_linux_x86-64_shared_openmpi418_avx2", "orca_7_0_0_linux_x86-64_shared_openmpi418_avx2",
    "orca_6_0_1", "orca_6_1_0", "orca-7.0.0", "ORCA6", "orca7", "orca", "orca_old_2025-09-02_115148",
    "opt", "orcaversion", "my_orca_6_1", "",
]


@pytest.mark.parametrize("name", _NAMES)
def test_every_install_name_reader_answers_as_before(name, monkeypatch, tmp_path):
    from delfin import orca_plot_menu, runtime_setup

    m = OLD_INSTALL_NAME.search(name)
    old = m.group(1).replace("_", ".").replace("-", ".") if m else ""
    assert V.install_name_version(name) == old
    d = tmp_path / (name or "noname")
    d.mkdir()
    (d / "orca").write_text("")
    assert runtime_setup.describe_orca_installation(str(d)) == (
        f"ORCA {old}" if old else f"ORCA ({d.name})")
    m7 = OLD_PLOT_MENU.search(d.name)
    want = None if not m7 else (orca_plot_menu.ORCA7_FINISH if int(m7.group(1)) >= 7
                                else orca_plot_menu.ORCA6_FINISH)
    if not any(OLD_PLOT_MENU.search(p) for p in d.resolve().parts[:-1]):
        assert orca_plot_menu._finish_from_path(str(d / "orca")) == want


def test_installations_sort_as_before(monkeypatch, tmp_path):
    from delfin import runtime_setup

    for key in ("DELFIN_ORCA_BASE", "ORCA_BINARY", "ORCA_PATH"):
        monkeypatch.delenv(key, raising=False)
    monkeypatch.setattr(runtime_setup.shutil, "which", lambda _n: None)
    monkeypatch.setattr(runtime_setup, "discover_system_tool_candidates", lambda *a, **k: [])
    for name in ("orca_6_0_1", "orca_7_0_0_linux", "orca_6_1_1", "orca_6_1_0", "orca"):
        (tmp_path / name).mkdir()
        (tmp_path / name / "orca").write_text("")
    got = [Path(p).name for p in runtime_setup.discover_orca_installations(search_roots=[tmp_path])]
    assert got == ["orca_7_0_0_linux", "orca_6_1_1", "orca_6_1_0", "orca_6_0_1", "orca"]


# -------------------------------------------------------------- the parser itself

@pytest.mark.parametrize("version, path", sorted(_REAL.items()))
def test_the_real_header_of_each_installed_orca_is_read(version, path):
    text = path.read_text()
    assert V.banner_text(text) == version
    assert V.banner_version(text) == tuple(int(x) for x in version.split("."))
    assert V.banner_version(text, patch_required=True) == V.banner_version(text)


@pytest.mark.parametrize("line, full, strict", [
    ("Program Version 6.0.1 -  RELEASE  -", (6, 0, 1), "6.0.1"),
    ("Program Version 6.1.0  -  RELEASE  -", (6, 1, 0), "6.1.0"),
    ("Program Version 6.1.1  -  RELEASE   -", (6, 1, 1), "6.1.1"),
    ("Program Version 7.0.0  -  RELEASE   -", (7, 0, 0), "7.0.0"),
    ("Program Version 7.0.1", (7, 0, 1), "7.0.1"),
    ("Program Version 16.10.2", (16, 10, 2), "16.10.2"),
    ("Program Version 6.1", (6, 1, 0), ""),
    ("Program Version 6", None, ""),
    ("libXC version: 7.0.0", None, ""),
    ("", None, ""),
])
def test_the_parser_keeps_major_minor_and_patch(line, full, strict):
    """Mutants killed here: a dropped patch level ((6, 1) or "6.1"), a major
    read as one digit (16 -> 1 or 6), minor and patch swapped, a parser that
    takes any 'version' word (libXC's), and a patch that defaults silently
    where the caller requires one."""
    assert V.banner_version(line) == full
    assert V.banner_text(line, patch_required=True) == strict
    assert V.banner_version(line, patch_required=True) == (full if strict else None)


def test_the_first_header_counts():
    text = "Program Version 6.1.1  -  RELEASE   -\n...\nProgram Version 7.0.0\n"
    assert V.banner_version(text) == (6, 1, 1)


# --------------------------------------------------------------- the feature table

def test_the_feature_table_holds_only_the_gates_code_applied_before():
    assert set(V.FEATURES) == {"opi_output_reader", "orca7_vocabulary", "orca_plot_menu_7"}
    for row in V.FEATURES.values():
        assert row.what and row.source
        V.in_range("6.1.1", row.orca)  # every range parses


@pytest.mark.parametrize("name, version, holds", [
    ("orca7_vocabulary", (6, 1, 1), False),
    ("orca7_vocabulary", (7, 0, 0), True),
    ("orca7_vocabulary", "7.0.0", True),
    ("orca7_vocabulary", (7,), True),
    ("orca7_vocabulary", (6, 99, 99), False),
    ("opi_output_reader", (6, 1, 0), False),
    ("opi_output_reader", (6, 1, 1), True),
    ("opi_output_reader", (7, 0, 0), True),
    ("orca_plot_menu_7", (6,), False),
    ("orca_plot_menu_7", (7,), True),
    ("orca_plot_menu_7", (8,), True),
])
def test_a_feature_holds_from_its_version_on(name, version, holds):
    assert V.feature(name, version) is holds


def test_an_unknown_feature_is_an_error_not_a_no():
    with pytest.raises(KeyError):
        V.feature("orca7_vocabluary", (7, 0, 0))


def test_the_moved_gates_are_the_table_rows():
    from delfin import opi_compat, orca_knowledge

    assert orca_knowledge.REJECTED_BELOW == (7, 0, 0) == V.since("orca7_vocabulary")
    assert opi_compat.MIN_ORCA_VERSION == (6, 1, 1) == V.since("opi_output_reader")


@pytest.mark.parametrize("expr, version, holds", [
    (">=6.0", "6.1.1", True), (">=6.0", "5.0.4", False), (">=6.0,<7", "7.0.0", False),
    (">=6.0,<7", "6.1.1", True), ("==6.1.1", "6.1.1", True), (">6.1.1", "6.1.1", False),
    ("<=6.1", "6.1.0", True),
])
def test_a_version_range_reads_as_the_cards_read_it(expr, version, holds):
    from delfin.orca_knowledge.checks import applies

    assert V.in_range(version, expr) is holds
    assert applies({"applies": {"orca": expr}}, {"orca_version": version}) is holds


@pytest.mark.parametrize("expr, holds", [(">=6.0", True), (">=6.0,<7", False),
                                         ("<6.0", False), ("==6.1.1", False), (">5", True)])
def test_a_range_without_a_version_holds_only_without_an_upper_bound(expr, holds):
    from delfin.orca_knowledge.checks import applies

    assert V.holds_without_version(expr) is holds
    assert applies({"applies": {"orca": expr}}, {}) is holds


# ---------------------------------------------------------- the chosen binary

def _fake_orca(directory: Path, header: str) -> Path:
    directory.mkdir(parents=True)
    binary = directory / "orca"
    binary.write_text(f"#!/bin/sh\necho '{header}'\n")
    binary.chmod(0o755)
    return binary


def test_the_chosen_orca_comes_with_the_version_it_states(tmp_path, monkeypatch):
    """The directory is the one chosen_orca_base picks, unchanged; the
    version is the binary's own word, not its directory name."""
    from delfin import runtime_setup

    for key in ("DELFIN_ORCA_BASE", "ORCA_BINARY", "ORCA_PATH"):
        monkeypatch.delenv(key, raising=False)
    old = _fake_orca(tmp_path / "orca", "   Program Version 6.1.1  -  RELEASE   -")
    _fake_orca(tmp_path / "orca_7_0_0", "   Program Version 7.0.0  -  RELEASE   -")
    settings = {"local": {"orca_base": str(old.parent)}}
    base = runtime_setup.chosen_orca_base(settings, "local")
    assert base == str(old.parent)
    assert runtime_setup.chosen_orca_version(settings, "local") == (base, (6, 1, 1))
