"""The redaction keeps the notation science is written in.

Measured 2026-12-08 on the third review of the public-search package:
``search_sources.public_query`` removed the SHAPES of private text, and
standard notation has several of those shapes. A method/basis pair is a
``dir/file`` (``B3LYP/6-31G(d) geometry optimization`` went out as
``) geometry optimization``, ``PBE0/def2-TZVP`` as nothing at all), a program
and its version are a spaced identifier (``ORCA 6`` -> ``""``), a nuclide, a
cluster or a benchmark set is an identifier (``13C``, ``Au55``, ``S22``), a
module path is a host (``ase.io.read`` -> ``.read``), and a packaging file is
a file on somebody's disk (``setup.py``).

Two tables, read together. ``_SCIENCE`` is realistic questions with the words
that must reach a search engine; ``_PRIVATE`` is the shapes that must still
not, including the identifier shapes that sit next to the new exemptions
(``AB12-3``, ``CS12``, ``AU55``, ``Ni4471``, ``work/DX4471``). Both are spelled
out rather than derived from the product's tables, so neither can move with
the code it checks.

The last test is the fallback note of ``web_search``: it compared the text
that answered with the question instead of with the text that was sent, so
any redaction -- or a double space -- produced "Nothing matched the whole
query" for a search whose first, whole attempt had answered.
"""

from __future__ import annotations

import json
import socket
import urllib.parse

import pytest

from delfin.agent import search_sources as ss
from delfin.agent import web_tools as w

#: ``(question, words that must survive, each as a whole token)``.
_SCIENCE = [
    # a method and its basis set, and other slash-written science
    ("B3LYP/6-31G(d) geometry optimization", ("B3LYP/6-31G(d)", "geometry")),
    ("PBE0/def2-TZVP", ("PBE0/def2-TZVP",)),
    ("M06-2X/def2-TZVP barrier heights", ("M06-2X/def2-TZVP",)),
    ("B3LYP/6-31G(d)//PBE0/def2-TZVP energies",
     ("B3LYP/6-31G(d)//PBE0/def2-TZVP",)),
    ("MeOH/H2O mixture density", ("MeOH/H2O",)),
    ("N2/O2 separation membrane", ("N2/O2",)),
    ("HOMO/LUMO gap of pentacene", ("HOMO/LUMO",)),
    ("TCP/IP port for the license server", ("TCP/IP",)),
    ("SPC/E water model", ("SPC/E",)),
    ("energy in kcal/mol", ("kcal/mol",)),
    # auxiliary basis sets
    ("def2/J auxiliary basis", ("def2/J",)),
    ("cc-pVTZ/C auxiliary basis for RI-MP2", ("cc-pVTZ/C",)),
    ("def2-TZVP/C or def2/JK for RIJK", ("def2-TZVP/C", "def2/JK")),
    # a program, a standard or a technique with its version, year or quantity
    ("ORCA 6 TDDFT nroots", ("ORCA", "6", "TDDFT", "nroots")),
    ("VASP 6 install", ("VASP", "6")),
    ("CUDA 12 support for GPU4PySCF", ("CUDA", "12")),
    ("GCC 13 flags for xtb", ("GCC", "13")),
    ("PEP 8 line length", ("PEP", "8")),
    ("ISO 8601 date format", ("ISO", "8601")),
    ("CODATA 2018 constants", ("CODATA", "2018")),
    ("NMR 400 MHz spectrum", ("NMR", "400", "MHz")),
    ("MD 300 K equilibration", ("MD", "300", "K")),
    ("UV 254 nm lamp", ("UV", "254", "nm")),
    # nuclides and clusters
    ("13C NMR chemical shifts", ("13C",)),
    ("15N labelling", ("15N",)),
    ("57Fe Mossbauer isomer shift", ("57Fe",)),
    ("195Pt NMR shielding", ("195Pt",)),
    ("Au55 cluster", ("Au55",)),
    ("Pt13 cluster magnetism", ("Pt13",)),
    ("Mn12 single molecule magnet", ("Mn12",)),
    ("CdSe13 cluster band gap", ("CdSe13",)),
    ("compound 13C labelling", ("13C",)),
    # benchmark sets, force fields, enzymes and materials
    ("S22 benchmark", ("S22",)),
    ("GW100 set", ("GW100",)),
    ("X23 lattice energies", ("X23",)),
    ("S30L benchmark", ("S30L",)),
    ("MOR41 reaction energies", ("MOR41",)),
    ("ROST61", ("ROST61",)),
    ("OE62 dataset", ("OE62",)),
    ("GDB-17 database", ("GDB-17",)),
    ("MMFF94 force field", ("MMFF94",)),
    ("P450 enzyme mechanism", ("P450",)),
    ("ZIF-90 MOF", ("ZIF-90",)),
    # module paths and public file names
    ("ase.io.read usage", ("ase.io.read",)),
    ("scipy.io loadmat", ("scipy.io",)),
    ("pymatgen.io vasp", ("pymatgen.io",)),
    ("setup.py install fails", ("setup.py",)),
    ("pyproject.toml build backend", ("pyproject.toml",)),
    ("requirements.txt pin a version", ("requirements.txt",)),
    ("__init__.py import order", ("__init__.py",)),
    ("environment.yml conda", ("environment.yml",)),
]


@pytest.mark.parametrize("question, must_keep", _SCIENCE,
                         ids=[q for q, _ in _SCIENCE])
def test_the_science_reaches_the_search(question, must_keep):
    """RED on 301142e3c for every row but the three auxiliary-basis rows,
    which the ``is_science_word`` guard kept there and the path rule keeps
    now: they are the controls that the new rule did not take them out.
    """
    words = ss.public_query(question).split()
    missing = [word for word in must_keep if word not in words]
    assert not missing, (question, missing, words)


#: ``(question, fragments that must not survive)``. The shapes that stay
#: removed next to each exemption above: an identifier with a numbered part, a
#: spaced code, a code after a label, a path with a private part, a host that
#: only starts like a library, a project file behind a directory, two symbols
#: written in capitals, a symbol in the wrong case, a four-digit count, a
#: nuclide with an impossible mass number, and a sub-batch letter.
_PRIVATE = [
    ("sample DX-4471 failed", ("DX-4471",)),
    ("AB12-3 failed to converge", ("AB12-3",)),
    ("DX-4471-02 failed", ("DX-4471-02",)),
    ("DX 4471 failed", ("DX", "4471")),
    ("DX 4471 A failed", ("DX", "4471")),
    ("batch 7 failed", ("7",)),
    ("work/DX4471 failed", ("work/DX4471", "DX4471")),
    ("data/run1 failed", ("data/run1", "run1")),
    ("alice_project/notes failed", ("alice_project",)),
    ("results/mol.xyz failed", ("results/mol.xyz", "mol.xyz")),
    ("data/results/output failed", ("data/results/output",)),
    ("v1.2/x failed", ("v1.2/x",)),
    ("home//alice/x failed", ("alice",)),
    ("the barrier in 10.1021/acs.jctc.0c00123", ("10.1021",)),
    ("pandas.mycompany.com is down", ("mycompany",)),
    ("api.internal is down", ("api.internal",)),
    ("hpc01.university.edu refused", ("hpc01", "university")),
    ("alice/setup.py broken", ("alice",)),
    ("CS12 failed", ("CS12",)),
    ("BN123 failed", ("BN123",)),
    ("AU55 failed", ("AU55",)),
    ("Ni4471 failed", ("Ni4471",)),
    ("12b failed", ("12b",)),
    ("99B failed", ("99B",)),
]


@pytest.mark.parametrize("question, must_not", _PRIVATE,
                         ids=[q for q, _ in _PRIVATE])
def test_a_private_shape_next_to_the_notation_is_still_removed(question,
                                                               must_not):
    """GREEN on 301142e3c except ``AB12-3`` and ``DX-4471-02``, which the
    identifier shape did not reach there (the hyphen after the number ended
    the match). The rest pin that the exemptions did not open anything."""
    out = ss.public_query(question)
    leaked = [frag for frag in must_not if frag in out.split() or frag in out]
    assert not leaked, (question, leaked, out)


def test_a_machine_named_like_a_method_does_not_take_the_method(monkeypatch):
    """The ``is_science_word`` guard in ``_identity_hits``.

    The path rule keeps ``def2/J`` on its own now, so what reaches the guard
    is an account or a machine whose name IS a method. Failing input: a host
    called ``PBE0``. Without the guard the identity pass removes ``PBE0`` from
    ``PBE0/def2-TZVP`` and the question goes out as ``/def2-TZVP``.
    """
    monkeypatch.setattr(ss, "_identity", lambda: {"home": "/home/alice",
                                                  "account": "alice",
                                                  "host": "PBE0"})
    assert ss.public_query("PBE0/def2-TZVP energies") == "PBE0/def2-TZVP energies"


def test_a_composite_method_keeps_its_parts_and_a_directory_does_not():
    """``//`` passes only when every part names a method or basis set.

    Two ways to break it, one assertion each: every ``//`` read as a path
    loses the composite, and the per-part ``is_science_word`` check dropped
    lets ``foo//bar/baz`` through, which has the same separator and names
    nothing a search needs.
    """
    assert ss.public_query("B3LYP/6-31G(d)//PBE0/def2-TZVP") == (
        "B3LYP/6-31G(d)//PBE0/def2-TZVP")
    assert ss.public_query("foo//bar/baz failed") == "failed"


# -- the fallback note --------------------------------------------------------

_CHALLENGE = (b"<html><body>anomaly</body></html>", "text/html", 202)


@pytest.fixture
def _indexes(monkeypatch):
    """DuckDuckGo refuses; English Wikipedia answers one exact text.

    Returns a setter for that text. Every other source answers nothing, and
    every host resolves to a recorded public address (no DNS)."""
    def resolve(host, *args, **kwargs):
        return [(socket.AF_INET, socket.SOCK_STREAM, 6, "",
                 ("93.184.216.34", 443 if not args else args[0]))]

    monkeypatch.setattr(socket, "getaddrinfo", resolve)
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))
    monkeypatch.setenv("DELFIN_WEB_METASEARCH", "off")
    w._QUERY_CACHE.clear()
    ss._INDEX_CACHE.clear()
    ss.forget_stackexchange_pause()
    answers: dict[str, str] = {}

    def q(url, key):
        return urllib.parse.parse_qs(urllib.parse.urlparse(url).query).get(key, [""])[0]

    def fetch(url, timeout_s, want_status=False, headers=None):
        if "duckduckgo.com/html" in url:
            return _CHALLENGE
        if "api.duckduckgo.com" in url:
            return (b"{}", "application/json", 200)
        if "api.openalex.org" in url:
            return (b'{"results": []}', "application/json", 200)
        if "en.wikipedia.org" in url and q(url, "list") == "search":
            if q(url, "srsearch") == answers.get("text"):
                body = {"query": {"search": [{"title": "Electronic lab notebook",
                                              "snippet": "an ELN"}]}}
                return (json.dumps(body).encode(), "application/json", 200)
            return (b'{"query": {"search": []}}', "application/json", 200)
        if "wikipedia.org" in url and q(url, "list") == "search":
            return (b'{"query": {"search": []}}', "application/json", 200)
        if "wikipedia.org" in url:
            return (json.dumps([q(url, "search"), [], [], []]).encode(),
                    "application/json", 200)
        raise TimeoutError("not recorded: " + url)

    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    return answers


@pytest.mark.parametrize("question, sent", [
    ("Chemotion  ELN", "Chemotion ELN"),
    ("Chemotion ELN for sample DX-4471", "Chemotion ELN for sample"),
])
def test_an_answer_to_the_whole_sent_text_is_not_called_a_narrowing(
        _indexes, question, sent):
    """RED on 301142e3c: ``attempt != query`` compared the public text with
    the question, so the first attempt -- the whole text that was sent --
    counted as a narrowed one, and the note said nothing had matched.

    Failing input: a question whose public text differs from it only by a
    double space, and one with an identifier the redaction removed.
    """
    _indexes["text"] = sent
    out = w.web_search(question)
    assert out.get("results"), out
    assert "searched_for" not in out, out
    assert "Nothing matched" not in out.get("note", ""), out


@pytest.mark.parametrize("question,private", [
    ("files in projects/novartis xtb", "novartis"),
    ("SCF fails for data/aspirin", "aspirin"),
    ("the jobs in results/acme crashed", "acme"),
])
def test_a_folder_under_a_directory_word_is_a_path(question, private):
    """``X/Y`` with a place in a file tree in front is somebody's folder,
    however ordinary its words: the slash notation rule must not let a
    project or company name through as ``projects/novartis``."""
    assert private not in ss.public_query(question), ss.public_query(question)



# -- the final review's must-not cases (2026-12-08) ---------------------------

@pytest.mark.parametrize("question,private", [
    ("sample S123 in toluene", "S123"),
    ("compound C045 binding energy", "C045"),
    ("batch B12 purity", "B12"),
    ("measured P001 and P002", "P001"),
    ("sample Au55 yield", "Au55"),
    ("alice/thesis chapter on DFT", "alice"),
    ("hmax/ligands docking", "hmax"),
    ("BASF/oncology screening", "BASF"),
    ("DX 4471 K shows a phase change", "4471"),
    ("sample XYZ 4471 ppm", "4471"),
    ("API 1234 tablet dissolution", "1234"),
    ("jobs on jax.internal crashed", "jax.internal"),
    ("B3LYP/alice//PBE0/bob comparison", "alice"),
])
def test_a_private_shape_the_notation_rules_must_not_let_through(question, private):
    """Each of these reached every public source through one of the notation
    exemptions (a one-letter cluster, a two-word folder, a unit after a code,
    a code word before a number, a library-named host, one science part in a
    composite): measured at 73f6e890b by the final review."""
    sent = ss.public_query(question)
    assert private not in sent, (question, sent)


@pytest.mark.parametrize("question", [
    "BP86/def2-SVP/J single points",
    "wB97X-D/def2-TZVP benchmark",
    "M06-2X/6-31G* scan",
    "B3LYP/6-311+G(2d,p) frequencies",
    "AMBER ff14SB parameters",
    "OC20 dataset adsorption",
    "barrier in kJ/mol",
    "solubility in mg/mL",
    "compound 13C labelling",
])
def test_notation_the_allow_list_keeps(question):
    """Controls for the allow-list: every part of each is science."""
    assert ss.public_query(question) == question
