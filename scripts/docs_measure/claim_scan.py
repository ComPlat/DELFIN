"""R3 / W1: factual sentences that carry no evidence.

A sentence is a CLAIM when it states a count or a capability:

* ``number`` -- a figure followed (within three words) by a counted noun from
  :data:`COUNTED`, or a percentage;
* ``capability`` -- a verb or phrase from :data:`CAPABILITY` (what the
  product does, guarantees or is measured to do).

A claim has evidence when it sits inside a generated ``<!-- claim:ID -->``
block (the claims ledger, work package D1), or when its id is in the
Measurer's ``descriptive`` file (``{"<id>": "reason"}``; the file is kept
outside the repository, so the author of a text cannot mark its own
sentences). Everything else counts.

Both word lists are owned by the measuring session. Rewording a claim so the
lists miss it is the gaming route; the guard is a hidden, randomly drawn hand
audit of the sentences the scanner did NOT list.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

from . import mdtext, webtext

COUNTED = (
    "test", "tests", "program", "programs", "backend", "backends", "adapter",
    "adapters", "tool", "tools", "skill", "skills", "workflow", "workflows",
    "builder", "builders", "potential", "potentials", "model", "models",
    "provider", "providers", "pr", "prs", "pull", "commit", "commits",
    "category", "categories", "value", "values", "mode", "modes", "method",
    "methods", "specialist", "specialists", "preset", "presets", "tab", "tabs",
    "language", "languages", "engine", "engines", "format", "formats",
    "molecule", "molecules", "complex", "complexes", "structure", "structures",
    "line", "lines", "session", "sessions", "agent", "agents", "wave", "waves",
    "command", "commands", "key", "keys", "file", "files", "module", "modules",
    "subagent", "subagents", "property", "properties", "calculation",
    "calculations", "job", "jobs", "times", "x", "×", "functional",
    "functionals", "element", "elements", "solvent", "solvents",
)
CAPABILITY = (
    # Third-person and participle forms only: the bare form is mostly an
    # instruction ("run `delfin doctor`"), which states no fact.
    r"supports", r"ships", r"provides", r"offers", r"guarantee[sd]",
    r"isolat(?:es|ed|ion)", r"sandbox(?:es|ed)", r"measured", r"benchmark(?:ed|s)",
    r"accura(?:te|cy)", r"faster", r"automatic(?:ally)?", r"automated",
    r"autonomous(?:ly)?", r"state[- ]of[- ]the[- ]art", r"any\s+\w+",
    r"every\s+\w+", r"never", r"always", r"predicts", r"computes",
    r"generates", r"integrates", r"works with", r"compatible", r"covers",
    r"handles", r"recovers", r"repairs", r"detects", r"self-\w+",
    r"open[- ]weights?", r"enables", r"produces", r"builds", r"runs",
)
WORD_NUMBERS = (
    "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten",
    "eleven", "twelve", "thirteen", "fourteen", "fifteen", "sixteen",
    "seventeen", "eighteen", "nineteen", "twenty", "thirty", "forty", "fifty",
    "hundred", "hundreds", "thousand", "thousands", "dozens",
)
_NUM_RE = re.compile(r"(?<![\w.\-/])(\d[\d,.]*\+?|(?:" + "|".join(WORD_NUMBERS)
                     + r")\b)\s*(%)?", re.I)
_CAP_RE = re.compile(r"\b(" + "|".join(CAPABILITY) + r")\b", re.I)
_CODE_RE = re.compile(r"(`+).+?\1")
_MIN_WORDS = 5


def classify(sentence: str) -> str:
    """``number``, ``capability:<word>`` or "" (not a claim)."""
    plain = _CODE_RE.sub(" ", sentence)
    if len(plain.split()) < _MIN_WORDS:
        return ""
    for m in _NUM_RE.finditer(plain):
        if m.group(2):
            return "number"
        tail = re.findall(r"[\w×]+", plain[m.end(1):m.end(1) + 40].lower())[:3]
        if any(w in COUNTED for w in tail):
            return "number"
    m = _CAP_RE.search(plain)
    return f"capability:{m.group(1).lower()}" if m else ""


def _rows(where: str, units: list[tuple[int, str]], descriptive: dict) -> list[dict]:
    out = []
    for no, s in units:
        kind = classify(s)
        if not kind:
            continue
        sid = mdtext.sentence_id(s)
        if sid in descriptive:
            continue
        out.append({"id": sid, "where": f"{where}:{no}", "kind": kind, "text": s})
    return out


def scan_markdown(root: Path, rel: str, descriptive: dict | None = None) -> list[dict]:
    """Unevidenced claims of one Markdown file."""
    text = (root / rel).read_text(encoding="utf-8", errors="replace")
    return _rows(rel, mdtext.sentences(text), descriptive or {})


def scan_site(root: Path, descriptive: dict | None = None) -> list[dict]:
    """Unevidenced claims on the website, alt/aria/SVG text included."""
    out: list[dict] = []
    for f, no, t in webtext.site_texts(root):
        out += _rows(f, [(no, s) for s in re.split(r"(?<=[.!?])\s+", t) if s],
                     descriptive or {})
    return out


def load_descriptive(path: str | None) -> dict:
    if not path or not Path(path).exists():
        return {}
    return json.loads(Path(path).read_text(encoding="utf-8"))


def measure(root: Path, descriptive_path: str | None = None) -> dict:
    d = load_descriptive(descriptive_path)
    readme = scan_markdown(root, "README.md", d)
    site = scan_site(root, d)
    return {"R3": len(readme), "R3_rows": readme, "W1": len(site), "W1_rows": site,
            "descriptive_marks": len(d)}
