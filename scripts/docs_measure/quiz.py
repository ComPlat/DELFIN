"""R2 / M2 / W2 / M3: a reader model answers a held-out bank from the docs only.

The reader never sees the code, the key or another reader's answers. It
gets the document text (and, by the bank's reader kind, may open a link of
that document or a section of the manual), answers, and a mechanical judge
compares each answer with the bank's code-derived key (``accept`` /
``reject`` regexes; M3: ``variants`` with the code's ``truth``).

Reader kinds (``bank["reader"]``):

* ``hop`` (R2) -- the base document in full; ``OPEN: <link>`` serves a
  Markdown file the document links, up to ``max_hops`` per question batch;
* ``toc`` (M2) -- the manual's table of contents; ``OPEN: <n>`` serves one
  section; one question per conversation, so "sections opened" is per item;
* ``doc`` (W2, M3) -- one document in full, no tools; M3 asks the same
  facts of every document in ``documents`` separately.

The bank (questions, keys, the reader's frame) is data passed in by path:
the hidden 80 % lives outside the repository and never reaches a prompt of
a builder, a PR or this tree.
"""
from __future__ import annotations

import json
import re
import statistics
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from . import links, llm, mdtext, webtext

#: ``A3: ...``, also behind a list number or bullet and in bold ("1. A1:",
#: "- **A2:**"): a reader that numbers its lines has still answered.
_ANS_RE = re.compile(r"^\s*(?:[-*]\s+|\d+[.)]\s+)?\**A(\d+)\**\s*[:.)\-]\**\s*(.*)$")
_OPEN_RE = re.compile(r"^\s*OPEN:\s*(.+?)\s*$", re.M)
SECTION_CAP = 12000


def document_text(root: Path, name: str) -> str:
    if name == "website":
        return "\n".join(t for _, _, t in webtext.site_texts(root))
    if name == "website:first_screen":
        return webtext.first_screen(root)
    return (root / name).read_text(encoding="utf-8", errors="replace")


def linked_files(root: Path, rel: str) -> dict[str, str]:
    """``{target as written: repository path}`` for the Markdown a doc links."""
    out: dict[str, str] = {}
    base = (root / rel).parent
    for _, target in links.links_of((root / rel).read_text(encoding="utf-8")):
        m = links._REPO_URL_RE.match(target)
        path = (m.group(1) or "") if m else ("" if target.startswith(("http", "#", "mailto"))
                                             else target.split("#", 1)[0])
        if not path:
            continue
        full = (root / path) if m else (base / path)
        if full.is_file() and full.suffix.lower() == ".md":
            out[target] = full.resolve().relative_to(root.resolve()).as_posix()
    return out


def manual_sections(text: str) -> list[tuple[str, str]]:
    """``(numbered title, text)`` for every heading of level 2-4 of the manual."""
    hs = [h for h in mdtext.headings(text) if 2 <= h.level <= 4]
    rows = text.splitlines()
    out = []
    for i, h in enumerate(hs):
        end = hs[i + 1].line - 1 if i + 1 < len(hs) else len(rows)
        out.append(("  " * (h.level - 2) + f"[{i + 1}] {h.title}",
                    "\n".join(rows[h.line - 1:end])[:SECTION_CAP]))
    return out


def parse_answers(text: str, n: int) -> list[tuple[str, str]]:
    """``[(answer, source)]`` for questions 1..n; a missing answer is ""."""
    found: dict[int, list[str]] = {}
    cur = None
    for line in text.splitlines():
        m = _ANS_RE.match(line)
        if m:
            cur = int(m.group(1))
            found[cur] = [m.group(2)]
        elif cur is not None and line.strip() and not _OPEN_RE.match(line):
            found[cur].append(line.strip())
    out = []
    for i in range(1, n + 1):
        a = " ".join(found.get(i, [])).strip()
        src = ""
        if "SOURCE:" in a:
            a, _, src = a.rpartition("SOURCE:")
            a = a.rstrip(" |")
        out.append((a.strip(), src.strip()))
    return out


_NOT_STATED_RE = re.compile(r"(?i)^\W*not stated\b")


def judge(item: dict, answer: str) -> bool:
    a = answer.strip()
    if not a or _NOT_STATED_RE.match(a):
        return False
    if any(re.search(r, a, re.I | re.S) for r in item.get("reject", [])):
        return False
    return any(re.search(r, a, re.I | re.S) for r in item["accept"])


def variant(item: dict, answer: str) -> str:
    """M3: the variant label an answer gives, "" for not stated or unknown."""
    a = answer.strip()
    if not a or _NOT_STATED_RE.match(a):
        return ""
    for label, rx in item["variants"].items():
        if re.search(rx, a, re.I | re.S):
            return label
    return "?"


def _questions(items: list[dict]) -> str:
    return "\n".join(f"{i}. {it['q']}" for i, it in enumerate(items, 1))


def _run_hop(root, bank, model, items, seed):
    frame = bank["frame"]
    doc = bank["documents"][0]
    allowed = linked_files(root, doc)
    msgs = [{"role": "system", "content": frame["system"]},
            {"role": "user", "content": f"DOCUMENT {doc}:\n\n{document_text(root, doc)}\n\n"
             f"QUESTIONS:\n{_questions(items)}\n\n{frame['instructions']}"}]
    budget = bank.get("max_hops", 1) * len(items)
    opened: list[str] = []
    text = ""
    for _ in range(budget + 1):
        text, _meta = model.chat(msgs, seed)
        msgs.append({"role": "assistant", "content": text})
        wants = _OPEN_RE.findall(text)
        if any(_ANS_RE.match(ln) for ln in text.splitlines()) or not wants:
            break
        served = []
        for w in wants:
            path = allowed.get(w) or (w if w in allowed.values() else "")
            if path and len(opened) < budget:
                opened.append(path)
                served.append(f"FILE {path}:\n\n{document_text(root, path)[:40000]}")
            else:
                served.append(f"{w}: not available (not a Markdown link of {doc}, "
                              "or the open budget is spent)")
        msgs.append({"role": "user", "content": "\n\n".join(served) + "\n\n" + frame["after_open"]})
    return [{"id": it["id"], "answer": a, "source": s, "correct": judge(it, a),
             "hops": int(bool(s) and doc not in s)}
            for it, (a, s) in zip(items, parse_answers(text, len(items)))], len(opened)


def _run_toc(root, bank, model, item, seed):
    frame = bank["frame"]
    secs = manual_sections(document_text(root, bank["documents"][0]))
    toc = "\n".join(t for t, _ in secs)
    msgs = [{"role": "system", "content": frame["system"]},
            {"role": "user", "content": f"TABLE OF CONTENTS:\n{toc}\n\nQUESTION: {item['q']}\n\n"
             + frame["instructions"]}]
    opened: list[int] = []
    text = ""
    for _ in range(bank.get("max_turns", 4)):
        text, _meta = model.chat(msgs, seed)
        msgs.append({"role": "assistant", "content": text})
        wants = [int(n) for w in _OPEN_RE.findall(text) for n in re.findall(r"\d+", w)]
        if "ANSWER:" in text or not wants:
            break
        served = []
        for n in wants[:3]:
            if 1 <= n <= len(secs) and len(opened) < bank.get("max_sections", 6):
                opened.append(n)
                served.append(secs[n - 1][1])
            else:
                served.append(f"[{n}] not available")
        msgs.append({"role": "user", "content": "\n\n".join(served) + "\n\n" + frame["after_open"]})
    answer = text.split("ANSWER:", 1)[1].strip() if "ANSWER:" in text else ""
    return {"id": item["id"], "answer": answer, "correct": judge(item, answer),
            "sections": len(opened)}


def _run_doc(root, bank, model, items, seed, doc):
    frame = bank["frame"]
    msgs = [{"role": "system", "content": frame["system"]},
            {"role": "user", "content": f"DOCUMENT:\n\n{document_text(root, doc)}\n\n"
             f"QUESTIONS:\n{_questions(items)}\n\n{frame['instructions']}"}]
    text, _meta = model.chat(msgs, seed)
    rows = []
    for it, (a, _s) in zip(items, parse_answers(text, len(items))):
        row = {"id": it["id"], "doc": doc, "answer": a}
        if "variants" in it:
            row["label"] = variant(it, a)
        else:
            row["correct"] = judge(it, a)
        rows.append(row)
    return rows


class Model:
    def __init__(self, provider: str, model: str, temperature: float):
        self.provider, self.model, self.temperature = provider, model, temperature
        self.served = ""
        self.requests = 0

    def chat(self, msgs, seed):
        text, meta = llm.chat(self.provider, self.model, msgs, seed=seed,
                              temperature=self.temperature)
        self.served = meta.get("served", self.model)
        self.requests += 1
        return text, meta


def _chunks(items, n):
    by_split: dict[str, list] = {}
    for it in items:
        by_split.setdefault(it["split"], []).append(it)
    return [part[i:i + n] for part in by_split.values() for i in range(0, len(part), n)]


def run(root: Path, bank: dict, model: Model, seeds: list[int], workers: int = 2,
        splits: tuple[str, ...] = ("dev", "hidden")) -> dict:
    """All raw rows of one bank for one model, every seed."""
    items = [it for it in bank["items"] if it["split"] in splits]
    jobs = []
    for seed in seeds:
        if bank["reader"] == "toc":
            jobs += [(seed, [it["id"]], lambda it=it, s=seed: [_run_toc(root, bank, model, it, s)])
                     for it in items]
        elif bank["reader"] == "hop":
            jobs += [(seed, [it["id"] for it in ch], lambda ch=ch, s=seed: _run_hop(root, bank, model, ch, s)[0])
                     for ch in _chunks(items, bank.get("batch", 6))]
        else:
            jobs += [(seed, [it["id"] for it in ch], lambda ch=ch, s=seed, d=d: _run_doc(root, bank, model, ch, s, d))
                     for d in bank["documents"] for ch in _chunks(items, bank.get("batch", 25))]

    def go(job):
        seed, ids, fn = job
        try:
            return [dict(r, seed=seed) for r in fn()]
        except Exception as exc:   # a failed call scores 0 and stays in the denominator
            return [{"seed": seed, "error": str(exc)[:200], "ids": ids}]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        rows = [r for out in pool.map(go, jobs) for r in out]
    return {"metric": bank["metric"], "provider": model.provider, "model": model.model,
            "served": model.served, "temperature": model.temperature, "seeds": seeds,
            "requests": model.requests, "rows": rows}


def _spread(values: list[float]) -> dict:
    return {"median": statistics.median(values) if values else None,
            "min": min(values) if values else None, "max": max(values) if values else None,
            "per_seed": values}


def aggregate(bank: dict, raw: dict) -> dict:
    """Per split: score per seed, median and spread; failed categories."""
    items = {it["id"]: it for it in bank["items"]}
    rows = [r for r in raw["rows"] if "id" in r]
    errors = sum(1 for r in raw["rows"] if "error" in r)
    out: dict = {"errors": errors}
    for split in ("dev", "hidden"):
        ids = [i for i, it in items.items() if it["split"] == split]
        if not ids:
            continue
        if bank["metric"] == "M3":
            per_seed = []
            for seed in raw["seeds"]:
                n = 0
                for i in ids:
                    labels = {r["label"] for r in rows if r["id"] == i and r["seed"] == seed
                              and r["label"] not in ("", "?")}
                    n += len(labels) >= 2
                per_seed.append(n)
            out[split] = {"contradictions": _spread(per_seed), "facts": len(ids)}
            continue
        per_seed, extra, cats = [], [], {}
        for seed in raw["seeds"]:
            got = [r for r in rows if r["seed"] == seed and r["id"] in ids]
            per_seed.append(sum(r["correct"] for r in got))
            key = "sections" if bank["reader"] == "toc" else "hops"
            if bank["reader"] in ("toc", "hop"):
                extra.append(sum(r.get(key, 0) for r in got))
            for r in got:
                if not r["correct"]:
                    c = items[r["id"]].get("category", "-")
                    cats[c] = cats.get(c, 0) + 1
        out[split] = {"correct": _spread(per_seed), "items": len(ids), "failed_by_category": cats}
        if extra:
            out[split]["sections_opened" if bank["reader"] == "toc" else "hops"] = _spread(extra)
    return out


def load(path: str) -> dict:
    return json.loads(Path(path).read_text(encoding="utf-8"))
