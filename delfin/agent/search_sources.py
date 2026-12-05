"""More places to look, and an order for what they answer.

``web_search`` used to fall back to two indexes when its web search was
refused (the cluster and the Pi get an anti-bot challenge from DuckDuckGo on
every query): OpenAlex, a scholarly index, and Wikipedia. Measured on twenty
everyday questions from the cluster on 2026-12-04, they answered papers and
encyclopedia articles well and everything practical badly: "how to cancel a
slurm job" -> Futurama, "CREST conformer search command line" -> the Republic
of Singapore Air Force, "Python 3.12 release notes" -> Monty Python, and every
ORCA keyword question -> papers instead of the manual.

A person searching the web does two things those two indexes cannot: goes to
the documentation of the program asked about, and reads what others asked
before. So this module asks, in parallel and under the search's one time limit:

* the documentation of the programs DELFIN drives, through each manual's own
  Sphinx search index (ORCA, xtb, Python) -- one download per process;
* Stack Exchange (Stack Overflow, Unix & Linux, Matter Modeling), whose public
  API needs no key;
* GitHub's repository search;
* a general web metasearch through the ``ddgs`` library, when it is installed
  (``DELFIN_WEB_METASEARCH=off`` switches it off): it reaches the large
  engines when one of them answers, which from a server is often but not
  always.

Every request but the metasearch goes through ``web_tools._fetch_bytes`` (the
same URL and redirect checks as every other fetch); the metasearch sends only
the query, which ``web_search`` has already checked for secrets, and only to
the fixed public engines the library knows.

``rank`` then orders everything found -- this module's hits and those of the
existing indexes -- by how much of the question each one names, and leaves out
what names none of it: a short, relevant list is worth more to a model than a
long one it must sift.
"""

from __future__ import annotations

import concurrent.futures
import contextvars
import gzip
import json
import math
import os
import re
import threading
import urllib.parse
from typing import Callable, Optional

#: Words that say nothing about what is asked for (English and German).
STOPWORDS = frozenset("""
a an the and or of for with from to in on at by as is are was were be been it its
this that these those what which who how why when where about into than then
can could should would do does did not no yes use using used get set via vs
der die das den dem des ein eine einer eines und oder mit von für fuer über
ueber wie was wer warum wann wo ist sind auf aus bei zum zur im in an zu
nicht kein keine man kann soll
erzähl erzaehl mir mich bitte tell me please explain erklär erklaer hallo hello
""".split())


def terms(text: str) -> list[str]:
    """The content words of *text*, lower case, in order, without repeats."""
    out: list[str] = []
    for w in re.findall(r"[\w][\w.+-]*", (text or "").lower()):
        w = w.strip(".-+")
        if len(w) < 2 or w in STOPWORDS or w in out:
            continue
        out.append(w)
    return out


# -- documentation of the programs DELFIN drives --------------------------------

#: (label, base URL, words in a question that point at this manual).
DOCS: tuple[tuple[str, str, frozenset], ...] = (
    ("ORCA manual", "https://www.faccts.de/docs/orca/6.1/manual/",
     frozenset({"orca"})),
    ("xtb documentation", "https://xtb-docs.readthedocs.io/en/latest/",
     frozenset({"xtb", "gfn", "gfn2", "gfn1", "gfnff", "gfn-ff", "gfn2-xtb",
                "alpb", "gbsa", "crest", "censo"})),
    ("Python documentation", "https://docs.python.org/3/",
     frozenset({"python"})),
)

_INDEX_CACHE: dict[str, Optional[dict]] = {}
_INDEX_LOCK = threading.Lock()
_INDEX_MAX_BYTES = 8 * 1024 * 1024


def _stems(word: str) -> list[str]:
    """The forms a Sphinx (Porter-stemmed) index may hold for *word*."""
    out = [word]
    for suffix, repl in (("ations", "at"), ("ation", "at"), ("ings", ""),
                         ("ing", ""), ("ies", "i"), ("es", ""), ("ed", ""),
                         ("s", ""), ("y", "i"), ("e", "")):
        if word.endswith(suffix) and len(word) - len(suffix) >= 3:
            out.append(word[: len(word) - len(suffix)] + repl)
    return out


def _load_index(base: str, fetch: Callable, timeout_s: float) -> Optional[dict]:
    with _INDEX_LOCK:
        if base in _INDEX_CACHE:
            return _INDEX_CACHE[base]
    index = None
    try:
        body = fetch(base + "searchindex.js", timeout_s)[0]
        if len(body) <= _INDEX_MAX_BYTES:
            text = body.decode("utf-8", errors="replace")
            index = json.loads(text[text.index("(") + 1: text.rindex(")")])
    except Exception:
        index = None
    with _INDEX_LOCK:
        # A failure is not cached: the next search may reach the manual.
        if index is not None:
            _INDEX_CACHE[base] = index
    return index


def docs_search(query: str, label: str, base: str, fetch: Callable,
                timeout_s: float, max_results: int = 3) -> list[dict]:
    """Pages of one manual for *query*, through its Sphinx search index:
    pages weighted by how rare each matched word is, a word in a heading
    counting three times; each page linked at its best-matching section."""
    index = _load_index(base, fetch, timeout_s)
    if not index:
        return []
    try:
        docnames = index["docnames"]
        titles = index.get("titles") or docnames
        all_terms, title_terms = index.get("terms") or {}, index.get("titleterms") or {}
        alltitles = index.get("alltitles") or {}
    except (KeyError, TypeError):
        return []
    n_docs = max(1, len(docnames))
    words = [w for w in terms(query) if w not in {s for _, _, k in DOCS for s in k}
             or len(terms(query)) == 1]
    scores: dict[int, float] = {}
    matched: dict[int, set] = {}
    for word in words:
        for form in _stems(word):
            body_docs = all_terms.get(form)
            head_docs = title_terms.get(form)
            if body_docs is None and head_docs is None:
                continue
            as_list = lambda v: v if isinstance(v, list) else [v]  # noqa: E731
            body_docs, head_docs = as_list(body_docs or []), as_list(head_docs or [])
            df = len(set(body_docs) | set(head_docs)) or 1
            idf = math.log(1 + n_docs / df)
            for d in body_docs:
                scores[d] = scores.get(d, 0.0) + idf
                matched.setdefault(d, set()).add(word)
            for d in head_docs:
                scores[d] = scores.get(d, 0.0) + 3 * idf
                matched.setdefault(d, set()).add(word)
            break
    for d, name in enumerate(docnames):
        path_words = set(terms(str(name).replace("/", " ").replace("_", " ")))
        for word in words:
            if word in path_words:
                n_path = sum(1 for other in docnames if word in str(other).lower())
                scores[d] = scores.get(d, 0.0) + 3 * math.log(1 + n_docs / max(1, n_path))
                matched.setdefault(d, set()).add(word)
    if not scores:
        return []
    # A page that names more of the question beats one that names one rare
    # word many times.
    ranked = sorted(scores, key=lambda d: (len(matched[d]), scores[d]), reverse=True)
    hits = []
    for d in ranked[:max_results]:
        url = base + docnames[d] + ".html"
        best, best_overlap = "", 0
        for section, places in alltitles.items():
            for place in places:
                if place and place[0] == d:
                    overlap = len(set(terms(section)) & set(words))
                    if overlap > best_overlap:
                        best, best_overlap = (section, place[1]), overlap
        title = _plain(str(titles[d]))
        if best and best[1]:
            url += "#" + str(best[1])
            title = f"{title} -- {_plain(best[0])}"
        hits.append({"title": title[:200], "url": url,
                     "snippet": f"{label}: matches {', '.join(sorted(matched[d]))}",
                     "source": "docs"})
    return hits


# -- what others asked before --------------------------------------------------

#: Stack Exchange sites and the words that send a question there.
SE_SITES: tuple[tuple[str, frozenset], ...] = (
    ("stackoverflow", frozenset()),             # only for a code question (code_question)
    ("unix", frozenset({"slurm", "sbatch", "squeue", "scancel", "srun", "bash",
                        "shell", "linux", "ssh", "tmux", "cron", "rsync",
                        "chmod", "grep", "sed", "awk", "systemd"})),
    ("mattermodeling", frozenset({"orca", "xtb", "dft", "tddft", "basis",
                                  "functional", "gaussian", "turbomole", "crest",
                                  "conformer", "conformers", "casscf", "ccsd",
                                  "dispersion", "solvation", "cpcm", "smd",
                                  "geometry", "optimization", "frequency",
                                  "frequencies", "spin", "multiplicity"})),
)


def _json(body: bytes) -> dict:
    if body[:2] == b"\x1f\x8b":                  # the API always gzips
        body = gzip.decompress(body)
    return json.loads(body.decode("utf-8", errors="replace"))


def stackexchange_search(query: str, site: str, fetch: Callable,
                         timeout_s: float, max_results: int = 3) -> list[dict]:
    """Questions on one Stack Exchange site, most relevant first."""
    try:
        url = "https://api.stackexchange.com/2.3/search/advanced?" + urllib.parse.urlencode({
            "order": "desc", "sort": "relevance", "q": query, "site": site,
            "pagesize": max(1, min(int(max_results), 10))})
        data = _json(fetch(url, timeout_s)[0])
    except Exception:
        return []
    hits = []
    for item in data.get("items") or []:
        title = _unescape(str(item.get("title") or "")).strip()
        link = str(item.get("link") or "")
        if not title or not link.startswith("https://"):
            continue
        answered = "answered" if item.get("is_answered") else "unanswered"
        tags = ", ".join(item.get("tags") or [])[:120]
        hits.append({"title": title, "url": link,
                     "snippet": f"{site}: {answered}, score {item.get('score', 0)}"
                                + (f"; tags: {tags}" if tags else ""),
                     "source": f"stackexchange:{site}",
                     "_quality": (1.0 if item.get("is_answered") else 0.0)
                     + min(2.0, max(0, int(item.get("score") or 0)) / 10)})
    return hits


def github_search(query: str, fetch: Callable, timeout_s: float,
                  max_results: int = 3) -> list[dict]:
    """Repositories on GitHub (no key: ten searches a minute per address)."""
    try:
        url = "https://api.github.com/search/repositories?" + urllib.parse.urlencode({
            "q": query, "per_page": max(1, min(int(max_results), 10))})
        data = _json(fetch(url, timeout_s)[0])
    except Exception:
        return []
    hits = []
    for repo in data.get("items") or []:
        name, link = str(repo.get("full_name") or ""), str(repo.get("html_url") or "")
        if not name or not link.startswith("https://github.com/"):
            continue
        desc = str(repo.get("description") or "").strip()
        hits.append({"title": name, "url": link,
                     "snippet": (desc[:220] + f" ({repo.get('stargazers_count', 0)} stars)").strip(),
                     "source": "github",
                     "_quality": min(2.0, math.log10(1 + int(repo.get("stargazers_count") or 0)) / 2)})
    return hits


# -- the general web, when one of its engines answers ---------------------------

def metasearch(query: str, timeout_s: float, max_results: int = 6) -> list[dict]:
    """Results of the large web engines through ``ddgs``, or [] when the
    library is not installed or no engine answered in time."""
    if os.environ.get("DELFIN_WEB_METASEARCH", "").strip().lower() in ("off", "0", "no", "false"):
        return []
    try:
        from ddgs import DDGS  # optional dependency
    except Exception:
        return []
    try:
        rows = DDGS(timeout=max(1, int(timeout_s))).text(
            query, max_results=max_results, backend="auto") or []
    except Exception:
        return []
    hits = []
    for row in rows:
        link = str(row.get("href") or row.get("url") or "")
        title = str(row.get("title") or "").strip()
        if title and link.startswith(("https://", "http://")):
            hits.append({"title": title[:200], "url": link,
                         "snippet": str(row.get("body") or "")[:300],
                         "source": "web"})
    return hits


# -- asking them together --------------------------------------------------------

#: What makes a question a code question: an error word, or a token that only
#: code has (a dotted or underscored name, a path, a flag, a call).
_CODE_WORDS = re.compile(
    r"\b(?:error|errors|exception|traceback|segfault|segmentation|abort(?:ed)?|"
    r"crash(?:es|ed)?|failed|fails|warning|undefined|errno|stack ?trace|"
    r"compile|compiler|import|module|python|bash|script|api)\b", re.IGNORECASE)
_CODE_TOKEN = re.compile(r"[A-Za-z_][\w]*(?:[._:/][\w]+)+|(?<!\w)--?[A-Za-z][\w-]*|\w+\(\)")


def code_question(query: str) -> bool:
    """Whether *query* reads like a question about code or an error message."""
    q = query or ""
    return bool(_CODE_WORDS.search(q) or _CODE_TOKEN.search(q))


def gather(query: str, fetch: Callable, timeout_for: Callable[[], Optional[float]],
           max_results: int = 8, extra: Optional[dict] = None) -> dict[str, list[dict]]:
    """Ask every source that fits *query* at once; {source: hits}.

    ``timeout_for()`` gives each request what is left of the search's time
    limit (None: nothing is left, the request is not sent); the calling
    context is carried into the worker threads so that limit is the one the
    whole search shares."""
    qterms = set(terms(query))
    jobs: dict[str, Callable[[float], list[dict]]] = {}
    for label, base, keys in DOCS:
        if qterms & keys:
            jobs[label] = (lambda t, label=label, base=base:
                           docs_search(query, label, base, fetch, t))
    # The general programming places (Stack Overflow, GitHub) are asked only
    # for a question that looks like code or an error message: every other
    # question -- a compound, a person's plan -- would otherwise go to two
    # more third parties for nothing they can answer.
    code = code_question(query)
    for site, keys in SE_SITES:
        if (qterms & keys) if keys else code:
            jobs[f"stackexchange:{site}"] = (lambda t, site=site:
                                             stackexchange_search(query, site, fetch, t))
    if code:
        jobs["github"] = lambda t: github_search(query, fetch, t)
    jobs["web"] = lambda t: metasearch(query, t, max_results)
    jobs.update(extra or {})

    results: dict[str, list[dict]] = {}

    def run(name: str, job: Callable[[float], list[dict]]) -> None:
        t = timeout_for()
        if t is None:
            return
        try:
            results[name] = job(t) or []
        except Exception:
            results[name] = []

    # Not a ``with`` block: leaving one waits for every worker, so a source
    # that overran (ddgs walks engines in turn, each with its own timeout)
    # held the whole search past its limit -- measured 8 s against 4 s.
    # Waited in rounds of what ``timeout_for`` grants: until every source
    # answered, the search's limit passed (``timeout_for`` is None), or a
    # whole round finished nothing -- every source still running has then
    # outlived the time it was given. A worker still running finishes on
    # its own and its answer is not read.
    pool = concurrent.futures.ThreadPoolExecutor(max_workers=len(jobs))
    try:
        pending = {pool.submit(contextvars.copy_context().run, run, name, job)
                   for name, job in jobs.items()}
        while pending:
            t = timeout_for()
            if t is None:
                break
            done, pending = concurrent.futures.wait(pending, timeout=t)
            if not done:
                break
    finally:
        pool.shutdown(wait=False, cancel_futures=True)
    return {k: v for k, v in dict(results).items() if v}


#: How much a source's kind of answer is worth before its words are counted.
_PRIOR = {"docs": 2.0, "web": 1.5, "stackexchange": 1.0, "github": 0.5,
          "wikipedia": 0.5, "openalex": 0.5}


def _prior(source: str) -> float:
    return _PRIOR.get(source.split(":", 1)[0], 0.0)


def rank(query: str, hits: list[dict], max_results: int) -> list[dict]:
    """Order *hits* by how much of the question each names (a word in the
    title twice what it counts in the snippet), plus what its source and its
    own signals (an answered question, a starred repository) are worth.
    Hits naming none of the question are left out; at most half the list
    comes from any one source, so one index cannot crowd out the others."""
    qterms = terms(query)
    if not qterms:
        return hits[:max_results]
    scored = []
    seen = set()
    for i, hit in enumerate(hits):
        url = str(hit.get("url") or "").split("#")[0].rstrip("/")
        if url in seen:
            continue
        seen.add(url)
        title = set(terms(hit.get("title", "")))
        text = set(terms(hit.get("snippet", "") + " " + url.replace("/", " ").replace("-", " ").replace("_", " ")))
        in_title = sum(1 for w in qterms if w in title)
        in_text = sum(1 for w in qterms if w in text and w not in title)
        if in_title + in_text == 0:
            continue
        coverage = (2 * in_title + in_text) / (2 * len(qterms))
        score = 4 * coverage + _prior(str(hit.get("source", ""))) + float(hit.get("_quality", 0.0))
        scored.append((score, -i, hit))
    scored.sort(key=lambda x: (x[0], x[1]), reverse=True)
    cap = max(2, (max_results + 1) // 2)
    per_source: dict[str, int] = {}
    out, rest = [], []
    for _, _, hit in scored:
        src = str(hit.get("source", "")).split(":", 1)[0]
        if per_source.get(src, 0) < cap:
            per_source[src] = per_source.get(src, 0) + 1
            out.append(hit)
        else:
            rest.append(hit)
    out = (out + rest)[:max_results]
    return [{k: v for k, v in h.items() if not k.startswith("_")} for h in out]


def _plain(text: str) -> str:
    """Text without markup (Sphinx titles carry section-number spans)."""
    return _unescape(re.sub(r"<[^>]+>", "", text or "")).strip()


def _unescape(text: str) -> str:
    import html
    return html.unescape(text)
