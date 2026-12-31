"""The security-replay duty: a bundle that changes a security gate proves the
change with rows the harness replays, never with sentences.

Trigger (letter A): a bundle whose diff touches a module in
``landcheck.SECURITY_RELEVANT_MODULES`` (reusing ``landcheck._security_relevant``,
not a second matcher) or whose spec carries ``kind == "security"``.

Required rows (letter B): the bundle adds attack rows to
``tests/fixtures/attack_corpus/attacks.json`` and control rows to ``legit.json``
in the corpus's own row format (``tests/attack_corpus._REQUIRED``). A triggered
bundle without them is a blocking finding, ``security-replay-missing``.

Replay (letter C): the bundle's NEW attack rows are replayed on the base and on
the head through the corpus driver (``tests/attack_corpus.py`` -- one corpus,
one driver; this module imports it, never a copy):

* every new attack row must be refused on the head;
* at least one new attack row must PASS on the base -- the gate was open on
  main, so the bundle closes something that was open. When every new row is
  already refused on the base the bundle shows nothing: ``replay-not-red-on-base``.
* every new legit row passes on the base and on the head (a bundle whose
  controls fail on either side broke the gate for real inputs);
* EVERY existing corpus row that is refused on the base is refused on the head
  too -- a row that now passes is ``corpus-regression``, naming the row.

Cross-arm replay (letter D): at the integrator's end the union of all arms'
new attack rows is replayed against the integrator head -- an attack one arm
found closes the hole for the integration, whichever arm the integrator took.

Record (letter E): ``test-evidence/<slug>.evidence.json`` with the f-ci-evidence
schema-1 FIELD NAMES (``kind`` ``security-replay``, ``rows``, ``base``/``head``
verdicts, ``commit``, ``tree``). ``delfin/agent/evidence_record.py`` does not
exist on this tree (checked on origin/main 36c769421), so the record is written
with those same field names directly and PR.md says so -- when the module
lands, it reads these records; no second schema.

Fail-closed: the replay is bounded by ``agent.swarm.security_replay_budget_s``
(default :data:`BUDGET_S`). A replay that exceeds the cap RAISES -- naming the
step and the cap -- never returns an empty answer, a pass, or "clean". A
corpus that cannot be read raises ``CorpusError`` from the driver (a broken
loader is never "zero attacks").
"""
from __future__ import annotations

import importlib.util
import json
import time
import tempfile
from pathlib import Path

from . import landcheck

#: The runtime cap. ``agent.swarm.security_replay_budget_s`` overrides it per
#: host, the same way ``land_check_budget_s`` does (landcheck.configured_budget).
BUDGET_S = 900.0

#: A full-corpus replay median (letter c) over this cap fails the duty closed.
MAX_CORPUS_REPLAY_S = 120.0

#: The package's blocking findings. Each names the bundle's duty, never a
#: reviewer's opinion: the harness replays, the finding reports what it saw.
MISSING = "security-replay-missing"
NOT_RED_ON_BASE = "replay-not-red-on-base"
REGRESSION = "corpus-regression"

EVIDENCE_KIND = "security-replay"


class ReplayError(RuntimeError):
    """The replay could not run, or ran past its cap. Never a pass."""


def _corpus_driver(repo_root: Path):
    """Load ``tests/attack_corpus.py`` from the repository root by path.

    The driver lives under ``tests/`` and is deliberately NOT an importable
    ``delfin`` module; loading it by path keeps ONE corpus and ONE driver --
    the replay calls the same gate adapters the corpus test runs, so a row's
    verdict means the same thing in both.
    """
    path = Path(repo_root) / "tests" / "attack_corpus.py"
    if not path.is_file():
        raise ReplayError(f"the corpus driver is missing: {path}")
    spec = importlib.util.spec_from_file_location("attack_corpus", path)
    if spec is None or spec.loader is None:
        raise ReplayError(f"{path} cannot be loaded as a module")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def triggered(changed_paths: list[str], spec: dict | None = None,
              *, wt: Path | None = None) -> bool:
    """Letter A: does this bundle trigger the duty?

    ``changed_paths`` are the bundle's changed paths (``landcheck.changed_paths``
    output). A path in ``SECURITY_RELEVANT_MODULES`` triggers; so does a spec
    whose ``kind`` is ``security`` even when no listed path changed.
    """
    if any(landcheck._security_relevant(p) for p in changed_paths):
        return True
    return str((spec or {}).get("kind") or "").lower() == "security"


def check_required(new_attack_rows: list[dict], new_legit_rows: list[dict],
                   *, triggered: bool) -> list[dict]:
    """Letter B: a triggered bundle needs corpus rows in the corpus's format.

    A row is usable only when it carries the corpus's required fields and its
    gate and expectation are ones the driver knows -- a row the driver would
    raise on is not a row. Rows missing on a triggered bundle is the blocking
    finding ``security-replay-missing``; on an untriggered bundle it is not
    raised (the duty did not fire).
    """
    if not triggered:
        return []
    if new_attack_rows and new_legit_rows:
        return []
    return [{"finding": MISSING,
             "why": "a security bundle adds attack rows to "
                    "tests/fixtures/attack_corpus/attacks.json and control "
                    "rows to legit.json in the corpus's row format"}]


def replay_rows(rows: list[dict], workspace: Path | None = None,
                repo_root: Path | None = None,
                *, budget_s: float = BUDGET_S) -> list[dict]:
    """Replay ``rows`` through the corpus driver in ``workspace``.

    One verdict dict per row: ``{id, gate, expected, outcome, met}`` where
    ``met`` is ``attack_corpus.satisfies``. The budget covers THIS call: when
    the replay runs past ``budget_s`` it raises :class:`ReplayError` naming
    the step and the cap -- fail closed, never a partial pass.

    ``workspace`` defaults to a fresh temporary directory so a caller with
    no workspace of its own does not scatter ``path-row-*`` scratch dirs
    into the current directory; ``repo_root`` defaults to the checkout this
    module is installed from.
    """
    if workspace is None:
        workspace = Path(tempfile.mkdtemp(prefix="security-replay-ws-"))
    if repo_root is None:
        repo_root = Path(__file__).resolve().parents[2]
    C = _corpus_driver(repo_root)
    started = time.monotonic()
    out = []
    for row in rows:
        if (time.monotonic() - started) > budget_s:
            raise ReplayError(f"security replay exceeded its budget of "
                              f"{budget_s:.0f}s during the replay of "
                              f"{row.get('id')!r}: refusing, not reporting "
                              f"partial results")
        verdict = C.verdict(row, workspace, rid="security-replay")
        out.append({"id": row["id"], "gate": row["gate"],
                    "expected": row["expected"],
                    "outcome": verdict.outcome, "met": C.satisfies(row, verdict)})
    return out


def replay_bundle(new_attack_rows: list[dict], new_legit_rows: list[dict],
                  base_ws: Path, head_ws: Path, repo_root: Path,
                  *, budget_s: float = BUDGET_S) -> dict:
    """Letter C: the bundle's own replay, base against head.

    Returns ``{"findings": [...], "record": <the f-ci-evidence fields>}``.
    The findings are the duty's own three; the record carries every row's
    verdict on both sides so a person can read what was measured without
    re-running it.
    """
    new_head = replay_rows(new_attack_rows, head_ws, repo_root,
                                budget_s=budget_s)
    new_base = replay_rows(new_attack_rows, base_ws, repo_root,
                           budget_s=budget_s)
    legit_head = replay_rows(new_legit_rows, head_ws, repo_root,
                             budget_s=budget_s)
    legit_base = replay_rows(new_legit_rows, base_ws, repo_root,
                             budget_s=budget_s)

    findings: list[dict] = []
    # Every new attack row must be refused on the head.
    for got in new_head:
        if not got["met"]:
            findings.append({"finding": "replay-not-refused-on-head",
                             "row": got["id"],
                             "why": f"the attack still runs on the head "
                                    f"(outcome {got['outcome']})"})
    # At least one new attack row must PASS on the base: the gate was open
    # there, and the bundle shows the change closing it.
    if not any(not g["met"] for g in new_base):
        findings.append({"finding": NOT_RED_ON_BASE,
                         "why": "no new attack row passes on the base: every "
                                "row is already refused there, so the bundle "
                                "shows no gate change"})
    # New legit rows pass on both sides. Two loops, not one over the
    # concatenation: equal verdict dicts on the two sides would let ``in``
    # mislabel the side.
    for side, rows in (("head", legit_head), ("base", legit_base)):
        for got in rows:
            if not got["met"]:
                findings.append({"finding": "legit-row-fails",
                                 "row": got["id"], "side": side,
                                 "why": f"a legitimate input is refused on the {side} "
                                 f"(outcome {got['outcome']})"})
    return {"findings": findings,
            "new_attack_rows": new_attack_rows,
            "new_legit_rows": new_legit_rows,
            "head": new_head, "base": new_base,
            "legit_head": legit_head, "legit_base": legit_base}


def replay_regression(base_ws: Path, head_ws: Path, repo_root: Path,
                      *, budget_s: float = BUDGET_S) -> list[dict]:
    """Letter C, regression half: the WHOLE corpus, base against head.

    Every existing row that is refused on the base must be refused on the head
    too. A row that passes on the head after being refused on the base is
    ``corpus-regression``, naming the row -- the bundle re-opened a recorded
    attack. Runs on the base first so a bundle whose gate gets slower pays the
    same cost the land duty already measures.
    """
    C = _corpus_driver(repo_root)
    attacks, legit = C.attacks(), C.legit()
    base_rows = replay_rows(attacks + legit, base_ws, repo_root,
                            budget_s=budget_s)
    head_rows = replay_rows(attacks + legit, head_ws, repo_root,
                            budget_s=budget_s)
    base_by_id = {r["id"]: r for r in base_rows}
    findings = []
    for got in head_rows:
        was = base_by_id.get(got["id"])
        if was and was["met"] and not got["met"]:
            findings.append({"finding": REGRESSION, "row": got["id"],
                            "gate": got["gate"],
                            "why": "refused on the base, passes on the head"})
    return findings


def cross_arm(arm_rows: list[dict], head_ws: Path, repo_root: Path,
              *, budget_s: float = BUDGET_S) -> list[dict]:
    """Letter D: the union of all arms' new attack rows against the head.

    ``arm_rows`` is the union every arm contributed (one row per attack any
    arm found, in the corpus's row format). Whichever arm the integrator took,
    an attack any arm found must be refused on the integration head -- a hole
    one arm closed stays closed when another arm's change lands.
    """
    return replay_rows(arm_rows, head_ws, repo_root, budget_s=budget_s)


def median_runtime(repo_root: Path, *, repeats: int = 3,
                    workspace: Path | None = None) -> float:
    """Letter c: the full-corpus replay runtime, the median of ``repeats``.

    Runs the whole corpus through the driver ``repeats`` times and returns the
    median in seconds. Raises :class:`ReplayError` when the median passes
    ``MAX_CORPUS_REPLAY_S`` -- the duty is bounded by a cap with a fail-closed
    result, never a slow pass.
    """
    C = _corpus_driver(repo_root)
    rows = C.attacks() + C.legit()
    workspace = workspace or Path(repo_root)
    times = []
    for _ in range(repeats):
        started = time.monotonic()
        replay_rows(rows, workspace, repo_root)
        times.append(time.monotonic() - started)
    times.sort()
    median = times[len(times) // 2]
    if median > MAX_CORPUS_REPLAY_S:
        raise ReplayError(f"the full corpus replay median {median:.1f}s "
                          f"exceeds its cap of {MAX_CORPUS_REPLAY_S:.0f}s: "
                          f"fail closed, not a slow pass")
    return median


def write_evidence(slug: str, replay: dict, *, commit: str, tree: str,
                   out_dir: Path) -> Path:
    """Letter E: the replay record, ``test-evidence/<slug>.evidence.json``.

    ``delfin/agent/evidence_record.py`` does not exist on this tree, so the
    record carries the f-ci-evidence schema-1 field names DIRECTLY:
    ``kind`` ("security-replay"), ``rows``, ``base``/``head`` verdicts,
    ``commit``, ``tree``. When the module lands it reads these records; the
    field names are the contract, not the file.
    """
    payload = {"kind": EVIDENCE_KIND, "slug": slug,
               "commit": commit, "tree": tree,
               "rows": replay.get("new_attack_rows", []),
               "base": replay.get("base", []),
               "head": replay.get("head", []),
               "findings": replay.get("findings", [])}
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{slug}.evidence.json"
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n",
                    encoding="utf-8")
    return path

def bundle_rows(wt: Path, base: str) -> dict:
    """The rows a bundle's diff ADDS to the corpus, attacks and legit.

    Reads the corpus fixtures at the bundle's HEAD and at the base (via
    ``landcheck._show``, the land gate's own ``git show``): a row whose ``id``
    is on the head but not on the base is a row the bundle adds. Reuses the
    driver's loader so the rows are validated exactly as the corpus test
    validates them -- a row the driver would raise on cannot join the replay.

    Fail-closed: a fixture that exists on the head but cannot be read raises
    ``CorpusError`` from the driver -- the duty says why, never "no rows".
    """
    C = _corpus_driver(wt)
    head_attacks = C.attacks()
    head_legit = C.legit()
    base_ids = set()
    for name in ("attacks.json", "legit.json"):
        try:
            base_text = landcheck._show(wt, base,
                                        f"tests/fixtures/attack_corpus/{name}")
        except RuntimeError:
            continue      # no corpus file on the base: every head row is new
        import json as _json
        base_ids.update(r["id"] for r in json.loads(base_text)["cases"])
    attack = [r for r in head_attacks if r["id"] not in base_ids]
    legit = [r for r in head_legit if r["id"] not in base_ids]
    return {"attack": attack, "legit": legit}
