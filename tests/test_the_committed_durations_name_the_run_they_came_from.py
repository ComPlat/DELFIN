"""The shard weights carry the run they were measured on.

Input: ``.github/ci/ci_shards.py`` (``load_durations``,
``durations_source``, the ``durations`` and ``plan`` commands) and the
committed ``.github/ci/test-durations.json``.

Output: the properties that make the shard plan traceable to a measurement:

- the committed durations file names the date and the run ids of the CI run
  it was regenerated from, so a reader can re-download the shard reports it
  was built from (``gh run download <id> -p 'tests-shard-*'``);
- the ``durations`` command refuses to write a list it cannot attribute:
  no ``--run-id``, no JSON on stdout, exit 1;
- ``load_durations`` refuses a dict-shaped file (one with a ``files`` key)
  that carries no source, so every shard run fails loudly on an
  unattributable list instead of planning on data of unknown age;
- the ``plan`` command prints the source, so the human-readable plan names
  where its weights came from.

Why this exists: on 2026-12-10 and again on 2026-12-15 a shard of the
required ``tests (py3.11)`` check met the 30-minute job limit because
``test-durations.json`` had silently gone stale (156-2007 files with no
measured time; run 49532696902). The regeneration commands never recorded
which run produced the list, so the only place the source run was written
down was the commit message; the artifact itself gave no hint of its age.

The control (``test_a_sourced_durations_file_loads``) passes on the base
too: a ``files``-shaped list that does carry its source still loads --
a rule that refused everything would pass the refusals above and be useless.
"""

from __future__ import annotations

import datetime as _dt
import importlib.util
import json
import re
import subprocess
import sys
from pathlib import Path

from conftest import child_env

ROOT = Path(__file__).resolve().parents[1]
CI_DIR = ROOT / ".github" / "ci"
COMMITTED = CI_DIR / "test-durations.json"


def _load_ci_shards():
    spec = importlib.util.spec_from_file_location(
        "ci_shards_under_test_provenance", CI_DIR / "ci_shards.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


cs = _load_ci_shards()


# --------------------------------------------------------------------------
# the committed artifact
# --------------------------------------------------------------------------

def test_the_committed_durations_name_their_measurement_run():
    """The list every CI shard plans from must name its source.

    Red on the base: the committed file has only the generic ``about``
    string, no ``source`` key, so a reader cannot tell which run it came
    from or how old it is -- the staleness that cancelled shards twice.
    """
    data = json.loads(COMMITTED.read_text(encoding="utf-8"))
    src = data["source"]                      # KeyError on the base
    _dt.date.fromisoformat(src["date"])       # refuse a non-date
    assert src["run_ids"], "no run id recorded"
    for rid in src["run_ids"]:
        assert re.fullmatch(r"[0-9]{6,}", str(rid)), (
            f"run id {rid!r} is not a GitHub Actions run id; the source must "
            "be re-downloadable with `gh run download <id>`")


def test_durations_source_reads_the_provenance_of_the_committed_file():
    """``durations_source`` is the one reader every consumer uses.

    Red on the base: the function does not exist there.
    """
    src = cs.durations_source(COMMITTED)
    committed = json.loads(COMMITTED.read_text(encoding="utf-8"))
    assert src == {"date": committed["source"]["date"],
                   "run_ids": [str(r) for r in committed["source"]["run_ids"]]}


def test_a_durations_file_without_a_source_is_refused(tmp_path):
    """A ``files``-shaped list that cannot be traced to a run must not load.

    This is the guard that runs on every CI shard: the plugin loads the
    committed file before planning, so an unattributable list stops the
    shard instead of silently booking it. Red on the base: the file loads
    and the shard plans on weights of unknown age. The three shapes are the
    ways a source can be unusable -- absent, naming no run, naming no date
    -- and each must refuse; a check that only looked at one leaves the
    other two open.
    """
    shapes = {
        "no source block": {"about": "x", "files": {"tests/test_a.py": 1.0}},
        "source with no run id": {
            "files": {"tests/test_a.py": 1.0},
            "source": {"date": "2026-12-15", "run_ids": []}},
        "source with no usable date": {
            "files": {"tests/test_a.py": 1.0},
            "source": {"date": "", "run_ids": ["1"]}},
    }
    for name, data in shapes.items():
        p = tmp_path / "test-durations.json"
        p.write_text(json.dumps(data))
        try:
            cs.load_durations(p)
        except ValueError as exc:
            assert "traced" in str(exc), (name, exc)
        else:
            raise AssertionError(
                f"{name}: a files-shaped durations list loaded without a "
                "traceable source; the staleness that cancelled CI shards "
                "is back")


def test_a_sourced_durations_file_loads(tmp_path):
    """The control: a files-shaped list WITH a source loads, base and branch.

    A rule that refused everything would pass the refusal tests above and be
    useless; this pins that the artifact format still loads when it carries
    its provenance. The base ignores the ``source`` key and loads it too.
    """
    p = tmp_path / "ok.json"
    p.write_text(json.dumps({
        "files": {"tests/test_a.py": 2.5, "tests/test_b.py": 1.0},
        "source": {"date": "2026-12-15", "run_ids": ["1"]}}))
    assert cs.load_durations(p) == {"tests/test_a.py": 2.5,
                                    "tests/test_b.py": 1.0}


# --------------------------------------------------------------------------
# the durations command that writes the artifact
# --------------------------------------------------------------------------

_UNIVERSE = [f"tests/test_{c}.py::test_{i}" for c in "abc" for i in range(3)]


def _green_reports(root: Path, shards: int = 3) -> Path:
    """A complete, green report set -- verify passes over it."""
    files = sorted({cs.file_of(n) for n in _UNIVERSE})
    plan = cs.plan(files, {}, shards)
    for k in range(1, shards + 1):
        d = root / f"tests-shard-{k}"
        d.mkdir(parents=True)
        sel = [n for n in _UNIVERSE if plan[cs.file_of(n)] == k]
        (d / "universe.txt").write_text("\n".join(sorted(_UNIVERSE)) + "\n")
        (d / "selected.txt").write_text("".join(n + "\n" for n in sel))
        (d / "ran.txt").write_text("".join(n + "\n" for n in sel))
        (d / "meta.json").write_text(json.dumps({
            "shard": k, "shards": shards, "sha": "abc", "exitstatus": 0,
            "plan_digest": cs.plan_digest(plan)}))
        (d / "durations.json").write_text(json.dumps(
            {cs.file_of(n): 1.0 for n in sel}))
    return root


def _durations_cli(root: Path, tmp_path: Path, *extra: str):
    env = {**child_env(tmp_path), "GITHUB_STEP_SUMMARY": ""}
    return subprocess.run(
        [sys.executable, str(CI_DIR / "ci_shards.py"), "durations", str(root),
         *extra],
        capture_output=True, text=True, env=env, cwd=str(tmp_path))


def test_durations_refuses_to_write_without_a_run_id(tmp_path):
    """Fail closed: no source, no artifact.

    Red on the base: ``durations`` writes the JSON and exits 0 whatever
    provenance it was given -- every stale list in the repository's history
    was written exactly this way.
    """
    root = _green_reports(tmp_path / "r")
    run = _durations_cli(root, tmp_path)
    assert run.returncode == 1, (
        "durations exited 0 without --run-id; the artifact it wrote would "
        "carry no way to trace its age:\n" + run.stdout[:200])
    assert not run.stdout.strip().startswith("{"), run.stdout[:200]
    assert "run-id" in run.stderr.lower() or "run id" in run.stderr.lower(), \
        run.stderr[:300]


def test_durations_writes_the_run_ids_and_date_it_is_given(tmp_path):
    """The provenance lands in the artifact verbatim, and is readable.

    Red on the base: the flags do not exist (argparse exits 2, no JSON).
    """
    root = _green_reports(tmp_path / "r")
    run = _durations_cli(root, tmp_path, "--run-id", "49527979293",
                         "--run-id", "49532696902",
                         "--source-date", "2026-12-15")
    assert run.returncode == 0, run.stdout + run.stderr
    data = json.loads(run.stdout)
    assert data["source"] == {"date": "2026-12-15",
                              "run_ids": ["49527979293", "49532696902"]}
    assert len(data["files"]) == len({cs.file_of(n) for n in _UNIVERSE})
    # what it wrote is what the reader accepts
    p = tmp_path / "round.json"
    p.write_text(run.stdout)
    assert cs.durations_source(p) == data["source"]
    # one second per shard-file: three files, one second each
    assert sum(cs.load_durations(p).values()) == 3.0


def test_durations_refuses_a_source_date_that_is_not_a_date(tmp_path):
    """`--source-date yesterday` must not silently become the artifact."""
    root = _green_reports(tmp_path / "r")
    run = _durations_cli(root, tmp_path, "--run-id", "1",
                         "--source-date", "yesterday")
    assert run.returncode == 1, run.stdout + run.stderr
    assert not run.stdout.strip().startswith("{"), run.stdout[:200]


def test_durations_refuses_a_run_id_that_is_not_an_actions_run_id(tmp_path):
    """`--run-id main` would record a source nothing can re-download."""
    root = _green_reports(tmp_path / "r")
    run = _durations_cli(root, tmp_path, "--run-id", "main")
    assert run.returncode == 1, run.stdout + run.stderr
    assert not run.stdout.strip().startswith("{"), run.stdout[:200]


def test_durations_defaults_the_source_date_to_today_utc(tmp_path):
    root = _green_reports(tmp_path / "r")
    run = _durations_cli(root, tmp_path, "--run-id", "1")
    assert run.returncode == 0, run.stdout + run.stderr
    got = json.loads(run.stdout)["source"]["date"]
    assert got == _dt.datetime.now(_dt.timezone.utc).date().isoformat()


# --------------------------------------------------------------------------
# the plan command names its weights' source
# --------------------------------------------------------------------------

def test_the_plan_command_reports_where_its_weights_came_from(tmp_path):
    """Red on the base: the plan prints no source line.

    ``delfin-dev precheck`` and the human running the documented
    ``ci_shards.py plan`` command are the readers: a plan quoted from stale
    weights is only diagnosable if the plan names the measurement.
    """
    dur = tmp_path / "test-durations.json"
    dur.write_text(json.dumps({
        "files": {"tests/test_a.py": 10.0, "tests/test_b.py": 1.0},
        "source": {"date": "2026-12-15", "run_ids": ["42"]}}))
    collected = tmp_path / "collected.txt"
    collected.write_text("tests/test_a.py::test_x\ntests/test_b.py::test_y\n")
    env = {**child_env(tmp_path), "GITHUB_STEP_SUMMARY": ""}
    run = subprocess.run(
        [sys.executable, str(CI_DIR / "ci_shards.py"), "plan",
         "--collected", str(collected), "--durations", str(dur),
         "--shards", "2"],
        capture_output=True, text=True, env=env, cwd=str(tmp_path))
    assert run.returncode == 0, run.stdout + run.stderr
    assert "2026-12-15" in run.stdout, run.stdout
    assert "42" in run.stdout, run.stdout
