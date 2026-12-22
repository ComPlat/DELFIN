"""The review fixes hold: no class-2 line on the serve path, per-class
fail-closed, and a CHANGED delfin file uses the added-line span.

A new test file on purpose: the land gate runs the decision table's test on
the fixer base (wave/f-land-self-review/zz-land) and refuses a test that
already passes there. The pre-existing acceptance file passes on that base;
this one is red there for the two serve-path behaviours it names. The third
test (the span branch) passes on the fixer base too: it exists to kill the
span mutant the lander's suite missed, and is red on origin/main with the
rest of the file (the module does not exist there).
"""
import subprocess

try:
    from delfin.agent.swarm import selfreview
except ImportError:  # origin/main: the module this bundle adds is absent
    selfreview = None


def _git(repo, *args):
    r = subprocess.run(["git", "-C", str(repo), *args],
                       capture_output=True, text=True, timeout=60)
    assert r.returncode == 0, r.stderr
    return r.stdout


def _repo(tmp_path):
    """A real git repository: base commit, then one that CHANGES a delfin
    file by inserting a definition and adds a test."""
    assert selfreview is not None, (
        "delfin.agent.swarm.selfreview does not exist on this tree: "
        "these tests are red on any base without the bundle's module")
    repo = tmp_path / "bundle"
    repo.mkdir()
    _git(repo, "init", "-q")
    _git(repo, "config", "user.email", "fixture@example.invalid")
    _git(repo, "config", "user.name", "fixture")
    (repo / "delfin").mkdir()
    (repo / "tests").mkdir()
    (repo / "delfin" / "changed.py").write_text(
        "def existing():\n    return 0\n\n\ndef untouched():\n    return 1\n")
    (repo / "tests" / "test_base.py").write_text(
        "def test_base():\n    assert True\n")
    _git(repo, "add", ".")
    _git(repo, "commit", "-qm", "base")
    base = _git(repo, "rev-parse", "HEAD").strip()
    (repo / "delfin" / "changed.py").write_text(
        "def existing():\n    return 0\n\n\ndef touched_new():\n    return 2\n"
        "\n\ndef untouched():\n    return 1\n")
    (repo / "tests" / "test_new.py").write_text(
        "def test_new():\n    assert True\n")
    _git(repo, "add", ".")
    _git(repo, "commit", "-qm", "change")
    return repo, base


def test_serve_findings_has_no_class_two_line(tmp_path):
    repo, base = _repo(tmp_path)
    lines = selfreview.serve_findings(repo, base)
    assert any("no caller in delfin/: touched_new" in ln for ln in lines), lines
    assert not any("revert" in ln for ln in lines), lines


def test_a_class_raising_keeps_the_other_classes_findings(tmp_path, monkeypatch):
    repo, base = _repo(tmp_path)

    def boom():
        raise RuntimeError("floor unreadable")

    monkeypatch.setattr(selfreview, "pre_floor", boom)
    lines = selfreview.serve_findings(repo, base)
    assert any("no caller in delfin/: touched_new" in ln for ln in lines), lines
    assert any("catalogue reachability suite was not on the floor" in ln
               for ln in lines), lines


def test_a_changed_file_uses_the_added_line_span(tmp_path):
    repo, base = _repo(tmp_path)
    names = selfreview.changed_delfin_names(repo, base, "HEAD")
    by_name = {d["name"]: d for d in names}
    assert set(by_name) == {"touched_new"}, sorted(by_name)
    assert by_name["touched_new"]["added"] is False, by_name["touched_new"]
