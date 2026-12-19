"""The defect corpus ships its diffs, so it measures the same on every clone.

``review_defects`` names twenty defects by the commit that brought each in.
Five of those commits exist only in the wave branches of the host the corpus
was built on; a clone of the published repository could not replay them,
``unresolved()`` named them and ``--corpus-module review_defects`` refused on
every machine but one. The diffs now ship inside ``review_corpus.tar.gz``
with a recorded sha256 each, and the commit ids stay as provenance.

Every case below runs without git and without the commits, which is the
condition of a fresh clone.
"""
import hashlib
import io
import subprocess
import tarfile

import pytest

from delfin.agent.swarm import land, review_defects, review_recall


def test_every_defect_reads_a_shipped_diff_whose_digest_matches():
    """Each defect names a shipped file, and the file hashes to its record."""
    assert review_defects.unresolved() == []
    for d in review_defects.defects():
        data = land._corpus_read(d["diff"])
        assert hashlib.sha256(data).hexdigest() == d["sha256"] != "", d["id"]


def test_the_shipped_diff_is_used_with_no_git_at_all(monkeypatch):
    """module_corpus reaches the 51 cases without one git call.

    Fails on the base: every defect was materialised with ``git diff`` and a
    clone missing a commit refused the whole corpus. Re-pinned from 26 (the
    2026-12-06 corpus) to 51 -- 36 defects and 15 controls -- when the corpus
    grew past the 29 positives a 90 % recall claim needs; the re-pin is
    intentional and recorded in scratch/PR.md.
    """
    def no_git(*a, **k):
        raise AssertionError("git was run for a shipped diff")

    monkeypatch.setattr(land, "git", no_git)
    from delfin.agent import safe_git
    monkeypatch.setattr(safe_git, "run", no_git)
    with review_recall.module_corpus("review_defects") as cases:
        assert len(cases) == 51
        defects = [c for c in cases if c["expect"] == "refuse"]
        assert len(defects) == 36
        for c in defects:
            assert land.case_diff(c).startswith("diff --git"), c["id"]


def _swap_member(monkeypatch, name, data):
    """The shipped corpus as it is, except one member replaced or removed."""
    land._corpus_cache.clear()
    land._corpus_read("manifest.json")            # fill the cache once
    cache = dict(land._corpus_cache)
    if data is None:
        cache.pop(name)
    else:
        cache[name] = data
    monkeypatch.setattr(land, "_corpus_cache", cache)


@pytest.mark.parametrize("data", [None, b"diff --git a/x b/x\n"],
                         ids=["missing", "altered"])
def test_a_missing_or_altered_shipped_diff_is_a_refusal(monkeypatch, data):
    """Fail closed: a shipped diff that is gone or edited names its commit.

    The control is the first test in this file, which passes on the same
    archive with nothing swapped.
    """
    commit = review_defects.commits()[0]
    _swap_member(monkeypatch, review_defects.diff_name(commit), data)
    assert review_defects.unresolved() == [commit]
    with pytest.raises(ValueError) as err:
        with review_recall.module_corpus("review_defects"):
            pass
    assert commit in str(err.value)
    lines = []
    assert review_recall.main(["--check", "--corpus-module", "review_defects",
                               "m"], out=lines.append) == 2
    assert any("refused" in line and commit in line for line in lines), lines


def test_a_commit_without_a_recorded_digest_is_named(monkeypatch):
    """A diff nobody recorded a digest for is not trusted, even if present."""
    commit = review_defects.commits()[0]
    digests = dict(review_defects.DIFF_SHA256)
    digests.pop(commit)
    monkeypatch.setattr(review_defects, "DIFF_SHA256", digests)
    assert review_defects.unresolved() == [commit]


def _repo(tmp_path):
    repo = tmp_path / "checkout"
    repo.mkdir()
    env = {"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@e",
           "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@e",
           "HOME": str(tmp_path), "PATH": "/usr/bin:/bin"}

    def git(*args):
        return subprocess.run(["git", *args], cwd=repo, capture_output=True,
                              check=True, text=True, env=env).stdout.strip()

    git("init", "-q", ".")
    (repo / "f.txt").write_text("one\n")
    git("add", "f.txt")
    git("commit", "-q", "-m", "one")
    (repo / "f.txt").write_text("two\n")
    git("commit", "-q", "-am", "two")
    return repo, git("rev-parse", "HEAD")


def _one_defect(monkeypatch, commit, digest):
    d = review_defects.DEFECTS[0]._replace(commit=commit, base=f"{commit}^")
    monkeypatch.setattr(review_defects, "DEFECTS", (d,))
    monkeypatch.setattr(review_defects, "DIFF_SHA256", {commit: digest})


def _tiny_archive(path):
    raw = io.BytesIO()
    with tarfile.open(fileobj=raw, mode="w:gz") as tar:
        info = tarfile.TarInfo("./manifest.json")
        info.size = 2
        tar.addfile(info, io.BytesIO(b"{}"))
    path.write_bytes(raw.getvalue())


def test_the_rebuild_writes_the_git_diff_byte_for_byte(tmp_path, monkeypatch):
    """The regeneration path: the archive gains ``git diff base commit`` exactly,
    the other members stay, and a second rebuild is byte-equal."""
    repo, head = _repo(tmp_path)
    want = subprocess.run(["git", "diff", f"{head}^", head], cwd=repo,
                          capture_output=True, check=True).stdout
    _one_defect(monkeypatch, head, hashlib.sha256(want).hexdigest())
    archive = tmp_path / "corpus.tar.gz"
    _tiny_archive(archive)
    review_defects.rebuild_archive(repo, archive)
    first = archive.read_bytes()
    with tarfile.open(archive) as tar:
        names = {m.name: tar.extractfile(m).read() for m in tar.getmembers()}
    assert names["./manifest.json"] == b"{}"
    assert names[f"./defect_{head}.diff"] == want
    review_defects.rebuild_archive(repo, archive)
    assert archive.read_bytes() == first


def test_the_rebuild_refuses_a_missing_commit_or_a_changed_digest(tmp_path,
                                                                  monkeypatch):
    """Two refusals, the archive untouched by either."""
    repo, head = _repo(tmp_path)
    archive = tmp_path / "corpus.tar.gz"
    _tiny_archive(archive)
    before = archive.read_bytes()

    _one_defect(monkeypatch, "1" * 40, "0" * 64)
    with pytest.raises(ValueError, match="cannot show"):
        review_defects.rebuild_archive(repo, archive)
    assert archive.read_bytes() == before

    _one_defect(monkeypatch, head, "0" * 64)
    with pytest.raises(ValueError, match="record the new digest"):
        review_defects.rebuild_archive(repo, archive)
    assert archive.read_bytes() == before
