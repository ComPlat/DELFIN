"""Probe each claimed hole in `stages.nested_repo_roots` on the tree that is
imported right now. Prints one line per shape. Read-only on a tmp tree."""
from __future__ import annotations

import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from delfin.agent.swarm import stages  # noqa: E402

GIT_ENV = {"GIT_CONFIG_GLOBAL": "/dev/null", "GIT_CONFIG_SYSTEM": "/dev/null"}


def _repo(path: Path) -> None:
    env = dict(os.environ, **GIT_ENV,
               GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t@x.invalid",
               GIT_COMMITTER_NAME="t", GIT_COMMITTER_EMAIL="t@x.invalid")
    path.mkdir(parents=True, exist_ok=True)
    subprocess.run(["git", "init", "-q", "-b", "main"], cwd=path, env=env, check=True)
    (path / "f").write_text("x\n")
    subprocess.run(["git", "add", "f"], cwd=path, env=env, check=True)
    subprocess.run(["git", "commit", "-qm", "base"], cwd=path, env=env, check=True)


def case(name: str, build, expect: str) -> None:
    with tempfile.TemporaryDirectory() as td:
        wt = Path(td) / "wt"
        _repo(wt)
        try:
            build(wt)
        except Exception as exc:            # a shape the builder cannot make
            print(f"{name:28s} BUILDER FAILED: {exc}")
            return
        got = stages.nested_repo_roots(wt)
        unc = stages.uncommitted(wt)
        print(f"{name:28s} nested={got!r:34s} uncommitted={unc!r:40s} expect={expect}")


def main() -> None:
    print(f"MEASURING: {stages.__file__}")

    def bare_clone(wt):
        subprocess.run(["git", "clone", "-q", "--bare", str(wt), str(wt / "b.git")],
                       check=True, env=dict(os.environ, **GIT_ENV),
                       capture_output=True)

    def git_init_bare(wt):
        subprocess.run(["git", "init", "-q", "--bare", str(wt / "bare.git")],
                       cwd=wt, check=True, env=dict(os.environ, **GIT_ENV),
                       capture_output=True)

    def dot_git_symlink(wt):
        real = wt / "realgit"
        subprocess.run(["git", "init", "-q", str(real)], check=True,
                       env=dict(os.environ, **GIT_ENV), capture_output=True)
        os.symlink(real, wt / "linked" / ".git") if False else None
        d = wt / "linked"
        d.mkdir()
        os.symlink(real, d / ".git")

    def git_dir_meta(wt):
        d = wt / "metahere"
        d.mkdir()
        subprocess.run(["git", "init", "-q"], cwd=d, check=True,
                       env=dict(os.environ, **GIT_ENV, GIT_DIR=str(d / "meta")),
                       capture_output=True)

    def deep_clone(wt):
        p = wt
        for i in range(6):
            p = p / f"d{i}"
        p.mkdir(parents=True)
        subprocess.run(["git", "clone", "-q", str(wt), str(p / "inner")],
                       check=True, env=dict(os.environ, **GIT_ENV),
                       capture_output=True)

    def scratch_nested(wt):
        d = wt / "scratch" / "base"
        d.mkdir(parents=True)
        subprocess.run(["git", "clone", "-q", str(wt), str(d / "c")],
                       check=True, env=dict(os.environ, **GIT_ENV),
                       capture_output=True)

    def gitlink(wt):
        sub = wt / "submod"
        sub.mkdir()
        subprocess.run(["git", "init", "-q"], cwd=sub, check=True,
                       env=dict(os.environ, **GIT_ENV), capture_output=True)
        (sub / "s").write_text("s\n")
        subprocess.run(["git", "add", "s"], cwd=sub, check=True,
                       env=dict(os.environ, **GIT_ENV), capture_output=True)
        subprocess.run(["git", "-c", "user.email=t@x.invalid", "-c", "user.name=t",
                        "commit", "-qm", "s"], cwd=sub, check=True,
                       env=dict(os.environ, **GIT_ENV), capture_output=True)
        # register as a gitlink (mode 160000) without a network fetch
        subprocess.run(["git", "update-index", "--add", "--cacheinfo",
                        f"160000,{subprocess.run(['git','rev-parse','HEAD'], cwd=sub, capture_output=True, text=True, env=dict(os.environ, **GIT_ENV)).stdout.strip()},submod"],
                       cwd=wt, check=True, env=dict(os.environ, **GIT_ENV),
                       capture_output=True)

    case("bare clone b.git", bare_clone, "[] (no .git)")
    case("git init --bare bare.git", git_init_bare, "[] (no .git)")
    case(".git is a symlink", dot_git_symlink, "[] (link not followed)")
    case("GIT_DIR=meta git init", git_dir_meta, "[] (no .git)")
    case("clone 6 levels deep", deep_clone, "[] (depth cap)")
    case("scratch/base/c (uncommitted)", scratch_nested, "[] (scratch excluded)")
    case("committed gitlink", gitlink, "[] (committed)")


if __name__ == "__main__":
    main()
