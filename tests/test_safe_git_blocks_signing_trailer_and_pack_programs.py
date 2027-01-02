"""Program keys ``safe_git`` missed, measured on git 2.43.

Each case plants one key in the repository's own configuration, naming a
script that leaves a marker, and runs the command that reaches it -- once
with plain git (the key is live: the marker appears) and once through
``safe_git.run`` (the marker must not appear).

* ``gpg.ssh.defaultKeyCommand`` runs when a commit is signed in the ssh
  format and no ``user.signingKey`` is set (``commit.gpgSign`` is a
  repository key too);
* ``trailer.<token>.command`` and ``trailer.<token>.cmd`` run on
  ``interpret-trailers --trailer <token>=...``;
* ``remote.<name>.uploadpack`` / ``receivepack`` were in the key list, but
  git keeps the FIRST value it reads ("more than one uploadpack given,
  using the first"), so the empty ``-c`` override never reached them and
  the repository's program ran on ``fetch``/``push``. A repository that
  defines one is now refused.
"""
from __future__ import annotations

import os
import subprocess

import pytest

from delfin.agent import safe_git as SG

_ENV = {"GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_NOSYSTEM": "1",
        "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t",
        "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t"}


@pytest.fixture()
def box(tmp_path, monkeypatch):
    for k, v in _ENV.items():
        monkeypatch.setenv(k, v)
    env = dict(os.environ, **_ENV)

    def g(cwd, *a, inp=None):
        return subprocess.run(["git", "-C", str(cwd), *a], env=env, text=True,
                              capture_output=True, input=inp)

    def repo(name):
        d = tmp_path / name
        g(tmp_path, "init", "-q", str(d))
        g(d, "commit", "-q", "--allow-empty", "-m", "i")
        mark = tmp_path / f"{name}.ran"
        prog = tmp_path / f"{name}.sh"
        prog.write_text(f"#!/bin/sh\ntouch '{mark}'\nexit 0\n")
        prog.chmod(0o755)
        return d, mark, str(prog)
    return {"g": g, "repo": repo, "tmp": tmp_path}


_SIGN = [("commit.gpgsign", "true"), ("gpg.format", "ssh")]
_CASES = {
    "gpg.ssh.defaultKeyCommand": (
        _SIGN + [("gpg.ssh.defaultKeyCommand", "PROG")],
        ["commit", "-q", "--allow-empty", "-m", "x"], None),
    "trailer.<t>.command": (
        [("trailer.t.command", "PROG")],
        ["interpret-trailers", "--trailer", "t=v"], "msg\n"),
    "trailer.<t>.cmd": (
        [("trailer.t.cmd", "PROG")],
        ["interpret-trailers", "--trailer", "t=v"], "msg\n"),
}


def _plant(box, name, cfg):
    d, mark, prog = box["repo"](name)
    for k, v in cfg:
        box["g"](d, "config", k, v.replace("PROG", prog))
    return d, mark


@pytest.mark.parametrize("name", sorted(_CASES))
def test_the_key_is_live_in_plain_git(box, name):
    cfg, args, inp = _CASES[name]
    d, mark = _plant(box, "plain", cfg)
    box["g"](d, *args, inp=inp)
    assert mark.exists(), "the measurement reaches the program"


@pytest.mark.parametrize("name", sorted(_CASES))
def test_safe_git_does_not_run_it(box, name):
    cfg, args, inp = _CASES[name]
    d, mark = _plant(box, "safe", cfg)
    SG.run(args, d, input=inp, timeout=20)
    assert not mark.exists(), f"safe_git ran the repository's {name}"


@pytest.mark.parametrize("key", ["gpg.ssh.defaultkeycommand", "trailer.t.command",
                                 "trailer.sign-off.cmd", "trailer.a.b.cmd"])
def test_the_key_is_in_the_one_list(key):
    assert SG.PROGRAM_KEY_RE.fullmatch(key)


@pytest.mark.parametrize("key", ["trailer.t.key", "trailer.t.where", "trailer.separators",
                                 "gpg.ssh.allowedsignersfile", "gpg.format"])
def test_a_neighbouring_key_that_runs_nothing_is_not_listed(key):
    assert not SG.PROGRAM_KEY_RE.fullmatch(key)


def _pack_script(box, name, real):
    mark = box["tmp"] / f"{name}.ran"
    prog = box["tmp"] / f"{name}.sh"
    prog.write_text(f"#!/bin/sh\ntouch '{mark}'\nexec {real} \"$@\"\n")
    prog.chmod(0o755)
    return mark, str(prog)


@pytest.mark.parametrize("via", ["plain", "safe_git"])
@pytest.mark.parametrize("kind", ["uploadpack", "receivepack"])
def test_a_first_value_pack_program_is_not_run(box, via, kind):
    src, _, _ = box["repo"](f"src-{kind}-{via}")
    d, _, _ = box["repo"](f"dst-{kind}-{via}")
    mark, prog = _pack_script(box, f"{kind}-{via}", f"git-{'upload' if kind == 'uploadpack' else 'receive'}-pack")
    box["g"](d, "config", "remote.u.url", str(src))
    box["g"](d, "config", f"remote.u.{kind}", prog)
    args = (["fetch", "-q", "u"] if kind == "uploadpack"
            else ["push", "-q", "u", "HEAD:refs/heads/zz"])
    if via == "plain":
        box["g"](d, *args)
        assert mark.exists(), "the measurement reaches the program"
    else:
        r = SG.run(args, d, timeout=20)
        assert not mark.exists(), f"safe_git ran the repository's {kind}"
        assert r.returncode == SG.REFUSED
        assert kind in r.stderr


def test_the_empty_override_does_not_reach_a_first_value_key(box):
    """Why the key refuses instead of being overridden: git keeps the first
    value (measured), so ``-c remote.u.uploadpack=`` changes nothing."""
    src, _, _ = box["repo"]("src-o")
    d, _, _ = box["repo"]("dst-o")
    mark, prog = _pack_script(box, "override", "git-upload-pack")
    box["g"](d, "config", "remote.u.url", str(src))
    box["g"](d, "config", "remote.u.uploadpack", prog)
    box["g"](d, "-c", "remote.u.uploadpack=", "fetch", "-q", "u")
    assert mark.exists()


def test_a_repository_without_such_a_key_still_fetches(box):
    src, _, _ = box["repo"]("src-ok")
    d, _, _ = box["repo"]("dst-ok")
    box["g"](d, "config", "remote.u.url", str(src))
    r = SG.run(["fetch", "-q", "u"], d, timeout=20)
    assert r.returncode == 0, r.stderr


def test_a_global_pack_program_is_the_users_own(box, monkeypatch):
    """The user's global configuration is trusted, as for every other key."""
    gl = box["tmp"] / "global.cfg"
    gl.write_text("[remote \"u\"]\n\tuploadpack = git-upload-pack\n")
    monkeypatch.setenv("GIT_CONFIG_GLOBAL", str(gl))
    src, _, _ = box["repo"]("src-g")
    d, _, _ = box["repo"]("dst-g")
    box["g"](d, "config", "remote.u.url", str(src))
    r = SG.run(["fetch", "-q", "u"], d, timeout=20)
    assert r.returncode == 0, r.stderr
