"""Paths a containment gate cannot place by ``realpath``/``resolve``.

Shared by the per-gate tests of the containment backlog
(tests/test_a_backlog_gate_*.py). Two shapes, both measured on this
host's Linux and on Python 3.11 and 3.13:

* ``loop(at)``: a link to itself. ``Path.resolve`` raises on it up to
  Python 3.12 and keeps it where it sits from 3.13; ``os.path.realpath``
  keeps it on every Python.
* a component past PATH_MAX: ``realpath`` stops following links once the
  absolute name it builds passes PATH_MAX (``lstat`` answers
  ENAMETOOLONG) and keeps the rest as written, while the kernel follows a
  shorter spelling of the same name. :func:`link_out_past_path_max` gives
  a name that ``realpath`` reads INSIDE a root while the last link leads
  OUT (the hole of a granting gate); :func:`short_name_back_in` gives one
  ``realpath`` reads OUTSIDE while the kernel resolves it INSIDE (the
  hole of a refusing gate).
"""
from __future__ import annotations

import os
from contextlib import contextmanager
from pathlib import Path

SEG = "d" * 200


def loop(at: Path) -> Path:
    """``at`` as a symlink to itself."""
    os.symlink(str(at), str(at))
    return at


def chain(n: int) -> str:
    return "/".join([SEG] * n)


@contextmanager
def deep(base: Path, depth: int):
    """``base/SEG/...`` (``depth`` levels) made through dir fds, so its
    absolute name may pass PATH_MAX; yields the fd of the deepest level and
    a list for the names made there, and removes the chain by fd."""
    fds = [os.open(str(base), os.O_RDONLY)]
    made: list[str] = []
    try:
        for _ in range(depth):
            os.mkdir(SEG, dir_fd=fds[-1])
            fds.append(os.open(SEG, os.O_RDONLY, dir_fd=fds[-1]))
        yield fds[-1], made
    finally:
        for name in made:
            try:
                os.unlink(name, dir_fd=fds[-1])
            except OSError:
                pass
        for i in range(len(fds) - 1, 0, -1):
            os.close(fds[i])
            os.rmdir(SEG, dir_fd=fds[i - 1])
        os.close(fds[0])


@contextmanager
def link_out_past_path_max(root: Path, target: Path, tail: str = "f"):
    """``root/SEG^22/out/<tail>`` with ``out`` -> ``target``: ``realpath``
    gives up past PATH_MAX and keeps it under ``root``; the link leads to
    ``target``. ``tail`` may be "" for the link itself."""
    with deep(root, 22) as (fd, made):
        os.symlink(str(target), "out", dir_fd=fd)
        made.append("out")
        name = f"{root}/{chain(22)}/out" + (f"/{tail}" if tail else "")
        assert os.path.realpath(name).startswith(str(root) + "/")
        yield name


@contextmanager
def short_name_back_in(scratch: Path, target: Path):
    """A name under ``scratch/o`` shorter than PATH_MAX that the kernel
    resolves to ``target``, while ``realpath`` gives up past PATH_MAX and
    reads it outside: ``o/A`` -> ``o/SEG^11``, eleven more SEG levels, then
    ``L`` -> ``target``."""
    outside = scratch / "o"
    outside.mkdir()
    with deep(outside, 22) as (fd, made):
        os.symlink(str(target), "L", dir_fd=fd)
        made.append("L")
        os.symlink(str(outside / chain(11)), str(outside / "A"))
        name = f"{outside}/A/{chain(11)}/L"
        assert len(name) < 4096
        assert os.stat(name).st_ino == os.stat(str(target)).st_ino
        assert not os.path.realpath(name).startswith(str(target))
        try:
            yield name
        finally:
            os.unlink(str(outside / "A"))
