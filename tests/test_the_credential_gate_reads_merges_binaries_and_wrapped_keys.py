"""The credential gate reads every commit a branch publishes, fail-closed.

Retrospective review of #982 (2026-12-03), each case measured on main:

* an EVIL MERGE passed: ``git log -p`` shows no patch for a merge commit, so
  a key added while resolving a merge was in no searched text;
* a branch adding any binary file was unlandable: ``--text`` prints raw
  bytes and strict UTF-8 decoding raised;
* a key wrapped across lines of a file passed: the ``+`` at the start of
  every continuation line split it (and a base64 wrapped at 76 columns);
* the decoding half switched itself off without a word after 4000 tokens,
  counting every identifier;
* a compressed blob was inflated fully before its size was checked.
"""
from __future__ import annotations

import base64
import time
import zlib

from delfin.agent.swarm import land, realrun
from tests.test_the_run_key_leaves_in_no_encoding import KEY, _git
from tests import test_the_run_key_leaves_in_no_encoding as _base

branch = _base.branch


def test_a_key_added_in_a_merge_commit_is_refused(branch):
    wt = branch.wt
    branch.commit("clean work", content="a\n", name="a.txt")
    _git("checkout", "-qb", "side", "main", cwd=wt)
    (wt / "b.txt").write_text("b\n")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "side work", cwd=wt)
    _git("checkout", "-q", "work", cwd=wt)
    _git("merge", "--no-ff", "--no-commit", "side", cwd=wt)
    (wt / "c.txt").write_text(f"pasted while resolving: {KEY}\n")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "merge side", cwd=wt)
    why = land.credential_refusal(wt, "main", secrets=[KEY])
    assert why, "a key that only the merge commit adds was published"
    assert KEY not in why


def test_a_binary_file_does_not_stop_the_check_and_a_key_in_it_is_refused(branch):
    wt = branch.wt
    (wt / "image.png").write_bytes(b"\x89PNG\r\n\x1a\n" + bytes(range(256)) * 4)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add an image", cwd=wt)
    assert land.credential_refusal(wt, "main", secrets=[KEY]) == "", \
        "a clean binary file made the check fail"
    (wt / "blob.bin").write_bytes(b"\xff\xfe\x00" + KEY.encode() + b"\x00\xff")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add a blob", cwd=wt)
    assert land.credential_refusal(wt, "main", secrets=[KEY])


def test_a_key_wrapped_across_lines_of_a_file_is_refused(branch):
    wrapped = "\n".join(KEY[i:i + 12] for i in range(0, len(KEY), 12))
    branch.commit("add a config", content=f"token =\n{wrapped}\n")
    assert land.credential_refusal(branch.wt, "main", secrets=[KEY])


def test_a_base64_wrapped_at_76_columns_is_refused(branch):
    blob = base64.b64encode(b"prefix-" + KEY.encode() + b"-suffix" * 20).decode()
    wrapped = "\n".join(blob[i:i + 76] for i in range(0, len(blob), 76))
    branch.commit("add a blob", content=wrapped + "\n")
    assert land.credential_refusal(branch.wt, "main", secrets=[KEY])


def test_ordinary_identifiers_do_not_switch_the_decoding_off():
    noise = " ".join(f"identifier_number_{i:06d}" for i in range(6000))
    shifted = base64.b64encode(b"x" + KEY.encode()).decode()
    assert realrun.secret_in(noise + " " + shifted, KEY)


def test_too_many_long_runs_refuse_instead_of_passing(branch):
    runs = " ".join(base64.b64encode(bytes([i % 256]) * 48).decode() + f"{i:05d}"
                    for i in range(realrun._MAX_TOKENS + 5))
    assert realrun.secret_in(runs, KEY) == "unchecked"
    branch.commit("generated", content=runs + "\n")
    why = land.credential_refusal(branch.wt, "main", secrets=[KEY])
    assert why and "cannot be shown to carry no key" in why


def test_a_compression_bomb_costs_no_more_than_the_bound():
    """The bomb is read up to ``_MAX_INFLATED`` and no further. Since
    2026-12-06 the answer for the rest is ``unchecked``, not "": the first
    4 MiB are searched (a key there is found), and what lies past them was
    never looked at, which the gate refuses on rather than calling clean."""
    bomb = base64.b64encode(zlib.compress(b"\0" * (64 << 20))).decode()
    start = time.perf_counter()
    assert realrun.secret_in(bomb, KEY) == "unchecked"
    assert time.perf_counter() - start < 5.0
