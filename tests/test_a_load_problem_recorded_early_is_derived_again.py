"""A load problem recorded while the catalogue was half-built is re-derived.

The shipped-preset validation runs at import time, and its tool vocabulary
comes from ``api_client``, which is itself mid-import at that moment because
``tool_catalog`` -> ``subagents`` -> ``api_client`` -> ``tool_catalog`` is a
real cycle. The failing import is swallowed (`except Exception: pass`,
subagents.py), so every shipped preset once recorded
``tools: ... is not a known tool`` for names that exist, and the record was
permanent: whichever module a process imported first decided the answer.

FALSIFIED by a record that keeps its import-time verdict, or by one that
clears itself without checking -- the second half is what the control below
is for. Measured before the fix: importing ``api_client`` first recorded 7
problems and importing ``subagents`` first recorded 0, in the same tree.

These tests run in a SUBPROCESS because the defect is about import order,
and import order cannot be varied inside an already-running interpreter.
"""
from __future__ import annotations

import pathlib
import subprocess
import sys
import textwrap

from conftest import child_env

REPO = pathlib.Path(__file__).resolve().parents[1]

ORDERS = {
    # The order a test file that imports api_client uses, and the one that
    # produced the false red.
    "api_client-first": "import delfin.agent.api_client",
    "tool_catalog-first": "import delfin.agent.tool_catalog",
    # The order that was always fine; the control case.
    "subagents-first": "from delfin.agent import subagents",
}

PROBE = textwrap.dedent(
    """
    import pathlib, sys
    from delfin.agent import subagents as SA
    pack = (pathlib.Path(SA.__file__).resolve().parent / "pack" / "agents").resolve()
    shipped = {k: v for k, v in SA.PRESET_LOAD_PROBLEMS.items()
               if pathlib.Path(k).parent.resolve() == pack}
    print("SHIPPED", len(shipped))
    for k, v in shipped.items():
        print("PROBLEM", pathlib.Path(k).name, v[0][:60])
    """
)


def _run(order: str, env: dict) -> tuple[int, str]:
    src = ORDERS[order] + "\n" + PROBE
    proc = subprocess.run(
        [sys.executable, "-c", src],
        cwd=str(REPO), capture_output=True, text=True,
        env={**env, "PYTHONPATH": str(REPO), "PATH": "/usr/bin:/bin"},
        timeout=120,
    )
    first = [ln for ln in proc.stdout.splitlines() if ln.startswith("SHIPPED")]
    assert first, f"the probe printed no verdict:\n{proc.stdout}\n{proc.stderr}"
    return int(first[0].split()[1]), proc.stdout


def test_a_shipped_record_is_the_same_whichever_module_is_imported_first(
        tmp_path):
    """All three orders agree, and none of them records a shipped problem.

    The input that makes this fail: any order that leaves
    ``PRESET_LOAD_PROBLEMS`` holding the import-time verdict -- which is
    exactly what the base does for the first two orders.
    """
    env = child_env(tmp_path)
    results = {order: _run(order, env) for order in ORDERS}
    bad = {o: out for o, (n, out) in results.items() if n}
    assert bad == {}, (
        "the shipped presets' verdict depends on which module was imported "
        "first:\n" + "\n".join(f"--- {o}\n{out}" for o, out in bad.items()))


def test_the_record_still_reports_a_preset_that_is_genuinely_broken(
        tmp_path):
    """The control: the re-derivation checks, it does not merely clear.

    Without this, deleting the validation would pass the test above -- an
    empty record is the easiest way to make a record look healthy. A
    shipped-looking file naming a tool that does not exist must still be
    refused, in the same process, after the refresh has run.
    """
    src = textwrap.dedent(
        f"""
        import pathlib
        from delfin.agent import subagents as SA

        # Read once, so the import-time verdict has been re-derived.
        len(SA.PRESET_LOAD_PROBLEMS)

        broken = pathlib.Path({str(tmp_path)!r}) / "broken_subagent.md"
        broken.write_text(
            "---\\nname: broken\\ndescription: a test type\\n"
            "tools: genuinely_not_a_tool_xyz\\n---\\nBody.\\n",
            encoding="utf-8",
        )
        problems = SA.validate_preset(str(broken))
        print("PROBLEMS", len(problems))
        for p in problems:
            print("SAYS", p)
        """
    )
    proc = subprocess.run(
        [sys.executable, "-c", src],
        cwd=str(REPO), capture_output=True, text=True,
        env={**child_env(tmp_path), "PYTHONPATH": str(REPO),
             "PATH": "/usr/bin:/bin"},
        timeout=120,
    )
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "PROBLEMS 1" in proc.stdout, (
        "a preset naming a tool that does not exist was not refused, so the "
        f"record's health check has no teeth:\n{proc.stdout}")
    assert "genuinely_not_a_tool_xyz" in proc.stdout, proc.stdout
