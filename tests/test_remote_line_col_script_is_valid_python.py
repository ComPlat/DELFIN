"""The remote line/column lookup ships a valid Python script.

``line_col_from_remote_file_offset`` builds its helper by string
interpolation inside a non-raw triple-quoted template.  A ``b"\\n"`` written
there once became a literal line break in the string the remote host
received -- the remote ``python3 -c`` died with a SyntaxError and the
line/column lookup never worked.  Two things are protected here:

1. every remote script this module builds must compile as Python, checked
   through the real ``_run_ssh_command`` seam so the script text is the one
   the module would actually send;
2. the line/column script must run locally against a small file and report
   the (line, column) of a byte offset inside it, so the lookup is measured
   end to end, not just parsed.
"""
import json
import shlex

import delfin.remote_archive as RA


def _capture_script(callable_, *args, **kwargs):
    """Call a module function, capturing the remote script it builds.

    ``_run_ssh_command`` is the one seam every remote helper passes through:
    ``_remote_python_command`` builds ``python3 -c <script> <args>`` and the
    helper hands it to this seam.  Replacing the seam records the command
    without a network and returns no output, exactly as the member's
    reproduction did.
    """
    captured = {}
    def _fake_run(host, user, port, cmd):
        captured["cmd"] = cmd
        return "{}"
    RA._run_ssh_command = _fake_run
    try:
        result = callable_(*args, **kwargs)
    finally:
        RA._run_ssh_command = _ORIGINAL_RUN
    toks = shlex.split(captured["cmd"])
    assert toks[0] == "python3" and toks[1] == "-c", captured["cmd"]
    return toks[2], result


_ORIGINAL_RUN = RA._run_ssh_command


def test_every_remote_script_the_module_builds_compiles():
    """Each captured script is valid Python -- a raw line break inside the
    template turned this into a remote SyntaxError before the fix."""
    scripts = _scripts_of_public_helpers()
    assert scripts, "the seam capture found no scripts to check"
    for name, script in scripts.items():
        try:
            compile(script, f"<remote:{name}>", "exec")
        except SyntaxError as err:
            raise AssertionError(
                f"{name}: the remote script is not valid Python "
                f"(line {err.lineno}): {err.text!r}") from err


def _scripts_of_public_helpers():
    """Capture one script per public remote helper, with minimal args.

    The three helpers cover every ``_remote_script`` body shape the module
    builds today (span search, line/column, folder listing).
    """
    seen = {}
    # text-span helper: query over a relative path
    seen["span_search"] = _capture_script(
        RA.search_remote_file, "h", "u", "/root", "22", "f.txt", "needle")[0]
    # line/column lookup -- the script this package fixed
    seen["line_col"] = _capture_script(
        RA.line_col_from_remote_file_offset, "h", "u", "/root", "22",
        "f.txt", 10)[0]
    # folder listing helper
    seen["list_folder"] = _capture_script(
        RA.list_remote_folder_files, "h", "u", "/root", "22", "f.txt",
        "*.log", False, 1024, None, False)[0]
    return {
        name: script
        for name, script in seen.items()
        if "chunk.find" in script or "import" in script
    }


def test_line_col_script_runs_locally_on_a_small_file():
    """The captured line/column script, run for real on a temp file."""
    script = _scripts_of_public_helpers()["line_col"]
    import pathlib
    import subprocess
    import tempfile

    work = tempfile.mkdtemp()
    target = pathlib.Path(work) / "f.txt"
    target.write_text("alpha\nbeta\ngamma\n", encoding="utf-8")
    # byte offset of the 2nd line start ("beta")
    offset = len("alpha\n")

    proc = subprocess.run(
        ["python3", "-c", script, work, "f.txt", str(offset), "1024"],
        capture_output=True, text=True, timeout=30,
    )
    assert proc.returncode == 0, proc.stderr
    payload = json.loads(proc.stdout)
    assert payload["line"] == 2, payload
    assert payload["col"] == 1, payload
