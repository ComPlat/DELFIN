"""The secret guard sees the names and shapes SECRET_GUARD.md promises.

Each test drives ``scripts/secret_guard.py`` through its public entry points
(``main(argv)`` for the CLI verbs, ``run_tree``/``run_all`` for the scans)
and is red on origin/main for the reason named in its docstring.

Synthetic values are assembled at run time from harmless pieces so this file
never carries a matching literal itself.
"""
from __future__ import annotations

import contextlib
import importlib.util
import io
import pathlib
import subprocess
import sys

_ROOT = pathlib.Path(__file__).resolve().parents[1]

_spec = importlib.util.spec_from_file_location(
    "secret_guard_under_test", _ROOT / "scripts" / "secret_guard.py")
secret_guard = importlib.util.module_from_spec(_spec)
sys.modules["secret_guard_under_test"] = secret_guard
_spec.loader.exec_module(secret_guard)

_SCRIPT = _ROOT / "scripts" / "secret_guard.py"
_PLAIN = "plain" + "secretvalue"  # 16 chars, no shape rule fires on it


def _plant(tree: pathlib.Path, relpath: str, text: str) -> pathlib.Path:
    path = tree / relpath
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _cli(argv: list[str]) -> tuple[int, str]:
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = secret_guard.main(argv)
    return rc, out.getvalue()


# F1: a config name with more than one dot is still config-like.
def test_a_multi_dot_config_name_is_still_config_like(tmp_path):
    """deploy.prod.yaml must be treated as a config: origin/main's
    _is_config used partition('.') so the 'extension' was 'prod.yaml' and
    the credential_assignment rule was silently disabled for it."""
    _plant(tmp_path, "deploy.prod.yaml", f'password = "{_PLAIN}"\n')
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 1, out
    assert "deploy.prod.yaml" in out
    assert "credential_assignment" in out


def test_a_single_dot_config_stays_refused_control(tmp_path):
    """Control: the simple name keeps working on both base and branch."""
    _plant(tmp_path, "foo.yaml", f'password = "{_PLAIN}"\n')
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 1, out
    assert "credential_assignment" in out


# F2: --staged must survive a binary file in the staged set.
def _git_repo(path: pathlib.Path) -> None:
    subprocess.run(["git", "init", "-q", str(path)], check=True)


def test_staged_scan_survives_a_binary_blob(tmp_path, monkeypatch):
    """A staged PNG made --staged crash with UnicodeDecodeError on
    origin/main, because the staged blob was decoded as text."""
    _git_repo(tmp_path)
    png = tmp_path / "logo.png"
    png.write_bytes(bytes([0x89]) + b"PNG\r\n\x1a\n" + b"\x00\x01\x02")
    subprocess.run(["git", "-C", str(tmp_path), "add", "logo.png"], check=True)
    monkeypatch.chdir(tmp_path)
    rc, out = _cli(["--staged"])
    assert rc == 0, out
    assert "clean" in out


def test_staged_scan_still_refuses_a_text_credential_control(tmp_path, monkeypatch):
    """Control: the text case is reported by --staged on both base and branch."""
    _git_repo(tmp_path)
    _plant(tmp_path, "configs/app.cfg", f"password={_PLAIN}\n")
    subprocess.run(["git", "-C", str(tmp_path), "add", "configs/app.cfg"],
                   check=True)
    monkeypatch.chdir(tmp_path)
    rc, out = _cli(["--staged"])
    assert rc == 1, out
    assert "configs/app.cfg" in out


def test_staged_scan_finds_a_key_header_in_a_staged_binary(tmp_path, monkeypatch):
    """A staged binary that carries a PEM header is still refused."""
    _git_repo(tmp_path)
    pem = ("-----BEGIN " + "RSA PRIVATE" + " KEY-----\nX\n").encode()
    _plant(tmp_path, "pkg/keys.png", "")
    (tmp_path / "pkg" / "keys.png").write_bytes(b"\x00\x01" + pem)
    subprocess.run(["git", "-C", str(tmp_path), "add", "pkg/keys.png"],
                   check=True)
    monkeypatch.chdir(tmp_path)
    rc, out = _cli(["--staged"])
    assert rc == 1, out
    assert "private_key" in out


# F5: a key-material file name is reported even when its bytes are binary.
def test_tree_scan_reports_a_binary_p12_key_file(tmp_path):
    """run_tree took a binary branch that called only scan_binary and never
    check_path, so certs/cert.p12 (a name _SECRET_PATH_RE lists) was silent."""
    _plant(tmp_path, "certs/cert.p12", "")
    (tmp_path / "certs" / "cert.p12").write_bytes(
        b"\x30\x82\x01\x00" + b"binary key material " * 4)
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 1, out
    assert "certs/cert.p12" in out
    assert "secret_path" in out


def test_tracked_scan_reports_a_binary_p12_key_file(tmp_path, monkeypatch):
    """run_all has the same binary branch and must report the name too."""
    _git_repo(tmp_path)
    _plant(tmp_path, "certs/cert.p12", "")
    (tmp_path / "certs" / "cert.p12").write_bytes(
        b"\x30\x82\x01\x00" + b"binary key material " * 4)
    subprocess.run(["git", "-C", str(tmp_path), "add", "certs/cert.p12"],
                   check=True)
    monkeypatch.chdir(tmp_path)
    rc, out = _cli([])
    assert rc == 1, out
    assert "certs/cert.p12" in out
    assert "secret_path" in out


def test_a_plain_png_stays_clean_control(tmp_path):
    """Control: an ordinary binary without a key name or header is clean."""
    _plant(tmp_path, "images/logo.png", "")
    (tmp_path / "images" / "logo.png").write_bytes(
        bytes([0x89]) + b"PNG\r\n\x1a\n" + b"\x00\x01\x02")
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 0, out


# F4: outside a git work tree the guard must fail closed, not report clean.
def test_whole_tree_scan_fails_closed_outside_a_git_work_tree(tmp_path,
                                                               monkeypatch):
    """No .git: origin/main's _git returned git's empty stdout, so the CLI
    printed 'clean' and exited 0 while both files were refused by --tree."""
    _plant(tmp_path, "notes.txt",
           "-----BEGIN " + "RSA PRIVATE" + " KEY-----\nX\n")
    _plant(tmp_path, "app.yaml", f'password = "{_PLAIN}"\n')
    monkeypatch.chdir(tmp_path)
    rc, out = _cli([])
    assert rc == 2, out
    assert "--tree" in out
    assert "clean" not in out.lower()


def test_tree_flag_still_refuses_the_same_files_control(tmp_path, monkeypatch):
    """Control: --tree reports the same directory without any git."""
    _plant(tmp_path, "notes.txt",
           "-----BEGIN " + "RSA PRIVATE" + " KEY-----\nX\n")
    _plant(tmp_path, "app.yaml", f'password = "{_PLAIN}"\n')
    monkeypatch.chdir(tmp_path)
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 1, out
    assert "notes.txt" in out and "app.yaml" in out


def test_a_relative_tree_path_still_scans(tmp_path, monkeypatch):
    """F8 (real run, base side): --tree with a RELATIVE path scanned nothing.

    run_tree chdirs into root before walking root.rglob('*'); a relative
    root re-resolves against the changed cwd, the walk visits zero files,
    and the CLI reports a vacuous 'clean' for a tree that holds a
    credential assignment. The finding must be reported, on the CLI verb
    the hook actually calls.
    """
    tree = tmp_path / "scratch-rel-tree"
    tree.mkdir()
    _plant(tree, "app.yaml", f'password = "{_PLAIN}"\n')
    monkeypatch.chdir(tmp_path)
    # Relative path, exactly as a person would type it.
    rc, out = _cli(["--tree", "scratch-rel-tree"])
    assert rc == 1, out
    assert "app.yaml" in out, out
    assert "credential_assignment" in out or "credential" in out.lower(), out


def test_a_relative_tree_path_control_absolute_still_refuses(tmp_path, monkeypatch):
    """Control: the same tree scanned by ABSOLUTE path refuses on both
    base and branch, so the new test's red side is the relative path, not
    the scan itself."""
    tree = tmp_path / "scratch-rel-tree"
    tree.mkdir()
    _plant(tree, "app.yaml", f'password = "{_PLAIN}"\n')
    monkeypatch.chdir(tmp_path)
    rc, out = _cli(["--tree", str(tree)])
    assert rc == 1, out
    assert "app.yaml" in out, out


def test_staged_scan_fails_closed_outside_a_git_work_tree(tmp_path,
                                                          monkeypatch):
    """--staged has no tree to fall back on: it refuses and says why."""
    _plant(tmp_path, "app.yaml", f'password = "{_PLAIN}"\n')
    monkeypatch.chdir(tmp_path)
    rc, out = _cli(["--staged"])
    assert rc == 2, out
    assert "clean" not in out.lower()


# F3: an env-style name (a long identifier prefix before the keyword) is caught.
def test_an_env_style_credential_name_is_refused(tmp_path):
    """KIT_TOOLBOX_API_KEY and OPENAI_API_KEY have more than three characters
    before the keyword; origin/main's optional prefix was [A-Za-z_]{1,3}, so
    the documented structural coverage of the KIT key never matched."""
    _plant(tmp_path, "config.yaml", f"KIT_TOOLBOX_API_KEY={_PLAIN}\n"
                                    f"OPENAI_API_KEY={_PLAIN}\n")
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 1, out
    assert out.count("credential_assignment") >= 2, out


def test_an_exported_env_style_credential_is_refused(tmp_path):
    """The shell form `export NAME=value` in a .sh file is caught too."""
    _plant(tmp_path, "run.sh", f"export KIT_TOOLBOX_API_KEY={_PLAIN}\n")
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 1, out
    assert "credential_assignment" in out


def test_a_short_prefix_name_stays_refused_control(tmp_path):
    """Control: DB_PASSWORD= keeps matching on both base and branch."""
    _plant(tmp_path, "config.yaml", f"DB_PASSWORD={_PLAIN}\n")
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 1, out
    assert "credential_assignment" in out


# F6: key: value lines in JSON/YAML configs are credential assignments too.
def test_a_json_key_colon_value_credential_is_refused(tmp_path):
    """SECRET_GUARD.md lists .json/.yaml/.yml under credential assignments,
    but origin/main's pattern required '=' so `"api_key": "..."` never matched."""
    _plant(tmp_path, "settings.json",
           '{\n  "api_key": "' + _PLAIN + '"\n}\n')
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 1, out
    assert "settings.json" in out
    assert "credential_assignment" in out


def test_a_yaml_password_colon_value_is_refused(tmp_path):
    """`password: <literal>` in a .yaml file is caught through the colon form."""
    _plant(tmp_path, "deploy.yaml", f"password: {_PLAIN}\n")
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 1, out
    assert "deploy.yaml" in out
    assert "credential_assignment" in out


def test_a_colon_key_that_only_starts_like_a_keyword_stays_silent_control(tmp_path):
    """Control: `authoritative_source:` and `secret_ref: cred:<name>` are not
    credentials; the keyword must be a whole name segment."""
    _plant(tmp_path, "deploy.yaml",
           "authoritative_source: https://example.com/abc\n"
           "secret_ref: cred:lamp_plug\n")
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 0, out


def test_an_equals_assignment_stays_refused_control(tmp_path):
    """Control: the '=' form keeps working on both base and branch."""
    _plant(tmp_path, "config.yaml", f"api_key = {_PLAIN}\n")
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 1, out
    assert "credential_assignment" in out


def test_a_shell_expansion_value_is_not_weakened_control(tmp_path):
    """Control: only a shell default expansion (`${VAR:-x}`) is not a literal;
    a plain expansion in a value is still refused on both base and branch."""
    _plant(tmp_path, "config.yaml", "DB_PASSWORD=${FOO}/bar\n")
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 1, out
    assert "credential_assignment" in out


# F7: SECRET_GUARD.md promises `configs/` is treated as config-like.
def test_a_credential_in_a_configs_directory_is_refused(tmp_path):
    """_is_config was extension-only, so `configs/app` (no suffix) was skipped
    although SECRET_GUARD.md lists a `configs/` directory under the
    credential-assignment rule."""
    _plant(tmp_path, "configs/app", f'password = "{_PLAIN}"\n')
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 1, out
    assert "configs/app" in out
    assert "credential_assignment" in out


def test_a_configs_directory_outside_the_suffix_rule_stays_silent_control(tmp_path):
    """Control: an ordinary directory without the credential shape is clean."""
    _plant(tmp_path, "src/module.py", "value = 1\n")
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 0, out


# F6 boundary: the reviewer identity mark is skipped only at its own shape.
def test_a_24_hex_reviewer_mark_is_not_a_credential_control(tmp_path):
    """Control: a ratings reviewer mark (24 lowercase hex, token_hex(12))
    under a colon key is a public name mark, not a credential."""
    mark = "ab" * 12
    _plant(tmp_path, "ratings/demo/review_x.json",
           '  "token": "' + mark + '",\n')
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 0, out


def test_a_longer_hex_token_under_a_colon_key_is_still_refused(tmp_path):
    """A 32-char lowercase hex value is a credential-shaped literal, not the
    24-char reviewer mark, so the colon form must report it."""
    long_hex = "ab" * 16
    _plant(tmp_path, "settings.json",
           '  "api_key": "' + long_hex + '",\n')
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 1, out
    assert "credential_assignment" in out


def test_a_hex_value_under_an_equals_key_is_still_refused_control(tmp_path):
    """Control: the '=' form never skipped a hex value, on base or branch."""
    _plant(tmp_path, "config.yaml", f"api_key = {'ab' * 12}\n")
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 1, out
    assert "credential_assignment" in out


def test_a_shell_default_expansion_value_stays_silent_control(tmp_path):
    """Control: `export X_TOKEN="slurm_${SLURM_JOB_ID:-0}"` in a shell file is
    a value resolved at run time, not a literal; the widened prefix makes it
    match the rule, so the default-expansion skip keeps it silent (as it is
    on the base, where the old 1-3 char prefix never matched the name)."""
    _plant(tmp_path, "submit.sh",
           'export DELFIN_RUN_TOKEN="slurm_${SLURM_JOB_ID:-0}"\n')
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 0, out


# --- Mutation kills: each test fails when the named line flips (land gate) ---

def test_a_placeholder_value_stays_silent_kills_113(tmp_path):
    """Kills mutant at secret_guard.py:113 (flip_return in _not_a_literal,
    the _PLACEHOLDER branch). Flipping 'return True' to 'return False'
    reports placeholder-shaped values; this test asserts the placeholder
    stays silent, so the mutant's report breaks the rc == 0 assertion."""
    _plant(tmp_path, "config.yaml",
           'password = "${PLACEHOLDER}"\n')
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 0, out
    assert "credential_assignment" not in out, out


def test_a_dotenv_file_is_config_like_kills_233_234(tmp_path):
    """Kills mutants at secret_guard.py:233 (negate_condition) and 234
    (flip_return) in _is_config: 'base == \".env\" or
    base.startswith(\".env.\") -> return True'. Negating the condition or
    flipping the return makes a .env file NOT config-like, so the
    credential_assignment rule never fires on it; the rc and rule-name
    assertions fail under either mutant."""
    _plant(tmp_path, ".env", f"password={_PLAIN}\n")
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 1, out
    assert ".env" in out
    assert "credential_assignment" in out


def test_git_failure_raises_GitError_kills_371(tmp_path, monkeypatch):
    """Kills mutant at secret_guard.py:371 (drop_raise in _git's
    OSError/SubprocessError handler). Dropping the raise lets a failed git
    subprocess fall through; this test asserts the GitError propagates as
    rc 2 with the fail-closed message, so the mutant's path breaks the
    assertions."""
    _plant(tmp_path, "app.yaml", f'password = "{_PLAIN}"\n')
    monkeypatch.chdir(tmp_path)
    import unittest.mock
    with unittest.mock.patch("subprocess.run",
                             side_effect=OSError("git not found")):
        rc, out = _cli([])
    assert rc == 2, out
    assert "cannot scan" in out, out
    assert "clean" not in out.lower(), out


def test_run_all_binary_branch_scans_binary_content_kills_460(tmp_path,
                                                              monkeypatch):
    """Kills mutant at secret_guard.py:460 (negate_condition on
    _has_binary_suffix in run_all). Negating it sends binary-suffix tracked
    files to scan_text -- whose _readable_text returns '' for binary
    suffixes -- instead of scan_binary, so a key header inside a tracked
    binary is never found. Asserting the private_key finding fails under
    the mutant."""
    _git_repo(tmp_path)
    pem = ("-----BEGIN " + "RSA PRIVATE" + " KEY-----\nX\n").encode()
    _plant(tmp_path, "keys/leak.png", "")
    (tmp_path / "keys" / "leak.png").write_bytes(b"\x00\x01" + pem)
    subprocess.run(["git", "-C", str(tmp_path), "add", "keys/leak.png"],
                   check=True)
    monkeypatch.chdir(tmp_path)
    rc, out = _cli([])
    assert rc == 1, out
    assert "keys/leak.png" in out
    assert "private_key" in out


# F9: an underscore dotenv name is a credential store too.
def test_an_underscore_dotenv_name_is_config_like(tmp_path):
    """.env_api_tokens must be config-like so credential_assignment fires
    on it: _is_config accepted only `.env` and `.env.` prefixed names, so
    `KIT_TOOLBOX_API_KEY=...` inside `.env_api_tokens` scanned clean (rc 0)
    on base AND branch (measured 2026-12-28, scratch/envfix-probe)."""
    _plant(tmp_path, ".env_api_tokens", f"KIT_TOOLBOX_API_KEY={_PLAIN}\n")
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 1, out
    assert ".env_api_tokens" in out
    assert "credential_assignment" in out


def test_a_plain_dotenv_stays_refused_control(tmp_path):
    """Control: the plain `.env` name keeps working on base, branch and
    after the widening."""
    _plant(tmp_path, ".env", f"KIT_TOOLBOX_API_KEY={_PLAIN}\n")
    rc, out = _cli(["--tree", str(tmp_path)])
    assert rc == 1, out
    assert "credential_assignment" in out


def test_staged_flag_routes_to_run_staged_kills_496(tmp_path, monkeypatch):
    """Kills mutant at secret_guard.py:496 (negate_condition on
    'elif args.staged:' in main). Negating it routes --staged to run_all()
    instead of run_staged(); only run_staged reads the staged blob from the
    index, so this test makes the worktree copy clean while the staged blob
    carries the key header -- run_all finds nothing, and the assertions on
    the staged blob's own finding fail under the mutant."""
    _git_repo(tmp_path)
    pem = ("-----BEGIN " + "RSA PRIVATE" + " KEY-----\nX\n").encode()
    _plant(tmp_path, "staged.png", "")
    (tmp_path / "staged.png").write_bytes(b"\x00\x01" + pem)
    subprocess.run(["git", "-C", str(tmp_path), "add", "staged.png"],
                   check=True)
    (tmp_path / "staged.png").write_bytes(b"\x00\x01\x02\x03")
    monkeypatch.chdir(tmp_path)
    rc, out = _cli(["--staged"])
    assert rc == 1, out
    assert "staged.png" in out
    assert "private_key" in out


def test_a_failed_git_show_on_a_staged_file_fails_closed(tmp_path, monkeypatch):
    """A staged path whose ``git show :path`` fails must not scan as clean:
    empty bytes from a failed show are no evidence that the file is clean."""
    monkeypatch.setattr(secret_guard, "staged_files", lambda: ["app.yaml"])
    real_run = subprocess.run

    def run(cmd, *a, **k):
        if cmd[:2] == ["git", "show"]:
            return subprocess.CompletedProcess(cmd, 128, b"", b"fatal: bad object")
        return real_run(cmd, *a, **k)

    monkeypatch.setattr(subprocess, "run", run)
    monkeypatch.chdir(tmp_path)
    rc, out = _cli(["--staged"])
    assert rc == 2, out
    assert "clean" not in out.lower(), out
