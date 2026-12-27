"""Generate golden sha256 of the exact remote_command each builder produces.

Run on the untouched origin/main tree. Prints a python dict to paste into
tests/test_the_remote_python_command_is_built_once.py.
"""
import hashlib
import sys

sys.path.insert(0, ".")
from delfin import remote_archive as ra

CALLS = []


def fake_run(host, user, port, command):
    CALLS.append(command)
    # canned stdout per function (functions that json.loads get valid JSON)
    return LAST_STDOUT[0]


LAST_STDOUT = ['{"root_path":"/remote/root","relative_path":"","entries":[]}']
ra._run_ssh_command = fake_run

ROOT = "/remote/root"
H = "remote.invalid"
U = "nobody"
P = 22

EDGE = "sp ace'sq$dollar`tick`\u00fcber"
DASH = "-dash-first"
MULTI = "l1\nl2"

results = {}


def rec(name, fn, stdout):
    LAST_STDOUT[0] = stdout
    CALLS.clear()
    fn()
    assert len(CALLS) == 1, (name, len(CALLS))
    results[name] = hashlib.sha256(CALLS[0].encode("utf-8")).hexdigest()


# 1/2 build_remote_list_command: pure builder, no ssh
def _hash_direct(name, cmd):
    results[name] = hashlib.sha256(cmd.encode("utf-8")).hexdigest()


_hash_direct("build_remote_list_command.edge",
             ra.build_remote_list_command(ROOT, EDGE, "date_desc"))
_hash_direct("build_remote_list_command.dash",
             ra.build_remote_list_command(ROOT, DASH, "name"))
_hash_direct("build_remote_list_command.empty",
             ra.build_remote_list_command(ROOT, "", "name"))
_hash_direct("build_remote_text_preview_command.edge",
             ra.build_remote_text_preview_command(ROOT, EDGE, max_bytes=99))
_hash_direct("build_remote_text_preview_command.dash",
             ra.build_remote_text_preview_command(ROOT, DASH))
_hash_direct("build_remote_text_preview_command.empty",
             ra.build_remote_text_preview_command(ROOT, ""))

# 3-13 via _run_ssh_command
rec("list_remote_entries.edge",
    lambda: ra.list_remote_entries(H, U, ROOT, P, EDGE, sort_mode="date_asc"),
    '{"root_path":"/remote/root","relative_path":"x","entries":[]}')
rec("list_remote_entries.empty",
    lambda: ra.list_remote_entries(H, U, ROOT, P, ""),
    '{"root_path":"/remote/root","relative_path":"","entries":[]}')
rec("read_remote_text_preview.edge",
    lambda: ra.read_remote_text_preview(H, U, ROOT, P, EDGE),
    '{"text":"hi","size":2,"truncated":false}')
rec("write_remote_text_file.edge",
    lambda: ra.write_remote_text_file(H, U, ROOT, P, EDGE, "content \u00e4\n"),
    "/remote/root/f\n")
rec("write_remote_text_file.dash",
    lambda: ra.write_remote_text_file(H, U, ROOT, P, DASH, ""),
    "/remote/root/-dash-first\n")
rec("read_remote_text_chunk.edge",
    lambda: ra.read_remote_text_chunk(H, U, ROOT, P, EDGE, start_byte=5, chunk_bytes=100),
    '{"text":"t","data_b64":"","size":9,"chunk_start":5,"chunk_end":5}')
rec("search_remote_file.edge",
    lambda: ra.search_remote_file(H, U, ROOT, P, EDGE, MULTI, max_matches=7),
    "[[0, 3]]")
rec("search_remote_file.dash",
    lambda: ra.search_remote_file(H, U, ROOT, P, DASH, EDGE),
    "[]")
rec("line_col_from_remote_file_offset.edge",
    lambda: ra.line_col_from_remote_file_offset(H, U, ROOT, P, EDGE, 42, chunk_bytes=8),
    '{"line":3,"col":5}')
rec("list_remote_folder_files.edge",
    lambda: ra.list_remote_folder_files(
        H, U, ROOT, P, EDGE, MULTI, recursive=True, max_content_bytes=123,
        folder_relative_paths=[EDGE, DASH], include_current=True),
    "[]")
rec("list_remote_folder_files.dash",
    lambda: ra.list_remote_folder_files(H, U, ROOT, P, "", DASH),
    "[]")
rec("remote_mkdir.edge",
    lambda: ra.remote_mkdir(H, U, ROOT, P, EDGE, MULTI),
    "OK\n")
rec("remote_mkdir.dash",
    lambda: ra.remote_mkdir(H, U, ROOT, P, "", DASH),
    "OK\n")
rec("remote_rename.edge",
    lambda: ra.remote_rename(H, U, ROOT, P, EDGE, MULTI),
    "OK\n")
rec("remote_duplicate.edge",
    lambda: ra.remote_duplicate(H, U, ROOT, P, EDGE),
    "job_copy\n")
rec("remote_duplicate.dash",
    lambda: ra.remote_duplicate(H, U, ROOT, P, DASH),
    "job_copy2\n")
rec("remote_copy.edge",
    lambda: ra.remote_copy(H, U, ROOT, P, [EDGE, DASH], EDGE),
    '{"done":[],"errors":[]}')
rec("remote_move.edge",
    lambda: ra.remote_move(H, U, ROOT, P, [EDGE], ""),
    '{"done":["x"],"errors":[]}')
rec("remote_delete.edge",
    lambda: ra.remote_delete(H, U, ROOT, P, [EDGE, DASH]),
    '{"deleted":[],"errors":[]}')

print("GOLDEN = {")
for k in sorted(results):
    print(f'    "{k}": "{results[k]}",')
print("}")
