"""The remote Table panel reads a value from the whole file, or says it did not.

The remote scan read at most 2 MiB of every matched file and said nothing
about it.  A ``last`` column -- the shipped "ORCA Total Energy (Eh)" preset
-- then reported the last energy of the first 2 MiB, not of the file: for an
ORCA output of a few MB, a different SCF cycle's number, shown as the answer.
The local browser reads the whole file, so the two tabs disagreed on one file.

Only the SSH transport is replaced: the scan script itself runs, locally,
over real files.
"""

from __future__ import annotations

import re
import subprocess

import pytest

from delfin import remote_archive

def _run_here(host, user, port, command):
    result = subprocess.run(["sh", "-c", command], stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, check=False)
    if result.returncode != 0:
        raise RuntimeError(result.stdout)
    return result.stdout


def _orca_out(path, filler_bytes):
    """An output whose first and last energies differ, *filler_bytes* apart."""
    line = "  ITER       Energy         Delta-E        Max-DP      RMS-DP\n"
    path.write_text("FINAL SINGLE POINT ENERGY      -100.000000000\n"
                    + line * (filler_bytes // len(line) + 1)
                    + "FINAL SINGLE POINT ENERGY      -200.000000000\n",
                    encoding="utf-8")


@pytest.fixture
def archive(tmp_path, monkeypatch):
    monkeypatch.setattr(remote_archive, "_run_ssh_command", _run_here)
    root = tmp_path / "remote"
    (root / "job1").mkdir(parents=True)
    _orca_out(root / "job1" / "job.out", 3 * 1024 * 1024)
    return root


def _scan(root, **kwargs):
    return remote_archive.list_remote_folder_files(
        "remote.invalid", "nobody", str(root), 22, "", "job.out", **kwargs)


def test_the_scan_says_when_it_read_only_part_of_a_file(archive):
    (short,) = _scan(archive, max_content_bytes=1024 * 1024)
    assert short["truncated"] is True
    assert "-200.000000000" not in short["content"]
    (whole,) = _scan(archive, max_content_bytes=8 * 1024 * 1024)
    assert whole["truncated"] is False
    assert whole["content"].rstrip().endswith("-200.000000000")


def _remote_tab(tmp_path, monkeypatch, scan):
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_remote_archive as remote
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir(exist_ok=True)
    monkeypatch.setattr(
        remote, "load_transfer_settings",
        lambda: {"host": "remote.invalid", "user": "nobody",
                 "remote_path": str(tmp_path / "remote"), "port": 22})
    monkeypatch.setattr(remote, "_list_remote_folder_files", scan)
    ctx = DashboardContext(calc_dir=tmp_path / "calc",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda *a, **k: None
    page, refs = remote.create_tab(ctx)
    refs["table_btn"].click()
    return refs, page


def _run_energy_table(refs, page):
    import ipywidgets as widgets

    # The shipped preset, chosen on the page as a user chooses it.
    (row, *_rest) = [w for w in _walk(page)
                     if "remote-table-col-row" in getattr(w, "_dom_classes", ())]
    preset = next(w for w in _walk(row) if isinstance(w, widgets.Dropdown)
                  and "Preset" in " ".join(map(str, w.options)))
    preset.value = "ORCA Total Energy (Eh)"
    refs["table_file_input"].value = "job.out"
    refs["table_run_btn"].click()
    body = refs["table_output_html"].value
    return [re.sub(r"<[^>]+>", "", c).strip()
            for c in re.findall(r"<td[^>]*>(.*?)</td>", body, re.DOTALL)]


def _walk(node, seen=None):
    seen = set() if seen is None else seen
    if id(node) in seen:
        return
    seen.add(id(node))
    yield node
    for child in getattr(node, "children", ()) or ():
        yield from _walk(child, seen)


def _closed_over(refs, name):
    """A name the Run button's handler closes over (not exported in refs)."""
    handler = refs["table_run_btn"]._click_handlers.callbacks[0]
    cells = dict(zip(handler.__code__.co_freevars,
                     (c.cell_contents for c in handler.__closure__ or ())))
    return cells[name]




def test_the_last_energy_of_a_three_megabyte_output_is_its_last(
        archive, tmp_path, monkeypatch):
    def scan(host, user, remote_path, port, rel, pattern, **kwargs):
        return _scan(archive, **{k: v for k, v in kwargs.items()
                                 if k == "max_content_bytes"})

    refs, page = _remote_tab(tmp_path, monkeypatch, scan)
    cells = _run_energy_table(refs, page)
    assert cells == ["job1", "-200.000000000"], cells


def test_a_file_longer_than_the_panel_reads_is_marked_not_cut_silently(
        archive, tmp_path, monkeypatch):
    def scan(host, user, remote_path, port, rel, pattern, **kwargs):
        return _scan(archive, max_content_bytes=1024 * 1024)

    refs, page = _remote_tab(tmp_path, monkeypatch, scan)
    cells = _run_energy_table(refs, page)
    assert cells[0] == "job1 (truncated)", cells
    status = re.sub(r"<[^>]+>", "", _closed_over(refs, "table_status_html").value)
    assert "1 file(s) longer than" in status, status
