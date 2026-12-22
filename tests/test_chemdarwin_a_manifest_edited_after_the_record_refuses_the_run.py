"""A manifest edited AFTER the record was written refuses, naming the field.

The acceptance rules this pins, all through ``delfin chemdarwin run
--manifest FILE`` via ``delfin.main.main``:

* a run records the manifest's hash in its own ``run.json``;
* two runs of the same manifest are byte-for-byte identical -- the hash
  included -- and the recorded digest equals the manifest's recomputed one;
* editing ANY manifest value after the record exists makes the next run
  refuse (exit 4) and name the changed dotted field -- a hash comparison,
  not a diff of prose;
* the freeze file (``campaign_freeze.json``) exists BEFORE the first
  measurement completes: a run whose record was never written but whose
  freeze was made still refuses a changed manifest, so a crash mid-campaign
  cannot be papered over by editing the manifest and resuming;
* reformatting the file (indent, key order) is not an edit -- the digest
  covers canonical content, and a REAL edit at the same bytes of formatting
  still refuses.

RED ON THE BASE: ``--manifest`` is not a flag on origin/main, so every
drive here dies in argparse SystemExit(2); the digest test imports
``delfin.chemdarwin.campaign``, absent there. The control passes on both
sides.

The input that would make each test fail is named in its docstring.
"""

from __future__ import annotations

import json

import pytest

from delfin.main import main

from test_chemdarwin_a_manifest_missing_a_required_field_refuses_the_run \
    import valid_manifest


def _write(path, manifest):
    path.write_text(json.dumps(manifest), encoding="utf-8")
    return path


def _drive(tmp_path, manifest_path, out):
    return main(["chemdarwin", "run", "--oracle", "qed", "--budget", "3",
                 "--seed", "5", "--manifest", str(manifest_path),
                 "--out", str(out)])


def _setup(tmp_path):
    """A first successful campaign run; returns (manifest_path, out_dir)."""
    mpath = _write(tmp_path / "manifest.json", valid_manifest())
    out = tmp_path / "run"
    rc = _drive(tmp_path, mpath, out)
    assert rc == 0, "the first run must succeed for the scenario to exist"
    return mpath, out


def test_control_the_two_files_import_and_the_plain_path_works(tmp_path):
    """Importing the shared manifest literal works and a plain (no-manifest)
    run still exits 0. Passes on base and branch alike.
    """
    assert valid_manifest()["objective"]["nature"] == "measured"
    out = tmp_path / "plain"
    assert main(["chemdarwin", "run", "--oracle", "qed", "--budget", "2",
                 "--seed", "1", "--out", str(out)]) == 0


def test_the_record_carries_the_manifests_own_digest(tmp_path):
    """run.json's campaign_manifest_hash equals manifest_hash(manifest)
    recomputed from the embedded campaign_manifest. Fails if the record
    stores a digest of something else (the file bytes, a timestamp).
    """
    from delfin.chemdarwin.campaign import manifest_hash

    mpath, out = _setup(tmp_path)
    record = json.loads((out / "run.json").read_text(encoding="utf-8"))

    recomputed = manifest_hash(record["campaign_manifest"])
    assert record["campaign_manifest_hash"] == recomputed, (
        "the recorded digest must be the manifest's own canonical digest")


def test_two_runs_of_one_manifest_are_byte_identical(tmp_path):
    """Same manifest, same seed, two output trees: identical run.json bytes,
    identical recorded hash. Fails if the record picks up a timestamp, a
    path, or any run-varying value.
    """
    mpath = _write(tmp_path / "manifest.json", valid_manifest())
    first, second = tmp_path / "a", tmp_path / "b"

    assert _drive(tmp_path, mpath, first) == 0
    assert _drive(tmp_path, mpath, second) == 0

    a = (first / "run.json").read_bytes()
    b = (second / "run.json").read_bytes()
    assert a == b, "two runs of one manifest must be byte-for-byte equal"
    rec = json.loads(a.decode())
    assert rec["campaign_manifest_hash"], "and the hash must be in there"


def test_editing_one_value_after_the_record_refuses_naming_the_field(
        tmp_path, capsys):
    """After a successful run, change budget.total_timeouts: the next run
    refuses (rc 4) and names 'budget.total_timeouts' in stderr. Fails if
    the comparison is a prose diff, if it passes, or if it refuses without
    naming what moved.
    """
    mpath, out = _setup(tmp_path)
    edited = valid_manifest()
    edited["budget"]["total_timeouts"] = "8 h wall per campaign"
    _write(mpath, edited)

    rc = _drive(tmp_path, mpath, out)

    err = capsys.readouterr().err
    assert rc == 4
    assert "budget.total_timeouts" in err, (
        f"the refusal must name the changed field: {err}")


@pytest.mark.parametrize("section,field,new", [
    ("chemical_domain", "edit_radius", 2),
    ("measurement", "solvent", "dmf"),
    ("map", "bin_edges", [0.0, 45.0, 90.0]),
    ("objective", "direction", "maximize"),
    ("comparison", "random_seeds", [4, 5, 6]),
    ("budget", "audit_allocation", "20% of the meter"),
    ("audit", "sampling_seed", 999),
    ("evidence_contract", "required_links", ["geometry", "output"]),
])
def test_every_section_can_be_caught_when_edited(tmp_path, capsys, section,
                                                 field, new):
    """One edited value per section is named by the refusal. This is the
    per-section regression net for the field-diff walker: a walker that
    only sees top-level sections would name "budget" and fail the budget
    row's dotted-path assertion.
    """
    mpath, out = _setup(tmp_path)
    edited = valid_manifest()
    edited[section][field] = new
    _write(mpath, edited)

    rc = _drive(tmp_path, mpath, out)

    err = capsys.readouterr().err
    assert rc == 4
    assert f"{section}.{field}" in err, (
        f"refusal must name {section}.{field}, got: {err}")


def test_reformatting_the_file_is_not_an_edit(tmp_path):
    """Re-writing the SAME content with indent=4 and reversed key order is
    not a changed campaign: the rerun passes. Fails if the hash covers raw
    file bytes instead of canonical JSON.
    """
    mpath, out = _setup(tmp_path)
    manifest = json.loads(mpath.read_text(encoding="utf-8"))

    def reversed_keys(obj):
        if isinstance(obj, dict):
            return {k: reversed_keys(obj[k]) for k in reversed(list(obj))}
        return obj

    mpath.write_text(json.dumps(reversed_keys(manifest), indent=4),
                     encoding="utf-8")

    assert _drive(tmp_path, mpath, out) == 0


def test_a_crashed_first_run_still_refuses_an_edited_manifest(
        tmp_path, monkeypatch, capsys):
    """The freeze is written BEFORE the first measurement: with run.execute
    made to die (no run.json was ever written), an edited manifest on the
    retry still refuses and names the field -- the crash did not erase the
    frozen declaration. Fails if the freeze is written after execute(),
    which is where 'crash then edit then resume' would become possible.
    """
    import delfin.chemdarwin.cli as cli

    mpath = _write(tmp_path / "manifest.json", valid_manifest())
    out = tmp_path / "run"

    def boom(self):
        raise RuntimeError("simulated crash during measurement")

    monkeypatch.setattr(cli.Run, "execute", boom)
    with pytest.raises(RuntimeError):
        _drive(tmp_path, mpath, out)
    assert (out / "campaign_freeze.json").is_file(), (
        "the freeze must exist although the record never got written")
    assert not (out / "run.json").exists()

    edited = valid_manifest()
    edited["map"]["tie_rule"] = "coin flip"
    _write(mpath, edited)
    monkeypatch.undo()

    rc = _drive(tmp_path, mpath, out)

    err = capsys.readouterr().err
    assert rc == 4
    assert "map.tie_rule" in err


def test_an_existing_record_without_the_hash_refuses_overwrite(
        tmp_path, capsys):
    """A run.json written without the manifest discipline (no
    campaign_manifest_hash) is evidence the campaign cannot vouch for: a
    --manifest run refuses to overwrite it. Fails if silent overwrite wins.
    """
    out = tmp_path / "run"
    out.mkdir()
    (out / "run.json").write_text(json.dumps({"seed": 1}),
                                  encoding="utf-8")
    mpath = _write(tmp_path / "manifest.json", valid_manifest())

    rc = _drive(tmp_path, mpath, out)

    err = capsys.readouterr().err
    assert rc == 4
    assert "campaign_manifest_hash" in err


def test_the_digest_of_the_test_manifest_is_a_pinned_hex(tmp_path):
    """The digest of one manifest is fixed hex -- a pinned value, so a
    change to the canonical form (separators, ensure_ascii, key order)
    that would silently re-label old campaigns is caught. Fails if the
    digest function's bytes-on-disk meaning changes at all.
    """
    from delfin.chemdarwin.campaign import manifest_hash

    digest = manifest_hash(valid_manifest())
    assert digest == ("1ae8d4d59afaeee692971bc8b2d21028d4e30a0bedc5ce65"
                      "5f77a9ae9d1504b1"), (
        "the canonical form of a manifest changed: old campaign records "
        "would no longer verify")

    mpath, out = _setup(tmp_path)
    record = json.loads((out / "run.json").read_text(encoding="utf-8"))
    assert record["campaign_manifest_hash"] == digest
