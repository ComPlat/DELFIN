"""A proxy objective that does not name its proxies REFUSES the run.

The manifest's objective section carries a ``nature``: "measured" means the
campaign measures the formula's quantity itself; "proxy" means the formula
stands in for something the campaign never measures -- an orbital gap is
not an absorption measurement. When the nature says "proxy" the manifest
must list the proxies and say what each one stands in for; leaving that
list empty (or omitting the entries' ``stands_in_for``) is exactly the
after-the-fact rationalisation this whole package exists to refuse, so the
run refuses and names ``objective.proxies``.

Driven through ``delfin chemdarwin run --manifest FILE`` via
``delfin.main.main``. RED ON THE BASE: ``--manifest`` is not a flag on
origin/main -- argparse SystemExit(2) before any of these rules can answer.
The control passes on both sides.

The input that would make each test fail is named in its docstring.
"""

from __future__ import annotations

import json

from delfin.main import main

from test_chemdarwin_a_manifest_missing_a_required_field_refuses_the_run \
    import valid_manifest


def _drive(tmp_path, manifest):
    path = tmp_path / "manifest.json"
    path.write_text(json.dumps(manifest), encoding="utf-8")
    out = tmp_path / "run"
    rc = main(["chemdarwin", "run", "--oracle", "qed", "--budget", "3",
               "--seed", "5", "--manifest", str(path), "--out", str(out)])
    return rc, out


def test_control_the_shared_manifest_literal_is_a_measured_objective():
    """The BASE literal from the companion file is a consistent campaign:
    nature "measured" with an empty proxy list. Import and read only;
    passes on base and branch alike.
    """
    objective = valid_manifest()["objective"]
    assert objective["nature"] == "measured"
    assert objective["proxies"] == []


def test_proxy_objective_with_empty_proxies_refuses(tmp_path, capsys):
    """nature "proxy" + proxies [] refuses and names objective.proxies.
    This is the acceptance rule verbatim: a proxy quantity with an empty
    proxy field cannot run. Fails if [] is accepted for a proxy.
    """
    manifest = valid_manifest()
    manifest["objective"]["nature"] = "proxy"
    manifest["objective"]["proxies"] = []

    rc, out = _drive(tmp_path, manifest)

    err = capsys.readouterr().err
    assert rc == 4
    assert "objective.proxies" in err, (
        f"the refusal must name objective.proxies: {err}")
    assert not out.exists(), "the refusal must happen before measuring"


def test_proxy_entry_without_stands_in_for_refuses(tmp_path, capsys):
    """A proxy declared by name alone ("homo_lumo_gap") but not saying WHAT
    it stands in for refuses: the manifest must state, in that field, that
    an orbital gap is not an absorption measurement. Fails if bare names
    pass.
    """
    manifest = valid_manifest()
    manifest["objective"]["nature"] = "proxy"
    manifest["objective"]["proxies"] = [
        {"proxy": "homo_lumo_gap"},
        {"proxy": "fosc", "stands_in_for": "oscillator strength at lambda "
                                           "max of the measured spectrum"},
    ]

    rc, _ = _drive(tmp_path, manifest)

    err = capsys.readouterr().err
    assert rc == 4
    assert "objective.proxies[0]" in err
    assert "proxies[1]" not in err, (
        "the refusal must name the offending entry, not the clean one")


def test_proxy_objective_with_declared_proxies_runs(tmp_path):
    """nature "proxy" WITH a named proxy and its stands_in_for: rc 0, and
    the run record testifies to it. The input that would make this fail:
    a validator that refuses ALL proxy objectives -- that would satisfy
    the empty-proxies rule while blocking legitimate declared-proxy
    campaigns, so both directions are pinned here.
    """
    manifest = valid_manifest()
    manifest["objective"]["nature"] = "proxy"
    manifest["objective"]["proxies"] = [
        {"proxy": "homo_lumo_gap_ev",
         "stands_in_for": "first vertical absorption energy (NOT measured "
                          "in this campaign)"},
    ]

    rc, out = _drive(tmp_path, manifest)

    assert rc == 0
    record = json.loads((out / "run.json").read_text(encoding="utf-8"))
    declared = record["campaign_manifest"]["objective"]
    assert declared["nature"] == "proxy"
    assert declared["proxies"][0]["stands_in_for"], (
        "the record must carry the proxy declaration, not launder it")


def test_measured_objective_with_a_secret_proxy_refuses(tmp_path, capsys):
    """nature "measured" but a NON-EMPTY proxy list is a contradiction: a
    quantity the campaign measures declares no proxies, or the nature is
    wrong. Refuses naming objective.proxies. Fails if the two fields are
    allowed to disagree -- that is the rationalisation route.
    """
    manifest = valid_manifest()
    manifest["objective"]["nature"] = "measured"
    manifest["objective"]["proxies"] = [
        {"proxy": "homo_lumo_gap", "stands_in_for": "absorption"},
    ]

    rc, _ = _drive(tmp_path, manifest)

    err = capsys.readouterr().err
    assert rc == 4
    assert "objective.proxies" in err


def test_unknown_nature_refuses(tmp_path, capsys):
    """objective.nature "probably_measured" refuses with the allowed set in
    the message -- "proxy" and "measured" are the only two answers, and a
    third wording cannot slide between them. Fails if nature is a free
    text field.
    """
    manifest = valid_manifest()
    manifest["objective"]["nature"] = "probably_measured"

    rc, _ = _drive(tmp_path, manifest)

    err = capsys.readouterr().err
    assert rc == 4
    assert "objective.nature" in err
