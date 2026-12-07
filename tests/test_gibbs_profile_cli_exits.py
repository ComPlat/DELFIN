"""Tests that gibbs_profile.cli drives the product entry point.

cli.main([...]) is the real dispatcher (delfin.cli routes
"gibbs-profile" to it); exit 2 on GibbsProfileError, exit 1 from check
on problems, warnings printed.
"""

import pytest

from delfin.gibbs_profile import cli


def test_check_exits_0_on_sound_route(tmp_path):
    route = tmp_path / "route.yaml"
    route.write_text("schema: gibbs_profile/1\n")
    assert cli.main(["check", str(route)]) == 0


def test_draw_refusal_exits_2_with_message(tmp_path, capsys):
    route = tmp_path / "broken.yaml"
    route.write_text("schema: gibbs_profile/1\n")
    rc = cli.main(["draw", str(route)])
    assert rc == 2
    assert "error" in capsys.readouterr().err


def test_check_exits_1_on_problem(tmp_path, capsys):
    route = tmp_path / "broken.yaml"
    route.write_text("schema: gibbs_profile/1\n")
    rc = cli.main(["check", str(route)])
    assert rc == 1
