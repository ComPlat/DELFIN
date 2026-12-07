"""Tests that gibbs_profile.cli drives the product entry point.

cli.main([...]) is the real dispatcher; exit 2 on GibbsProfileError, exit 1
from check on problems.

discover/route_io/energies/analysis belong to parallel packages built
against the documented signatures; cli.py imports them lazily inside its
actions, so these tests stub them in sys.modules and measure the CLI's own
contract: the exit codes and what is printed.
"""

import sys
import types

import pytest

from delfin.gibbs_profile import cli
from delfin.gibbs_profile.types import GibbsProfileError


def _stub_neighbours(monkeypatch):
    for name in ("discover", "route_io", "energies", "analysis"):
        monkeypatch.setitem(sys.modules, "delfin.gibbs_profile." + name,
                                types.ModuleType(name))


def test_check_exits_1_when_route_refuses(tmp_path, monkeypatch, capsys):
    """check on a route the contract refuses: exit 1, problem printed."""
    _stub_neighbours(monkeypatch)
    route = tmp_path / "broken.yaml"
    route.write_text("schema: gibbs_profile/1\n")

    def raise_refusal(path):
        raise GibbsProfileError("route names no state 'SM'")

    monkeypatch.setattr(cli, "_load_route", raise_refusal)
    rc = cli.main(["check", str(route)])
    assert rc == 1
    assert "problem" in capsys.readouterr().err


def test_draw_refusal_exits_2(tmp_path, monkeypatch, capsys):
    """draw on a route that refuses: exit 2 with the message on stderr."""
    _stub_neighbours(monkeypatch)
    route = tmp_path / "broken.yaml"
    route.write_text("schema: gibbs_profile/1\n")

    def raise_refusal(path):
                                raise GibbsProfileError("composition differs from the reference")

    monkeypatch.setattr(cli, "_load_route", raise_refusal)
    rc = cli.main(["draw", str(route)])
    assert rc == 2
    assert "composition differs" in capsys.readouterr().err
