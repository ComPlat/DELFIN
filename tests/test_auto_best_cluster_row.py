"""F2 red test: AUTO/BEST must offer the cluster (the routes are the heaviest).

Run: nice -n 15 ~/micromamba/envs/delfin-ci/bin/python -m pytest
     tests/test_auto_best_cluster_row.py -q
"""
import pytest

sf = pytest.importorskip("delfin.dashboard.submit_form")


def test_the_two_routes_offer_the_cluster():
    assert sf.offers_the_cluster("AUTO", True) is True
    assert sf.offers_the_cluster("BEST", True) is True


def test_the_routes_live_in_the_heavy_set():
    assert "AUTO" in sf._HEAVY_METHODS
    assert "BEST" in sf._HEAVY_METHODS
    # the plain builders stay out
    assert "QUICK" not in sf._HEAVY_METHODS
    assert "NORMAL" not in sf._HEAVY_METHODS
