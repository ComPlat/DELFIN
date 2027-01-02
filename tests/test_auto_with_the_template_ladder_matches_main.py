"""Auto with the template ladder resolves as origin/main did, through the CONTROL readers (review N7).

The golden (tests/fixtures/occupier_auto_read_path_golden_main.json) was
computed by an origin/main snapshot (4423b0334, after 9b2a7ddd8) with
agent_workspace OCC_DCOUNT_2712/round10_3012/golden_auto_read_path.py: main's
TEMPLATE filled in and written as a file, read by read_control_file and
OCCUPIER_parser (remove_existing_sequence_blocks included), three recorded
winner chains (none, pure winners, broken-symmetry winners), every charge
-3..+3 with and without a parity hint.  Here the same CONTROL text, and the
branch's own template (the choice list in place of OCCUPIER_method=auto),
must give the same bundles byte for byte.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.config import OCCUPIER_parser, read_control_file, set_control_value
from delfin.define import TEMPLATE
from delfin.occupier_auto import record_auto_preference
from delfin.occupier_sequences import resolve_sequences_for_delta

GOLDEN = json.loads((Path(__file__).parent / "fixtures" / "occupier_auto_read_path_golden_main.json").read_text())


def _branch_template_text() -> str:
    text = TEMPLATE
    for key, value in (("charge", "0"), ("method", "OCCUPIER"), ("solvent", "water"), ("smiles_converter", "QUICK")):
        text = set_control_value(text, key, value)
    assert "OCCUPIER_candidates=[auto|custom|dcount|dcount_all]" in text
    return text


@pytest.mark.parametrize("which", ["main_template", "branch_template"])
@pytest.mark.parametrize("chain", sorted(GOLDEN["chains"]))
@pytest.mark.parametrize("reader", [read_control_file, OCCUPIER_parser], ids=["read_control_file", "OCCUPIER_parser"])
def test_auto_with_the_template_ladder_resolves_as_main_did(tmp_path, monkeypatch, which, chain, reader):
    # pin (green before as well): the read path and the winner rules under auto are main's
    text = GOLDEN["control_text"] if which == "main_template" else _branch_template_text()
    control = tmp_path / "CONTROL.txt"
    control.write_text(text, encoding="utf-8")
    (tmp_path / "input.txt").write_text("[Fe+3]\n", encoding="utf-8")
    root = tmp_path / "run"
    root.mkdir()
    monkeypatch.setenv("DELFIN_OCC_ROOT", str(root))
    monkeypatch.chdir(root)
    config = reader(str(control))
    for delta, (m, bs, parity) in GOLDEN["chains"][chain].items():
        record_auto_preference(parity, 1, int(delta), m_value=m, bs_value=bs)
    for delta in range(-3, 4):
        for hint in (None, "even", "odd"):
            got = json.loads(json.dumps(resolve_sequences_for_delta(config, delta, hint)))
            want = GOLDEN["resolved"][f"{chain}:{reader.__name__}:{delta}:{hint}"]
            assert json.dumps(got, sort_keys=True) == json.dumps(want, sort_keys=True), (which, chain, delta, hint)
