"""The ETKDG builder refuses metal-containing SMILES.

The builder's contract is the metal-free organic route (AUTO_ORGANIC_ROUTE:
"with a metal nothing changes"). A metal complex reaching RDKit's embed
returns a generic "embedded nothing"; the honest behaviour is a refusal that
names the rule, so the dashboard shows why and the shared CI skips the
metal legs for etkdg.
"""
import pytest

from delfin.common.etkdg_builder import NotExpressible, run_etkdg

COBALT = "[NH3][Co+2]([NH3])([NH3])([NH3])([NH3])([NH3])Cl"


def test_etkdg_refuses_a_metal_smiles(tmp_path):
    with pytest.raises(NotExpressible) as exc:
        run_etkdg(COBALT, str(tmp_path))
    assert "metal" in str(exc.value).lower()


def test_etkdg_refuses_metal_via_the_dashboard_entry(tmp_path):
    from delfin.dashboard import structure_editor as se
    result = se._run_external_build(COBALT, "etkdg")
    # the refusal is the error the dashboard shows, not a silent empty frame
    assert result["error"] and "metal" in result["error"].lower()
