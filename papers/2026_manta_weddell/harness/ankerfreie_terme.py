"""Wie sieht das Urteil aus, wenn NUR ankerfreie Terme zaehlen?

Klassifizierung aus der Quelltextpruefung (21 verankert / 15 ankerfrei).
⚠️ Historik-Terme sind bei 6 Laeufen DOPPELZAEHLUNGEN des eigenen off-Arms und
   werden hier getrennt gefuehrt, nicht mitgezaehlt.
"""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import glob, json, os

VERANKERT = {"capability_lost","isomers_lost","ccdc_isomer_lost","tier2_regressed",
 "smiles_ccdc_regressed","torn_ligand_regressed","root_defects_increased",
 "poly_lost","poly_type_lost","poly_cshm_regressed","poly_became_unassessable",
 "n_good_regressions","ccdc_linkage_lost","sp2_donor_oop_regressed",
 "pyramid_frame_regressed","hapto_modes_lost","bridge_iso_lost",
 "ccdc_hapto_mode_lost","ccdc_bridge_config_lost","realism_regressed","battery_blind"}
ANKERFREI = {"ccdc_backbone_lost","ccdc_pucker_lost","ccdc_arrangement_lost",
 "ccdc_biaryl_lost","ccdc_pyramid_lost","build_lost","broken_regressed",
 "hard_frames_regressed","ccdc_backbone_stereo_lost","stereo_config_lost",
 "ccdc_atropisomer_lost","realism_lost","realism_pillar_failed","axis_confound",
 "eye_mismatch"}
UNGUELTIG = {"torsff6k","dplane6k"}

R=_paper_path("MANTA2/results", workspace=True)
zeilen=[]
for p in sorted(glob.glob(R+"/verdict_*.json")):
    L=os.path.basename(p)[8:-5]
    try: V=json.load(open(p))
    except Exception: continue
    lg=V.get("landing_gate")
    if not isinstance(lg,dict): continue
    s=lg.get("sample") or {}
    nc=s.get("n_compared")
    if not isinstance(nc,int): nc=(V.get("affected") or 0)+(V.get("byte_identical") or 0)
    ni=s.get("n_intersection")
    if not isinstance(ni,int): ni=(V.get("never_worse") or {}).get("n_intersection")
    if not (isinstance(nc,int) and isinstance(ni,int) and nc>=5000 and ni>=100): continue
    bb=lg.get("blocked_by") or []
    direkt=[t for t in bb if not t.startswith("historic_")]
    hist=[t for t in bb if t.startswith("historic_")]
    af=[t for t in direkt if t.split("[")[0] in ANKERFREI]
    va=[t for t in direkt if t.split("[")[0] in VERANKERT]
    rest=[t for t in direkt if t.split("[")[0] not in VERANKERT and t.split("[")[0] not in ANKERFREI]
    zeilen.append((len(af),L,nc,ni,len(direkt),len(hist),va,af,rest))
zeilen.sort()
print("%-14s %6s %6s %4s %4s %4s  %s" % ("Lauf","comp","inter","dir","hist","AF","ankerfreie Sperrer"))
for naf,L,nc,ni,nd,nh,va,af,rest in zeilen:
    mark=" ⛔UNGUELTIG" if L in UNGUELTIG else ""
    print("%-14s %6d %6d %4d %4d %4d  %s%s" % (L,nc,ni,nd,nh,naf,", ".join(af) or "-",mark))
    if rest: print("%-14s %s" % ("","   nicht klassifiziert: "+", ".join(rest)))
gueltig=[z for z in zeilen if z[1] not in UNGUELTIG]
null=[z[1] for z in gueltig if z[0]==0]
print("\ngueltige Laeufe mit beiden Boeden: %d" % len(gueltig))
print("davon OHNE einen einzigen ankerfreien Sperrer: %d  -> %s" % (len(null), ", ".join(null)))
