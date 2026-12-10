"""Origin of every \\PN key used in the draft: source build, judge version, moved or historical (23.11.2026).

Usage: python number_provenance.py DRAFT_DIR OUT.md
Reads the three registries (data/paper_numbers.json, data/si_analysis_numbers.json, data/curated_numbers.json) and
every .tex file of the draft; one row per key family (the key up to its third dot level for curated./si., else its
second), with the files that use it, the registry source and a classification by explicit rules (RULES below,
first match wins).
"""
import json
import os
import re
import sys
from collections import defaultdict

USE = re.compile(r"\\PN(?:\[\d\])?\{([^}]*)\}")
FROZEN = "frozen build c3189ce42"
FINAL = "final F (7f75025a)"

# (key prefix, build, judge, class, note) -- first match wins
RULES = [
    ("curated.history_v24", "pre-freeze champion pcmbid6k_off", "version 24 (RV12)", "historical",
     "earlier reading, named in the text"),
    ("curated.within_system_earlier_final", "August build unioniso10k_on", FINAL, "re-read", "earlier build, final judge"),
    ("curated.within_system_earlier", "August build unioniso10k_on", "August version", "historical", "named as earlier"),
    ("curated.crystal_hard_pct", "crystals of the pool (own)", FINAL, "moved 23.11.", "paired_floor --graph-map"),
    ("curated.fig3_samebuild_final", "pre-freeze champion pcmbid6k_off", FINAL, "re-read (not cited)", ""),
    ("curated.isomers_samebuild_final", "pre-freeze champion pcmbid6k_off", FINAL, "re-read (not cited)", ""),
    ("curated.fig3_", FROZEN, FINAL, "moved 23.11.", ""),
    ("curated.within_system_final", FROZEN, FINAL, "moved 23.11.", ""),
    ("curated.isomers_frozen_final", FROZEN, FINAL, "moved 23.11.", ""),
    ("curated.polyhedron_defaults_common", FROZEN + " + competitors (held-out)", FINAL, "result, final", "tau4 from frames"),
    ("curated.blind_rating_status", "set V (held-out, 9 tool runs)", FINAL, "status", "not rated"),
    ("curated.hard_by_path_freeze2", FROZEN + " (full set)", FINAL + ", main reading", "result, final", ""),
    ("curated.path_labels_freeze2", FROZEN + " (full set)", "none (probe)", "result, final", ""),
    ("curated.hapto_handover", FROZEN + " (full set)", "none (labels)", "result, final", ""),
    ("curated.frzdet", "pool builds at the freeze commit", "none (bytes)", "result, final", ""),
    ("curated.freeze2_fullset", FROZEN + " (full set)", FINAL + ", main reading + second reading (nt6)", "result, final",
     "fullset_scale.py, pool definitions; reproduces the pool numbers on the 6000 pool"),
    ("curated.freeze2", FROZEN + " (full set)", "none (build status)", "result, final", ""),
    ("curated.cod_vs_csd", "pool builds at the freeze commit (frzdet_a, frzcod)", FINAL, "result, final", ""),
    ("curated.xyz2mol_check", "input set / crystals", "external (xyz2mol_tm)", "result, external", ""),
    ("curated.mogul_sample", FROZEN + " + competitors (held-out)", "Mogul + " + FINAL, "result, final", ""),
    ("curated.judge_config", "judge environment of the frozen reading", FINAL, "result, final", ""),
    ("curated.polyhedron_dcount.common", "preliminary bench set: " + FROZEN + " + competitors", FINAL + " (RVBF4)", "moved 23.11.", "SI table"),
    ("curated.polyhedron_dcount.earlier", "pre-freeze champion pcmbid6k_off", "version 24 (RV12)", "historical", ""),
    ("curated.polyhedron_dcount", FROZEN, FINAL, "moved 23.11.", "polyhedron_dcount.py on the frozen reading"),
    ("curated.mace_isomers", "bench set: MANTA frames of the frozen build + epic-MACE", FINAL, "moved 23.11.",
     "mace_isomers_F.py on the RVBF4 readings"),
    # loop record and other curated families, confirmed one by one on 23.11.2026
    ("curated.and_gate", "loop record (gate arithmetic)", "none (probabilities)", "historical (confirmed)", ""),
    ("curated.atom_map_element_order", "crystals / constructor frames of September", "version 24 (named)",
     "historical (confirmed)", "a defect of the judge"),
    ("curated.cod_constants_landing", "landing 8 A/B arms (6000 pool)", "version of its day (table caption)",
     "historical (confirmed)", ""),
    ("curated.cod_constants", "shipped code c7fb662a/c3189ce42", "none (constants)", "build constant", ""),
    ("curated.cod_table_overlap", "construction tables vs pool", "none (family overlap)", "build-independent", ""),
    ("curated.config_freeze", "frozen code c3189ce42", "none (configuration)", "build constant", ""),
    ("curated.cost_law", "August test sets", "August versions (named: Fig. 4b legend)", "historical (confirmed)", ""),
    ("curated.detcross", "freeze-commit pool builds, server vs cluster", "none (bytes)", "result, final", ""),
    ("curated.determinism", "repeat samples of A/B runs", "none (bytes)", "historical (confirmed)", ""),
    ("curated.det_local", "competitor repeat runs", "none (bytes)", "result, final", ""),
    ("curated.det_prefix", "null runs of 09.10.", "none (bytes)", "historical (confirmed)", "named as earlier pair"),
    ("curated.early_landings_density", "landing arms (August/September)", "version of their time (SI note named)",
     "historical (confirmed)", ""),
    ("curated.early_loop", "loop verdicts July-August", "version of their time", "historical (confirmed)", ""),
    ("curated.full_input_entries", "input set", "none", "build-independent", ""),
    ("curated.input_set", "input set", "none", "build-independent", ""),
    ("curated.gate_field_coverage", "judge/gate code of September", "none (code count)", "historical (confirmed)", ""),
    ("curated.goodhart_dilution", "candidate A/B arms", "version 24 (named: Fig. 4c legend)", "historical (confirmed)",
     ""),
    ("curated.landing10_cod", "landing 10 A/B arms re-built with COD tables", "final F (eye_env_RVF_null6k_b)",
     "historical arms, final judge", ""),
    ("curated.landing9_cod", "landing 9 A/B arms re-built with COD tables", "final F (eye_env_RVF_null6k_b)",
     "historical arms, final judge", ""),
    ("curated.libm_cross_platform", "cluster pilot vs server", "none (bytes)", "historical (confirmed)", ""),
    ("curated.lone_pair_landing", "landing 7 A/B arms", "version of its day (table caption)", "historical (confirmed)",
     ""),
    ("curated.null_gate", "null run null6k_a/b", "version of the gate code 12.11.", "historical (confirmed)", ""),
    ("curated.ob_nudge_seed", "landing 6 (determinism)", "none (bytes) / version of its day", "historical (confirmed)", ""),
    ("curated.uff_soft_pin_nondeterminism", "legacy UFF step reproducer", "none (bytes)", "historical (confirmed)", ""),
    ("curated.weddell_determinism_f", "null run null6k_b read twice", "F as of 08.10. (named)", "historical (confirmed)",
     "judge determinism"),
    ("curated.weddell_determinism", "null run null6k_b read twice", "version 27 (named)", "historical (confirmed)", ""),
    ("curated.", "loop record", "version of its time", "historical (loop record)", "check the entry's source"),
    ("si.fair.", FROZEN + " + competitors (held-out)", FINAL + " (nt6; Molassembler/rxembed provisional)",
     "result, final", ""),
    ("si.determinism.", "frzdet pool builds + competitor repeats", "none (bytes)", "result, final", ""),
    ("si.heldout.", "input set (SMILES)", "none", "build-independent", ""),
    ("si.chemspace.", FROZEN + " (pool reading) + input decomposition", FINAL, "moved 23.11.", "clean shares per class"),
    ("si.stage1.n_set", "input set (held-out list)", "none", "build-independent", ""),
    ("si.stage1.", "competitors on the held-out set", "F3 readings RVS1I (12.10.)", "TO MOVE",
     "superseded by si.fair (final F); re-key or re-read"),
    ("si.topk.pool", FROZEN + " (frames in emitted order)", FINAL, "moved 23.11.", "chelate-aware hooks"),
    ("si.topk.", "bench set: " + FROZEN + " + competitors", FINAL + " (RVBF4)", "moved 23.11.", ""),
    ("si.taxonomy.", FROZEN + " (pool reading)", FINAL, "moved 23.11.", ""),
    ("si.cost.", "pool build at the freeze commit (frzdet_a) + bench + xTB", FINAL + " (RVBF4)", "moved 23.11.", "no build cache"),
    ("si.xtb.", "bench set: " + FROZEN + " + competitors, GFN2-xTB (MANTA rerun 23.11.)", FINAL + " (RVBF4)", "moved 23.11.",
     "level C held-out xTB pending"),
    ("comparison.", "bench set: " + FROZEN + " + competitors", FINAL + " (RVBF4)", "moved 23.11.",
     "preliminary comparison, enters no ranking"),
    ("landings.", "landing A/B arms", "version of their time", "historical", ""),
    ("ab.", "landing A/B arms", "version of their time", "historical", ""),
    ("verdict", "landing verdicts", "version of their time", "historical", ""),
    ("loop.", "loop record", "version of its time", "historical", ""),
    ("trajectory", "landing arms", "mixed (version of their time)", "historical", ""),
    ("runtime.pool", "pool build at the freeze commit (frzdet_a, server)", "none", "moved 23.11.", "no build cache"),
    ("meta.", "registry", "", "meta", ""),
    ("", FROZEN + " (pool_6000, read entries incl. re-read)", FINAL, "moved 23.11.",
     "build_paper_data.py on the frozen reading"),
]


def origin_of_key(k):
    for pre, b, j, c, n in RULES:
        if k.startswith(pre):
            return b, j, c, n
    return RULES[-1][1:]


def build_note():
    draft, out = sys.argv[1], sys.argv[2]
    reg = {}
    for f, pre in (("paper_numbers.json", ""), ("si_analysis_numbers.json", ""), ("curated_numbers.json", "curated.")):
        for k, e in json.load(open(os.path.join(draft, "data", f))).items():
            if isinstance(e, dict):
                reg[pre + k] = e
    uses = defaultdict(list)
    for fn in sorted(f for f in os.listdir(draft) if f.endswith(".tex") and f != "pn_macros.tex"):
        for i, line in enumerate(open(os.path.join(draft, fn), errors="replace"), 1):
            if line.lstrip().startswith("%"):
                continue
            for k in USE.findall(line):
                uses[k].append(f"{fn}:{i}")
    fam = defaultdict(lambda: {"keys": set(), "uses": []})
    for k, u in uses.items():
        parts = k.split(".")
        f = ".".join(parts[:3]) if k.startswith(("curated.", "si.")) else ".".join(parts[:2])
        fam[f]["keys"].add(k)
        fam[f]["uses"] += u
    rows = []
    for f in sorted(fam):
        b, j, c, n = origin_of_key(f)
        src = ""
        for cand in sorted(reg, key=len, reverse=True):
            if f.startswith(cand) or cand.startswith(f):
                src = str(reg[cand].get("source", ""))[:120]
                break
        files = sorted({u.split(":")[0] for u in fam[f]["uses"]})
        rows.append((c, f, len(fam[f]["keys"]), len(fam[f]["uses"]), ", ".join(files), b, j, n, src))
    by_cls = defaultdict(int)
    for r in rows:
        by_cls[r[0]] += r[3]
    with open(out, "w") as fh:
        fh.write("# Zahlenherkunft: jeder \\PN-Schluessel des Entwurfs (Stand 23.11.2026)\n\n")
        fh.write("Regel des Autors (23.11.2026): Zahlen, die das ERGEBNIS der Konstruktion beschreiben, stehen auf dem "
                 "eingefrorenen Bau (c3189ce42) unter der finalen WEDDELL-Version (7f75025a); Zahlen der "
                 "SCHLEIFENGESCHICHTE bleiben, wie sie damals gemessen wurden, und der Text nennt ihre Augenversion.\n\n"
                 "Erzeugt mit agent_workspace PENDINGS_2026_11_23/number_provenance.py (Regeln dort, erste passende "
                 "Vorsilbe gewinnt). Zeile = Schluesselfamilie (bis zur dritten Ebene bei curated./si., sonst zweite). "
                 "Die Klasse 'historical (loop record)' ist eine Vorgabe fuer die uebrigen curated-Eintraege und muss je "
                 "Eintrag bestaetigt werden.\n\n")
        fh.write("## Verwendungen je Klasse\n\n| Klasse | Verwendungen im Text |\n|---|---|\n")
        for c, n in sorted(by_cls.items(), key=lambda x: -x[1]):
            fh.write(f"| {c} | {n} |\n")
        fh.write("\n## Schluesselfamilien\n\n| Klasse | Familie | Schluessel | Verwendungen | Dateien | Bau | Auge | "
                 "Anmerkung | Quelle (Register) |\n|---|---|---|---|---|---|---|---|---|\n")
        for r in sorted(rows):
            fh.write("| " + " | ".join(str(x).replace("|", "/") for x in r) + " |\n")
    print(f"{len(uses)} keys, {len(rows)} families -> {out}")
    for c, n in sorted(by_cls.items(), key=lambda x: -x[1]):
        print(f"  {c}: {n} uses")


if __name__ == "__main__":
    build_note()
