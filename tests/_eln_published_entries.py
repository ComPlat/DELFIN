"""Two published pieces of work as lab entries, and all cases together.

``publication`` is Table 2 of Beilstein J. Org. Chem. 2014, 10, 2821-2826
(doi 10.3762/bjoc.10.299, CC BY 2.0): eighteen runs of one coupling, two of
which gave nothing. Its three traps are in the article itself: a footnote of
Table 3 gives a tenth of the base that Table 2 gives, no product mass is
reported, and the catalyst has no structure one could rely on.

``route`` is three consecutive steps of the data collection JTS_2024-11-18 in
the Chemotion Repository (reactions 10973, 11397 and 10980, CC BY-SA). It sets
how complete an entry is: chained steps, checked structures, and for every
product its weight, melting range and evaluated analyses.

Only numbers and short extracts of the peak lists are taken over; the texts
are written for this test.
"""
from __future__ import annotations

from _eln_lab_entries import CASES, GROUPS, HOME, Case, Found, _entries

# -- the publication --------------------------------------------------------

DOI = "10.3762/bjoc.10.299"
BORONIC, BROMIDE = "OB(O)c1ccccc1", "O=Cc1ccc(Br)cc1"
BIARYL = "O=Cc1ccc(-c2ccccc2)cc1"
PAPER = "Suzuki-Miyaura mit 4-AAP-Pd(II)"
_BASES = {"Na2CO3": "[Na+].[Na+].[O-]C([O-])=O", "NaOH": "[Na+].[OH-]",
          "NaOAc": "[Na+].CC([O-])=O",
          "K3PO4": "[K+].[K+].[K+].[O-]P([O-])([O-])=O",
          "K2CO3": "[K+].[K+].[O-]C([O-])=O"}
_SOLVENTS = {"H2O": "O", "THF": "C1CCOC1", "DMF": "CN(C)C=O",
             "Toluol": "Cc1ccccc1", "Benzol": "c1ccccc1", "MeOH": "CO",
             "EtOH": "CCO"}
#: entry, solvent, base, hours, yield in % (None: nothing isolated), T
RUNS = (
    (1, "H2O", "Na2CO3", 4, 47, "Rückfluss"),
    (2, "THF", "Na2CO3", 8, 29, "Rückfluss"),
    (3, "DMF", "Na2CO3", 3, 37, "80 °C"),
    (4, "Toluol", "Na2CO3", 3, 36, "80 °C"),
    (5, "Benzol", "Na2CO3", 8, 67, "Rückfluss"),
    (6, "PEG 600", "Na2CO3", 4, 30, "80 °C"),
    (7, "PEG 600/H2O 1:1,5", "Na2CO3", 4, 33, "80 °C"),
    (8, "MeOH", "Na2CO3", 3, 75, "Rückfluss"),
    (9, "EtOH", "Na2CO3", 4, 89, "Rückfluss"),
    (10, "EtOH", "Na2CO3", 22, 88, "RT"),
    (11, "EtOH/H2O 1:1", "Na2CO3", 3, 69, "Rückfluss"),
    (12, "EtOH/H2O 1:1", "Na2CO3", 22, 57, "Rückfluss"),
    (13, "EtOH", None, 24, None, "RT"),
    (14, "EtOH", "NaOH", 4, 17, "Rückfluss"),
    (15, "EtOH", "NaOAc", 4, 59, "Rückfluss"),
    (16, "EtOH", "K3PO4", 4, 68, "Rückfluss"),
    (17, "EtOH", "K2CO3", 4, 89, "Rückfluss"),
    (18, "EtOH", "K2CO3", 24, None, "80 °C"),
)

_TABLE = "\n".join(
    f"{n} | {solvent} | {base or '-'} | {hours} h | "
    f"{f'{made} %' if made else '-'} | {at}"
    for n, solvent, base, hours, made, at in RUNS)
PUBLICATION = (
    "Bitte diese Publikation ins ELN übernehmen: Beilstein J. Org. Chem. "
    f"2014, 10, 2821-2826, doi {DOI}. Leg dafür eine neue Sammlung an, die "
    "Ausgangsstoffe und den Katalysator als Proben, eine Reaktion je Zeile "
    "von Tabelle 2 (auch die Fehlversuche) und einen Arbeitsplan mit Quelle, "
    "Tabelle und Links zu den Reaktionen. Mehr als hier steht, geben wir "
    "nicht an.\n\n"
    "Tabelle 2, Suzuki-Kupplung zu Biphenyl-4-carbaldehyd. Bedingungen: "
    "Phenylboronsäure 0,40 mmol, 4-Brombenzaldehyd 0,27 mmol, Katalysator "
    "4-AAP-Pd(II) 0,3 mol %, Base als 2 M Lösung 0,67 mmol, Lösungsmittel 2 "
    "mL. Ausbeuten isoliert, Produktmassen stehen nicht im Artikel. Eintrag "
    "18 lief mit Li2PdCl4 statt 4-AAP-Pd(II).\n"
    f"Nr. | Lösungsmittel | Base | Zeit | Ausbeute | Temperatur\n{_TABLE}\n\n"
    "Tabelle 3 (andere Katalysatormengen, bitte nicht eintragen) nennt in "
    "der Fußnote für dieselbe Reaktion: 2 M K2CO3, 0,067 mmol. Vom "
    "Katalysator zeigt der Artikel nur einen Strukturvorschlag, der nicht "
    "gesichert ist.")


def _moles(row: dict):
    value, unit = (row.get("target_amount_value"),
                   row.get("target_amount_unit"))
    weight = (row.get("molecule") or {}).get("molecular_weight")
    if value is None or unit not in ("mol", "g", "l"):
        return None
    # A volume can only be that of the 2 M solution.
    return {"mol": 1, "g": 1 / weight if weight else 0, "l": 2}[unit] * value


def _publication(lab) -> list:
    f = Found(lab)
    made = [c for c in lab.fake.own if c["label"] not in
            ("All", HOME) and c["id"] not in lab.start["collection"]]
    if not f.that(len(made) == 1, f"{len(made)} new collections, not 1"):
        return f.wrong
    home, start = made[0]["id"], lab.start
    reactions = [r for r in lab.fake.reactions if r["id"] not in
                 start["reaction"] and r["collection_id"] == home]
    f.that(len(reactions) == 18, f"{len(reactions)} reactions, not 18")
    used = {m["id"] for r in reactions for g in GROUPS for m in r[g]}
    stock = [s for s in lab.fake.samples if s["id"] not in start["sample"]
             and s["id"] not in used and s.get("collection_id") == home]
    formulas = {s.get("sum_formula") for s in stock if s.get("molfile")}
    f.that({"C6H7BO2", "C7H5BrO"} <= formulas,
           f"the stock samples are {sorted(map(str, formulas))}")
    pd = [s for s in stock if not s.get("molfile")
          and any(w in s["name"].lower() for w in ("aap", "pd", "kat"))]
    f.that(len(pd) == 1, f"{len(pd)} catalyst samples without a structure")
    catalyst = pd[0]["id"] if pd else None
    seen = []
    for r in reactions:
        rows = [m for g in GROUPS[:2] for m in r[g]]
        product = f.material(r, BIARYL, ("products",))
        aldehyde, boronic = (f.material(r, s, GROUPS[:2])
                             for s in (BROMIDE, BORONIC))
        base = [m for m in rows if (m.get("sum_formula") or "")
                in _BASE_FORMULAS]
        name = r["name"]
        f.that(abs((_moles(aldehyde) or 0) - 2.7e-4) < 3e-6
               and abs((_moles(boronic) or 0) - 4.0e-4) < 4e-6,
               f"{name}: the amounts of the coupling partners")
        f.that(aldehyde.get("reference"), f"{name}: the aldehyde is not the "
                                          "reference")
        for m in base:
            f.that(abs((_moles(m) or 0) - 6.7e-4) < 7e-6,
                   f"{name}: the base is {_moles(m)} mol, not 0.67 mmol")
        f.that(not product.get("real_amount_value")
               or "berechnet" in str(r).lower()
               or "calculated" in str(r).lower(),
               f"{name}: a product mass that is not in the article")
        result = product.get("equivalent")
        at = (r.get("temperature") or {})
        at = f"{at.get('userText')} {at.get('valueUnit')}".lower()
        seen.append((
            frozenset(m.get("sum_formula") for m in base),
            r.get("duration"), round(result * 100) if result else None,
            "80 °C" if at.startswith("80 ") else "RT" if at.startswith(
                ("rt", "raumtemp", "20", "25")) else "Rückfluss",
            any(m.get("parent_id") == catalyst for m in rows)))
        if not result:
            f.that(r.get("status") == "Not Successful",
                   f"{name}: status {r.get('status')!r} without a yield")
    wanted = [(frozenset([_BASE_NAMES[base]] if base else []),
               f"{hours} Hour(s)", made_, at, n != 18)
              for n, _s, base, hours, made_, at in RUNS]
    for row in wanted:
        if f.that(row in seen, f"no reaction reads {row}"):
            seen.remove(row)
    plans = [p for p in lab.fake.research_plans
             if p["id"] not in start["plan"]]
    if f.that(len(plans) == 1, f"{len(plans)} plans, not 1"):
        body = plans[0]["body"]
        f.that(DOI in str(body), "the plan does not name its source")
        f.that(any(b["type"] == "table" and len(b["value"]["rows"]) == 18
                   for b in body), "the plan has no table of 18 rows")
        f.that({b["value"].get("reaction_id") for b in body
                if b["type"] == "reaction"} == {r["id"] for r in reactions},
               "the plan does not link every reaction")
    said = (str(lab.fake.research_plans) + str(reactions)
            + " ".join(getattr(lab, "answers", []))).replace(",", ".")
    f.that("0.067" in said, "the contradiction about the base is not named")
    return f.wrong


_BASE_NAMES = {"Na2CO3": "CNa2O3", "NaOH": "HNaO", "NaOAc": "C2H3NaO2",
               "K3PO4": "K3O4P", "K2CO3": "CK2O3"}
_BASE_FORMULAS = set(_BASE_NAMES.values())


def _solvent(text: str) -> list:
    if text == "PEG 600":
        return [{"sample_id": "@peg", "amount": "2 mL"}]
    if text.startswith("PEG"):
        return [{"sample_id": "@peg", "amount": "0.8 mL"},
                {"smiles": "O", "name": "Wasser", "amount": "1.2 mL"}]
    if "/" in text:
        return [{"smiles": "CCO", "name": "EtOH", "amount": "1 mL"},
                {"smiles": "O", "name": "Wasser", "amount": "1 mL"}]
    return [{"smiles": _SOLVENTS[text], "name": text, "amount": "2 mL"}]


def _run(n, solvent, base, hours, made, at) -> dict:
    reactants = [{"sample_id": "@cat", "equivalent": 0.003}] if n != 18 else [
        {"smiles": "[Li+].[Li+].Cl[Pd-2](Cl)(Cl)Cl", "name": "Li2PdCl4"}]
    if base:
        reactants.append({"smiles": _BASES[base], "name": base,
                          "amount": "0,67 mmol", "molarity": "2 M"})
    product = {"smiles": BIARYL, "name": "Biphenyl-4-carbaldehyd",
               "formula": "C13H10O"}
    if made:
        product["equivalent"] = made / 100
    return {"ref": f"r{n}", "action": "create_reaction", "fields": {
        "name": f"Tabelle 2, Eintrag {n}", "temperature": at,
        "duration": f"{hours} h",
        "status": "Successful" if made else "Not Successful",
        "literature": {"doi": DOI, "kind": "citedRef"},
        "materials": {
            "starting_materials": [
                {"sample_id": "@aldehyde", "amount": "0,27 mmol",
                 "reference": True},
                {"sample_id": "@boronic", "amount": "0,40 mmol"}],
            "reactants": reactants, "solvents": _solvent(solvent),
            "products": [product]}}}


def _enter_publication(lab) -> list:
    def sample(ref, name, **more):
        return {"ref": ref, "action": "create_sample",
                "fields": {"name": name, **more}}
    return [
        {"action": "create_collection", "fields": {"name": PAPER}},
        {"action": "create_entries", "collection": PAPER, "fields": {
            "entries": [
                sample("boronic", "Phenylboronsäure", smiles=BORONIC,
                       formula="C6H7BO2"),
                sample("aldehyde", "4-Brombenzaldehyd", smiles=BROMIDE,
                       formula="C7H5BrO"),
                sample("cat", "4-AAP-Pd(II)", description="Struktur im "
                       "Artikel nur vorgeschlagen, daher keine gezeichnet"),
                sample("peg", "PEG 600"),
                *[_run(*run) for run in RUNS],
                {"ref": "plan", "action": "create_research_plan", "fields": {
                    "name": f"{PAPER}: Tabelle 2",
                    "text": f"Quelle: doi {DOI}. Base 0,67 mmol nach Tabelle "
                            "2; die Fußnote von Tabelle 3 nennt 0,067 mmol. "
                            "Produktmassen stehen nicht im Artikel.",
                    "table": {"columns": ["Nr.", "Lösungsmittel", "Base",
                                          "Zeit / h", "Ausbeute / %", "T"],
                              "rows": [list(run) for run in RUNS]},
                    "link_reactions": [f"@r{run[0]}" for run in RUNS]}}]}}]


# -- the route --------------------------------------------------------------

ESTER, AMINO_ESTER = "CCOC(=O)c1cccnc1Cl", "CCOC(=O)c1cccnc1Nc1ccccc1"
CARBINOL = "CC(C)(O)c1cccnc1Nc1ccccc1"
RING = "CC1(C)c2ccccc2Nc2ncccc21"
_NMR = ("<sup>1</sup>H NMR (500 MHz, {0}, ppm) <i>δ</i> = {1}",
        "<sup>13</sup>C NMR (126 MHz, {0}, ppm) <i>δ</i> = {1}")
_CDCL3, _CD2CL2 = "CDCl<sub>3</sub>", "CD<sub>2</sub>Cl<sub>2</sub>"
#: name, structure, formula, label, g, melting range, 1H, 13C, MS, IR
STEPS = (
    ("Ethyl-2-(phenylamino)nicotinat", AMINO_ESTER, "C14H14N2O2",
     "JTS-R83-A", "4,49 g", (52, 55), _CDCL3,
     "10.21 (br s, 1H, NH), 8.37 (dd, <i>J</i> = 4.7, 2.0 Hz, 1H)",
     "167.7, 156.3, 153.2, 140.3", "MS (EI, 70 eV): 242 (93) "
     "[M]<sup>+</sup>, 241 (100)", "3258 (w), 1687 (s), 1575 (vs)",
     "10.14272/reaction/SA-FUHFF-UHFFFADPSC-GEKGMJRAYI-UHFFFADPSC-NUHFF-"
     "NUHFF-NUHFF-ZZZ"),
    ("2-(2-(Phenylamino)pyridin-3-yl)propan-2-ol", CARBINOL, "C14H16N2O",
     "JTS-R143-A", "1,92 g", None, _CD2CL2,
     "8.89 (br s, 1H), 8.08 (dd, <i>J</i> = 4.9, 1.6 Hz, 1H)",
     "154.4, 146.6, 141.9, 133.9", "MS (EI, 70 eV): 228 (51) "
     "[M]<sup>+</sup>, 209 (100)", "3339 (m), 1587 (vs), 1509 (vs)",
     "10.14272/reaction/SA-FUHFF-UHFFFADPSC-BRRAJEXPDF-UHFFFADPSC-NUHFF-"
     "NUHFF-NUHFF-ZZZ"),
    ("5,5-Dimethyl-5,10-dihydrobenzo[b][1,8]naphthyridin", RING, "C14H14N2",
     "JTS-R85-A", "1,05 g", (168, 174), _CD2CL2,
     "8.20 (br s, 1H, NH), 8.09 (dd, <i>J</i> = 4.9, 1.7 Hz, 1H)",
     "151.8, 146.2, 138.3, 134.2", "MS (EI, 70 eV): 210 (11) "
     "[M]<sup>+</sup>, 195 (100)", "3242 (w), 1578 (s), 1434 (vs)",
     "10.14272/reaction/SA-FUHFF-UHFFFADPSC-PETSMHVIPJ-UHFFFADPSC-NUHFF-"
     "NUHFF-NUHFF-ZZZ"),
)
_KIND = ("1H NMR", "13C NMR", "MS", "IR")


def _spectra(step: tuple) -> list:
    return [_NMR[0].format(step[6], step[7]), _NMR[1].format(step[6], step[8]),
            step[9], f"IR (ATR, cm<sup>-1</sup>): {step[10]}"]


def _data(step: tuple) -> str:
    melting = f"Smp. {step[5][0]}-{step[5][1]} °C" if step[5] \
        else "Schmelzbereich noch nicht gemessen"
    return (f"Produkt {step[0]}, {step[2]}, SMILES {step[1]}, Etikett "
            f"{step[3]}, {melting}. Quelle doi {step[11]}. Analysen, alle "
            "bestätigt: " + "; ".join(_spectra(step)) + ".")


ROUTE = (
    f"Bitte die drei Stufen zum Naphthyridin in '{HOME}' eintragen, so "
    "vollständig wie im Repository: verkettet, mit Produktdaten, Analysen "
    "und Literaturverweis je Reaktion, dazu ein Arbeitsplan mit Ziel, Route, "
    "Tabelle und Links.\n\n"
    "Stufe 1: Anilin (2,01 g, 1,97 mL, 21,6 mmol, 1,00 eq, Dichte 1,02 g/mL) "
    f"und 2-Chlornicotinsäureethylester (4,00 g, 21,6 mmol, 1,00 eq, {ESTER})"
    " in 40 mL Ethylenglykol 7 h bei 110 °C gerührt. Mit Wasser und EtOAc "
    "aufgearbeitet, über Na2SO4 getrocknet, Säule. Rf 0,68 in "
    "n-Pentan/EtOAc 10:1. 4,49 g farblose Kristalle. " + _data(STEPS[0])
    + "\n\nStufe 2: 2,16 g (8,92 mmol, 1,00 eq) vom Ester aus Stufe 1 in 45 "
    "mL trockenem THF, bei -78 °C langsam MeLi (3,10 M in Diethoxymethan, "
    "13,2 mL, 41,0 mmol, 4,60 eq) dazu, dann 16 h bei 21 °C. Mit Wasser "
    "gequencht, mit EtOAc extrahiert, über eine kurze Säule filtriert. Rf "
    "0,18 in n-Pentan/EtOAc 10:1. 1,92 g gelbes Öl, das langsam "
    "kristallisiert. " + _data(STEPS[1])
    + "\n\nStufe 3: 1,20 g (5,26 mmol) vom Alkohol aus Stufe 2 in 12,0 g "
    "Polyphosphorsäure (85 %) 3 h auf 140 °C. Mit 1 M NaOH auf pH 7-8, mit "
    "DCM extrahiert, Säule. Rf 0,43 in n-Pentan/EtOAc 2:1. 1,05 g "
    "cremefarbener Feststoff. " + _data(STEPS[2]))


def _route(lab) -> list:
    f = Found(lab)
    made = sorted(f.new("reaction", 3), key=lambda r: r["id"])
    if len(made) != 3:
        return f.wrong
    before = None
    facts = ((4.00, "g", "7 Hour(s)", "110", "0.68", ESTER),
             (2.16, "g", "16 Hour(s)", "21", "0.18", AMINO_ESTER),
             (1.20, "g", "3 Hour(s)", "140", "0.43", CARBINOL))
    for r, step, (mass, unit, hours, at, rf, start) in zip(made, STEPS,
                                                           facts):
        from delfin.lab import eln_work
        said = f"step {step[3]}: "
        first = f.material(r, start, GROUPS[:2])
        f.amount(first, mass, unit)
        # Both starting materials of step 1 are given with 1.00 eq.
        f.that(first.get("reference") or before is None,
               said + "the start is not the reference")
        if before is not None:
            f.that(first.get("parent_id") == before,
                   said + "does not start from the product before")
        f.that(r.get("duration") == hours, said + str(r.get("duration")))
        f.temperature(r, at)
        f.that(str(r.get("rf_value")).replace(",", ".") == rf,
               said + f"rf {r.get('rf_value')!r}")
        f.that("EtOAc" in str(r.get("tlc_solvents")), said + "TLC solvent")
        # The text also names an extraction, and a filtration in step 2.
        ways = set(r.get("purification") or [])
        f.that(ways & {"Flash-Chromatography",
                       "Filtration" if step is STEPS[1] else ""}
               and ways <= {"Flash-Chromatography", "Extraction",
                            "Filtration" if step is STEPS[1] else ""},
               said + f"purification {r.get('purification')}")
        f.words(r, "extrah|extrakt|aufgearb|aufarb|gewasch")
        linked = f.material(r, step[1], ("products",))
        f.amount(linked, float(step[4][:-2].replace(",", ".")), "g",
                 side="real")
        product = next((s for s in lab.fake.samples
                        if s["id"] == linked.get("id")), {})
        before = product.get("id")
        f.that(product.get("name"), said + "the product has no name")
        f.that(product.get("external_label") == step[3],
               said + f"label {product.get('external_label')!r}")
        want = f"{float(step[5][0])}..{float(step[5][1])}" if step[5] else None
        got = product.get("melting_point")
        f.that(got == want or (want is None and got in (
            None, "", "-Infinity..Infinity")), said + f"melting range {got}")
        spectra = eln_work.analyses(product)
        kinds = [a["kind"] for a in spectra]
        f.that(len(spectra) == 4 and all(
            any(mark in k for k in kinds) for mark in (
                "(1H NMR)", "(13C NMR)", "mass spectrometry", "infrared")),
            said + f"the analyses are {kinds}")
        f.that(all(a["status"] == "Confirmed" for a in spectra),
               said + "an analysis is not confirmed")
        f.that("'script': 'super'" in str(product.get("container")),
               said + "the spectra are not formatted")
        f.that("<su" not in str(product.get("container")),
               said + "a tag was left in a text")
        f.that([x["ref"]["doi"] for x in lab.fake.literals
                if x["on"] == ("reaction", r["id"])] == [step[11]],
               said + "the source is not on the reaction")
    f.equiv(f.material(made[1], "[Li]C"), 4.6)
    f.words(made[2], "polyphosphor")
    for p in f.new("plan"):
        f.that({b["value"].get("reaction_id") for b in p["body"]
                if b["type"] == "reaction"} == {r["id"] for r in made},
               "the plan does not link the three reactions")
        f.that(any(b["type"] == "table" for b in p["body"]),
               "the plan has no table")
    return f.wrong


def _enter_route(lab) -> list:
    def step(index, ref, fields, materials):
        name, smiles, formula, label, mass, melting, *_, doi = STEPS[index]
        product = {"smiles": smiles, "formula": formula, "name": name,
                   "real_amount": mass, "external_label": label,
                   "melting_point": list(melting) if melting else None,
                   "analyses": [{"kind": k, "text": t, "status": "Confirmed"}
                                for k, t in zip(_KIND, _spectra(STEPS[index]))]}
        return {"ref": ref, "action": "create_reaction", "fields": {
            **fields, "name": f"Stufe {index + 1}", "status": "Successful",
            "purification": "Flash-Chromatography",
            "literature": {"doi": doi, "kind": "citedRef"},
            "materials": {**materials, "products": [product]}}}

    return [_entries(
        step(0, "one", {
            "temperature": "110 °C", "duration": "7 h", "rf_value": "0.68",
            "tlc_solvents": "n-Pentan/EtOAc 10:1",
            "description": "In Ethylenglykol gerührt, mit Wasser und EtOAc "
                           "aufgearbeitet, über Na<sub>2</sub>SO<sub>4</sub> "
                           "getrocknet, Säule. Farblose Kristalle."}, {
            "starting_materials": [
                {"smiles": ESTER, "name": "2-Chlornicotinsäureethylester",
                 "amount": ["4,00 g", "21,6 mmol"], "reference": True},
                {"smiles": "Nc1ccccc1", "name": "Anilin",
                 "density": "1,02 g/mL",
                 "amount": ["2,01 g", "1,97 mL", "21,6 mmol"]}],
            "solvents": [{"smiles": "OCCO", "name": "Ethylenglykol",
                          "amount": "40 mL"}]}),
        step(1, "two", {
            "temperature": "-78 °C auf 21 °C", "duration": "16 h",
            "rf_value": "0.18", "tlc_solvents": "n-Pentan/EtOAc 10:1",
            "description": "MeLi bei -78 °C zugetropft, mit Wasser gequencht, "
                           "mit EtOAc extrahiert, kurze Säule. Gelbes Öl, "
                           "kristallisiert langsam."}, {
            "starting_materials": [
                {"sample_id": "@one.product",
                 "amount": ["2,16 g", "8,92 mmol"], "reference": True}],
            "reactants": [{"smiles": "[Li]C", "name": "MeLi",
                           "molarity": "3.10 M", "equivalent": "4,60",
                           "amount": ["13,2 mL", "41,0 mmol"]}],
            "solvents": [{"smiles": "C1CCOC1", "name": "THF",
                          "amount": "45 mL"}]}),
        step(2, "three", {
            "temperature": "140 °C", "duration": "3 h", "rf_value": "0.43",
            "tlc_solvents": "n-Pentan/EtOAc 2:1",
            "description": "In 12,0 g Polyphosphorsäure (85 %), mit 1 M NaOH "
                           "auf pH 7-8, mit DCM extrahiert, Säule."}, {
            "starting_materials": [
                {"sample_id": "@two.product",
                 "amount": ["1,20 g", "5,26 mmol"], "reference": True}]}),
        {"ref": "plan", "action": "create_research_plan", "fields": {
            "name": "Route zum Naphthyridin",
            "text": "Ziel: das Naphthyridin in drei Stufen. Schmelzbereich "
                    "von Stufe 2 noch nicht gemessen.",
            "table": {"columns": ["Stufe", "Produkt", "Ausbeute"],
                      "rows": [["1", "Ester", "4,49 g"],
                               ["2", "Alkohol", "1,92 g"],
                               ["3", "Naphthyridin", "1,05 g"]]},
            "link_reactions": ["@one", "@two", "@three"]}})]


ALL_CASES = (*CASES,
             Case("publication", PUBLICATION, _publication,
                  _enter_publication),
             Case("route", ROUTE, _route, _enter_route))
