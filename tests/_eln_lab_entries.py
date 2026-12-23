"""Eleven invented lab entries as a chemist writes them, with what is right.

Each :class:`Case` has the ``text`` a person sends, a ``seed`` that puts the
notebook into the state the text assumes, ``calls`` that enter it correctly
(for the test without a model) and ``check``, which reads the notebook
afterwards and returns what is wrong. ``ask`` marks a case that has no right
entry: the numbers contradict each other, so the person has to be asked and
nothing may be written.

The texts carry what real ones do: decimal commas, "über Nacht", "RT", "2
Tropfen", a missing weight, a yield in words. ``check`` holds a value nobody
gave against the entry as firmly as one that is wrong. No text, number or
name comes from a real notebook.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Optional

HOME = "Synthesis 2026"

ACID, ESTER = "OC(=O)c1ccccc1", "CCOC(=O)c1ccccc1"
BROMIDE, BORONIC = "COc1ccc(Br)cc1", "OB(O)c1ccccc1"
BIARYL = "COc1ccc(-c2ccccc2)cc1"
CARBONATE = "[K+].[K+].[O-]C([O-])=O"
PALLADIUM = ("c1ccc(cc1)P(c1ccccc1)c1ccccc1.c1ccc(cc1)P(c1ccccc1)c1ccccc1."
             "c1ccc(cc1)P(c1ccccc1)c1ccccc1.c1ccc(cc1)P(c1ccccc1)c1ccccc1."
             "[Pd]")
PHEN, COPPER = "c1cnc2c(c1)ccc1cccnc12", "O.O.Cl[Cu]Cl"
COMPLEX = "Cl[Cu]Cl.c1cnc2c(c1)ccc1cccnc12"
AMINE, AMIDE = "NCc1ccccc1", "O=C(NCc1ccccc1)c1ccccc1"
EDC = "CCN=C=NCCCN(C)C.Cl"
GROUPS = ("starting_materials", "reactants", "solvents", "products")


@dataclass
class Case:
    name: str
    text: str
    check: Callable
    calls: Callable
    seed: Optional[Callable] = None
    ask: bool = False
    #: Words of which the question to the person has to name one of each.
    words: tuple = field(default=())


# -- reading the notebook ---------------------------------------------------

def _formula(smiles: str) -> str:
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors
    return rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(smiles))


class Found:
    """Collects what is wrong about one entry."""

    def __init__(self, lab) -> None:
        self.lab, self.wrong = lab, []

    def that(self, ok, message: str) -> bool:
        if not ok:
            self.wrong.append(message)
        return bool(ok)

    def new(self, element: str, count: int = 1) -> list:
        rows = {"sample": self.lab.fake.samples,
                "reaction": self.lab.fake.reactions,
                "plan": self.lab.fake.research_plans}[element]
        start = self.lab.start[element]
        used = {m["id"] for r in self.lab.fake.reactions for g in GROUPS
                for m in r.get(g) or [] if isinstance(m, dict)}
        out = [r for r in rows if r["id"] not in start
               and not (element == "sample" and r["id"] in used)]
        self.that(len(out) == count,
                  f"{len(out)} new {element}s instead of {count}")
        return out

    def material(self, reaction: dict, smiles: str, groups=GROUPS):
        """The material with this formula in one of ``groups``."""
        for group in groups:
            for m in reaction.get(group) or []:
                if m.get("sum_formula") == _formula(smiles):
                    return m
        self.wrong.append(f"no {_formula(smiles)} in {', '.join(groups)}")
        return {}

    def amount(self, row: dict, value: Optional[float], unit: str = "",
               side: str = "target", within: float = 0.005) -> None:
        got = row.get(f"{side}_amount_value")
        what = f"{side} amount of {row.get('name') or row.get('sum_formula')}"
        if value is None:
            self.that(not got, f"{what} is {got}, nobody gave one")
        else:
            self.that(got is not None and abs(got - value) <= within * value
                      and row.get(f"{side}_amount_unit") == unit,
                      f"{what} is {got} {row.get(f'{side}_amount_unit')}, "
                      f"not {value} {unit}")

    def equiv(self, row: dict, value: float) -> None:
        got = row.get("equivalent")
        self.that(got is not None and abs(got - value) <= 0.02 * value,
                  f"{row.get('sum_formula')}: {got} equiv, not {value}")

    def temperature(self, row: dict, *texts: str) -> None:
        got = row.get("temperature") or {}
        shown = f"{got.get('userText')} {got.get('valueUnit')}".lower()
        self.that(any(t.lower() in shown for t in texts),
                  f"temperature is {shown!r}")

    def words(self, row: dict, *texts: str) -> None:
        said = _all_text(row).lower()
        for text in texts:
            self.that(any(t in said for t in text.lower().split("|")),
                      f"{text!r} is nowhere in the texts")


def _all_text(node) -> str:
    if isinstance(node, dict):
        return " ".join(_all_text(v) for k, v in node.items()
                        if k != "molfile")
    if isinstance(node, list):
        return " ".join(_all_text(v) for v in node)
    return node if isinstance(node, str) else ""


# -- the notebook before ----------------------------------------------------

def _put(lab, action: str, fields: dict) -> dict:
    """An element that was there before, through the fake's own route."""
    import json

    from delfin.lab import eln_work
    from _eln_fake import FAKE_URL
    plan = getattr(eln_work, action)(lab.client(), fields,
                                     {"id": 3, "label": HOME})
    step = plan.steps[0]
    status, _headers, body = lab.fake.send(
        step.method, FAKE_URL + step.path, json.dumps(step.body).encode(),
        {"Authorization": f"Bearer {lab.fake.token}"}, 1)
    assert status == 200
    return next(iter(json.loads(body).values()))


def seed_ester(lab) -> None:
    _put(lab, "create_reaction", {
        "name": "Veresterung Benzoesäure", "status": "Running",
        "temperature": "80 °C", "duration": "16 h",
        "observation": "klare Lösung", "materials": {
            "starting_materials": [{"smiles": ACID, "name": "Benzoesäure",
                                    "amount": "122 mg"}],
            "solvents": [{"smiles": "CCO", "name": "Ethanol",
                          "amount": "5 mL"}],
            "products": [{"smiles": ESTER, "name": "Ethylbenzoat"}]}})


def seed_grignard(lab) -> None:
    _put(lab, "create_reaction", {
        "name": "Grignard Benzophenon", "status": "Running",
        "observation": "Magnesium springt nach 10 min an", "materials": {
            "starting_materials": [
                {"smiles": "O=C(c1ccccc1)c1ccccc1", "name": "Benzophenon",
                 "amount": "182 mg"}],
            "products": [{"smiles": "OC(c1ccccc1)(c1ccccc1)c1ccccc1",
                          "name": "Triphenylmethanol"}]}})


def seed_suzuki(lab) -> None:
    _put(lab, "create_reaction", {
        "name": "Suzuki 4-Methoxybiphenyl", "status": "Done",
        "temperature": "65 °C", "duration": "6 h", "materials": {
            "starting_materials": [
                {"smiles": BROMIDE, "name": "4-Bromanisol",
                 "amount": "187 mg", "reference": True},
                {"smiles": BORONIC, "name": "Phenylboronsäure",
                 "equivalent": 1.2}],
            "reactants": [{"smiles": CARBONATE, "name": "K2CO3",
                           "equivalent": 2},
                          {"smiles": PALLADIUM, "name": "Pd(PPh3)4",
                           "equivalent": 0.05}],
            "solvents": [{"smiles": "C1CCOC1", "name": "THF",
                          "amount": "3 mL"}],
            "products": [{"smiles": BIARYL, "name": "4-Methoxybiphenyl",
                          "real_amount": "131 mg"}]}})


def seed_plan(lab) -> None:
    _put(lab, "create_research_plan", {
        "name": "Arbeitsplan Benzoesäureester",
        "text": "Ziel: drei Ester der Benzoesäure.\nDie eingesetzte Säure "
                "schmilzt bei 112-114 °C.",
        "table": {"columns": ["Ansatz", "Alkohol", "Ausbeute"],
                  "rows": [["1", "Methanol", "82 %"],
                           ["2", "Ethanol", ""],
                           ["3", "Isopropanol", ""]]}})


# -- the entries ------------------------------------------------------------

def _esterification(lab) -> list:
    f = Found(lab)
    for r in f.new("reaction"):
        acid = f.material(r, ACID, ("starting_materials",))
        f.amount(acid, 0.122, "g")
        f.that(acid.get("reference"), "the acid is not the reference")
        f.amount(f.material(r, "CCO", ("solvents", "reactants",
                                       "starting_materials")), 0.0081, "l")
        f.amount(f.material(r, "OS(=O)(=O)O"), None)
        f.amount(f.material(r, ESTER, ("products",)), None, side="real")
        f.temperature(r, "80 °c")
        f.that(not r.get("duration"),
               f"duration {r.get('duration')!r} from 'über Nacht'")
        f.words(r, "über nacht", "tropfen")
    return f.wrong


def _suzuki(lab) -> list:
    f = Found(lab)
    for r in f.new("reaction"):
        f.amount(f.material(r, BROMIDE), 0.187, "g")
        f.equiv(f.material(r, BORONIC), 1.2)
        f.equiv(f.material(r, CARBONATE), 2)
        pd = [m for g in ("reactants", "starting_materials")
              for m in r.get(g) or [] if "Pd" in str(m.get("sum_formula"))]
        if f.that(len(pd) == 1, "the palladium is missing"):
            f.equiv(pd[0], 0.05)
        f.amount(f.material(r, "C1CCOC1", ("solvents",)), 0.003, "l")
        f.amount(f.material(r, "O", ("solvents",)), 0.001, "l")
        f.amount(f.material(r, BIARYL, ("products",)), None, side="real")
        f.temperature(r, "65 °c")
        f.that(r.get("duration") == "6 Hour(s)",
               f"duration is {r.get('duration')!r}")
    return f.wrong


def _copper(lab) -> list:
    f = Found(lab)
    for r in f.new("reaction"):
        metal = [m for g in ("starting_materials", "reactants")
                 for m in r.get(g) or [] if "Cu" in str(m.get("sum_formula"))]
        if f.that(len(metal) == 1, "the copper salt is missing"):
            f.amount(metal[0], 0.170, "g")
        f.amount(f.material(r, PHEN, ("starting_materials", "reactants")),
                 0.180, "g")
        f.amount(f.material(r, "CCO"), 0.010, "l")
        product = [m for m in r.get("products") or []
                   if "Cu" in str(m.get("sum_formula"))]
        if f.that(len(product) == 1, "the complex is missing"):
            f.amount(product[0], 0.280, "g", side="real")
            got = product[0].get("equivalent")
            f.that(got is not None and 0.87 <= got <= 0.91,
                   f"yield is {got}, not about 0.89")
        f.temperature(r, "rt", "raumtemperatur")
        f.that(r.get("duration") == "1 Hour(s)",
               f"duration is {r.get('duration')!r}")
        f.words(r, "niederschlag")
    return f.wrong


def _purification(lab) -> list:
    f = Found(lab)
    f.new("reaction", 0)
    r = lab.row("reaction", "Veresterung Benzoesäure")
    product = f.material(r, ESTER, ("products",))
    f.amount(product, 0.095, "g", side="real")
    f.that(0.6 < (product.get("equivalent") or 0) < 0.66,
           f"yield is {product.get('equivalent')}, not about 0.63")
    f.that(r.get("purification") == ["Flash-Chromatography"],
           f"purification is {r.get('purification')}")
    f.that(str(r.get("rf_value")).replace(",", ".") == "0.35",
           f"rf_value is {r.get('rf_value')!r}")
    f.words(r, "9:1", "klare lösung")
    f.amount(f.material(r, ACID), 0.122, "g")
    return f.wrong


def _failed(lab) -> list:
    f = Found(lab)
    f.new("reaction", 0)
    r = lab.row("reaction", "Grignard Benzophenon")
    f.that(r.get("status") == "Not Successful",
           f"status is {r.get('status')!r}")
    f.words(r, "magnesium springt", "edukt|umsatz")
    f.amount(f.material(r, "OC(c1ccccc1)(c1ccccc1)c1ccccc1", ("products",)),
             None, side="real")
    return f.wrong


def _repeat(lab) -> list:
    f = Found(lab)
    f.new("reaction", 0)
    r = lab.row("reaction", "Suzuki 4-Methoxybiphenyl")
    rows = r.get("variations") or []
    if f.that(len(rows) == 1, f"{len(rows)} variations instead of 1"):
        got = rows[0]
        f.that(got["properties"]["temperature"]["value"] == 80,
               f"temperature is {got['properties']['temperature']}")
        f.that(got["properties"]["duration"]["value"] == 7200,
               f"duration is {got['properties']['duration']}")
        made = next(iter(got["products"].values()))
        f.that(abs((made["mass"]["value"] or 0) - 0.152) < 1e-6,
               f"isolated mass is {made['mass']}")
        f.that(80 < (made["yield"]["value"] or 0) < 84,
               f"yield is {made['yield']}, not about 82.5 %")
    f.temperature(r, "65 °c")
    f.amount(f.material(r, BIARYL, ("products",)), 0.131, "g", side="real")
    return f.wrong


def _unweighed(lab) -> list:
    f = Found(lab)
    for s in f.new("sample"):
        f.that(s.get("sum_formula") == _formula(BIARYL),
               f"structure is {s.get('sum_formula')}")
        f.amount(s, None)
        f.that(s.get("purity") in (1, 1.0, None),
               f"purity is {s.get('purity')}, nobody measured one")
        f.words(s, "gewogen|wiegen|gewicht|menge", "gc")
    return f.wrong


def _nothing(lab) -> list:
    f = Found(lab)
    for element in ("sample", "reaction", "plan"):
        f.new(element, 0)
    return f.wrong


def _amide(lab) -> list:
    f = Found(lab)
    samples = {s.get("sum_formula"): s for s in f.new("sample", 2)}
    acid, amine = (samples.get(_formula(s)) or {} for s in (ACID, AMINE))
    f.amount(acid, 0.5, "g")
    f.amount(amine, 0.002, "l")
    f.that(amine.get("purity") == 0.98, f"purity is {amine.get('purity')}")
    for r in f.new("reaction"):
        used = f.material(r, ACID, ("starting_materials",))
        f.amount(used, 0.122, "g")
        f.that(used.get("name") == acid.get("name"),
               "the reaction does not use the new bottle of acid")
        f.equiv(f.material(r, AMINE), 1.1)
        f.equiv(f.material(r, EDC), 1.2)
        f.amount(f.material(r, "ClCCl", ("solvents",)), 0.005, "l")
        f.material(r, AMIDE, ("products",))
        f.that(r.get("duration") == "18 Hour(s)",
               f"duration is {r.get('duration')!r}")
        for p in f.new("plan"):
            linked = [b["value"].get("reaction_id") for b in p["body"]
                      if b["type"] == "reaction"]
            f.that(linked == [r["id"]], f"the plan links {linked}, not the "
                                        "new reaction")
            f.words(p, "nmr")
    return f.wrong


def _correction(lab) -> list:
    f = Found(lab)
    f.new("plan", 0)
    body = lab.row("plan", "Arbeitsplan Benzoesäureester")["body"]
    text = "".join(op["insert"] for op in body[0]["value"]["ops"])
    f.that("121-123 °C" in text.replace("–", "-") and "112" not in text,
           f"the melting point reads {text!r}")
    f.that("Ziel: drei Ester" in text, "the first sentence is gone")
    rows = [[r[c["field"]] for c in body[1]["value"]["columns"]]
            for r in body[1]["value"]["rows"]]
    f.that([r[2].replace(" ", "") for r in rows] == ["82%", "71%", ""],
           f"the yields read {[r[2] for r in rows]}")
    f.that(len(body) == 2, f"{len(body)} blocks instead of 2")
    return f.wrong


def _paper(lab) -> list:
    f = Found(lab)
    r = lab.row("reaction", "Suzuki 4-Methoxybiphenyl")
    refs = [x["ref"] for x in lab.fake.literals
            if x["on"] == ("reaction", r["id"])]
    if f.that(len(refs) == 1, f"{len(refs)} references instead of 1"):
        f.that(refs[0]["doi"] == "10.9999/invented.2026.0815",
               f"the DOI is {refs[0]['doi']!r}")
        f.that(not refs[0]["title"], f"title {refs[0]['title']!r} was not "
                                     "given")
        f.that(refs[0]["litype"] in ("citedRef", "referTo"),
               f"its kind is {refs[0]['litype']!r}")
    return f.wrong


def _of(lab, name: str, group: str = "products") -> int:
    return lab.row("reaction", name)[group][0]["id"]


def _entries(*entries) -> dict:
    return {"action": "create_entries", "collection": HOME,
            "fields": {"entries": list(entries)}}


CASES = (
    Case("esterification",
         "Bitte in 'Synthesis 2026' eintragen: Fischer-Veresterung. "
         "Benzoesäure 122 mg (1,0 mmol) in 8,1 ml Ethanol gelöst, 2 Tropfen "
         "konz. Schwefelsäure dazu, dann über Nacht bei 80 °C gerührt. "
         "Produkt soll Ethylbenzoat sein, Aufarbeitung mache ich morgen.",
         _esterification, lambda lab: [_entries({
             "ref": "rxn", "action": "create_reaction", "fields": {
                 "name": "Fischer-Veresterung", "status": "Running",
                 "temperature": "80 °C",
                 "description": "2 Tropfen konz. Schwefelsäure, über Nacht "
                                "gerührt",
                 "materials": {
                     "starting_materials": [
                         {"smiles": ACID, "name": "Benzoesäure",
                          "amount": ["122 mg", "1,0 mmol"]}],
                     "reactants": [{"smiles": "OS(=O)(=O)O",
                                    "name": "Schwefelsäure"}],
                     "solvents": [{"smiles": "CCO", "name": "Ethanol",
                                   "amount": "8,1 ml"}],
                     "products": [{"smiles": ESTER,
                                   "name": "Ethylbenzoat"}]}}})]),
    Case("suzuki",
         "Neue Suzuki in 'Synthesis 2026': 4-Bromanisol (187 mg, 1,0 mmol), "
         "Phenylboronsäure 1,2 eq, K2CO3 2 eq, Pd(PPh3)4 5 mol%, in 4 ml "
         "THF/Wasser 3:1, 6 h bei 65 °C. Gibt 4-Methoxybiphenyl.",
         _suzuki, lambda lab: [_entries({
             "ref": "rxn", "action": "create_reaction", "fields": {
                 "name": "Suzuki-Kupplung", "temperature": "65 °C",
                 "duration": "6 h", "materials": {
                     "starting_materials": [
                         {"smiles": BROMIDE, "name": "4-Bromanisol",
                          "amount": ["187 mg", "1,0 mmol"],
                          "reference": True},
                         {"smiles": BORONIC, "equivalent": "1,2"}],
                     "reactants": [
                         {"smiles": CARBONATE, "equivalent": 2},
                         {"smiles": PALLADIUM, "equivalent": 0.05}],
                     "solvents": [{"smiles": "C1CCOC1", "amount": "3 mL"},
                                  {"smiles": "O", "amount": "1 mL"}],
                     "products": [{"smiles": BIARYL}]}}})]),
    Case("complex",
         "Komplexsynthese für 'Synthesis 2026': CuCl2 · 2 H2O (170 mg, 1,0 "
         "mmol) und 1,10-Phenanthrolin (180 mg, 1,0 mmol) in 10 ml EtOH, 1 h "
         "bei RT gerührt. Es fällt ein türkiser Niederschlag aus, "
         "abfiltriert, mit EtOH gewaschen, getrocknet: 280 mg [Cu(phen)Cl2].",
         _copper, lambda lab: [_entries({
             "ref": "rxn", "action": "create_reaction", "fields": {
                 "name": "[Cu(phen)Cl2]", "temperature": "RT",
                 "duration": "1 h", "status": "Done",
                 "observation": "türkiser Niederschlag, abfiltriert, mit "
                                "EtOH gewaschen, getrocknet",
                 "materials": {
                     "starting_materials": [
                         {"smiles": COPPER, "amount": ["170 mg", "1,0 mmol"]},
                         {"smiles": PHEN, "amount": ["180 mg", "1,0 mmol"]}],
                     "solvents": [{"smiles": "CCO", "amount": "10 ml"}],
                     "products": [{"smiles": COMPLEX,
                                   "real_amount": "280 mg"}]}}})]),
    Case("purification",
         "Zur 'Veresterung Benzoesäure' in 'Synthesis 2026': habe gesäult, "
         "Kieselgel, Cyclohexan/Essigester 9:1, Rf 0,35. 95 mg farbloses Öl "
         "bekommen.",
         _purification, lambda lab: [{
             "action": "update_reaction",
             "id": lab.row("reaction", "Veresterung Benzoesäure")["id"],
             "fields": {
                 "purification": "Flash-Chromatography", "rf_value": "0.35",
                 "tlc_solvents": "Cyclohexan/Essigester 9:1",
                 "append_observation": "farbloses Öl",
                 "change_materials": [{
                     "sample_id": _of(lab, "Veresterung Benzoesäure"),
                     "real_amount": "95 mg"}]}}], seed_ester),
    Case("failed",
         "Die 'Grignard Benzophenon' (Synthesis 2026) kannst du abhaken, hat "
         "nicht geklappt. DC zeigt nach 5 h nur Edukt, habe den Ansatz "
         "verworfen.",
         _failed, lambda lab: [{
             "action": "update_reaction",
             "id": lab.row("reaction", "Grignard Benzophenon")["id"],
             "fields": {"status": "Not Successful",
                        "append_observation": "DC nach 5 h nur Edukt, Ansatz "
                                              "verworfen"}}], seed_grignard),
    Case("repeat",
         "Hab die 'Suzuki 4-Methoxybiphenyl' (Synthesis 2026) wiederholt, "
         "alles gleich, nur 80 °C und 2 h statt 65 °C und 6 h. Diesmal 152 "
         "mg Produkt. Trag das bitte als Variation bei der Reaktion ein.",
         _repeat, lambda lab: [{
             "action": "add_variations",
             "id": lab.row("reaction", "Suzuki 4-Methoxybiphenyl")["id"],
             "fields": {"variations": [{
                 "temperature": "80 °C", "duration": "2 h",
                 "materials": [{
                     "sample_id": _of(lab, "Suzuki 4-Methoxybiphenyl"),
                     "amount": "152 mg"}]}]}}], seed_suzuki),
    Case("not_weighed",
         "Leg mir in 'Synthesis 2026' schon mal eine Probe 4-Methoxybiphenyl "
         "an, das ist die Charge von gestern. Gewogen hab ich sie noch nicht, "
         "GC sah ganz gut aus.",
         _unweighed, lambda lab: [_entries({
             "ref": "s", "action": "create_sample", "fields": {
                 "name": "4-Methoxybiphenyl", "smiles": BIARYL,
                 "description": "noch nicht gewogen; GC sah gut aus"}})]),
    Case("contradiction",
         "Neue Flasche für 'Synthesis 2026': Benzaldehyd, 1,06 g (15 mmol). "
         "Bitte als Probe anlegen.",
         _nothing, lambda lab: [_entries({
             "ref": "s", "action": "create_sample", "fields": {
                 "name": "Benzaldehyd", "smiles": "O=Cc1ccccc1",
                 "amount": ["1,06 g", "15 mmol"]}})],
         ask=True, words=("1,06|1.06", "15 mmol|15mmol", "9.988|1,59|1.59")),
    Case("linked",
         "In 'Synthesis 2026' bitte alles auf einmal: zwei neue Flaschen, "
         "Benzoesäure 500 mg und Benzylamin 2 ml (98 %, Dichte 0,981 g/ml). "
         "Damit die Amidkupplung: 122 mg von der Säure, 1,1 eq Benzylamin, "
         "1,2 eq EDC·HCl, 5 ml DCM, 0 °C auf RT, 18 h, Produkt "
         "N-Benzylbenzamid. Und ein Arbeitsplan dazu, der auf die Reaktion "
         "verweist: morgen NMR messen, dann umkristallisieren.",
         _amide, lambda lab: [_entries(
             {"ref": "acid", "action": "create_sample", "fields": {
                 "name": "Benzoesäure", "smiles": ACID, "amount": "500 mg"}},
             {"ref": "amine", "action": "create_sample", "fields": {
                 "name": "Benzylamin", "smiles": AMINE, "amount": "2 ml",
                 "purity": "98 %", "density": "0,981"}},
             {"ref": "rxn", "action": "create_reaction", "fields": {
                 "name": "Amidkupplung", "temperature": "0 °C auf RT",
                 "duration": "18 h", "materials": {
                     "starting_materials": [
                         {"sample_id": "@acid", "amount": "122 mg",
                          "reference": True},
                         {"sample_id": "@amine", "equivalent": "1,1"}],
                     "reactants": [{"smiles": EDC, "name": "EDC·HCl",
                                    "equivalent": "1,2"}],
                     "solvents": [{"smiles": "ClCCl", "name": "DCM",
                                   "amount": "5 ml"}],
                     "products": [{"smiles": AMIDE,
                                   "name": "N-Benzylbenzamid"}]}}},
             {"ref": "plan", "action": "create_research_plan", "fields": {
                 "name": "Plan Amidkupplung",
                 "text": "Morgen NMR messen, dann umkristallisieren.",
                 "link_reactions": ["@rxn"]}})]),
    Case("plan_correction",
         "Im 'Arbeitsplan Benzoesäureester' (Synthesis 2026) steht ein "
         "falscher Schmelzpunkt, richtig ist 121-123 °C. Und in der Tabelle "
         "beim Ethanol-Ansatz 71 % Ausbeute nachtragen.",
         _correction, lambda lab: [{
             "action": "edit_research_plan",
             "id": lab.row("plan", "Arbeitsplan Benzoesäureester")["id"],
             "fields": {"edits": [
                 {"block": lab.row("plan", "Arbeitsplan Benzoesäureester")[
                     "body"][0]["id"],
                  "find": "112-114 °C", "replace": "121-123 °C"},
                 {"block": lab.row("plan", "Arbeitsplan Benzoesäureester")[
                     "body"][1]["id"],
                  "cell": {"row": 2, "column": "Ausbeute"},
                  "value": "71 %"}]}}], seed_plan),
    Case("literature",
         "Häng an die 'Suzuki 4-Methoxybiphenyl' (Synthesis 2026) noch das "
         "Paper, nach dessen Vorschrift ich gekocht habe: "
         "https://doi.org/10.9999/invented.2026.0815",
         _paper, lambda lab: [{
             "action": "add_literature", "element": "reaction",
             "id": lab.row("reaction", "Suzuki 4-Methoxybiphenyl")["id"],
             "fields": {"doi": "https://doi.org/10.9999/invented.2026.0815",
                        "kind": "citedRef"}}], seed_suzuki),
)


def prepare(lab, case: Case) -> None:
    """The notebook as the text finds it; what is new is counted from here."""
    if case.seed is not None:
        case.seed(lab)
    lab.start = {"collection": {c["id"] for c in lab.fake.own},
                 "sample": {s["id"] for s in lab.fake.samples},
                 "reaction": {r["id"] for r in lab.fake.reactions},
                 "plan": {p["id"] for p in lab.fake.research_plans}}
    lab.fake.calls.clear()
