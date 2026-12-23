---
name: eln-linked-entries
description: Enter a whole experiment in a Chemotion ELN at once -- new samples, the reaction that uses them and its plan under one approval -- and change what is inside an entry: a text or table cell of a plan, a repeat with other conditions, a literature reference.
domains: code
---
# ELN: linked entries and changes inside one
> What a chemist tells in one message becomes one request, shown in full and approved once.

All of it goes through `eln_change`, with the order of the
`eln-everyday-work` playbook: read, file, show the lines, wait for the
person's approval, call `eln_send` once with `approval=<request_id>`, report
`not_confirmed`. `eln_send` sends what was filed; do not type the call again.

## Several entries that belong together: `create_entries`

`collection`, and `fields` such as

    {"entries": [
      {"ref": "phenol", "action": "create_sample", "fields":
        {"name": "phenol, new bottle", "smiles": "Oc1ccccc1", "amount": "25 g"}},
      {"ref": "rxn", "action": "create_reaction", "fields":
        {"name": "acetylation", "temperature": "40 °C", "materials": {
          "starting_materials": [{"sample_id": "@phenol",
                                  "amount": ["471 mg", "5.0 mmol"]}],
          "solvents": [{"smiles": "CC#N", "name": "MeCN", "amount": "12,5 ml"}],
          "products": [{"smiles": "CC(=O)Oc1ccccc1", "name": "phenyl acetate"}]}}},
      {"ref": "plan", "action": "create_research_plan", "fields":
        {"name": "plan", "text": "...", "link_reactions": ["@rxn"]}}]}

- An entry is `create_sample`, `create_reaction`, `create_research_plan` or
  `add_literature` (`"id": "@rxn"`, fields as below). `"@ref"` names an entry
  ABOVE it, in `sample_id`, `link_samples`, `link_reactions` and that `id`.
- It is also the way to enter ONE reaction or sample whose amounts the person
  stated twice.

In a material, `amount` may be a list of what the person gave for it
(`["122 mg", "1.0 mmol"]`): the parts are compared, and a contradiction is
refused. This holds inside `create_entries` only.

## Entries as complete as in a repository

A whole route or a published table is one `create_entries` request (at most 40
entries; make the collection first with `create_collection`). Give each
reaction what the source says about it:

- **The next step starts from the product before**: `"sample_id":
  "@rxn.product"` (`@rxn.product2` for a second product).
- **A product** takes, besides `smiles` and `name`: `real_amount` (weighed),
  `external_label`, `melting_point` ([low, high]), `boiling_point`,
  `description`, and `analyses`:
  `[{"kind": "1H NMR", "text": "...", "status": "Confirmed"}]`. One entry per
  method: "1H NMR", "13C NMR", "MS", "IR", "HPLC", "EA". `create_sample` takes
  `analyses` too.
- **`formula`** next to any `smiles` ("C8H8O2") is compared with the
  structure. Give it whenever the source prints one.
- **The source** goes on the reaction as `"literature": {"doi": "...",
  "kind": "citedRef"}`.
- **Procedure**: amounts, work-up and appearance in `description`; conditions
  in `temperature`, `duration`, `rf_value`, `tlc_solvents` and `purification`
  (Flash-Chromatography, TLC, HPLC, Extraction, Distillation, Dialysis,
  Filtration, Sublimation, Crystallisation, Recrystallisation,
  Precipitation; a list for several).
- **Formatting** in `description`, `observation`, a plan's `text` and an
  analysis `text`: `<sup>13</sup>C`, `CDCl<sub>3</sub>`, `<i>J</i>`, `<b>`.
- **The plan** has aim, source, a `table` and `link_reactions` to every
  reaction.

What a publication leaves out or contradicts:

- A compound without a certain structure goes in WITHOUT `smiles`, as its own
  `create_sample` with a sentence that says why, and is used by `@ref`.
- A yield without a weight is the product's `equivalent` (0.62 for 62 %), not
  a `real_amount`. A mass you calculated is called calculated in the
  `description`.
- A run that gave nothing is an entry with status "Not Successful".
- Two places in the source that disagree: enter the one that fits the rest,
  and name both numbers in the plan's text and in your answer.

## Say what the person said

- A mass AND an amount of substance ("471 mg (5.0 mmol)") go in together as a
  list: `"amount": ["471 mg", "5.0 mmol"]`. The tool compares them.
  `contradictory_amounts` means they do not fit: put both numbers to the
  person and ask. Do not pick one and do not leave one out to get through.
- A value nobody gave stays out, and is named in the answer: "a few drops"
  and "a spatula" are no amount, "looks clean" is no purity. Keep such wording in
  `description` or `observation`.
- "Overnight" is no number of hours: no `duration`, the word goes into
  `description`. `"RT"` is a valid `temperature` of a reaction.
- mol% is an `equivalent`: 2 mol% is 0.02. A solvent mixture is split by its
  ratio: 9 mL of 2:1 is 6 mL and 3 mL.
- What was isolated is the product's `real_amount`; the yield follows from it.

## When it stopped halfway

`partly_sent` says what is in the notebook, what failed and what was not
sent. File the same `eln_change` call again, with the failed entry
corrected if the server refused it. The tool looks what is there and files
only what is missing. Never enter the missing parts by hand with other calls
before that, and never set `start_over` unless the person wants everything a
second time.

## Inside a research plan: `edit_research_plan`

`id` and `fields: {"edits": [...]}`. `eln_read` (element `research_plans`)
shows each block with its `id`. An edit is one of

- `{"block": id, "find": "under air", "replace": "under argon"}`: a passage that is in
  that text exactly once
- `{"block": id, "cell": {"row": 2, "column": "Yield"}, "value": "38 %"}`: rows
  count from 1, without the heading
- `{"block": id, "add_rows": [["4", "butanol", ""]]}`
- `{"after": id, "text": "..."}` or `before`; also `table`, `link_samples`,
  `link_reactions`

## The same reaction under other conditions: `add_variations`

`id` of the reaction and `fields: {"variations": [{"temperature": "50 °C",
"duration": "90 min", "notes": "...", "materials": [{"sample_id": <id of a
material of this reaction>, "amount": "1.3 g"}]}]}`. Give only what differs.
For a product, `amount` is what was isolated. `"variation": 1` instead of a new
row adds a result to row 1. Temperature and duration are numbers here; words
go into `notes`. The reaction itself is not changed.

## A paper: `add_literature`

`element`, `id` and `fields`: `doi`, `url` or `title`, and `kind`: `citedRef`
(others describe this experiment), `citedOwn` (own work that does), `referTo`
(related). Never fill in a title or authors from memory.
