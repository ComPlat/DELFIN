---
name: eln-everyday-work
description: Everyday Chemotion ELN work -- set up a reaction with amounts and equivalents, record what happened, add yields and analyses, write a research plan, correct an entry. Every change filed for the person's approval.
domains: chemistry
---
# ELN: everyday notebook work
> Everything a chemist enters by hand, through `eln_change`: one call, one approval, one read back.

## The order, every time

1. Read first: `eln_find` for ids, `eln_read` for the element in full. A
   change is made against what the notebook says now.
2. Call `eln_change` with the fields the person gave. A missing amount, unit
   or time is asked for, never filled in.
3. The answer is a refusal with code `needs_approval`. It lists every change
   in `draft.changes`; show those lines, and the command
   `delfin-agent eln approve <request_id>`. Nothing is written yet.
4. After the person ran it, call `eln_send` once with
   `approval=<request_id>`. It sends the filed call; do not type that call
   again. If the element changed in between, the approval
   no longer fits: read again and file again. `eln_pending` lists under
   `approved_not_sent` what was approved and still has to be sent. Several
   approved requests are sent one after the other, each with its own id.
5. Read `not_confirmed` in the answer. Empty means a fresh read showed what
   was sent. Anything in it is reported as it stands. Name the file under
   `state_before_saved_in`: it holds the entry as it was before the change.
   There is no undo; the person can put a value back from that file.

## Set up a reaction

`action: create_reaction`, `collection`, and `fields` such as

    {"name": "Fischer esterification", "status": "Planned",
     "temperature": "80 °C", "duration": "16 h",
     "description": "Acid and alcohol were ...",
     "materials": {
       "starting_materials": [
         {"sample_id": 4711, "amount": "122 mg", "reference": true}],
       "reactants": [{"smiles": "CCO", "name": "ethanol", "equivalent": 5}],
       "products": [{"smiles": "CCOC(=O)c1ccccc1", "name": "ester"}]}}

- `sample_id` takes a portion of a sample that is in the notebook. Prefer it
  to a new `smiles`: the batch stays traceable. `eln_find` with `smiles`
  tells whether the compound is there.
- An `equivalent` without an amount is turned into one from the reference
  material, and an amount into an equivalent. The lines you are shown carry
  the result; pass them on so the person can check them.

## While and after it runs

- `action: update_reaction` with `id`: `status` ("Running", "Done"),
  a start and stop time
  (fields "start" and "stop"), `append_observation`, `append_description`. The append
  fields keep the present text; `observation` and `description` replace it.
- The isolated amount: `change_materials: [{"sample_id": <product id>,
  "real_amount": "95 mg"}]`. Take the product's id from `eln_read`.
- A forgotten reagent: `add_materials` with the same groups as above.
- A spectrum: the eln-attach-analysis playbook.

## Samples and research plans

- `action: update_sample` with `id` and only the fields that change.
- `action: create_research_plan`: `name`, `text`, `table` ({"columns": [...],
  "rows": [[...]]}), `link_samples`, `link_reactions`. `update_research_plan`
  adds at the end and leaves the present blocks alone.

- `action: create_collection` with `name`; `collection` names the one it
  goes into. A name that exists already is refused.

## What is refused, and what to say

- Taking a material out of a reaction, changing the structure of an existing
  sample and deleting anything are the person's own actions in the notebook.
- An element this account sees only in part is not changed, because its
  hidden values would be overwritten. Report the refusal.
- `refused_shape_unverified`: this server's answer to that request was never
  recorded. The person runs `delfin-agent eln probe --capture DIR
  --test-instance` once against a test instance; do not retry with other
  fields.
