---
name: eln-take-over-scheme
description: Take a reaction scheme over from a PDF or picture into the ELN -- every structure built and RDKit-checked before anything is drafted, then the samples and the reaction as approved drafts.
domains: chemistry
---
# ELN: take a scheme over from a PDF or picture
> Read a drawn scheme, rebuild each structure as SMILES, CHECK every one with RDKit before anything is drafted, then file approved drafts.

The person hands over a PDF or an image of a scheme -- "take this over
into the ELN". The trap is structural: a molecule read from a picture is
a hypothesis. A wrong structure drafted into the ELN is silent wrong
science, so the check before drafting is the procedure, not a nicety.

## 1. Read the scheme and list what it shows

- Read the file (`read_file` / the document reader). Enumerate the
  structures: reactants, products, conditions, and which arrows connect
  them. Quote what you could NOT read rather than guessing it -- a
  smudged substituent is a question for the person, not an R-group guess.
- Produce, per structure, a PROPOSED SMILES plus the molecular formula
  you expect from the drawing. Keep the list in your answer.

## 2. Check EVERY structure before anything is drafted

- Per structure: `geometry_build_smiles` with the proposed SMILES, then
  check the built molecule with RDKit -- it sanitises, and its molecular
  formula must equal the formula you read off the drawing. Same formula,
  sensible valences, correct ring counts.
- Then check the SCHEME as drawn with `check_scheme`: one call with
  `{"reactants": [...], "reagents": [...], "products": [...],
  "source": "<page/figure>"}`. It parses and sanitises every structure and
  checks that no product carries an element absent from the left side and
  that the formal charge balances across the arrow. Run it BEFORE any
  `eln_draft` call, never after; give `eln_draft` the same `scheme`
  argument so the verdict is filed with the draft it certifies.
- A structure that fails to build, fails to sanitise, or disagrees with
  the drawing is NOT drafted with a caveat. List it among the unchecked
  and ask. The scheme is taken over in parts if need be.
- Report the check per structure (built formula vs expected), so a person
  can audit which ones actually passed.

## 3. Draft the samples, then the reaction (all approval-gated)

- Resolve the target collection first (`eln_find`; eln-find-elements
  playbook).
- Each passed structure becomes a sample: `eln_draft` with
  `element: sample`, fields `name` and `collection_id`
  (eln-create-sample playbook for the detail).
- The reaction itself: `eln_draft` with `element: reaction`, a name
  built from the scheme ("A to B, <conditions>"), the same
  `collection_id`, and its `materials` (the reactant/product entries as
  the scheme's stoichiometry gives them). A reaction with no materials
  is legal but empty -- say so if you file one that way.
- Every one of these calls is FIRST refused with code `needs_approval`
  and carries its own `request_id` and the exact command
  `delfin-agent eln approve <request_id>`. Report the whole set -- one
  command per draft -- and that nothing exists yet.

## 4. Sends happen one approved call at a time

- After the person runs the commands and tells you: call `eln_send`
  once per draft with its own `approval=<request_id>`. One grant, one write, exact
  body. Quote the server's own refusal for any that fails; do not re-file
  it under a changed spelling.

## Never

- Never draft a structure that did not pass step 2.
- Never report a take-over as complete while any draft still waits on a
  person's approval.
