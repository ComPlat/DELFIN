---
name: eln-find-elements
description: Find elements in a Chemotion ELN by name, formula, product or collection, and report the population the server actually returned -- so a search answer states what it searched.
domains: chemistry
---
# ELN: find elements
> Search a Chemotion ELN for samples, reactions or collections and report the population of the answer.

The person asked what is in the ELN: "which samples in collection X have
no analysis?", "find the benzoic acid samples", "what did we make of
product 5a?". One procedure, four steps; every step names the call it is.

## 1. Resolve the collection before you search it

- "Which collections do I have?", or no collection named: `eln_find` with
  `element: collections` and no `collection` lists the account's own and
  shared collections with their ids. A search always needs a collection;
  one without it is refused with that same list, so pick from it.
- If the person named a collection, do not guess its id. `eln_find`
  resolves a collection LABEL server-side and reports the id and label it
  matched; call it with `element: samples` (the default) and
  `collection: <label>` and read the answer's `collection` row.
- A label that matches nothing answers with an error -- report it with the
  label you searched. Do not silently retry under another name.

## 2. One search, the narrowest body that answers the question

- `eln_find` takes `element` (`samples`, `reactions`, or `collections` to list them), `collection`, a
  `query` object (the search body the server gets), `max_pages`, and
  optionally `smiles` or `inchikey`.
- "Is this molecule already in the notebook, whatever it is called?" is a
  STRUCTURE search, and it is not a `query`: pass `smiles` (or `inchikey`)
  instead of a name. The answer carries a `structure` block with
  `query_inchikey` and `matched_by: molecule.inchikey`, and a row counts
  only when its OWN molecule carries that key -- so a same-named sample of a
  different compound is not a match. Give `smiles` or `inchikey`, never
  both: two structures in one call is refused, naming what it got.
- Pass the collection too. Without one, a structure search falls to the
  account's locked root collection `All`, and the answer says so; name the
  collection you meant instead of relying on that default.
- A SMILES the tool cannot read is refused rather than searched -- report
  the refusal as given, and do not retry the same string as a name.
- "has no analysis" is NOT a query key: search the collection, then read
  with `in_full: true` and read each row's `has_analysis` (true/false). A
  plain list says nothing about analyses or a reaction's materials and
  answers `null` there, which is "not known", not "none".
- Research plans: `element: research_plans` with a `collection` lists them;
  the server has no search for them.
- A `query` must be a JSON object; a string is refused with an error
  naming what it got.

- What `eln_find` cannot ask, `eln_search` can: part of a structure
  (`substructure`), a similar one, a text in any field, a condition on a
  field (`filter`), what changed since a day (`list`), the comments and the
  references. It answers in pages; `more` says how to get the next.
- Cell lines, devices, vessels, protein samples and generic elements:
  `eln_find` with that `element` lists them.

## 3. Report the population, not just the rows

- The answer carries `population`: how many rows the server returned and
  which collection. Quote it -- a count without its population answers a
  different question than the person asked.
- An empty answer is an answer: the tool adds a note carrying the search
  body the server got, and an empty result can also mean the element is
  not visible to this account. Say both.

## 4. Reading one element further

- `eln_read` takes an `id`. Use ONLY ids from an `eln_find` in this
  conversation -- never an id you remember or infer; ask if the person
  gave a name and several rows match.

## Reporting

- State the tool call you made (namespaced `mcp__delfin-ops__eln_find`),
  its arguments, and the row count. Quote a server refusal in its own
  words. This procedure writes nothing; if the person then asks for a
  change, that is a different playbook (eln-create-sample,
  eln-attach-analysis) and its approval rule applies there.
