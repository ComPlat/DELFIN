---
name: eln-attach-analysis
description: Attach an analysis file (spectrum, run export) to an ELN sample or reaction -- correct element, refused path respected, the upload filed for the person's approval.
domains: chemistry
---
# ELN: attach an analysis to an element
> Land one file (a spectrum, a run's export) on ONE ELN element, through the approval-gated path only.

The person has a file -- an IR spectrum, an NMR export, a crystallography
CIF -- and wants it on a sample or reaction in the ELN.

## 1. Find the element the file belongs to

- The attach call needs `element_type` (`sample` / `reaction`) and an
  INTEGER `element_id`. A name is not an id: `eln_find` first
  (eln-find-elements playbook), `eln_read` if you must confirm which row
  it is. Several matches: ask which -- never pick.
- If the person only says "the benzoic acid", that is a search, not an
  id.

## 2. Check the file is attachable before filing anything

- `eln_attach` reads a `path` (or takes `content` bytes). The path is
  checked against the same refuse-list the file tools use (credential and
  key material is refused before anything is read) -- that refusal is a
  gate, not an obstacle: report it and attach what the person actually
  means.
- A path that cannot be read answers `bad_path`; quote it, do not retry a
  spelling you invented.
- Know what the file is (size at least) -- it appears in the approval
  request the person will read.

## 3. File the attach -- expect the refusal

- `eln_attach` with `path`, `element_type`, `element_id`, and a
  `filename` (defaults to the file's own name).
- Like every write it is refused with code `needs_approval` first, and
  the refusal carries `request_id` and the exact command
  `delfin-agent eln approve <request_id>`. Report which element (type,
  id, name from your earlier read), which file, and that command.
- No attachment exists yet. Nothing was chunked, nothing landed.

## 4. The second call belongs to the person's command

- This procedure ends here until the person runs that command themselves
  and tells you to continue: only then repeat the SAME call once with
  `approval=<request_id>`. The grant is single-use and bound to this
  exact body -- changing file, element or name voids it.
- `eln_approve` as a tool always refuses: approving is the person's
  terminal command, and no call of yours can stand in for it.
- Report the created attachment's id from the successful answer, or the
  server's refusal in its own words.

## Reading back

- To show the file arrived, `eln_read` the element and point at the
  analysis row. Do not describe an attachment from the intent alone.
