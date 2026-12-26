---
name: eln-move-elements
description: Put Chemotion ELN elements into another collection or move them between collections -- filed for the person's approval; sharing with other people stays the person's own action in the notebook.
domains: chemistry
---
# ELN: elements between collections
> Put samples, reactions or research plans into a collection, or move them, through the approval-gated path. Sharing is not possible from here.

In Chemotion an element can be in several collections at once, and it is
always in the account's `All`. "Add" puts it into one more; "move" also
takes it out of the old one. Neither copies nor deletes the element.

## 1. Find both ends

- `eln_find` for the element ids and the collections (eln-find-elements
  playbook). Ids and names come from that answer, never from memory.
- If the person did not say whether it should stay in the old collection,
  ask: add and move differ exactly there.

## 2. File it -- expect the refusal

- `eln_change` with `action: add_to_collection` or `move_to_collection`,
  `element`, `id` (one, or several separated by commas), `collection`, and
  for a move `from_collection`.
- It is refused with code `needs_approval`, and carries every element by
  name, a `request_id` and the command `delfin-agent eln approve <request_id>`.
  Report those. Nothing has moved yet.

## 3. After the person's approval

- Call `eln_send` once with `approval=<request_id>`.
- Confirm with `eln_find` on both collections. `not_confirmed` names samples
  that stayed because a reaction in the old collection uses them; report
  them, that is a rule of the notebook.

## What has no route

- Sharing or syncing a collection with other people and deleting an element
  have no route here. The person does those in the notebook; say so and name
  the collection or element you verified. A new, empty collection is filed
  with `action: create_collection`.
