---
name: eln-move-elements
description: Move or share elements between Chemotion ELN collections -- what DELFIN can and cannot do: the route gate allowlists no move or share write, so the honest answer and the person's own action, not an improvised call.
domains: chemistry
---
# ELN: elements between collections
> A person wants a sample or reaction moved or shared between ELN collections: state what the product can actually do, and hand the move itself to the person.

The measured server fact first: DELFIN's ELN write surface is an
allowlist (`delfin/lab/eln_routes.py`), and it carries reads (searches,
collections) plus approval-gated creates for samples, research plans,
reactions and attachments. There is NO route allowlisted for moving,
sharing, syncing or copying an element between collections. So no tool
call of yours performs a move, and one must not be improvised against
another endpoint. The move itself is a click the person makes in the ELN
interface (right-click an element, "Move to collection" / "Share");
say that plainly rather than failing quietly.

## What you CAN still do, with `eln_find` and an approved `eln_draft`

1. Find both ends: `eln_find` the element and both collections (labels
   resolve server-side -- eln-find-elements playbook). `eln_read` the
   element so you know what it carries.
2. A move has no API here. What IS reachable is a NEW element drafted
   into the target collection: `eln_draft` (element `sample` or
   `reaction`) with the name, the target `collection_id`, and the
   materials a reaction needs. Say in your answer that this creates a
   second element, it does not move the first, and analyses do not come
   along.
3. That draft follows the ordinary write rule: it is refused with code
   `needs_approval` first and carries the exact command
   `delfin-agent eln approve <request_id>`; only the person's own run of
   that command, and a repeat of the same call with `approval=<id>`,
   sends it once.
4. Sharing (granting another user access to a collection) has no route
   either: it is the person's action in the ELN interface, and you report
   that with the element and collection names you verified.

## Reporting

- Never let "done" leave your mouth for a move: nothing you called moves
  anything. State which calls you made (`eln_find`, `eln_read`, and the
  drafted-copy refusal with its id if that route was wanted), and what
  the person must do in the interface.
- If the person insists a move endpoint exists, you can point at the
  allowlist's reason strings -- the refusal is DELFIN's measured rule,
  not your caution.
