"""The named blocks of the ORCA Builder's coordinates box, written back as text.

The box holds one block per structure -- ``name.xyz;comment``, the XYZ, a
closing ``*`` -- and the tab parses it into records
(``tab_orca_builder``'s ``_orca_parse_xyz_block_records``). These functions
write records back in that layout: after an edit of one block, and in another
order when WEDDELL's SORT FRAMES has judged every block.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Sequence


def blocks_text(records: List[Dict[str, Any]]) -> str:
    """Records as the box writes them: name, comment, atoms, a closing star."""
    rebuilt = []
    for record in records:
        label = record.get('raw_name') or record.get('filename') or 'block'
        suffix = record.get('suffix_comment', '')
        header = f'{label};{suffix}' if suffix else f'{label};'
        rebuilt.append(f'{header}\n{record["full_xyz"].strip()}\n*')
    return '\n\n'.join(rebuilt)


def in_order(records: List[Dict[str, Any]], order: Sequence[int]) -> Optional[str]:
    """The records in *order* (indices into them) as box text; ``None`` when
    *order* is not an ordering of exactly these records."""
    if not records or sorted(order) != list(range(len(records))):
        return None
    return blocks_text([records[k] for k in order])
