"""One fake notebook that answers every route DELFIN asks for.

The three parts keep their own file and source notes; this puts them together,
so the probe a person runs once can be run here as a whole, and a tool call
can be followed from the search to the write.
"""
from __future__ import annotations

from _eln_elements_fake import ElementsELN
from _eln_entries_fake import EntriesELN
from _eln_read_fake import ReadELN


class WholeELN(ReadELN, EntriesELN, ElementsELN):
    def _reader(self, method: str, path: str):
        if path == "/api/v1/literatures":
            return None             # EntriesELN keeps what was added
        return super()._reader(method, path)
