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
        head, _, number = path.rpartition("/")
        if method == "GET" and head == "/api/v1/attachments" \
                and number.isdigit() and int(number) not in self.blobs:
            data = self._uploaded_file(int(number))
            if data is not None:
                return lambda *a: self._bytes(data)
        return super()._reader(method, path)

    def _uploaded_file(self, number: int):
        """The bytes of a file that was uploaded into an analysis here."""
        todo = [r["container"] for rows in (
            self.samples, self.reactions, self.research_plans)
            for r in rows if isinstance(r.get("container"), dict)]
        while todo:
            node = todo.pop()
            todo += node.get("children") or []
            for att in node.get("attachments") or []:
                if att.get("id") == number:
                    return next((u["data"] for u in self.uploaded
                                 if u["filename"] == att["filename"]), None)
        return None
