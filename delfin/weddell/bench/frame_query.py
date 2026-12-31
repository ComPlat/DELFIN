"""Frame query (bench instrument): the names live in :mod:`delfin.weddell.pick`.

``describe_frame`` reads one frame into a record, ``pick`` returns the frames
of an ensemble whose records satisfy every condition.  The implementation is
the product module :mod:`delfin.weddell.pick` (one copy: the product command
``delfin weddell pick`` and this bench module call the same functions); this
module keeps the historical names and the bench command line.

Conditions (``where``): terms joined by ``;`` -- all must hold; see the
module text of :mod:`delfin.weddell.pick` for the fields and their rules.

Command line:  python -m delfin.weddell.bench.frame_query ENSEMBLE.xyz --where "CN=6; clean"
"""
from __future__ import annotations

import sys

from delfin.weddell.pick import (FACE_CC_MAX, FIELDS, ISOMER_LEVELS, ISOKEY2_OFF,
                                 NOT_JUDGED, NO_CENTRE, Frame, describe, describe_frame,
                                 format_record, isomer_groups, isokey2_on, judge_frames,
                                 main, parse_where, pick)

__all__ = ["FACE_CC_MAX", "FIELDS", "ISOMER_LEVELS", "ISOKEY2_OFF", "NOT_JUDGED",
           "NO_CENTRE", "Frame", "describe", "describe_frame", "format_record",
           "isomer_groups", "isokey2_on", "judge_frames", "main", "parse_where", "pick"]


if __name__ == "__main__":
    sys.exit(main())