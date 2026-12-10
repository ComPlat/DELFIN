#!/usr/bin/env python
"""HOW CLOSE DID THE CAMPAIGN REALLY COME TO A LANDING?

OCCASION (user, 28.08.2026): *"many of them only just missed landing,
didn't they?"* -- a claim with a denominator, thus measurable instead of remembered.

THE MEASUREMENT.  Every `verdict_*.json` carries `landing_gate.blocked_by`, a LIST
of the terms that prevented the landing.  Their LENGTH is what gets counted.

⚠ BUT A SMALL BLOCKER COUNT IS STILL NO CLOSENESS.  A run on 44 systems
   cannot land at all -- `sample_below_5000` and `affected_below_100` are
   blockers themselves, and they are healed with a larger sample, not with
   better construction.  That is why EVERY run is decomposed into two numbers:

       SUBSTANTIVE blockers   terms over construction/quality
       FORMAL   blockers      sample_below_5000, affected_below_100,
                              historic_ref_not_set, historic_unmeasurable, ...

   ⇒ "close" means: FEW SUBSTANTIVE blockers AND a sample that is large
      enough.  Everything else is a probe, not a landing candidate.

⚠ WHAT THIS MEASUREMENT DOES NOT SAY.  It reads the verdicts AS THEY WERE
   WRITTEN.  Many come from an OLDER instrument (timeout deduction,
   n_intersection, HIST6K and the provenance repair came later).  The numbers
   are therefore a SNAPSHOT of the verdicts, not a statement about how the
   same runs would be read today.  Exactly that stands in the result alongside.

Usage:  python harness/landing_margin_census.py [--min-sample 5000]
"""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import argparse
import glob
import json
import os

ERG = _paper_path("MANTA2/results", workspace=True)

# Terms that say NOTHING about the construction -- they say something about the
# SCOPE of the measurement or about a missing reference.
#
# ⚠ CORRECTED 31.08.2026: `affected_below_` STOOD HERE AND DOES NOT BELONG HERE.
#    The reasoning above ("healed with a larger sample") holds for
#    `sample_below_` -- for `affected_below_` it does NOT hold.  `affected` is
#    the number of systems the mechanism touches at all; it hangs on its
#    REACH, not on the pool.  A lever with 0.77 % reach has 44 affected on 6000
#    systems and still 77 on 10000 -- the threshold of 100 stays unreached.
#    That is a statement about the LEVER, not about the measurement.
#
#    The error was not harmless: `stereoff6k` thereby appeared as the ONLY
#    landable run with <= 3 substantive blockers -- i.e. as the one the
#    campaign came closest to a landing with.  Its gate says, though,
#    `affected_ok: false, n_affected: 44`.  It cannot land, and the census
#    swept the ground away instead of showing it.
FORMAL = ("sample_below_", "historic_ref_not_set",
          "historic_unmeasurable", "compared_below_", "n_compared_below")

# Its own class: not construction, but also not a formality.
REICHWEITE = ("affected_below_",)


def _formal(term):
    return any(term.startswith(p) or p in term for p in FORMAL)


def _reichweite(term):
    return any(term.startswith(p) or p in term for p in REICHWEITE)


def _stichprobe(v):
    """Size of the judged set -- step by step, whatever is there."""
    for pfad in (("landing_gate", "sample", "n_compared"),
                 ("landing_gate", "sample", "n_pool"),
                 ("never_worse", "n_compared"),
                 ("never_worse", "n_intersection")):
        cur = v
        for k in pfad:
            if not isinstance(cur, dict) or k not in cur:
                cur = None
                break
            cur = cur[k]
        if isinstance(cur, int):
            return cur
    return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-stichprobe", type=int, default=5000,
                    help="from which sample size a run CAN land at all")
    args = ap.parse_args()

    zeilen = []
    for f in sorted(glob.glob(os.path.join(ERG, "verdict_*.json"))):
        try:
            v = json.load(open(f))
        except Exception:
            continue
        lg = v.get("landing_gate") or {}
        bl = lg.get("blocked_by")
        if not isinstance(bl, list) or not bl:
            continue
        lab = os.path.basename(f)[len("verdict_"):-len(".json")]
        sach = [t for t in bl if not _formal(t) and not _reichweite(t)]
        form = [t for t in bl if _formal(t)]
        reich = [t for t in bl if _reichweite(t)]
        # The affected number straight from the gate, not guessed from the term text.
        naff = ((lg.get("sample") or {}).get("n_affected"))
        zeilen.append((len(sach), _stichprobe(v), lab, sach, form, reich, naff))

    if not zeilen:
        print("No verdicts with a blocker list found.")
        return 2

    # ⚠ LANDABLE NEEDS BOTH (corrected 31.08.).  Until today this line checked
    #    only the sample size.  But the gate also demands `n_affected >= 100`,
    #    and that term is NO formality -- it describes the reach of the lever.
    #    `stereoff6k` therefore stood as the only "landable" run with
    #    <= 3 substantive blockers, although its gate says `affected_ok: false`.
    gross = [z for z in zeilen
             if (z[1] or 0) >= args.min_stichprobe and not z[5]]
    reichw = [z for z in zeilen
              if (z[1] or 0) >= args.min_stichprobe and z[5]]
    klein = [z for z in zeilen if (z[1] or 0) < args.min_stichprobe]

    L = []
    L.append("=" * 78)
    L.append("WIE NAH WAR DIE KAMPAGNE AN EINER LANDUNG?")
    L.append("=" * 78)
    L.append("")
    L.append("  Verdikte mit Blockerliste        %4d" % len(zeilen))
    L.append("  Stichprobe >= %-5d UND Reichweite  %4d   <- ueberhaupt landefaehig"
             % (args.min_stichprobe, len(gross)))
    L.append("  Stichprobe gross, REICHWEITE zu klein %4d   <- Hebel zu schmal"
             % len(reichw))
    L.append("  Stichprobe kleiner               %4d   <- Sonden, koennen NICHT landen"
             % len(klein))
    L.append("")
    L.append("=" * 78)
    L.append("DIE LANDEFAEHIGEN, nach SACHLICHEN Blockern (formale abgezogen)")
    L.append("=" * 78)
    if gross:
        L.append("  %-24s %8s %6s  %s" % ("LAUF", "n", "sachl", "Terme"))
        for z in sorted(gross):
            L.append("  %-24s %8s %6d  %s"
                     % (z[2], z[1], z[0], ", ".join(z[3])[:52] or "-"))
    else:
        L.append("  KEINER.  Kein Verdikt ist zugleich gross genug UND breit genug.")
    L.append("")
    L.append("=" * 78)
    L.append("GROSSE STICHPROBE, ABER REICHWEITE UNTER 100 -- der Hebel ist zu schmal")
    L.append("=" * 78)
    L.append("  %-24s %8s %6s %6s  %s"
             % ("LAUF", "n", "betrf", "sachl", "Terme"))
    for z in sorted(reichw)[:16]:
        L.append("  %-24s %8s %6s %6d  %s"
                 % (z[2], z[1], z[6] if z[6] is not None else "?", z[0],
                    ", ".join(z[3])[:44] or "-"))
    if len(reichw) > 16:
        L.append("  ... und %d weitere" % (len(reichw) - 16))
    L.append("")
    L.append("=" * 78)
    L.append("DIE KNAPPEN, DIE ES NICHT SIND: <=3 sachliche Blocker, aber zu klein")
    L.append("=" * 78)
    _knapp = [z for z in klein if z[0] <= 3]
    L.append("  %-24s %8s %6s  %s" % ("LAUF", "n", "sachl", "Terme"))
    for z in sorted(_knapp)[:14]:
        L.append("  %-24s %8s %6d  %s"
                 % (z[2], z[1] if z[1] is not None else "?", z[0],
                    ", ".join(z[3])[:52] or "-"))
    L.append("  ... %d von %d kleinen Laeufen haben <=3 sachliche Blocker"
             % (len(_knapp), len(klein)))
    L.append("")
    L.append("=" * 78)
    L.append("URTEIL")
    L.append("=" * 78)
    if not gross:
        L.append("  🔴 KEIN Verdikt ist zugleich GROSS GENUG, BREIT GENUG und knapp.")
        L.append("     Die niedrigen Blockerzahlen stehen auf SONDEN oder auf Hebeln,")
        L.append("     die zu wenige Systeme anfassen -- beides kann nicht landen,")
        L.append("     egal wie sauber es ist.")
        L.append("     ⇒ 'viele waren knapp dran' haelt der Messung NICHT stand.")
    else:
        _nah = [z for z in gross if z[0] <= 3]
        L.append("  landefaehig UND <=3 sachliche Blocker: %d von %d"
                 % (len(_nah), len(gross)))
        for z in sorted(_nah):
            L.append("     %-22s n=%-7s betroffen=%-6s %d sachlich: %s"
                     % (z[2], z[1], z[6], z[0], ", ".join(z[3])))
    L.append("")
    L.append("  ⚠️ MOMENTAUFNAHME DER VERDIKTE, nicht der Laeufe.  Viele wurden mit")
    L.append("     einem AELTEREN Instrument geschrieben -- Zeitlimit-Abzug,")
    L.append("     n_intersection, HIST6K und die Herkunftsreparatur kamen spaeter.")
    L.append("     Wie dieselben Laeufe HEUTE gelesen wuerden, sagt nur `--compare`.")

    text = "\n".join(L)
    print(text)
    ziel = os.path.join(ERG, "landeabstand_zensus.txt")
    try:
        with open(ziel, "w") as fh:
            fh.write(text + "\n")
        print("\n[written] %s" % ziel)
    except Exception as exc:
        print("\n[WARNING] %s" % exc)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
