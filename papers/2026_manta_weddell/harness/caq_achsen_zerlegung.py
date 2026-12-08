#!/usr/bin/env python
"""WELCHE `_caq`-ACHSE TREIBT DIE `good_regressions` -- und ist sie dort besonders?

ANLASS (28.08.2026, Nutzer: *"die fuenf einzeln aufmachen gegen die caq-Achsen"*).
`GOOD REGRESSIONS` sperrt den Landepfad auf 11 Systemen; 6 sind fremderklaert
(Hapto-Drei, zwei Umsortierungen, ein Riss-Artefakt), **fuenf sind offen**:
`TMC038265 · TMC115121 · TMC212174 · TMC102584 · TMC011289`.  Auf allen gilt `OFF ⊆ ON` -- es
wurde nichts zerstoert -- und auf vier von fuenf wird jede DOKUMENTIERTE
Komponente von `manifold_gate` besser, waehrend der Wert sich verdoppelt.

Der Grund ist ein DRITTER, im Kommentarblock nicht genannter Term (`eye.py:3269`):

    _mgate = min(reals) + 3.0*broken_frac + 2.0*n_missing_iso      (:1849/:1851)
    _mgate += 2.0 * _caq                                            (:3269)

Diese Messung zerlegt `_caq` ACHSE FUER ACHSE und sagt, welche den Anstieg traegt.

🔁 DIE FORMEL IST ABGESCHRIEBEN, NICHT ERFUNDEN.  Woertlich aus `eye.py:3250-3268`
   (Bandwerte 3.0 / 2.0 / 30.0 / 30.0 / 2.0 / 0.3).  Ein nachempfundener Term
   waere meine Meinung, nicht das Instrument.

✅ DER SELBSTTEST IST EINGEBAUT UND ENTSCHEIDET ALLES.  Trifft die Nachbildung,
   muss ueber die GANZE Population gelten:
       manifold_gate == best_frame_gate + 3*broken_frac + 2*n_missing + 2*caq
   Geht die Identitaet nicht auf, ist die Zerlegung falsch und JEDE Achsenzahl
   darunter wertlos -- das wird oben ausgewiesen, bevor irgendein Ranking kommt.

⚠️ DIE GEGENPROBE, ohne die das Ranking nichts wert waere: dieselbe Zerlegung auf
   den Systemen, deren Tor FAELLT.  Steht dieselbe Achse dort genauso weit oben,
   ist sie einfach die groesste Achse im Korpus und erklaert die Steiger NICHT.

Gebrauch:  python harness/caq_achsen_zerlegung.py [ARM_A ARM_B] [--systeme A,B,C]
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
import os
import sys

sys.path.insert(0, _paper_path("MANTA2/harness", workspace=True))
from broken_regressed_austausch import _zeilen_nach_refcode      # noqa: E402

# --- WOERTLICH aus eye.py:3250-3268: (Feldname, Band, Divisor) --------------
CAQ_ACHSEN = [
    ("poly_cshm_vs_ccdc",      3.0,  3.0),
    ("ml_len_bv_sev",          2.0,  2.0),
    ("coord_angle_bv_sev",     2.0,  2.0),
    ("donor_angle_bv_sev",     2.0,  2.0),
    ("org_bond_bv_sev",        2.0,  2.0),
    ("graph_geom_bv_sev",      2.0,  2.0),
    ("elec_bv_sev",            2.0,  2.0),
    ("hydride_bv_sev",         2.0,  2.0),
    ("linear_centre_bv_sev",   2.0,  2.0),
    ("conj_planar_bv_sev",    30.0, 30.0),
    ("arrangement_bv_sev",    30.0, 30.0),
    ("reffree_torsion_bv_sev", 2.0,  2.0),
    ("lone_pair_bv_sev",       0.3,  0.3),
]
OFFEN = ["TMC038265", "TMC115121", "TMC212174", "TMC102584", "TMC011289"]


def _zahl(v):
    return v if isinstance(v, (int, float)) and not isinstance(v, bool) else None


def _caq_je_achse(zeile):
    """{Achse: Beitrag} nach eye.py:3250-3268.  Fehlende Achse = kein Beitrag."""
    out = {}
    for name, band, div in CAQ_ACHSEN:
        v = _zahl(zeile.get(name))
        out[name] = (max(0.0, float(v) - band) / div) if v is not None else 0.0
    return out


def _erwarteter_gate(zeile, caq):
    bfg = _zahl(zeile.get("best_frame_gate")) or 0.0
    bf = _zahl(zeile.get("broken_frac")) or 0.0
    miss = _zahl(zeile.get("n_isomers_missing")) or 0.0
    return bfg + 3.0 * bf + 2.0 * miss + 2.0 * caq


def _pz(a, b):
    return "%5.1f %%" % (100.0 * a / b) if b else "  n/a"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("arm_a", nargs="?", default="RVU_unioniso10k_off")
    ap.add_argument("arm_b", nargs="?", default="RVU_unioniso10k_on")
    ap.add_argument("--systeme", default=",".join(OFFEN))
    args = ap.parse_args()

    A = _zeilen_nach_refcode(args.arm_a)
    B = _zeilen_nach_refcode(args.arm_b)
    both = sorted(set(A) & set(B))
    if not both:
        print("KEIN Schnitt.", file=sys.stderr)
        return 2

    # ---------- SELBSTTEST ZUERST: geht die Identitaet auf? ----------
    treffer = daneben = ohne = 0
    for rc in both:
        for D in (A[rc], B[rc]):
            g = _zahl(D.get("manifold_gate"))
            if g is None:
                ohne += 1
                continue
            caq = sum(_caq_je_achse(D).values())
            if abs(g - _erwarteter_gate(D, caq)) < 0.002:
                treffer += 1
            else:
                daneben += 1
    ok = treffer + daneben

    L = ["=" * 78,
         "DIE `_caq`-ACHSEN EINZELN -- was traegt den Anstieg der good_regressions?",
         "   %s  ->  %s" % (args.arm_a, args.arm_b),
         "=" * 78, "",
         "=" * 78,
         "SELBSTTEST: trifft die abgeschriebene Formel die verbuchte Zahl?",
         "   gate == best_frame_gate + 3*broken_frac + 2*n_missing + 2*caq",
         "=" * 78,
         "  Zeilen geprueft         %6d   (ohne gate: %d)" % (ok, ohne),
         "  Identitaet TRIFFT       %6d   %s" % (treffer, _pz(treffer, ok)),
         "  Identitaet VERFEHLT     %6d   %s" % (daneben, _pz(daneben, ok)), ""]
    if ok and treffer / ok < 0.98:
        L += ["  ⛔ DIE NACHBILDUNG TRIFFT NICHT.  Damit ist jede Achsenzahl unten",
              "     wertlos -- es fehlt noch ein Term oder ein Band stimmt nicht.",
              "     KEIN Ranking wird ausgegeben."]
        print("\n".join(L))
        return 1
    L += ["  ✅ Die Zerlegung ist treu -- die Achsenzahlen darunter sind belastbar.", ""]

    # ---------- DIE FUENF EINZELN ----------
    ziel = [s for s in args.systeme.split(",") if s and s in A and s in B]
    L += ["=" * 78, "DIE OFFENEN SYSTEME, ACHSE FUER ACHSE", "=" * 78]
    for rc in ziel:
        ca, cb = _caq_je_achse(A[rc]), _caq_je_achse(B[rc])
        d_gate = (_zahl(B[rc].get("manifold_gate")) or 0) - (_zahl(A[rc].get("manifold_gate")) or 0)
        d_caq2 = 2.0 * (sum(cb.values()) - sum(ca.values()))
        rest = d_gate - d_caq2
        L.append("")
        L.append("  %s   gate %.2f -> %.2f  (%+.2f)   davon aus caq %+.2f, Rest %+.2f"
                 % (rc, _zahl(A[rc].get("manifold_gate")) or 0,
                    _zahl(B[rc].get("manifold_gate")) or 0, d_gate, d_caq2, rest))
        zeilen = []
        for name, band, _div in CAQ_ACHSEN:
            d = 2.0 * (cb[name] - ca[name])
            if abs(d) < 0.005:
                continue
            va, vb = _zahl(A[rc].get(name)), _zahl(B[rc].get(name))
            zeilen.append((abs(d), "       %-24s %+7.2f   (%s -> %s, Band %s)"
                           % (name, d, va, vb, band)))
        if zeilen:
            for _, t in sorted(zeilen, reverse=True):
                L.append(t)
        else:
            L.append("       (keine caq-Achse bewegt sich -- der Anstieg kommt woanders her)")

    # ---------- DAS RANKING + DIE GEGENPROBE ----------
    def _ranking(auswahl):
        summe = {n: 0.0 for n, _b, _d in CAQ_ACHSEN}
        for rc in auswahl:
            ca, cb = _caq_je_achse(A[rc]), _caq_je_achse(B[rc])
            for n in summe:
                summe[n] += 2.0 * (cb[n] - ca[n])
        return summe

    steiger = [rc for rc in both
               if (_zahl(B[rc].get("manifold_gate")) or 0) - (_zahl(A[rc].get("manifold_gate")) or 0) > 1.0]
    faller = [rc for rc in both
              if (_zahl(B[rc].get("manifold_gate")) or 0) - (_zahl(A[rc].get("manifold_gate")) or 0) < -1.0]
    rs, rf = _ranking(steiger), _ranking(faller)

    L += ["", "=" * 78,
          "DAS RANKING -- und die GEGENPROBE steht in derselben Zeile",
          "   Summe des caq-Beitrags (2*Delta) ueber alle Systeme der Gruppe",
          "=" * 78,
          "  %-24s %14s %14s" % ("ACHSE", "STEIGER n=%d" % len(steiger), "FALLER n=%d" % len(faller))]
    for n, _b, _d in sorted(CAQ_ACHSEN, key=lambda x: -abs(rs[x[0]])):
        if abs(rs[n]) < 0.01 and abs(rf[n]) < 0.01:
            continue
        L.append("  %-24s %+14.1f %+14.1f" % (n, rs[n], rf[n]))
    L += ["", "  ⚠️ Eine Achse, die bei STEIGERN und FALLERN gleich weit oben steht, ist",
          "     einfach die groesste Achse im Korpus und erklaert die Steiger NICHT.",
          "     Nur ein Vorzeichenunterschied oder ein klarer Groessenunterschied traegt.",
          "", "  ⚠️ Zusammenhang, nicht Ursache: die Zerlegung sagt, WOHER die Zahl kommt,",
          "     nicht, ob der gemessene Defekt echt ist."]

    text = "\n".join(L)
    print(text)
    ziel_datei = os.path.join(_paper_path("MANTA2/results", workspace=True),
                              "caq_achsen_zerlegung_%s_%s.txt" % (args.arm_a, args.arm_b))
    try:
        open(ziel_datei, "w").write(text + "\n")
        print("\n[geschrieben] %s" % ziel_datei)
    except Exception as exc:
        print("\n[WARNUNG] %s" % exc, file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
