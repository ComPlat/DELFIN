"""Figure 4 -- the agentic LLM loop under audit.

a  verdicts per week (July to the last stored verdict in October), how many carried the never-worse
   block and how many passed it; all landings (L9 and L10, judged by the landing rule of day 120 and
   not by the gate, dashed: a date only, no number of their A/B pairs) and discoveries about the judge
   on the same time axis
b  the price of adding frames: change of the hard-frame fraction per kind of added frame
c  shares deceive: hard-frame fraction vs absolute number of hard frames for one candidate
d  change of the absolute number of hard frames between the two arms of each landing (L6 marked as
   reproducibility, L8 as provenance of constants)
e  pass probability of an AND over n_J systems, (1-p)^n_J, with the observed outcomes
"""
from __future__ import annotations

import datetime as dt

import matplotlib.dates as mdates
import matplotlib.ticker as mticker
import numpy as np

import style as S
from lib.schematic import line_h, lw_scale, tint, wrap_mm

# ---------------------------------------------------------------- layout (mm from the top-left)
A_AX = (14.0, 15.0, 101.0, 54.0)      # panel a axes: x, y, w, h
EV_X = 119.5                          # event list of panel a (number column; text 3.6 mm right of it)
ROW2 = 85.0                           # panel letters of b-e (6 mm of white below the axis of a)
AX2_Y, AX2_H = ROW2 + 13.0, 48.0      # axes of b-e


def _d(s):
    return dt.date.fromisoformat(str(s))


DAY0 = dt.date(2026, 6, 30)          # campaign day 1 = 1 July 2026 (SI and Methods count days, not dates)


def _day(d):
    return (d - DAY0).days


def make_figure(fc):
    F = fc.fig_cfg("fig4")
    P = S.PALETTE
    fig = S.house_figure(F.get("width", "double"), F.get("height_mm", 150))
    W, H = (s / S.MM for s in fig.get_size_inches())
    k_lw = lw_scale()
    fs = S.TYPO.small
    lh = line_h(fs, 1.12)

    # ------------------------------------------------------------------ a: timeline
    wk = fc.table("loop_verdicts_by_week.csv") or []
    ax = fig.add_axes(S.mm_rect(fig, *A_AX))
    S.panel_head(fig, "a", 1.0, 1.0, "The loop over the study period: verdicts, landings and what was found in the judge",
                 title_w_mm=W - 2 - S.title_dx_mm())
    S.prelim_tag(fig, (1.0 + S.title_dx_mm()) / W, 1 - (1.0 + S.TYPO.panel * S.PT_MM * 1.25) / H,
                 "counts by file date; older verdicts lack the never-worse block", ha="left", va="top")
    if wk:
        x = [_d(r["week_start"]) + dt.timedelta(days=3) for r in wk]
        tot = np.array([r["n_verdicts"] for r in wk], float)
        gat = np.array([r["n_with_gate_fields"] for r in wk], float)
        ok = np.array([r["n_never_worse_passed"] for r in wk], float)
        ax.bar(x, tot, width=4.2, color=tint(P["ink3"], 0.35), lw=0, label="verdicts stored", zorder=2)
        ax.bar(x, gat, width=4.2, color=tint(P["loop"], 0.45), lw=0, label="with the never-worse block", zorder=2)
        ax.bar(x, ok, width=4.2, color=P["loop"], lw=0, label="passed it", zorder=3)
        ymax = tot.max() * 1.6
        ax.set_ylim(0, ymax)
        lands = fc.num("curated.landings") or []
        prev, k = None, 0
        for ln_ in sorted(lands, key=lambda e: e["date"]):
            d = _d(ln_["date"])
            k = k + 1 if prev is not None and (d - prev).days <= 6 else 0   # stack labels of close landings
            prev = d
            # grey: a landing for reproducibility (L6) or for the provenance of constants (L8), not for quality
            c_ln = P["ink3"] if ln_.get("kind") in ("reproducibility", "provenance") else P["constructor"]
            # dashed: judged by the landing rule of day 120, not by the loop's gate (L9, L10); only the merge
            # date is drawn -- their own A/B pairs used a table with family overlap and are not reported
            ls_ln = (0, (2.2, 1.4)) if ln_.get("judged") == "rule" else "-"
            ax.plot([d, d], [0, ymax * (0.46 + 0.085 * k)], color=c_ln, lw=0.6 * k_lw, ls=ls_ln, zorder=1)
            ax.text(d, ymax * (0.47 + 0.085 * k), ln_["label"], color=c_ln, fontsize=fs,
                    ha="center", va="bottom", fontweight="bold", zorder=5,
                    bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none"))
        ev = fc.num("curated.loop_events") or []
        yy = A_AX[1] - 0.2
        placed = {0.94: [], 0.80: [], 0.66: []}     # level -> dates of the badges already on it
        for i, e in enumerate(ev):
            d = _d(e["date"])
            # alternate between the two upper levels; a badge closer than five days to one on its level (badges
            # 4 and 6 overlapped, 24.11.2026) goes to the next free level
            pref = (0.94, 0.80, 0.66) if i % 2 == 0 else (0.80, 0.94, 0.66)
            lv = next((l_ for l_ in pref if all(abs((d - q).days) >= 5 for q in placed[l_])), pref[-1])
            placed[lv].append(d)
            y = ymax * lv
            ax.plot([d, d], [0, y], color=P["weddell"], lw=0.4 * k_lw, ls=(0, (1, 1.2)), zorder=1)
            ax.plot(d, y, "o", ms=8.6, color=P["weddell"], zorder=4, clip_on=False)
            ax.text(d, y, str(i + 1), ha="center", va="center", fontsize=fs, color="white",
                    fontweight="bold", zorder=5)
            ds = f"day\u00a0{_day(d)}"                                    # campaign day, as in the SI (NBSP: one line)
            txt = wrap_mm(f"{e['text']} ({ds})", W - EV_X - 3.6 - 1.0, fs)
            fig.text(EV_X / W, 1 - yy / H, f"{i + 1}", fontsize=fs, color=P["weddell"], fontweight="bold", va="top")
            fig.text((EV_X + 3.6) / W, 1 - yy / H, txt, fontsize=fs, color=P["ink2"], va="top", linespacing=1.12)
            yy += (txt.count("\n") + 1) * lh + 0.9
        ax.xaxis.set_major_locator(mticker.FixedLocator([mdates.date2num(DAY0 + dt.timedelta(days=n)) for n in (1, 31, 61, 91, 121)]))
        ax.xaxis.set_minor_locator(mdates.WeekdayLocator(byweekday=0))
        ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _p: f"day {_day(mdates.num2date(x).date())}"))
        x_end = _d("2026-11-14")
        ax.set_xlim(_d("2026-06-30"), x_end)
        # After the last week with a stored verdict file the loop kept running: the A/B pairs of L9 and L10
        # were built and judged by the landing rule outside the verdict store.  Shaded, so that the empty
        # weeks do not read as a pause.
        if any(e.get("judged") == "rule" for e in lands):
            gap0 = _d(wk[-1]["week_start"]) + dt.timedelta(days=7)
            ax.axvspan(gap0, x_end, color=tint(P["ink3"], 0.12), lw=0, zorder=0)
            ax.text(gap0 + (x_end - gap0) / 2, ymax * 0.80, "A/B runs\nwithout stored\nverdict", ha="center",
                    va="center", fontsize=fs, color=P["ink3"], linespacing=1.05, zorder=2)
        ax.set_ylabel("verdicts per week")
        h = ax.get_legend_handles_labels()
        h[0].append(ax.plot([], [], color=P["constructor"], lw=0.6 * k_lw)[0])
        h[1].append("landing")
        h[0].append(ax.plot([], [], color=P["ink3"], lw=0.6 * k_lw)[0])
        h[1].append("landing, not for quality")
        if any(e.get("judged") == "rule" for e in lands):
            h[0].append(ax.plot([], [], color=P["constructor"], lw=0.6 * k_lw, ls=(0, (2.2, 1.4)))[0])
            h[1].append("landing by the rule of day 120")
        # legend below the event list, outside the axes (inside them it ran into the dotted event lines)
        fig.legend(*h, loc="upper left", fontsize=fs, ncol=1, bbox_to_anchor=((EV_X - 1.6) / W, 1 - (yy + 0.8) / H),
                   labelspacing=0.15, borderaxespad=0.0, borderpad=0.0)
        S.ygrid(ax)

    # ------------------------------------------------------------------ b: cost law
    cl = fc.num("curated.cost_law") or []
    ax = fig.add_axes(S.mm_rect(fig, 31.0, AX2_Y, 18, AX2_H))
    S.panel_head(fig, "b", 1.0, ROW2, "Price of added frames")
    S.prelim_tag(fig, (1.0 + S.title_dx_mm()) / W, 1 - (ROW2 + S.TYPO.panel * S.PT_MM * 1.25) / H,
                 "earlier judge versions", ha="left", va="top")
    y = np.arange(len(cl))[::-1]
    for yy, e in zip(y, cl):
        ax.barh(yy, e["delta_pp"], height=0.42, color=P["defect"], lw=0)   # more hard frames: red, as in c and d
        # (was a graded tint of the legacy orange, a colour that names the legacy path everywhere else)
        ax.text(e["delta_pp"] + 0.4, yy, f"+{e['delta_pp']}", va="center", fontsize=fs)
    ax.set_yticks(y)
    ax.set_yticklabels([wrap_mm(e["operation"].replace(" of folds and conformers", " of folds x conformers")
                                .replace("rigid rotation to a new conformation", "rigid rotation")
                                .replace("re-embedding of a ligand", "ligand re-embedding"), 28.5, fs)
                        for e in cl], fontsize=fs, linespacing=1.05)
    ax.set_xlabel("Δ hard frames (pp)")
    ax.set_xlim(0, max([e["delta_pp"] for e in cl] + [1]) * 1.55)

    # ------------------------------------------------------------------ c: shares deceive
    g = fc.num("curated.goodhart_dilution") or {}
    S.panel_head(fig, "c", 54.0, ROW2, "Shares deceive")
    for j, (key0, key1, ttl, fmt, col) in enumerate((
            ("hard_frac_before_pct", "hard_frac_after_pct", "hard-frame\nfraction (%)", "{:.1f}", P["ink2"]),
            ("hard_before", "hard_after", "hard frames\n(absolute)", "{:,.0f}", P["defect"]))):
        ax = fig.add_axes(S.mm_rect(fig, 57.0 + j * 27.0, AX2_Y, 17, AX2_H))
        if g:
            v0, v1 = g[key0], g[key1]
            ax.plot([0, 1], [v0, v1], "-o", color=col, ms=2.5 * k_lw, lw=0.75 * k_lw, mec="none")
            for xx, v in ((0, v0), (1, v1)):
                up = v >= max(v0, v1)          # the higher end labelled above, the lower end below (off the line)
                ax.annotate(fmt.format(v).replace(",", " "), (xx, v), xytext=(0, 4 if up else -4),
                            textcoords="offset points", ha="center", va="bottom" if up else "top",
                            fontsize=fs)
            pad = abs(v1 - v0) * 1.6
            ax.set_ylim(min(v0, v1) - pad, max(v0, v1) + pad)
        ax.set_xlim(-0.3, 1.3)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["before", "after"], fontsize=fs, rotation=0)
        ax.tick_params(axis="x", labelsize=fs)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.set_title(ttl, fontsize=fs, pad=2, loc="center")
        if j == 1 and g:
            ax.text(0.5, 0.02, f"+{g['hard_added']:,} of {g['frames_added']:,}\nadded frames hard".replace(",", " "),
                    transform=ax.transAxes, ha="center", va="bottom", fontsize=fs, color=P["defect"])
    # ------------------------------------------------------------------ d: landings, absolute change
    tr = fc.table("landing_trajectory_PRELIMINARY_mixed_eye.csv") or []
    pairs = []
    for r in tr:
        f = str(r["rows_file"])
        if f.endswith("_on.json"):
            off = next((q for q in tr if q["series"] == r["series"] and q["rows_file"] == f.replace("_on.json", "_off.json")),
                       None)
            if off and r["landing"] not in [p[0] for p in pairs]:
                pairs.append((r["landing"], r["n_hard_frames"] - off["n_hard_frames"]))
    ax = fig.add_axes(S.mm_rect(fig, 115.0, AX2_Y, 20, AX2_H))
    S.panel_head(fig, "d", 105.0, ROW2, "Landings")
    S.prelim_tag(fig, (105.0 + S.title_dx_mm()) / W, 1 - (ROW2 + S.TYPO.panel * S.PT_MM * 1.25) / H,
                 "one judge per pair", ha="left", va="top")
    # L5 has no full-pool pair (a note instead of a bar); L6-L8 from their own A/B pair, both arms read by one
    # WEDDELL version, hard frames on the systems judged in both arms (curated numbers).  L6 removes a source of
    # non-determinism (reproducibility) and L8 replaces the source of two constants (provenance): drawn in grey,
    # not as a change of quality.
    own = []
    for lab, key in (("L6", "ob_nudge_seed"), ("L7", "lone_pair_landing"), ("L8", "cod_constants_landing")):
        e = fc.num(f"curated.{key}") or {}
        if "ab6k_hard_on" in e:
            own.append((lab, e["ab6k_hard_on"] - e["ab6k_hard_off"]))
    kind = {e["label"]: e.get("kind") for e in (fc.num("curated.landings") or [])}
    # 29.11.2026 (referee): every landing gets its bar.  L5 from its own A/B pair (affected systems, landing table);
    # L9 re-measured with the shipped tables on the pool part outside its development subsets (its own A/B pair
    # used a leaked table), its bar clipped at the axis end and labelled with its value; L10 has no total count in
    # that re-measurement and carries a note.
    l5 = fc.num("curated.landing5_mirror") or {}
    l5 = [("L5", l5["hard_on"] - l5["hard_off"])] if "hard_on" in l5 else []
    l9 = fc.num("curated.landing9_cod") or {}
    l9 = [("L9", l9["hard_on"] - l9["hard_off"])] if l9.get("hard_on") is not None else []
    labs = [p[0] for p in pairs] + [p[0] for p in l5] + [p[0] for p in own] + [p[0] for p in l9] + ["L10"]
    y = np.arange(len(labs))[::-1]
    yl = dict(zip(labs, y))
    for lab, dv in pairs + l5 + own + l9:
        yy = yl[lab]
        grey = kind.get(lab) in ("reproducibility", "provenance")
        shown = min(dv, 1700)
        ax.barh(yy, shown, height=0.42, lw=0,
                color=P["ink3"] if grey else (P["defect"] if dv > 0 else P["constructor"]))
        ax.text(shown + (60 if dv > 0 else -60), yy, f"{dv:+,}".replace(",", " ").replace("-", "−"), va="center",
                ha="left" if dv > 0 else "right", fontsize=fs, color=P["ink3"] if grey else P["ink"])
    ax.text(80, yl["L10"], "no total count", va="center", fontsize=fs, color=P["ink3"])
    ax.axvline(0, color=P["ink"], lw=0.5 * k_lw)
    ax.set_yticks(y)
    ax.set_yticklabels(labs, fontsize=fs)
    for t in ax.get_yticklabels():
        if kind.get(t.get_text()) in ("reproducibility", "provenance"):
            t.set_color(P["ink3"])
    ax.set_xlim(-2000, 2600)
    ax.set_xticks([0, 2000])
    ax.set_ylim(-0.6, len(labs) - 0.4)
    ax.set_xlabel("Δ hard frames")
    ax.spines["left"].set_visible(False)
    ax.tick_params(left=False)

    # ------------------------------------------------------------------ e: AND gate
    ag = fc.num("curated.and_gate") or {}
    ax = fig.add_axes(S.mm_rect(fig, 151.0, AX2_Y, 30, AX2_H))
    S.panel_head(fig, "e", 140.0, ROW2, "An AND over systems", title_w_mm=W - 140.0 - S.title_dx_mm())
    if ag:
        p = ag["p_block_per_system"]
        n = np.logspace(1, 4.1, 200)
        ax.plot(n, 100 * (1 - p) ** n, color=P["loop"], lw=0.75 * k_lw)
        for o in ag["observations"]:
            pv = 100 * (1 - p) ** o["n"]
            ax.plot(o["n"], pv, "o", ms=2.8 * k_lw, mfc=P["loop"] if o["passed"] else "white", mec=P["loop"],
                    mew=0.5 * k_lw, zorder=4, clip_on=False)   # a blocked run at ~0 % sits on the axis
        ax.axvline(ag["landing_pool"], color=P["ink3"], lw=0.5 * k_lw, ls=(0, (2, 1.5)))
        ax.text(ag["landing_pool"] * 0.85, 99, "landing\npool", ha="right", va="top", fontsize=fs,
                color=P["ink3"], linespacing=1.05)
        ax.text(12, 23, f"p = {p}", fontsize=fs, color=P["ink2"], va="bottom")   # above the legend, below the curve
    ax.set_xscale("log")
    ax.set_xlim(10, 12600)
    ax.set_ylim(0, 102)
    ax.set_xlabel("systems read\n" r"($n_{\mathcal{J}}$)", linespacing=1.05)
    ax.set_ylabel("pass probability (%)")
    S.ygrid(ax)
    h = [ax.plot([], [], "o", ms=2.8 * k_lw, mfc=P["loop"], mec=P["loop"], mew=0.5 * k_lw)[0],
         ax.plot([], [], "o", ms=2.8 * k_lw, mfc="white", mec=P["loop"], mew=0.5 * k_lw)[0]]
    ax.legend(h, ["passed", "blocked"], loc="lower left", fontsize=fs, handletextpad=0.1, ncol=1,
              borderaxespad=0.3, labelspacing=0.2)
    return fc.save(fig, "fig4_loop_under_audit")
