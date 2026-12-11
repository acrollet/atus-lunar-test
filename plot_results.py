"""Generate publication-quality 3-panel summary figure (summary.png) from
results.json, audit_results.json, and pnas_rerun_results.json."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

import core


def main():
    res = json.load(open(core.BASE_DIR / "results.json"))
    aud = json.load(open(core.BASE_DIR / "audit_results.json"))
    pnas = json.load(open(core.BASE_DIR / "pnas_rerun_results.json"))

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
    })

    fig = plt.figure(figsize=(14.0, 7.6), dpi=300, facecolor="white")
    gs = GridSpec(2, 2, width_ratios=[1.45, 1.0], wspace=0.28, hspace=0.42,
                  left=0.24, right=0.97, top=0.90, bottom=0.09)

    # ---------------- Panel A: Forest plot ----------------
    axA = fig.add_subplot(gs[:, 0])
    C_PNAS = "#C85200"
    C_NAT = "#1B4F72"
    C_SUB = "#2E86AB"
    C_REF = "#B03A2E"

    rows = [
        ("header", "PNAS 2026 human cohorts (with year×month FE)"),
        ("item", "Seattle main 3 cohorts (n=4,212)",
         pnas["Seattle_main3_cohorts"]["models"]["id_dow_ym_fe"]["effect"],
         pnas["Seattle_main3_cohorts"]["models"]["id_dow_ym_fe"]["lo"],
         pnas["Seattle_main3_cohorts"]["models"]["id_dow_ym_fe"]["hi"], C_PNAS, "s"),
        ("item", "Seattle all 5 cohorts (n=4,741)",
         pnas["Seattle_all5_cohorts"]["models"]["id_dow_ym_fe"]["effect"],
         pnas["Seattle_all5_cohorts"]["models"]["id_dow_ym_fe"]["lo"],
         pnas["Seattle_all5_cohorts"]["models"]["id_dow_ym_fe"]["hi"], C_PNAS, "s"),
        ("item", "Toba/Qom all 7 cohorts (n=7,850)",
         pnas["Tobas_all7_cohorts"]["models"]["id_dow_ym_fe"]["effect"],
         pnas["Tobas_all7_cohorts"]["models"]["id_dow_ym_fe"]["lo"],
         pnas["Tobas_all7_cohorts"]["models"]["id_dow_ym_fe"]["hi"], C_PNAS, "s"),

        ("header", "ATUS national sample (2003–2025, n=252,146)"),
        ("item", "P1: 12h vertical (prereg)",
         res["P1 vertical (prereg, 12h night)"]["effect_min_per_50uGal"],
         res["P1 vertical (prereg, 12h night)"]["ci95"][0],
         res["P1 vertical (prereg, 12h night)"]["ci95"][1], C_NAT, "o"),
        ("item", "P1b: 12h magnitude (dev. 1)",
         res["P1b magnitude (deviation 1, 12h night)"]["effect_min_per_50uGal"],
         res["P1b magnitude (deviation 1, 12h night)"]["ci95"][0],
         res["P1b magnitude (deviation 1, 12h night)"]["ci95"][1], C_NAT, "o"),
        ("item", "A_M24: 24h unaliased magnitude",
         res["A_M24 magnitude (24h unaliased)"]["effect_min_per_50uGal"],
         res["A_M24 magnitude (24h unaliased)"]["ci95"][0],
         res["A_M24 magnitude (24h unaliased)"]["ci95"][1], C_NAT, "o"),
        ("item", "T2b: emulated authors' series",
         aud["T2b emulated per-state series, 2003-25"]["effect"],
         aud["T2b emulated per-state series, 2003-25"]["lo"],
         aud["T2b emulated per-state series, 2003-25"]["hi"], C_NAT, "D"),
        ("item", "T2b: unweighted",
         aud["T2b unweighted"]["effect"],
         aud["T2b unweighted"]["lo"],
         aud["T2b unweighted"]["hi"], C_NAT, "D"),
        ("item", "T2b: excluding 2020 (n=243,586)",
         aud["T2b excluding 2020"]["effect"],
         aud["T2b excluding 2020"]["lo"],
         aud["T2b excluding 2020"]["hi"], C_NAT, "D"),
        ("item", "F: final-activity bedtime (n=245,367)",
         aud["F emulated authors' series"]["effect"],
         aud["F emulated authors' series"]["lo"],
         aud["F emulated authors' series"]["hi"], C_NAT, "D"),

        ("header", "ATUS subgroups & authors' CSV (2020–2025)"),
        ("item", "T2b: ages 18–25 (n=17,457)",
         aud["T2b ages 18-25"]["effect"],
         aud["T2b ages 18-25"]["lo"],
         aud["T2b ages 18-25"]["hi"], C_SUB, "o"),
        ("item", "T1: authors' CSV, all states (n=47,116)",
         aud["T1 authors' actual series, all states, 2020-25"]["effect"],
         aud["T1 authors' actual series, all states, 2020-25"]["lo"],
         aud["T1 authors' actual series, all states, 2020-25"]["hi"], C_SUB, "o"),
        ("item", "T1: authors' CSV, WA+OR+CA (n=6,535)",
         aud["T1 authors' actual series, WA+OR+CA, 2020-25"]["effect"],
         aud["T1 authors' actual series, WA+OR+CA, 2020-25"]["lo"],
         aud["T1 authors' actual series, WA+OR+CA, 2020-25"]["hi"], C_SUB, "o"),
        ("item", "T1: authors' CSV, WA only (n=1,291)",
         aud["T1 authors' actual series, WA only, 2020-25"]["effect"],
         aud["T1 authors' actual series, WA only, 2020-25"]["lo"],
         aud["T1 authors' actual series, WA only, 2020-25"]["hi"], C_SUB, "o"),
    ]

    axA.axvspan(10, 32, color=C_REF, alpha=0.06, zorder=0)
    axA.axvline(0, color="#666666", lw=1.0, ls="--", zorder=1)
    axA.axvline(10, color=C_REF, lw=1.1, ls=":", zorder=1)

    y_pos = []
    y_labels = []
    y_cur = len(rows)
    for row in rows:
        y_cur -= 1
        if row[0] == "header":
            if y_cur < len(rows) - 1:
                axA.axhline(y_cur + 0.55, color="#E0E0E0", lw=0.8, zorder=0)
            axA.text(-26.5, y_cur - 0.08, row[1], fontsize=9.0, fontweight="bold",
                     color="#333333", va="center", ha="left")
            continue
        _, lab, eff, lo, hi, col, mk = row
        y_pos.append(y_cur)
        y_labels.append(lab)
        axA.plot([lo, hi], [y_cur, y_cur], color=col, lw=2.0, solid_capstyle="round", zorder=3)
        axA.scatter([eff], [y_cur], color=col, marker=mk, s=38, zorder=4, edgecolors="white", linewidths=0.5)
        axA.text(33.2, y_cur, f"{eff:+.1f} [{lo:+.1f}, {hi:+.1f}]", fontsize=8.0,
                 va="center", ha="left", color="#333333", family="monospace")

    axA.set_yticks(y_pos)
    axA.set_yticklabels(y_labels, fontsize=8.8)
    axA.set_xlim(-27, 54)
    axA.set_xticks([-20, -10, 0, 10, 20, 30])
    axA.set_ylim(-0.8, len(rows) - 0.1)
    axA.set_xlabel("Sleep onset shift (min per 50 uGal, 95% HAC CI)", fontsize=9.5, labelpad=6)
    axA.text(10.8, 9.5, "Refutation\ncutoff (+10)", fontsize=8.0,
             color=C_REF, va="center", ha="left", fontweight="bold")
    axA.set_title("A. Sleep onset vs. tidal gravity (PNAS 2026 vs. ATUS)", loc="left",
                  fontsize=10.5, fontweight="bold", pad=8)

    # ---------------- Panel B: Lag scan ----------------
    axB = fig.add_subplot(gs[0, 1])
    lags = np.arange(-7, 8)
    axB.axhline(0, color="#666666", lw=0.9, ls="--", zorder=1)
    axB.axhline(10, color=C_REF, lw=1.0, ls=":", zorder=1)
    axB.axhspan(10, 12.5, color=C_REF, alpha=0.06, zorder=0)

    axB.plot(lags, aud["lag EM"]["effects"], "-o", color=C_NAT, lw=1.8, ms=4.2, label="EM (emulated authors')")
    axB.plot(lags, aud["lag M"]["effects"], "--s", color=C_SUB, lw=1.4, ms=3.5, label="M (12h magnitude)")
    axB.plot(lags, aud["lag V"]["effects"], ":^", color="#7F8C8D", lw=1.3, ms=3.5, label="V (12h vertical)")

    axB.set_xlim(-7.4, 7.4)
    axB.set_xticks(range(-7, 8, 2))
    axB.set_ylim(-3.0, 12.2)
    axB.set_xlabel("Exposure lag (days relative to diary night)", fontsize=9.0)
    axB.set_ylabel("Effect (min / 50 uGal)", fontsize=9.0)
    axB.legend(frameon=False, fontsize=8.0, loc="center left", bbox_to_anchor=(0.01, 0.56), ncol=1)
    axB.text(7.1, 10.4, "+10 cutoff", fontsize=7.8, color=C_REF, ha="right", va="bottom", fontweight="bold")
    axB.text(7.1, -2.5, f"max |t_HAC| = {max(aud['lag EM']['max_abs_t_hac'], aud['lag M']['max_abs_t_hac'], aud['lag V']['max_abs_t_hac']):.2f}",
             fontsize=8.0, color="#444444", ha="right", va="bottom")
    axB.set_title("B. ATUS lag scan (−7 to +7 days)", loc="left", fontsize=10.5, fontweight="bold", pad=8)

    # ---------------- Panel C: Lunar spectrum + S3 nap sensitivity ----------------
    axC = fig.add_subplot(gs[1, 1])
    spec_items = [
        ("13.66 d\n(Mf)", aud["spectrum fortnightly_Mf 13.66"]["amp"]),
        ("14.77 d\n(semi-syn.)", aud["spectrum semi-synodic 14.77"]["amp"]),
        ("27.32 d\n(tropical)", aud["spectrum tropical 27.32"]["amp"]),
        ("27.55 d\n(anomal.)", aud["spectrum anomalistic 27.55"]["amp"]),
        ("29.53 d\n(synodic)", aud["spectrum synodic 29.53"]["amp"]),
    ]
    bg_med = aud["spectrum_background"]["median"]
    bg_p95 = aud["spectrum_background"]["p95"]

    xs = np.arange(len(spec_items))
    vals = [v for _, v in spec_items]
    colors = [C_SUB if i < 4 else "#8E44AD" for i in range(len(spec_items))]
    axC.axhspan(0, bg_p95, color="#D5D8DC", alpha=0.35, zorder=0, label=f"Bg ≤95th pct ({bg_p95:.2f} min)")
    axC.axhline(bg_med, color="#566573", lw=1.0, ls="--", zorder=1, label=f"Bg median ({bg_med:.2f} min)")
    bars = axC.bar(xs, vals, width=0.58, color=colors, edgecolor="white", linewidth=0.6, zorder=3)
    for bar, v in zip(bars, vals):
        axC.text(bar.get_x() + bar.get_width() / 2, v + 0.04, f"{v:.2f}", ha="center", va="bottom", fontsize=8.0)

    axC.set_xticks(xs)
    axC.set_xticklabels([k for k, _ in spec_items], fontsize=8.2)
    axC.set_ylim(0, 1.92)
    axC.set_ylabel("Cosinor amplitude (min)", fontsize=9.0)
    axC.legend(frameon=False, fontsize=7.8, loc="upper left")
    s3_all = aud["G S3 illumination (year-rebalanced weights)"]["effect"]
    s3_alt = aud["G S3 illumination (final-activity bedtime)"]["effect"]
    s3_alt_p = aud["G S3 illumination (final-activity bedtime)"]["p_hac"]
    axC.text(
        0.98, 0.96,
        f"S3 Full vs New Moon:\n{s3_all:+.2f} min (all) → {s3_alt:+.2f} min\n(no evening naps, p={s3_alt_p:.2f})",
        transform=axC.transAxes, ha="right", va="top", fontsize=7.5,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#F8F9F9", edgecolor="#CCCCCC", lw=0.7),
    )
    axC.set_title("C. ATUS bedtime lunar spectrum (11–45 d)", loc="left", fontsize=10.5, fontweight="bold", pad=8)

    fig.suptitle(
        "No large lunisolar tidal-gravity delay in US sleep onset (ATUS 2003–2025, n = 252,146)",
        fontsize=12.5, fontweight="bold", y=0.965,
    )

    out_path = core.BASE_DIR / "summary.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
