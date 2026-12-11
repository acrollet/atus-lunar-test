"""Audit 5: Tests in the authors' units (HAC + ym-cluster SEs), weight & 2020 sensitivity,
calibrated season-matched month-block null (plus global-shift diagnostic), lag scan,
spectrum (including 13.66 d Mf & local-band comparison), alternative bedtime, and S3 check."""
import json
import numpy as np
import pandas as pd
from scipy import stats

import core

F = 50.0 * 60.0  # hours/uGal -> min per 50 uGal


def fit_report(mod, y, z, tag, out, scale=F, extra=""):
    b, se_hac, df_hac = mod.slope(y, z, hac_lags=14, cluster="date")
    _, se_date, _ = mod.slope(y, z, hac_lags=0, cluster="date")
    _, se_ym, _ = mod.slope(y, z, cluster="ym")
    tc = core.t_crit(df_hac)
    eff = b * scale
    lo, hi = (b - tc * se_hac) * scale, (b + tc * se_hac) * scale
    p_hac = float(2.0 * stats.t.sf(abs(b / se_hac), df_hac)) if se_hac > 0 else 1.0
    out[tag] = dict(
        effect=float(eff),
        lo=float(lo),
        hi=float(hi),
        se_hac=float(se_hac * scale),
        se_date_cluster=float(se_date * scale),
        se_ym_cluster=float(se_ym * scale),
        p_hac=p_hac,
        n=int(mod.n),
    )
    print(
        f"   {tag:56s} n={mod.n:6d}: {eff:+6.2f} "
        f"(95% HAC CI {lo:+.2f} to {hi:+.2f}; se_hac={se_hac*scale:.2f}, "
        f"se_date={se_date*scale:.2f}, se_ym={se_ym*scale:.2f}) {extra}"
    )


def main():
    rng = np.random.default_rng(20261211)
    d, V, M, AGE, day0, extra = core.load(weight_col="w", return_extra=True)
    em = np.load(core.require_file(core.BASE_DIR / "emulated.npz", "ATUS_DATA_DIR"))
    EM, SEA = em["EM"], em["SEA"]
    if "day0" in em.files:
        em_day0 = pd.Timestamp(em["day0"].item())
        if em_day0 != day0:
            raise ValueError(f"emulated.npz day0 ({em_day0}) != exposure.npz day0 ({day0})")

    st = d.GESTFIPS.astype(int).to_numpy()
    di = d.di.to_numpy()
    y = d.y.to_numpy()
    mod = core.Model(d)
    OUT = {}

    print("T. Tests in the authors' units (HAC SEs, year-rebalanced weights unless noted)")
    if core.AUTHORS_CSV.exists():
        g = pd.read_csv(core.AUTHORS_CSV)
        g = g[g.city == "Seattle"].copy()
        g["date"] = pd.to_datetime(dict(year=g.Year, month=g.Month, day=g.Day))
        gs = g.drop_duplicates("date").set_index("date").mean_Total_C
        theirs = d.date.map(gs).to_numpy()
        has = ~np.isnan(theirs)
        r_sea = float(np.corrcoef(SEA[di][has], theirs[has])[0, 1])
        r_em = float(np.corrcoef(EM[st, di][has], theirs[has])[0, 1])
        OUT["emulator_vs_authors_on_atus_dates"] = dict(r_seattle_equiv=r_sea, r_per_state=r_em)
        print(f"   emulator vs authors 2020-25: r(Seattle-equiv)={r_sea:.4f}; r(per-state)={r_em:.4f}")
        for tag, sub in (
            ("T1 authors' actual series, all states, 2020-25", has),
            ("T1 authors' actual series, WA+OR+CA, 2020-25", has & np.isin(st, [53, 41, 6])),
            ("T1 authors' actual series, WA only, 2020-25", has & (st == 53)),
        ):
            ds = d[sub].reset_index(drop=True)
            ms = core.Model(ds)
            fit_report(ms, ds.y.to_numpy(), theirs[sub], tag, OUT)
    else:
        print(f"   Skipping T1: authors' CSV not found at {core.AUTHORS_CSV}")

    fit_report(mod, y, SEA[di], "T2a emulated Seattle-equivalent series, 2003-25", OUT)
    fit_report(mod, y, EM[st, di], "T2b emulated per-state series, 2003-25", OUT)

    young = ((d.TEAGE >= 18) & (d.TEAGE <= 25)).to_numpy()
    ds_y = d[young].reset_index(drop=True)
    fit_report(core.Model(ds_y), ds_y.y.to_numpy(), EM[st, di][young], "T2b ages 18-25", OUT)

    # Weighting and 2020 COVID-gap sensitivity
    fit_report(core.Model(d.assign(w=1.0)), y, EM[st, di], "T2b unweighted", OUT)
    if "w_raw" in d.columns:
        fit_report(core.Model(d, weight_col="w_raw"), y, EM[st, di], "T2b raw BLS annual weights (w_raw)", OUT)
    no2020 = (d.date.dt.year != 2020).to_numpy()
    ds_n20 = d[no2020].reset_index(drop=True)
    fit_report(core.Model(ds_n20), ds_n20.y.to_numpy(), EM[st, di][no2020], "T2b excluding 2020", OUT)

    print("\nD1a. Calibrated season-matched month-block surrogate null (2000 draws)")
    yr = mod.resid(y)
    exposures = [
        ("prereg vertical (V)", V),
        ("prereg magnitude (M)", M),
        ("emulated authors' series (EM)", EM),
    ]
    if "V24" in extra:
        exposures.append(("24h unaliased vertical (V24)", extra["V24"]))
    if "M24" in extra:
        exposures.append(("24h unaliased magnitude (M24)", extra["M24"]))
    for nm, G in exposures:
        obs = float(mod.slope_batch(yr, G[st, di]))
        nul = mod.block_surrogate_null(G, st, yr, B=2000, rng=rng)
        p = core.centered_surrogate_p(obs, nul)
        OUT["block_null " + nm] = dict(
            obs=float(obs * F),
            null_median=float(np.median(nul) * F),
            null_sd=float(nul.std() * F),
            lo=float(np.quantile(nul, 0.025) * F),
            hi=float(np.quantile(nul, 0.975) * F),
            p=float(p),
        )
        print(
            f"   {nm:34s}: obs {obs*F:+.2f}; null med {np.median(nul)*F:+.2f}, "
            f"SD {nul.std()*F:.2f}, mid95 [{np.quantile(nul,.025)*F:+.2f}, {np.quantile(nul,.975)*F:+.2f}]; p={p:.3f}"
        )

    print("\nD1b. Global-shift diagnostic (low-DoF sensitivity; |shift| 10..725 d)")
    shifts = np.array([s for s in range(-725, 726) if abs(s) >= 10])
    for nm, G in exposures[:3]:
        obs = float(mod.slope_batch(yr, G[st, di]))
        nul = np.array([float(mod.slope_batch(yr, G[st, di + int(s)])) for s in shifts])
        p = core.centered_surrogate_p(obs, nul)
        OUT["gshift_diag " + nm] = dict(
            obs=float(obs * F),
            null_sd=float(nul.std() * F),
            lo=float(np.quantile(nul, 0.025) * F),
            hi=float(np.quantile(nul, 0.975) * F),
            p=float(p),
        )
        print(
            f"   {nm:34s}: obs {obs*F:+.2f}; gshift SD {nul.std()*F:.2f}, "
            f"mid95 [{np.quantile(nul,.025)*F:+.2f}, {np.quantile(nul,.975)*F:+.2f}]; p={p:.3f}"
        )

    print("\nD2. Lag scan (exposure on day D+lag vs onset on night D): min/50uGal [HAC t]")
    for nm, G in (("V", V), ("M", M), ("EM", EM)):
        res = [mod.slope(y, G[st, di + L], hac_lags=14) for L in range(-7, 8)]
        ts = [b / se for b, se, _ in res]
        print(
            f"   {nm:3s} "
            + " ".join(f"{L:+d}:{b*F:+.1f}[{t:+.1f}]" for L, (b, _, _), t in zip(range(-7, 8), res, ts))
        )
        OUT["lag " + nm] = dict(max_abs_t_hac=float(np.max(np.abs(ts))), effects=[float(b * F) for b, _, _ in res])

    print("\nE. Bedtime spectrum at 11-45 d periods (including 13.66 d Mf; full-band and local-band comparison)")
    t = di.astype(float)
    wy = mod.w * yr

    def amp_at(f):
        Z = np.column_stack([np.cos(2 * np.pi * f * t), np.sin(2 * np.pi * f * t)])
        C = mod.XtW @ Z
        Sxx = Z.T @ (mod.w[:, None] * Z) - C.T @ mod.A @ C
        b = np.linalg.solve(Sxx, Z.T @ wy)
        return float(np.hypot(*b) * 60.0)

    span = t.max() - t.min()
    fgrid = np.arange(1.0 / 45.0, 1.0 / 11.0, 1.0 / (2.0 * span))
    amps = np.array([amp_at(f) for f in fgrid])
    per = 1.0 / fgrid
    special = {
        "synodic 29.53": 29.530589,
        "semi-synodic 14.77": 14.765294,
        "anomalistic 27.55": 27.554550,
        "tropical 27.32": 27.321582,
        "fortnightly_Mf 13.66": 13.660791,
    }
    excl = np.zeros(len(fgrid), bool)
    for P in list(special.values()) + [14, 21, 28, 35, 42, 30.4369, 15.2184]:
        excl |= np.abs(fgrid - 1.0 / P) < 3.0 / span
    bg_mask = ~excl
    bg = amps[bg_mask]
    bg_per = per[bg_mask]
    for k, P in special.items():
        a = amp_at(1.0 / P)
        local = bg[(bg_per >= 0.75 * P) & (bg_per <= 1.25 * P)]
        sh_full = float(np.mean(bg >= a))
        sh_loc = float(np.mean(local >= a)) if len(local) > 0 else float("nan")
        print(
            f"   {k:22s}: amp {a:.2f} min; share>=a full-band ({len(bg)}): {sh_full:.3f}; "
            f"local +-25% ({len(local)}): {sh_loc:.3f}"
        )
        OUT["spectrum " + k] = dict(amp=a, share_bigger_full=sh_full, share_bigger_local=sh_loc)
    OUT["spectrum_background"] = dict(
        median=float(np.median(bg)),
        p95=float(np.quantile(bg, 0.95)),
        max=float(bg.max()),
        max_period_d=float(bg_per[bg.argmax()]),
    )

    print("\nF. Alternative bedtime: start of final diary activity if it is sleep (avoids evening naps)")
    if "onset_last_min" in d.columns:
        alt = d.onset_last_min.to_numpy(dtype=float)
    else:
        act = pd.read_csv(
            core.require_file(core.RAW_DIR / "act/atusact_0325.dat", "ATUS_RAW_DIR"),
            usecols=["TUCASEID", "TUACTIVITY_N", "TUACTDUR", "TUCUMDUR", "TRCODEP"],
        )
        last = act.loc[act.groupby("TUCASEID").TUACTIVITY_N.idxmax()].assign(start=lambda x: x.TUCUMDUR - x.TUACTDUR)
        last = last[(last.TRCODEP == 10101) & (last.start >= 840) & (last.start < 1440)].set_index("TUCASEID").start
        alt = d.TUCASEID.map(last).to_numpy(dtype=float)
    ok = ~np.isnan(alt)
    same_rate = float((alt[ok] == d.onset_min.to_numpy()[ok]).mean())
    print(f"   available for {ok.sum()} of {len(d)} diaries; identical to original in {same_rate:.3f}")
    OUT["F_meta"] = dict(n_available=int(ok.sum()), n_total=int(len(d)), identical_share=same_rate)
    ds_alt = d[ok].reset_index(drop=True)
    ms_alt = core.Model(ds_alt)
    ya = (alt[ok] - 840.0) / 60.0
    for nm, z in (
        ("prereg vertical", V[st, di][ok]),
        ("prereg magnitude", M[st, di][ok]),
        ("emulated authors' series", EM[st, di][ok]),
    ):
        fit_report(ms_alt, ya, z, "F " + nm, OUT)

    print("\nG. Robustness check of exploratory S3 illumination effect (full vs new moon, minutes)")
    illum = (1.0 - np.cos(np.radians(AGE[st, di]))) / 2.0
    fit_report(mod, y, illum, "G S3 illumination (year-rebalanced weights)", OUT, scale=60.0)
    fit_report(core.Model(d.assign(w=1.0)), y, illum, "G S3 illumination (unweighted)", OUT, scale=60.0)
    if "w_raw" in d.columns:
        fit_report(core.Model(d, weight_col="w_raw"), y, illum, "G S3 illumination (raw BLS weights)", OUT, scale=60.0)
    fit_report(core.Model(ds_n20), ds_n20.y.to_numpy(), illum[no2020], "G S3 illumination (excluding 2020)", OUT, scale=60.0)
    fit_report(ms_alt, ya, illum[ok], "G S3 illumination (final-activity bedtime)", OUT, scale=60.0)

    out_path = core.BASE_DIR / "audit_results.json"
    with open(out_path, "w") as fh:
        json.dump(OUT, fh, indent=1, default=float)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
