"""ATUS lunar-gravity analysis. Usage: python3 analyze.py sanity | real"""
import json
import sys
import numpy as np
import pandas as pd
from scipy import stats

import core

SYN = 29.530589
F_50UGAL_MIN = 50.0 * 60.0  # hours/uGal -> minutes per 50 uGal


def ci_dict(b, se, df, scale=F_50UGAL_MIN):
    tc = core.t_crit(df)
    eff = b * scale
    se_s = se * scale
    p = float(2.0 * stats.t.sf(abs(b / se), df)) if se > 0 else 1.0
    return dict(
        effect=float(eff),
        se=float(se_s),
        ci95=[float(eff - tc * se_s), float(eff + tc * se_s)],
        p=p,
        df=int(df),
    )


def run_exposure_test(mod, y, G, st, label, rng, B=2000, hac_lags=14, two_sided_refute=False):
    y_r = mod.resid(y)
    g = G[st, mod.di]
    b, se_hac, df_hac = mod.slope(y, g, hac_lags=hac_lags, cluster="date")
    _, se_date, _ = mod.slope(y, g, hac_lags=0, cluster="date")
    _, se_ym, _ = mod.slope(y, g, cluster="ym")

    null = mod.block_surrogate_null(G, st, y_r, B=B, rng=rng)
    p_surr = core.centered_surrogate_p(b, null)
    tc = core.t_crit(df_hac)

    f = F_50UGAL_MIN
    lo, hi = (b - tc * se_hac) * f, (b + tc * se_hac) * f
    return dict(
        label=label,
        n=int(mod.n),
        effect_min_per_50uGal=float(b * f),
        ci95=[float(lo), float(hi)],
        se_hac=float(se_hac * f),
        se_date_cluster=float(se_date * f),
        se_ym_cluster=float(se_ym * f),
        p_hac=float(2.0 * stats.t.sf(abs(b / se_hac), df_hac)) if se_hac > 0 else 1.0,
        null_median=float(np.median(null) * f),
        null_sd=float(null.std() * f),
        null_mid95=[float(np.quantile(null, 0.025) * f), float(np.quantile(null, 0.975) * f)],
        p_surrogate=float(p_surr),
        effect_min_per_SD=float(b * g.std() * 60.0),
        exposure_sd=float(g.std()),
        two_sided_refute=bool(two_sided_refute),
    )


def apply_holm(results):
    """Step-down Holm-Bonferroni correction across confirmatory tests."""
    order = np.argsort([r["p_surrogate"] for r in results])
    m = len(results)
    prev = 0.0
    for rank, idx in enumerate(order):
        adj = min(1.0, max(prev, results[idx]["p_surrogate"] * (m - rank)))
        results[idx]["p_holm"] = float(adj)
        prev = adj
    for r in results:
        lo, hi = r["ci95"]
        if r.get("two_sided_refute"):
            refuted = (lo > -10.0) and (hi < 10.0)
            consistent = (abs(r["effect_min_per_50uGal"]) >= 10.0) and (r["p_holm"] < 0.05)
            r["verdict"] = (
                "PNAS-magnitude consistent (two-sided)"
                if consistent
                else "refuted (CI excludes +-10)" if refuted else "inconclusive"
            )
        else:
            r["verdict"] = (
                "PNAS-consistent"
                if (r["effect_min_per_50uGal"] >= 10.0 and r["p_holm"] < 0.05)
                else "refuted (CI excludes +10)" if hi < 10.0 else "inconclusive"
            )


def run_sanity(mod, y_real, exposures, st, rng):
    """Validate null calibration and effect recovery while preserving real ATUS serial/date structure."""
    print(f"n = {mod.n}; y SD = {y_real.std() * 60:.1f} min; n_ym = {mod.n_ym}")
    y_r_real = mod.resid(y_real)
    OUT = dict(
        meta=dict(
            n=int(mod.n), n_ym=int(mod.n_ym), surrogate_B=300, seed=20261211,
            method="wild block bootstrap: year-month residual blocks sign-flipped; planted effect added",
            fp_surrogate="share of reps with block-surrogate p < 0.05",
            fp_hac="share of reps with HAC p < 0.05",
        ),
        exposures={},
    )

    def block_shuffle_y():
        """Randomly sign-flip year-month residual blocks (wild block bootstrap): preserves exact
        within-day clustering, within-month serial correlation, and heteroscedasticity under H0."""
        signs = rng.choice(np.array([-1.0, 1.0]), size=mod.n_ym)
        return y_r_real * signs[mod.ym_codes]

    for nm, G in exposures:
        g = G[st, mod.di]
        Rg = 50.0
        for plant, nrep in ((0, 40), (10, 8), (20, 8)):
            ps, phs, effs, meds, nsds, hacs = [], [], [], [], [], []
            for _ in range(nrep):
                ysh = block_shuffle_y() + (plant / 60.0) * (g - g.mean()) / Rg
                r = run_exposure_test(mod, ysh, G, st, nm, rng, B=300)
                ps.append(r["p_surrogate"])
                phs.append(r["p_hac"])
                effs.append(r["effect_min_per_50uGal"])
                meds.append(r["null_median"])
                nsds.append(r["null_sd"])
                hacs.append(r["se_hac"])
            fp = float(np.mean(np.array(ps) < 0.05))
            fph = float(np.mean(np.array(phs) < 0.05))
            OUT["exposures"].setdefault(nm, {})[f"plant_{plant}"] = dict(
                reps=int(nrep),
                mean_effect=float(np.mean(effs)),
                empirical_sd=float(np.std(effs)),
                mean_se_hac=float(np.mean(hacs)),
                mean_null_median=float(np.mean(meds)),
                mean_null_sd=float(np.mean(nsds)),
                frac_p_surrogate_lt_05=fp,
                frac_p_hac_lt_05=fph,
            )
            print(
                f"  {nm:10s} plant={plant:2d}: recovered {np.mean(effs):+6.2f} "
                f"(emp SD {np.std(effs):.2f}) | mean HAC SE {np.mean(hacs):.2f} | "
                f"null median {np.mean(meds):+.2f}, null SD {np.mean(nsds):.2f} | "
                f"frac p<0.05 = {fp:.3f} (surrogate), {fph:.3f} (HAC)"
            )

    out_path = core.BASE_DIR / "sanity_results.json"
    with open(out_path, "w") as fh:
        json.dump(OUT, fh, indent=1)
    print(f"Saved {out_path}")


def main():
    if len(sys.argv) < 2 or sys.argv[1] not in ("sanity", "real"):
        raise SystemExit("Usage: python3 analyze.py sanity | real")
    mode = sys.argv[1]
    rng = np.random.default_rng(20261211)

    d, V, M, AGE, _, extra = core.load(weight_col="w", return_extra=True)
    st = d.GESTFIPS.astype(int).to_numpy()
    di = d.di.to_numpy()
    d["elong"] = AGE[st, di]

    mod = core.Model(d)
    y_real = d.y.to_numpy()
    el = np.radians(d.elong.to_numpy())

    if mode == "sanity":
        exps = [("V_night", V), ("M_night", M)]
        if "V24" in extra:
            exps.append(("V_24h", extra["V24"]))
        if "M24" in extra:
            exps.append(("M_24h", extra["M24"]))
        run_sanity(mod, y_real, exps, st, rng)
        return

    OUT = {}
    print(
        f"n = {mod.n} diaries, {len(mod.uni)} diary dates, "
        f"{d.date.min().date()} to {d.date.max().date()}; "
        f"onset mean {y_real.mean() + 18:.2f}h SD {y_real.std() * 60:.0f} min"
    )

    # P1 (note: 12h night-mean vertical is dominated by the 14.19-d O1 alias and is essentially
    # uncorrelated with the authors' series within year-month (audit6.py), so it carries no sign
    # prediction; evaluate two-sided against +-10 min/50uGal)
    P1 = run_exposure_test(mod, y_real, V, st, "P1 vertical (prereg, 12h night)", rng, two_sided_refute=True)
    P1["note"] = (
        "12h night-mean signed vertical tide aliases diurnal O1 into 14.19d and is essentially "
        "uncorrelated with the authors' series within year-month (audit6.py), so it carries no sign "
        "prediction; two-sided +-10 threshold applied."
    )
    P1b = run_exposure_test(mod, y_real, M, st, "P1b magnitude (deviation 1, 12h night)", rng)
    apply_holm([P1, P1b])
    for r in (P1, P1b):
        OUT[r["label"]] = r
        print(json.dumps(r, indent=1))

    # Unaliased 24-hour full-day exposures (added post-audit)
    for k, lab in (("V24", "A_V24 vertical (24h unaliased)"), ("M24", "A_M24 magnitude (24h unaliased)")):
        if k in extra:
            r = run_exposure_test(mod, y_real, extra[k], st, lab, rng, two_sided_refute=(k == "V24"))
            OUT[lab] = r
            print(json.dumps(r, indent=1))

    # S1: cosinor on lunar elongation AND fixed synodic periods (29.53 d / 14.77 d), HAC covariance
    t_days = di.astype(float)
    for basis_nm, ang1, ang2 in (
        ("elongation", el, 2.0 * el),
        ("moon_age_period", 2.0 * np.pi * t_days / SYN, 2.0 * np.pi * t_days / (SYN / 2.0)),
    ):
        Z = np.column_stack([np.cos(ang1), np.sin(ang1), np.cos(ang2), np.sin(ang2)])
        b, Vc, df = mod.fit(y_real, Z, hac_lags=14)
        _, Vc0, _ = mod.fit(y_real, Z, hac_lags=0)
        for nm, sl, mult in (("29.5-d", slice(0, 2), 1), ("14.8-d", slice(2, 4), 2)):
            bb = b[sl]
            VV = Vc[sl, sl]
            VV0 = Vc0[sl, sl]
            amp = float(np.hypot(*bb) * 60.0)
            chi_hac = float(bb @ np.linalg.solve(VV, bb))
            chi_date = float(bb @ np.linalg.solve(VV0, bb))
            p_hac = float(stats.chi2.sf(chi_hac, 2))
            p_date = float(stats.chi2.sf(chi_date, 2))
            peak = float((np.degrees(np.arctan2(bb[1], bb[0])) % 360.0) / mult)
            key = f"S1 {nm}" if basis_nm == "elongation" else f"S1_period {nm}"
            OUT[key] = dict(
                amp_min=amp,
                peak_to_trough_min=2.0 * amp,
                p_hac=p_hac,
                p_date_cluster=p_date,
                peak_deg=peak,
            )
            print(
                f"{key:18s}: amp {amp:.2f} min (p2t {2*amp:.2f}); "
                f"p_hac = {p_hac:.3f} (p_date = {p_date:.3f}); peak {peak:.0f} deg"
            )

    # S2: gravity holding moon phase fixed (12 bins)
    bins = np.floor(np.degrees(el) / 30.0).astype(int) % 12
    PB = pd.get_dummies(bins, drop_first=True, dtype=float).to_numpy()
    for G, nm in ((V, "vertical"), (M, "magnitude")):
        g = G[st, di]
        b, Vc, df = mod.fit(y_real, np.column_stack([g, PB]), hac_lags=14)
        res = ci_dict(b[0], float(np.sqrt(max(Vc[0, 0], 0.0))), df)
        OUT[f"S2 {nm}"] = res
        print(
            f"S2 {nm}, moon-phase bins fixed: {res['effect']:+.2f} min/50uGal "
            f"(95% HAC CI {res['ci95'][0]:+.2f} to {res['ci95'][1]:+.2f}); p = {res['p']:.3f}"
        )

    # S3: moonlight illumination (report HAC, ym-clustered, and date-clustered SEs)
    illum = (1.0 - np.cos(el)) / 2.0
    b, se_hac, df_hac = mod.slope(y_real, illum, hac_lags=14)
    _, se_date, df_date = mod.slope(y_real, illum, hac_lags=0)
    _, se_ym, df_ym = mod.slope(y_real, illum, cluster="ym")
    s3 = ci_dict(b, se_hac, df_hac, scale=60.0)
    s3["se_date_cluster"] = float(se_date * 60.0)
    s3["se_ym_cluster"] = float(se_ym * 60.0)
    s3["p_date_cluster"] = float(2.0 * stats.t.sf(abs(b / se_date), df_date))
    s3["p_ym_cluster"] = float(2.0 * stats.t.sf(abs(b / se_ym), df_ym))
    OUT["S3 illumination"] = s3
    print(
        f"S3 full vs new moon: {s3['effect']:+.2f} min "
        f"(95% HAC CI {s3['ci95'][0]:+.2f} to {s3['ci95'][1]:+.2f}; "
        f"p_hac={s3['p']:.3f}, p_ym={s3['p_ym_cluster']:.3f}, p_date={s3['p_date_cluster']:.3f})"
    )

    # S4: age 18-25 subgroup (build clean subset Model to avoid collinear dummy columns)
    sub = ((d.TEAGE >= 18) & (d.TEAGE <= 25)).to_numpy()
    ds = d[sub].reset_index(drop=True)
    ms = core.Model(ds)
    ys = ds.y.to_numpy()
    for G, nm in ((V, "vertical"), (M, "magnitude")):
        b, se, df = ms.slope(ys, G[st, di][sub], hac_lags=14)
        res = ci_dict(b, se, df)
        res["n"] = int(sub.sum())
        OUT[f"S4 age18-25 {nm}"] = res
        print(
            f"S4 ages 18-25 (n={res['n']}), {nm}: {res['effect']:+.2f} min/50uGal "
            f"(95% HAC CI {res['ci95'][0]:+.2f} to {res['ci95'][1]:+.2f})"
        )

    # S5 (exploratory): Washington respondents with the authors' own Seattle series
    if core.AUTHORS_CSV.exists():
        g = pd.read_csv(core.AUTHORS_CSV)
        g = g[g.city == "Seattle"].copy()
        g["date"] = pd.to_datetime(dict(year=g.Year, month=g.Month, day=g.Day))
        gs = g.drop_duplicates("date").set_index("date").mean_Total_C
        theirs = d.date.map(gs).to_numpy()
        sub_wa = (d.GESTFIPS == 53).to_numpy() & ~np.isnan(theirs)
        if sub_wa.sum() > 50:
            ds_wa = d[sub_wa].reset_index(drop=True)
            ms_wa = core.Model(ds_wa)
            b, se, df = ms_wa.slope(ds_wa.y.to_numpy(), theirs[sub_wa], hac_lags=14)
            res = ci_dict(b, se, df)
            res["n"] = int(sub_wa.sum())
            OUT["S5 WA, authors' series"] = res
            print(
                f"S5 Washington diaries on authors' Seattle dates (n={res['n']}): "
                f"{res['effect']:+.2f} min/50uGal (95% HAC CI {res['ci95'][0]:+.2f} to {res['ci95'][1]:+.2f})"
            )
    else:
        print(f"Skipping S5: authors' CSV not found at {core.AUTHORS_CSV}")

    out_path = core.BASE_DIR / "results.json"
    with open(out_path, "w") as fh:
        json.dump(OUT, fh, indent=1)
    print(f"Saved results to {out_path}")


if __name__ == "__main__":
    main()
