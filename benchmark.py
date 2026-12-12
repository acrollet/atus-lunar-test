"""Benchmark: re-derive the Seattle and Toba/Qom effect sizes from the authors' own public data
(guadarf/Lunar-gravity-sleep: Data_S1 Seattle sleep, Data_S2 Toba/Qom sleep, Data_S4 gravity).

Within-person regressions of nightly actigraphic sleep onset (Start_Time) on the authors' daily
gravity series (mean_Total_C) in minutes per 50 uGal, under progressively ATUS-like controls
(including annual harmonics, year x month FE, and moon illumination), plus standalone Full-vs-New
Moon illumination contrasts. The primary 95% CI is two-way clustered by subject (ID) and night
(Cameron-Gelbach-Miller): repeated nights from the same person are the dominant dependence in actigraphy,
and nights are shared across people. Driscoll-Kraay HAC (L=14), lag-0 night-clustered, and subject-clustered
SEs are also reported, all with finite-sample DoF scaling. Writes benchmark_results.json."""
import json
import numpy as np
import pandas as pd
from scipy import stats

import core

F = 50.0 * 60.0  # hours/uGal -> minutes per 50 uGal
DATA_DIR = core.AUTHORS_CSV.parent
MIN_COHORT = 10  # the paper analyzes cohorts with at least 10 participants


def dummies(s):
    return pd.get_dummies(pd.Series(s).astype(str), drop_first=True, dtype=float).to_numpy()


def fe_fit(df, xcols, fes, scale, hac_lags=14):
    """OLS of Start_Time on xcols after partialling out `fes` (categorical or numeric).
    Returns two-way subject x night clustered SEs (primary lo/hi), plus Driscoll-Kraay HAC,
    night-clustered (lag-0), and subject-clustered SEs."""
    y = df.Start_Time.to_numpy(dtype=float)
    X = df[xcols].to_numpy(dtype=float)
    parts = [np.ones((len(df), 1))]
    for f in fes:
        if pd.api.types.is_numeric_dtype(df[f]):
            parts.append(df[f].to_numpy(dtype=float)[:, None])
        else:
            D = dummies(df[f])
            if D.shape[1] > 0:
                parts.append(D)
    Z = np.column_stack(parts)
    proj = lambda v: v - Z @ np.linalg.lstsq(Z, v, rcond=None)[0]
    yr, Xr = proj(y), proj(X)
    XtXi = np.linalg.inv(Xr.T @ Xr)
    b = XtXi @ (Xr.T @ yr)
    e = yr - Xr @ b
    sc = Xr * e[:, None]

    n = len(df)
    k = Xr.shape[1]
    p = int(np.linalg.matrix_rank(Z)) + k
    dof_adj = (n - 1.0) / max(n - p, 1.0)

    def vcov_cluster(col, lags=0):
        if lags > 0 and col == "night":
            di = (df.night - df.night.min()).dt.days.to_numpy(dtype=int)
            T = int(di.max()) + 1
            Gd = np.column_stack([np.bincount(di, sc[:, j], T) for j in range(k)])
            meat = Gd.T @ Gd
            L = min(int(lags), T - 1)
            for h in range(1, L + 1):
                wt = 1.0 - h / (L + 1.0)
                cross = Gd[h:].T @ Gd[:-h]
                meat = meat + wt * (cross + cross.T)
            ng = int(df.night.nunique())
        else:
            codes, uni = pd.factorize(df[col])
            G = np.column_stack([np.bincount(codes, sc[:, j], len(uni)) for j in range(k)])
            meat = G.T @ G
            ng = len(uni)
        Vc = XtXi @ meat @ XtXi * (ng / max(ng - 1.0, 1.0)) * dof_adj
        return Vc, ng

    se = lambda V: np.sqrt(np.maximum(np.diag(V), 0.0))
    V_hac, n_nights = vcov_cluster("night", lags=hac_lags)
    V_date, _ = vcov_cluster("night", lags=0)
    V_id, n_subjects = vcov_cluster("ID", lags=0)
    # Two-way (Cameron-Gelbach-Miller): subject + night - intersection. With one row per subject-night
    # the intersection is the heteroskedasticity-robust (HC) term.
    V_hc = XtXi @ (sc.T @ sc) @ XtXi * (n / max(n - 1.0, 1.0)) * dof_adj
    V_tw = V_id + V_date - V_hc
    se_hac, se_date, se_id, se_tw = se(V_hac), se(V_date), se(V_id), se(V_tw)
    df_tw = max(min(n_subjects, n_nights) - 1, 1)

    tc_n = core.t_crit(n_nights - 1)
    tc_tw = core.t_crit(df_tw)
    out = {}
    for i, c in enumerate(xcols):
        eff = float(b[i] * scale[i])
        sh = float(se_hac[i] * scale[i])
        sd = float(se_date[i] * scale[i])
        si = float(se_id[i] * scale[i])
        st = float(se_tw[i] * scale[i])
        out[c] = dict(
            effect=eff,
            lo=float(eff - tc_tw * st),
            hi=float(eff + tc_tw * st),
            se_twoway=st,
            p_twoway=float(2.0 * stats.t.sf(abs(eff / st), df_tw)) if st > 0 else 1.0,
            lo_hac=float(eff - tc_n * sh),
            hi_hac=float(eff + tc_n * sh),
            lo_date=float(eff - tc_n * sd),
            hi_date=float(eff + tc_n * sd),
            se_hac=sh,
            se_date_cluster=sd,
            se_subject_cluster=si,
            p_hac=float(2.0 * stats.t.sf(abs(eff / sh), max(n_nights - 1, 1))) if sh > 0 else 1.0,
            p_date=float(2.0 * stats.t.sf(abs(eff / sd), max(n_nights - 1, 1))) if sd > 0 else 1.0,
            p_subject=float(2.0 * stats.t.sf(abs(eff / si), max(n_subjects - 1, 1))) if si > 0 else 1.0,
        )
    meta = dict(
        n=int(n),
        n_subjects=int(n_subjects),
        n_recordings=int(df.ID_year.nunique()),
        n_nights=int(n_nights),
        gravity_sd_after_fe=float(Xr[:, 0].std()) if xcols[0] == "grav" else None,
    )
    return out, meta


def load_gravity(city):
    g = pd.read_csv(core.require_file(core.AUTHORS_CSV, "AUTHORS_GRAVITY_CSV"))
    g = g[g.city == city].copy()
    # The authors merge sleep nights on NightDate (3_crossCor_grav_sleep.R); it equals Year/Month/Day
    # in every row of Data_S4, which is the key the ATUS scripts use.
    g["night"] = pd.to_datetime(g.NightDate, format="%m/%d/%Y")
    return g.drop_duplicates("night").set_index("night")


def prep(sleep, grav):
    sleep = sleep.copy()
    sleep["grav"] = sleep.night.map(grav.mean_Total_C)
    sleep["illu"] = sleep.night.map(grav.Illu)
    sleep = sleep.dropna(subset=["Start_Time", "grav", "illu"]).reset_index(drop=True)
    sleep["weekend"] = (sleep.typeOfDay == "Weekend").astype(float)
    sleep["dow"] = sleep.night.dt.dayofweek.astype(str)
    sleep["ym"] = sleep.night.dt.strftime("%Y-%m")
    doy = sleep.night.dt.dayofyear.to_numpy(dtype=float)
    sleep["sin_yr"] = np.sin(2.0 * np.pi * doy / 365.25)
    sleep["cos_yr"] = np.cos(2.0 * np.pi * doy / 365.25)
    return sleep


def gravity_specs(df):
    """Gravity slope (min per 50 uGal) under progressively ATUS-like controls."""
    res = {}
    for tag, xcols, fes, scale in (
        ("person FE + weekend", ["grav", "weekend"], ["ID_year"], [F, 60.0]),
        ("person FE + day-of-week FE", ["grav"], ["ID_year", "dow"], [F]),
        ("person FE + day-of-week + annual sin/cos", ["grav"], ["ID_year", "dow", "sin_yr", "cos_yr"], [F]),
        ("person FE + day-of-week + year-month FE (ATUS-style)", ["grav"], ["ID_year", "dow", "ym"], [F]),
        ("ATUS-style + moon illumination", ["grav", "illu"], ["ID_year", "dow", "ym"], [F, 60.0]),
    ):
        est, meta = fe_fit(df, xcols, fes, scale)
        res[tag] = {**est["grav"], **meta}
        if "illu" in est:
            res[tag]["illumination_full_vs_new_min"] = est["illu"]
    return res


def show(tag, r, unit="min/50uGal"):
    print(
        f"   {tag:56s} n={r['n']:5d}: {r['effect']:+7.2f} {unit} "
        f"(95% CI two-way {r['lo']:+.2f} to {r['hi']:+.2f}, p={r['p_twoway']:.3f}; "
        f"se_tw={r['se_twoway']:.2f}, se_hac={r['se_hac']:.2f}, se_date={r['se_date_cluster']:.2f}, se_id={r['se_subject_cluster']:.2f})"
    )


def main():
    OUT = dict(
        meta=dict(
            units="minutes of sleep-onset delay per 50 uGal of the authors' mean_Total_C",
            se="two-way subject x night clustered (primary lo/hi, t with min(G)-1 df); also Driscoll-Kraay HAC (L=14, lo_hac/hi_hac), lag-0 night-clustered (lo_date/hi_date), and subject-clustered (ID)",
            min_cohort_size=MIN_COHORT,
        )
    )

    # ---- Seattle
    s = pd.read_csv(core.require_file(DATA_DIR / "Data_S1_all_sleepData_Seattle.csv", "AUTHORS_GRAVITY_CSV"))
    s.columns = [c.strip() for c in s.columns]
    s["night"] = pd.to_datetime(s.night)
    s = prep(s, load_gravity("Seattle"))
    sizes = s.groupby("year").ID_year.nunique()
    big = sizes[sizes >= MIN_COHORT].index.tolist()
    rng_s = s.groupby("ID_year").grav.agg(lambda v: v.max() - v.min())
    OUT["seattle_meta"] = dict(
        n_nights=int(len(s)),
        n_subjects=int(s.ID.nunique()),
        n_recordings=int(s.ID_year.nunique()),
        cohort_sizes={k: int(v) for k, v in sizes.items()},
        cohorts_analyzed=big,
        median_within_recording_gravity_range_uGal=float(rng_s.median()),
    )
    print(
        f"Seattle: {len(s)} nights, {s.ID.nunique()} subjects ({s.ID_year.nunique()} recordings), "
        f"cohorts {dict(sizes)}; median within-recording gravity range {rng_s.median():.1f} uGal"
    )

    OUT["seattle_gravity"] = {}
    for nm, df in (
        (f"cohorts with >= {MIN_COHORT} participants", s[s.year.isin(big)]),
        ("all cohorts", s),
    ):
        print(f" {nm} ({', '.join(sorted(df.year.unique()))})")
        OUT["seattle_gravity"][nm] = gravity_specs(df.reset_index(drop=True))
        for tag, r in OUT["seattle_gravity"][nm].items():
            show(tag, r)

    print(" by cohort (ID_year + dow | +ym)")
    OUT["seattle_gravity_by_cohort"] = {}
    for c, df in s.groupby("year"):
        df0 = df.reset_index(drop=True)
        est0, meta0 = fe_fit(df0, ["grav"], ["ID_year", "dow"], [F])
        est_ym, meta_ym = fe_fit(df0, ["grav"], ["ID_year", "dow", "ym"], [F])
        OUT["seattle_gravity_by_cohort"][c] = {**est0["grav"], **meta0, "with_ym_fe": {**est_ym["grav"], **meta_ym}}
        show(c, OUT["seattle_gravity_by_cohort"][c])

    print(" Full vs New Moon in Seattle (minutes; person FE + day-of-week FE)")
    OUT["seattle_illumination"] = {}
    for nm, df in (
        (f"cohorts with >= {MIN_COHORT} participants", s[s.year.isin(big)]),
        ("all cohorts", s),
    ):
        df0 = df.reset_index(drop=True)
        est, meta = fe_fit(df0, ["illu"], ["ID_year", "dow"], [60.0])
        r = {**est["illu"], **meta, "corr_gravity_illumination": float(np.corrcoef(df0.grav, df0.illu)[0, 1])}
        r.pop("gravity_sd_after_fe")
        OUT["seattle_illumination"][nm] = r
        show(nm, r, unit="min")

    # ---- Toba/Qom
    t = pd.read_csv(core.require_file(DATA_DIR / "Data_S2_all_sleepData_Tobas.csv", "AUTHORS_GRAVITY_CSV"))
    t["night"] = pd.to_datetime(t.night, format="%m/%d/%Y")
    t = prep(t.drop(columns=[c for c in ("Illu",) if c in t.columns]), load_gravity("Ingeniero Juarez"))
    tsizes = t.groupby("year").ID_year.nunique()
    rng_t = t.groupby("ID_year").grav.agg(lambda v: v.max() - v.min())
    OUT["toba_qom_meta"] = dict(
        n_nights=int(len(t)),
        n_subjects=int(t.ID.nunique()),
        n_recordings=int(t.ID_year.nunique()),
        cohort_sizes={k: int(v) for k, v in tsizes.items()},
        median_within_recording_gravity_range_uGal=float(rng_t.median()),
    )
    print(f"\nToba/Qom: {len(t)} nights, {t.ID.nunique()} subjects ({t.ID_year.nunique()} recordings)")
    OUT["toba_qom_gravity"] = {}
    for nm, df in (
        ("all cohorts", t),
        ("excluding Spring2017 (as the authors do)", t[t.year != "Spring2017"]),
    ):
        print(f" {nm}")
        OUT["toba_qom_gravity"][nm] = gravity_specs(df.reset_index(drop=True))
        for tag, r in OUT["toba_qom_gravity"][nm].items():
            show(tag, r)

    OUT["toba_qom_gravity_by_cohort"] = {}
    for c, df in t.groupby("year"):
        df0 = df.reset_index(drop=True)
        est0, meta0 = fe_fit(df0, ["grav"], ["ID_year", "dow"], [F])
        est_ym, meta_ym = fe_fit(df0, ["grav"], ["ID_year", "dow", "ym"], [F])
        OUT["toba_qom_gravity_by_cohort"][c] = {**est0["grav"], **meta0, "with_ym_fe": {**est_ym["grav"], **meta_ym}}
        show(c, OUT["toba_qom_gravity_by_cohort"][c])

    out_path = core.BASE_DIR / "benchmark_results.json"
    with open(out_path, "w") as fh:
        json.dump(OUT, fh, indent=1)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
