"""Benchmark: the effect size the ATUS tests are compared against, re-derived from the authors' own
public data (guadarf/Lunar-gravity-sleep: Data_S1 Seattle sleep, Data_S2 Toba/Qom sleep, Data_S4 gravity).

Within-person regression of nightly actigraphic sleep onset on the authors' daily gravity series
(mean_Total_C), reported in the same units as the ATUS tests (minutes per 50 uGal), under progressively
ATUS-like controls. Also reports the Full-vs-New-Moon contrast in the Seattle data.
Standard errors are cluster-robust by night only (no serial-correlation correction), so the intervals
are likely somewhat narrow. Writes benchmark_results.json."""
import json
import numpy as np
import pandas as pd

import core

F = 50.0 * 60.0  # hours/uGal -> minutes per 50 uGal
DATA_DIR = core.AUTHORS_CSV.parent
MIN_COHORT = 10  # the paper analyzes cohorts with at least 10 participants


def dummies(s):
    return pd.get_dummies(pd.Series(s).astype(str), drop_first=True, dtype=float).to_numpy()


def fe_fit(df, xcols, fes, scale):
    """OLS of Start_Time on xcols after partialling out the fixed effects in `fes`;
    night-clustered covariance with the same finite-sample scaling as core.Model.fit."""
    y = df.Start_Time.to_numpy(float)
    X = df[xcols].to_numpy(float)
    Z = np.column_stack([np.ones(len(df))] + [dummies(df[f]) for f in fes])
    proj = lambda v: v - Z @ np.linalg.lstsq(Z, v, rcond=None)[0]
    yr, Xr = proj(y), proj(X)
    XtXi = np.linalg.inv(Xr.T @ Xr)
    b = XtXi @ Xr.T @ yr
    e = yr - Xr @ b
    codes, uni = pd.factorize(df.night)
    S = np.zeros((len(uni), Xr.shape[1]))
    np.add.at(S, codes, Xr * e[:, None])
    n, ng = len(df), len(uni)
    p = int(np.linalg.matrix_rank(Z)) + Xr.shape[1]
    adj = (ng / max(ng - 1.0, 1.0)) * ((n - 1.0) / max(n - p, 1.0))
    se = np.sqrt(np.diag(XtXi @ (S.T @ S) @ XtXi) * adj)
    tc = core.t_crit(ng - 1)
    out = {}
    for i, c in enumerate(xcols):
        out[c] = dict(
            effect=float(b[i] * scale[i]),
            lo=float((b[i] - tc * se[i]) * scale[i]),
            hi=float((b[i] + tc * se[i]) * scale[i]),
            se=float(se[i] * scale[i]),
        )
    meta = dict(
        n=int(n),
        n_recordings=int(df.ID_year.nunique()),
        n_nights=int(ng),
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
    sleep["dow"] = sleep.night.dt.dayofweek
    sleep["ym"] = sleep.night.dt.strftime("%Y-%m")
    return sleep


def gravity_specs(df):
    """Gravity slope (min per 50 uGal) under progressively ATUS-like controls."""
    res = {}
    for tag, xcols, fes, scale in (
        ("person FE + weekend", ["grav", "weekend"], ["ID_year"], [F, 60.0]),
        ("person FE + day-of-week FE", ["grav"], ["ID_year", "dow"], [F]),
        ("person FE + day-of-week + year-month FE (ATUS-style)", ["grav"], ["ID_year", "dow", "ym"], [F]),
        ("ATUS-style + moon illumination", ["grav", "illu"], ["ID_year", "dow", "ym"], [F, 60.0]),
    ):
        est, meta = fe_fit(df, xcols, fes, scale)
        res[tag] = {**est["grav"], **meta}
        if "illu" in est:
            res[tag]["illumination_full_vs_new_min"] = est["illu"]
    return res


def show(tag, r):
    print(
        f"   {tag:56s} n={r['n']:5d}: {r['effect']:+7.2f} min/50uGal "
        f"(95% CI {r['lo']:+.2f} to {r['hi']:+.2f})"
    )


def main():
    OUT = dict(
        meta=dict(
            units="minutes of sleep-onset delay per 50 uGal of the authors' mean_Total_C",
            se="cluster-robust by night; no serial-correlation correction",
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
    rng = s.groupby("ID_year").grav.agg(lambda v: v.max() - v.min())
    OUT["seattle_meta"] = dict(
        n_nights=int(len(s)),
        n_recordings=int(s.ID_year.nunique()),
        cohort_sizes={k: int(v) for k, v in sizes.items()},
        cohorts_analyzed=big,
        median_within_recording_gravity_range_uGal=float(rng.median()),
    )
    print(
        f"Seattle: {len(s)} nights, {s.ID_year.nunique()} recordings, cohorts {dict(sizes)}; "
        f"median within-recording gravity range {rng.median():.1f} uGal"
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

    print(" by cohort (person FE + day-of-week FE)")
    OUT["seattle_gravity_by_cohort"] = {}
    for c, df in s.groupby("year"):
        est, meta = fe_fit(df.reset_index(drop=True), ["grav"], ["ID_year", "dow"], [F])
        OUT["seattle_gravity_by_cohort"][c] = {**est["grav"], **meta}
        show(c, OUT["seattle_gravity_by_cohort"][c])

    print(" Full vs New Moon (minutes; person FE + day-of-week FE)")
    OUT["seattle_illumination"] = {}
    for nm, df in (
        (f"cohorts with >= {MIN_COHORT} participants", s[s.year.isin(big)]),
        ("all cohorts", s),
    ):
        df = df.reset_index(drop=True)
        est, meta = fe_fit(df, ["illu"], ["ID_year", "dow"], [60.0])
        r = {**est["illu"], **meta, "corr_gravity_illumination": float(np.corrcoef(df.grav, df.illu)[0, 1])}
        r.pop("gravity_sd_after_fe")
        OUT["seattle_illumination"][nm] = r
        print(f"   {nm:56s} n={r['n']:5d}: {r['effect']:+7.2f} min (95% CI {r['lo']:+.2f} to {r['hi']:+.2f})")

    # ---- Toba/Qom
    t = pd.read_csv(core.require_file(DATA_DIR / "Data_S2_all_sleepData_Tobas.csv", "AUTHORS_GRAVITY_CSV"))
    t["night"] = pd.to_datetime(t.night, format="%m/%d/%Y")
    t = prep(t.drop(columns=[c for c in ("Illu",) if c in t.columns]), load_gravity("Ingeniero Juarez"))
    print(f"Toba/Qom: {len(t)} nights, {t.ID_year.nunique()} recordings")
    OUT["toba_qom_gravity"] = {}
    for nm, df in (
        ("all cohorts", t),
        ("excluding Spring2017 (as the authors do)", t[t.year != "Spring2017"]),
    ):
        est, meta = fe_fit(df.reset_index(drop=True), ["grav"], ["ID_year", "dow"], [F])
        OUT["toba_qom_gravity"][nm] = {**est["grav"], **meta}
        show(nm, OUT["toba_qom_gravity"][nm])
    OUT["toba_qom_gravity_by_cohort"] = {}
    for c, df in t.groupby("year"):
        est, meta = fe_fit(df.reset_index(drop=True), ["grav"], ["ID_year", "dow"], [F])
        OUT["toba_qom_gravity_by_cohort"][c] = {**est["grav"], **meta}
        show(c, OUT["toba_qom_gravity_by_cohort"][c])

    out_path = core.BASE_DIR / "benchmark_results.json"
    with open(out_path, "w") as fh:
        json.dump(OUT, fh, indent=1)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
