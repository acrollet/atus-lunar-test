"""Reproduce the human sleep-onset vs mean_Total_C regressions on the PNAS 2026
published datasets (Seattle Data_S1 and Toba/Qom Data_S2 merged with Data_S4)
with and without seasonal / year-month controls and HAC / subject-clustered SEs.
Saves pnas_rerun_results.json."""
import json
import numpy as np
import pandas as pd
from scipy import stats

import core

F_50UGAL_MIN = 50.0 * 60.0  # hours/uGal -> minutes per 50 uGal


def fit_panel(df, ycol, gcol, fe_cols):
    """OLS with FWL fixed effects; returns effect (min/50 uGal) and date-clustered,
    Driscoll-Kraay HAC (L=14), and subject-clustered (ID) SEs."""
    y = df[ycol].to_numpy(dtype=float)
    z = df[gcol].to_numpy(dtype=float)
    parts = [np.ones((len(df), 1))]
    for c in fe_cols:
        if np.issubdtype(df[c].dtype, np.number):
            parts.append(df[c].to_numpy(dtype=float)[:, None])
        else:
            D = pd.get_dummies(pd.Categorical(df[c]), drop_first=True, dtype=float).to_numpy()
            if D.shape[1] > 0:
                parts.append(D)
    X = np.column_stack(parts)
    XtX = X.T @ X
    A = np.linalg.pinv(XtX)
    yr = y - X @ (A @ (X.T @ y))
    zr = z - X @ (A @ (X.T @ z))

    zz = float(zr @ zr)
    b = float((zr @ yr) / zz)
    e = yr - zr * b
    sc = zr * e
    rank = int(np.linalg.matrix_rank(XtX)) + 1
    dof_adj = (len(df) - 1.0) / max(len(df) - rank, 1.0)

    def cluster_se(col, hac_lags=0):
        if hac_lags > 0 and col == "date":
            di = (df["date"] - df["date"].min()).dt.days.to_numpy(dtype=int)
            T = int(di.max()) + 1
            Gd = np.bincount(di, sc, T)
            meat = float(Gd @ Gd)
            L = min(int(hac_lags), T - 1)
            for h in range(1, L + 1):
                wt = 1.0 - h / (L + 1.0)
                meat += 2.0 * wt * float(Gd[h:] @ Gd[:-h])
            ng = int(df["date"].nunique())
        else:
            codes, uni = pd.factorize(df[col])
            G = np.bincount(codes, sc, len(uni))
            meat = float(G @ G)
            ng = len(uni)
        se = np.sqrt(max(meat, 0.0)) / zz * np.sqrt((ng / max(ng - 1.0, 1.0)) * dof_adj)
        return float(se), ng

    se_date, n_dates = cluster_se("date", hac_lags=0)
    se_hac, _ = cluster_se("date", hac_lags=14)
    se_id, n_ids = cluster_se("ID", hac_lags=0)

    eff = b * F_50UGAL_MIN
    tc_hac = float(stats.t.ppf(0.975, max(n_dates - 1, 1)))
    se_h_m = se_hac * F_50UGAL_MIN
    se_d_m = se_date * F_50UGAL_MIN
    se_id_m = se_id * F_50UGAL_MIN
    return dict(
        n=int(len(df)),
        n_subjects=int(n_ids),
        n_dates=int(n_dates),
        effect=float(eff),
        lo=float(eff - tc_hac * se_h_m),
        hi=float(eff + tc_hac * se_h_m),
        se_hac=float(se_h_m),
        se_date_cluster=float(se_d_m),
        se_subject_cluster=float(se_id_m),
        p_hac=float(2.0 * stats.t.sf(abs(eff / se_h_m), max(n_dates - 1, 1))) if se_h_m > 0 else 1.0,
        p_subject=float(2.0 * stats.t.sf(abs(eff / se_id_m), max(n_ids - 1, 1))) if se_id_m > 0 else 1.0,
        resid_grav_sd=float(zr.std()),
    )


def prep_dataset(csv_path, grav_df, city):
    s = pd.read_csv(core.require_file(csv_path, "ATUS_DATA_DIR"))
    s["date"] = pd.to_datetime(s["night"])
    gs = grav_df[grav_df.city == city].drop_duplicates("date").set_index("date")["mean_Total_C"]
    s["grav"] = s["date"].map(gs)
    s = s.dropna(subset=["Start_Time", "grav"]).copy()
    s["dow"] = s["date"].dt.dayofweek.astype(str)
    s["ym"] = (s["date"].dt.year * 100 + s["date"].dt.month).astype(str)
    doy = s["date"].dt.dayofyear.to_numpy(dtype=float)
    s["sin_yr"] = np.sin(2.0 * np.pi * doy / 365.25)
    s["cos_yr"] = np.cos(2.0 * np.pi * doy / 365.25)
    return s


def main():
    g = pd.read_csv(core.require_file(core.AUTHORS_CSV, "AUTHORS_GRAVITY_CSV"))
    g["date"] = pd.to_datetime(dict(year=g.Year, month=g.Month, day=g.Day))
    data_dir = core.AUTHORS_CSV.parent
    OUT = {}

    sea = prep_dataset(data_dir / "Data_S1_all_sleepData_Seattle.csv", g, "Seattle")
    sea_main3 = sea[sea["year"].isin(["AW2020", "SS2020", "SS2024"])].copy()
    toba = prep_dataset(data_dir / "Data_S2_all_sleepData_Tobas.csv", g, "Ingeniero Juarez")

    datasets = [
        ("Seattle_main3_cohorts", sea_main3),
        ("Seattle_all5_cohorts", sea),
        ("Tobas_all7_cohorts", toba),
    ]
    specs = [
        ("id_dow", ["ID_year", "dow"]),
        ("id_dow_annual_harmonics", ["ID_year", "dow", "sin_yr", "cos_yr"]),
        ("id_dow_ym_fe", ["ID_year", "dow", "ym"]),
    ]

    for ds_name, df in datasets:
        print(f"\n=== {ds_name} (n={len(df)}, subjects={df.ID.nunique()}, dates={df.date.nunique()}, grav SD={df.grav.std():.2f}) ===")
        OUT[ds_name] = {"raw_grav_sd": float(df.grav.std()), "models": {}, "by_cohort": {}}
        for sp_name, fes in specs:
            res = fit_panel(df, "Start_Time", "grav", fes)
            OUT[ds_name]["models"][sp_name] = res
            print(
                f"  {sp_name:24s}: {res['effect']:+6.2f} min/50uGal "
                f"(95% HAC CI {res['lo']:+.2f} to {res['hi']:+.2f}; "
                f"se_hac={res['se_hac']:.2f}, se_date={res['se_date_cluster']:.2f}, se_id={res['se_subject_cluster']:.2f}; "
                f"resid_g_sd={res['resid_grav_sd']:.2f})"
            )
        if ds_name != "Seattle_main3_cohorts":
            for yr, sub in df.groupby("year"):
                r0 = fit_panel(sub, "Start_Time", "grav", ["ID_year", "dow"])
                rym = fit_panel(sub, "Start_Time", "grav", ["ID_year", "dow", "ym"])
                OUT[ds_name]["by_cohort"][yr] = dict(id_dow=r0, id_dow_ym_fe=rym)
                print(
                    f"    cohort {yr:16s} (n={r0['n']:4d}, subj={r0['n_subjects']:2d}): "
                    f"{r0['effect']:+6.2f} (se_hac={r0['se_hac']:.2f}) | +ym: {rym['effect']:+6.2f} (se_hac={rym['se_hac']:.2f})"
                )

    out_path = core.BASE_DIR / "pnas_rerun_results.json"
    with open(out_path, "w") as fh:
        json.dump(OUT, fh, indent=1)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
