"""Audit 1: Date alignment, missing-cell checks, event positive controls (HAC SEs),
and independent PyEphem recomputation of nightly (and 24h) tidal exposures."""
import json
import numpy as np
import pandas as pd
import ephem

import core
from states import ST

GMm, GMs, RE, AU = 4.9028e12, 1.32712e20, 6.371e6, 1.495978707e11


def ephem_series_mean(la, lo, utc_times):
    vs, ns = [], []
    phi = np.radians(la)
    for t_ts in utc_times:
        t = t_ts.tz_localize(None).to_pydatetime()
        ob = ephem.Observer()
        ob.lon = str(lo)
        ob.lat = str(la)
        ob.date = t
        ob.pressure = 0
        lst = float(ob.sidereal_time())
        up = np.array([np.cos(phi) * np.cos(lst), np.cos(phi) * np.sin(lst), np.sin(phi)])
        r = RE * up
        tot = np.zeros(3)
        for body, GM in ((ephem.Moon(t), GMm), (ephem.Sun(t), GMs)):
            ra, dec, dist = float(body.g_ra), float(body.g_dec), body.earth_distance * AU
            Dv = dist * np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
            rel = Dv - r
            tot += GM * (rel / np.linalg.norm(rel) ** 3 - Dv / np.linalg.norm(Dv) ** 3)
        vs.append(float(tot @ up * 1e8))
        ns.append(float(np.linalg.norm(tot) * 1e8))
    return float(np.mean(vs)), float(np.mean(ns))


def night_ephem(f, date):
    """Exact match to build.py: mid-hour samples (:30) across local 18:00..06:00 (handles DST)."""
    la, lo, tz = ST[f]
    next_day = (date + pd.Timedelta(days=1)).strftime("%Y-%m-%d")
    start_utc = pd.Timestamp(date.strftime("%Y-%m-%d") + " 18:00", tz=tz).tz_convert("UTC")
    end_utc = pd.Timestamp(next_day + " 06:00", tz=tz).tz_convert("UTC")
    grid = pd.date_range(start_utc + pd.Timedelta(minutes=30), end_utc - pd.Timedelta(minutes=30), freq="h")
    return ephem_series_mean(la, lo, grid)


def day24_ephem(f, date):
    """Exact match to build.py: mid-hour samples (:30) across local 00:00..24:00 (handles DST)."""
    la, lo, tz = ST[f]
    next_day = (date + pd.Timedelta(days=1)).strftime("%Y-%m-%d")
    start_utc = pd.Timestamp(date.strftime("%Y-%m-%d") + " 00:00", tz=tz).tz_convert("UTC")
    end_utc = pd.Timestamp(next_day + " 00:00", tz=tz).tz_convert("UTC")
    grid = pd.date_range(start_utc + pd.Timedelta(minutes=30), end_utc - pd.Timedelta(minutes=30), freq="h")
    return ephem_series_mean(la, lo, grid)


def main():
    rng = np.random.default_rng(1)
    d, V, M, AGE, day0, extra = core.load(return_extra=True)
    st = d.GESTFIPS.astype(int).to_numpy()
    di = d.di.to_numpy()
    OUT = {}

    exp = (d.date.dt.dayofweek + 1) % 7 + 1
    match_rate = float((exp == d.TUDIARYDAY).mean())
    day_ok = bool(((day0 + pd.to_timedelta(di, unit="D")) == d.date).all())
    nan_cells = int(np.isnan(V[st, di]).sum() + np.isnan(M[st, di]).sum() + np.isnan(AGE[st, di]).sum())
    per_yr = d.groupby(d.date.dt.year).size()

    OUT["A1_date_weekday_match"] = match_rate
    OUT["A2_alignment"] = dict(
        day0_plus_di_matches_date=day_ok,
        nan_exposure_cells=nan_cells,
        n_diaries=int(len(d)),
        n_dates=int(d.date.nunique()),
        min_per_year=int(per_yr.min()),
        max_per_year=int(per_yr.max()),
    )
    print(f"A1. weekday(TUDIARYDATE) == TUDIARYDAY: {match_rate:.5f}")
    print(
        f"A2. day0+di == date: {day_ok} | NaN cells: {nan_cells} | "
        f"diaries {len(d)}, dates {d.date.nunique()}, per-year {per_yr.min()}/{per_yr.max()}"
    )

    print("A3. Event positive controls (minutes later than expected, 95% HAC CI):")
    mod = core.Model(d)
    y = d.y.to_numpy()
    sb = [
        "2003-01-26", "2004-02-01", "2005-02-06", "2006-02-05", "2007-02-04", "2008-02-03",
        "2009-02-01", "2010-02-07", "2011-02-06", "2012-02-05", "2013-02-03", "2014-02-02",
        "2015-02-01", "2016-02-07", "2017-02-05", "2018-02-04", "2019-02-03", "2020-02-02",
        "2021-02-07", "2022-02-13", "2023-02-12", "2024-02-11", "2025-02-09",
    ]
    el = ["2004-11-02", "2008-11-04", "2012-11-06", "2016-11-08", "2020-11-03", "2024-11-05"]
    ev = {
        "Super Bowl Sunday": d.date.isin(pd.to_datetime(sb)),
        "Presidential election night": d.date.isin(pd.to_datetime(el)),
        "Halloween": (d.date.dt.month == 10) & (d.date.dt.day == 31),
        "July 3 (eve of holiday)": (d.date.dt.month == 7) & (d.date.dt.day == 3),
        "Dec 31": (d.date.dt.month == 12) & (d.date.dt.day == 31),
    }
    OUT["A3_positive_controls"] = {}
    for k, m in ev.items():
        if m.sum() < 30:
            OUT["A3_positive_controls"][k] = dict(n=int(m.sum()), skipped=True)
            print(f"    {k:28s} n={int(m.sum())} (too few)")
            continue
        b, se, df = mod.slope(y, m.to_numpy(float), hac_lags=14)
        tc = core.t_crit(df)
        lo, hi = (b - tc * se) * 60.0, (b + tc * se) * 60.0
        OUT["A3_positive_controls"][k] = dict(n=int(m.sum()), effect_min=float(b * 60.0), lo=float(lo), hi=float(hi))
        print(f"    {k:28s} n={int(m.sum()):5d}: {b*60:+6.1f} min  ({lo:+.1f} to {hi:+.1f})")

    print("B. Independent recomputation of nightly exposures with PyEphem:")
    idx = rng.choice(len(d), 400, replace=False)
    mine = np.array([(V[st[i], di[i]], M[st[i], di[i]]) for i in idx])
    ind = np.array([night_ephem(int(st[i]), d.date.iloc[i]) for i in idx])
    OUT["B_pyephem_check"] = {}
    for j, nm in enumerate(["vertical", "magnitude"]):
        diff = mine[:, j] - ind[:, j]
        r = float(np.corrcoef(mine[:, j], ind[:, j])[0, 1])
        rms = float(np.sqrt((diff ** 2).mean()))
        max_d = float(np.abs(diff).max())
        sd = float(mine[:, j].std())
        OUT["B_pyephem_check"][nm] = dict(r=r, rms_diff_uGal=rms, max_abs_diff_uGal=max_d, exposure_sd_uGal=sd)
        print(f"    {nm:9s}: r = {r:.6f}; RMS diff {rms:.2f} uGal (max |diff| {max_d:.2f}); SD {sd:.1f} uGal")

    if "V24" in extra and "M24" in extra:
        V24, M24 = extra["V24"], extra["M24"]
        mine24 = np.array([(V24[st[i], di[i]], M24[st[i], di[i]]) for i in idx[:100]])
        ind24 = np.array([day24_ephem(int(st[i]), d.date.iloc[i]) for i in idx[:100]])
        for j, nm in enumerate(["vertical_24h", "magnitude_24h"]):
            diff = mine24[:, j] - ind24[:, j]
            r = float(np.corrcoef(mine24[:, j], ind24[:, j])[0, 1])
            rms = float(np.sqrt((diff ** 2).mean()))
            max_d = float(np.abs(diff).max())
            sd = float(mine24[:, j].std())
            OUT["B_pyephem_check"][nm] = dict(r=r, rms_diff_uGal=rms, max_abs_diff_uGal=max_d, exposure_sd_uGal=sd)
            print(f"    {nm:13s}: r = {r:.6f}; RMS diff {rms:.2f} uGal (max |diff| {max_d:.2f}); SD {sd:.1f} uGal")

    out_path = core.BASE_DIR / "audit1_results.json"
    with open(out_path, "w") as fh:
        json.dump(OUT, fh, indent=1)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
