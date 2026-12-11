"""Builds (1) per-state tidal exposures 2001-2027 (night-mean 18:00-06:00 and full 24h day)
and (2) the ATUS analysis file with year-rebalanced weights and both bedtime definitions.
No outcome statistics are computed here."""
import numpy as np
import pandas as pd

import core
import tides
from states import ST


def build_exposures():
    epoch = pd.Timestamp("1970-01-01", tz="UTC")
    # Mid-hour timestamps (:30) so 12 hourly samples 18:30..05:30 center exactly on 00:00 local,
    # and 24 hourly samples 00:30..23:30 center on 12:00 local.
    hrs = pd.date_range("2000-12-31 00:30", "2028-01-03 23:30", freq="h", tz="UTC")
    t = (hrs - epoch).total_seconds().to_numpy()
    ephem = tides.precompute_ephem(t)

    # Local midnight elongation needs exact :00 timestamps
    hrs0 = pd.date_range("2000-12-31 00:00", "2028-01-03 23:00", freq="h", tz="UTC")
    t0 = (hrs0 - epoch).total_seconds().to_numpy()
    elong = np.degrees(tides.moon_elongation(t0))

    days = pd.date_range("2001-01-01", "2027-12-31", freq="D")
    nd = len(days)
    V = np.full((57, nd), np.nan)
    M = np.full((57, nd), np.nan)
    V24 = np.full((57, nd), np.nan)
    M24 = np.full((57, nd), np.nan)
    AGE = np.full((57, nd), np.nan)

    for f, (la, lo, tz) in ST.items():
        tot = tides.tidal_components(t, la, lo, ephem=ephem)["tot"]
        v, m = tot["v"], tot["n"]

        li = hrs.tz_convert(tz).tz_localize(None)
        # Nighttime 18:00 day D .. 06:00 day D+1 (midpoints 18:30..05:30)
        sh = li - pd.Timedelta(hours=18)
        keep = sh.hour < 12
        key_night = sh[keep].normalize()
        V[f] = pd.Series(v[keep]).groupby(key_night).mean().reindex(days).to_numpy()
        M[f] = pd.Series(m[keep]).groupby(key_night).mean().reindex(days).to_numpy()

        # Full 24h calendar day 00:00..24:00 local (diurnal O1/P1/K1 tides cancel)
        key_day = li.normalize()
        V24[f] = pd.Series(v).groupby(key_day).mean().reindex(days).to_numpy()
        M24[f] = pd.Series(m).groupby(key_day).mean().reindex(days).to_numpy()

        # Lunar elongation at local midnight ending diary day D (00:00 day D+1)
        li0 = hrs0.tz_convert(tz).tz_localize(None)
        mid = li0.hour == 0
        e = pd.Series(elong[mid], index=li0[mid].normalize() - pd.Timedelta(days=1))
        AGE[f] = e[~e.index.duplicated()].reindex(days).to_numpy()

    out_path = core.BASE_DIR / "exposure.npz"
    np.savez_compressed(
        out_path,
        V=V,
        M=M,
        V24=V24,
        M24=M24,
        AGE=AGE,
        day0=np.datetime64(days[0].date()),
    )
    ok = list(ST)
    print(
        f"exposures saved to {out_path} | SDs (uGal): "
        f"V={np.nanstd(V[ok]):.2f}, M={np.nanstd(M[ok]):.2f}, "
        f"V24={np.nanstd(V24[ok]):.2f}, M24={np.nanstd(M24[ok]):.2f}"
    )


def build_atus():
    R = core.RAW_DIR
    act = pd.read_csv(
        core.require_file(R / "act/atusact_0325.dat", "ATUS_RAW_DIR"),
        usecols=["TUCASEID", "TUACTIVITY_N", "TUACTDUR", "TUCUMDUR", "TRCODEP"],
    )
    act["start"] = act.TUCUMDUR - act.TUACTDUR  # minutes after 04:00

    # Preregistered bedtime: first sleeping episode (010101) starting in [18:00, 04:00)
    sl = act[(act.TRCODEP == 10101) & (act.start >= 840) & (act.start < 1440)]
    first = sl.sort_values("start").groupby("TUCASEID").start.first()

    # Alternative bedtime (avoids evening naps): start of final diary activity if it is sleep
    last_act = act.loc[act.groupby("TUCASEID").TUACTIVITY_N.idxmax()]
    last_sl = last_act[
        (last_act.TRCODEP == 10101) & (last_act.start >= 840) & (last_act.start < 1440)
    ].set_index("TUCASEID").start

    resp = pd.read_csv(
        core.require_file(R / "resp/atusresp_0325.dat", "ATUS_RAW_DIR"),
        usecols=[
            "TUCASEID", "TUDIARYDATE", "TUDIARYDAY", "TRHOLIDAY",
            "TUFNWGTP", "TU20FWGT", "TELFS", "TRCHILDNUM", "TUYEAR",
        ],
    )
    rost = pd.read_csv(
        core.require_file(R / "rost/atusrost_0325.dat", "ATUS_RAW_DIR"),
        usecols=["TUCASEID", "TULINENO", "TEAGE", "TESEX"],
    )
    rost = rost[rost.TULINENO == 1].drop(columns="TULINENO")
    cps = pd.read_csv(
        core.require_file(R / "cps/atuscps_0325.dat", "ATUS_RAW_DIR"),
        usecols=["TUCASEID", "TULINENO", "GESTFIPS"],
    )
    cps = cps[cps.TULINENO == 1].drop(columns="TULINENO").drop_duplicates("TUCASEID")

    d = resp.merge(rost, on="TUCASEID", how="left").merge(cps, on="TUCASEID", how="left")
    d["onset_min"] = d.TUCASEID.map(first)
    d["onset_last_min"] = d.TUCASEID.map(last_sl)
    d["date"] = pd.to_datetime(d.TUDIARYDATE.astype(str), format="%Y%m%d")

    # Raw BLS annual weights (TU20FWGT for 2020 COVID gap year)
    d["w_raw"] = np.where(d.TUFNWGTP > 0, d.TUFNWGTP, d.TU20FWGT)
    # Year-rebalanced weights: preserve relative within-year survey weights (e.g. weekday vs
    # weekend & demographics) while normalizing each year's mean weight to 1.0 so shrinking
    # 2020-2025 sample sizes do not get 2.5-3x per-person weight and double estimator variance.
    yr_mean = d.groupby("TUYEAR")["w_raw"].transform(lambda s: s[s > 0].mean())
    d["w"] = np.where(d.w_raw > 0, d.w_raw / yr_mean, 0.0)

    out_path = core.BASE_DIR / "atus.pkl"
    print(
        f"respondents: {len(d)} | with evening sleep onset: {d.onset_min.notna().sum()} "
        f"| with final-activity sleep onset: {d.onset_last_min.notna().sum()} "
        f"| missing state: {d.GESTFIPS.isna().sum()} | bad weight: {(d.w_raw <= 0).sum()}"
    )
    d.to_pickle(out_path)


if __name__ == "__main__":
    build_exposures()
    build_atus()
