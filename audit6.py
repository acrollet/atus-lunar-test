"""Audit 6: How well does each physical exposure track the authors' gravity series?

Correlates night-mean (18:00-06:00 local) and 24-hour-mean vertical / magnitude tidal exposures with
the authors' mean_Total_C at their three sites, raw and within year-month (the variation the ATUS
models identify after year x month fixed effects), under both hourly sampling conventions
(on-the-hour as in the initial commit, mid-hour as in the current build.py).
If exposure.npz and emulated.npz are present, also correlates the per-state exposures with the
emulated authors' series over 2003-2025. Needs no ATUS data. Writes audit6_results.json."""
import json
import numpy as np
import pandas as pd

import core
import tides
from states import ST

SITES = {
    "Seattle": (47.61, -122.33, "America/Los_Angeles"),
    "Davis": (38.54, -121.74, "America/Los_Angeles"),
    "Ingeniero Juarez": (-23.9, -61.85, "America/Argentina/Cordoba"),
}
EPOCH = pd.Timestamp("1970-01-01", tz="UTC")


def within(x, ym):
    """Remove year-month means."""
    return x - pd.Series(x).groupby(ym).transform("mean").to_numpy()


def corr_pair(a, x, ym):
    ok = ~(np.isnan(a) | np.isnan(x))
    raw = float(np.corrcoef(a[ok], x[ok])[0, 1])
    wi = float(np.corrcoef(within(a[ok], ym[ok]), within(x[ok], ym[ok]))[0, 1])
    return dict(raw=raw, within_year_month=wi)


def site_exposures(la, lo, tz, index, minute_offset):
    hrs = pd.date_range(index.min() - pd.Timedelta(days=2), index.max() + pd.Timedelta(days=3), freq="h", tz="UTC")
    hrs = hrs + pd.Timedelta(minutes=minute_offset)
    tot = tides.tidal_components((hrs - EPOCH).total_seconds().to_numpy(), la, lo)["tot"]
    li = hrs.tz_convert(tz).tz_localize(None)
    sh = li - pd.Timedelta(hours=18)
    keep = sh.hour < 12
    night = sh[keep].normalize()
    day = li.normalize()
    return {
        "vertical_night": pd.Series(tot["v"][keep]).groupby(night).mean().reindex(index).to_numpy(),
        "magnitude_night": pd.Series(tot["n"][keep]).groupby(night).mean().reindex(index).to_numpy(),
        "vertical_24h": pd.Series(tot["v"]).groupby(day).mean().reindex(index).to_numpy(),
        "magnitude_24h": pd.Series(tot["n"]).groupby(day).mean().reindex(index).to_numpy(),
    }


def main():
    g = pd.read_csv(core.require_file(core.AUTHORS_CSV, "AUTHORS_GRAVITY_CSV"))
    g["date"] = pd.to_datetime(dict(year=g.Year, month=g.Month, day=g.Day))
    OUT = {"sites": {}}

    for c, (la, lo, tz) in SITES.items():
        s = g[g.city == c].drop_duplicates("date").set_index("date").sort_index().mean_Total_C
        a = s.to_numpy()
        ym = (s.index.year * 100 + s.index.month).to_numpy()
        res = dict(
            n_days=int(len(s)),
            authors_sd_raw=float(a.std()),
            authors_sd_within_year_month=float(within(a, ym).std()),
            authors_median_within_month_range=float(pd.Series(a).groupby(ym).agg(lambda v: v.max() - v.min()).median()),
            correlations={},
        )
        print(
            f"\n{c} ({len(s)} days): authors' series SD {res['authors_sd_raw']:.1f} uGal raw, "
            f"{res['authors_sd_within_year_month']:.1f} within year-month; median within-month range "
            f"{res['authors_median_within_month_range']:.1f}"
        )
        for lab, off in (("on_the_hour", 0), ("mid_hour", 30)):
            res["correlations"][lab] = {}
            print(f"   sampling {lab:12s}  [raw | within year-month]")
            for k, x in site_exposures(la, lo, tz, s.index, off).items():
                r = corr_pair(a, x, ym)
                res["correlations"][lab][k] = r
                print(f"      {k:16s} {r['raw']:+.3f} | {r['within_year_month']:+.3f}")
        OUT["sites"][c] = res

    ex_path, em_path = core.BASE_DIR / "exposure.npz", core.BASE_DIR / "emulated.npz"
    if ex_path.exists() and em_path.exists():
        ex, em = np.load(ex_path), np.load(em_path)
        day0 = pd.Timestamp(ex["day0"].item())
        if "day0" in em.files:
            em_day0 = pd.Timestamp(em["day0"].item())
            if em_day0 != day0:
                raise ValueError(f"emulated.npz day0 ({em_day0}) != exposure.npz day0 ({day0})")
        days = day0 + pd.to_timedelta(np.arange(ex["V"].shape[1]), unit="D")
        sel = np.asarray((days >= "2003-01-01") & (days <= "2025-12-31"))
        ym = (days.year * 100 + days.month).to_numpy()[sel]
        OUT["per_state_vs_emulated_2003_2025"] = {}
        print("\nPer-state exposure vs emulated authors' series, 2003-2025: median (min..max) across states")
        for k in ("V", "M", "V24", "M24"):
            if k not in ex.files:
                continue
            rs = [corr_pair(em["EM"][f][sel], ex[k][f][sel], ym) for f in ST]
            row = {}
            for kind in ("raw", "within_year_month"):
                v = np.array([r[kind] for r in rs])
                row[kind] = dict(median=float(np.median(v)), min=float(v.min()), max=float(v.max()))
            OUT["per_state_vs_emulated_2003_2025"][k] = row
            print(
                f"   {k:4s} raw {row['raw']['median']:+.3f} ({row['raw']['min']:+.2f}..{row['raw']['max']:+.2f}) | "
                f"within year-month {row['within_year_month']['median']:+.3f} "
                f"({row['within_year_month']['min']:+.2f}..{row['within_year_month']['max']:+.2f})"
            )
        w = np.array([within(em["EM"][f][sel], ym).std() for f in ST])
        OUT["emulated_sd_within_year_month"] = dict(median=float(np.median(w)), min=float(w.min()), max=float(w.max()))
    else:
        print("\nSkipping per-state comparison: run build.py (exposure.npz) and emulate.py (emulated.npz) first")

    out_path = core.BASE_DIR / "audit6_results.json"
    with open(out_path, "w") as fh:
        json.dump(OUT, fh, indent=1)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
