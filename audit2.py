"""Audit 2: What is the authors' 'mean_Total_C'? Compare against physical tidal candidates
and compare dominant spectral periods (persisted to audit2_results.json)."""
import json
import numpy as np
import pandas as pd

import core
import tides


def main():
    g = pd.read_csv(core.require_file(core.AUTHORS_CSV, "AUTHORS_GRAVITY_CSV"))
    g["date"] = pd.to_datetime(dict(year=g.Year, month=g.Month, day=g.Day))
    S = {c: g[g.city == c].drop_duplicates("date").set_index("date").sort_index() for c in g.city.unique()}
    j = S["Seattle"].join(S["Davis"], rsuffix="_d", how="inner")

    OUT = {
        "columns": list(g.columns),
        "seattle_vs_davis": dict(
            n_common_dates=int(len(j)),
            r=float(np.corrcoef(j.mean_Total_C, j.mean_Total_C_d)[0, 1]),
            sd_seattle=float(j.mean_Total_C.std()),
            sd_davis=float(j.mean_Total_C_d.std()),
            mean_seattle=float(j.mean_Total_C.mean()),
            mean_davis=float(j.mean_Total_C_d.mean()),
        ),
        "candidates": {},
        "spectrum_seattle": {},
    }
    print("columns:", OUT["columns"])
    sv = OUT["seattle_vs_davis"]
    print(
        f"authors' Seattle vs Davis on {sv['n_common_dates']} common dates: r = {sv['r']:.4f}; "
        f"SDs {sv['sd_seattle']:.1f}/{sv['sd_davis']:.1f}; means {sv['mean_seattle']:.1f}/{sv['mean_davis']:.1f}"
    )

    epoch = pd.Timestamp("1970-01-01", tz="UTC")
    sites = {
        "Seattle": (47.61, -122.33, "America/Los_Angeles"),
        "Davis": (38.54, -121.74, "America/Los_Angeles"),
        "Ingeniero Juarez": (-23.9, -61.85, "America/Argentina/Cordoba"),
    }

    rows = []
    for c, (la, lo, tz) in sites.items():
        s = S[c]
        hrs = pd.date_range(
            pd.Timestamp(s.index.min() - pd.Timedelta(days=3), tz=tz),
            pd.Timestamp(s.index.max() + pd.Timedelta(days=3), tz=tz),
            freq="h",
        )
        o = tides.tidal_components((hrs - epoch).total_seconds().to_numpy(), la, lo)
        m, su, tot = o["m"], o["s"], o["tot"]
        vt, htn = tot["v"], tot["hn"]
        cand = {
            "norm of total vector": tot["n"],
            "|v| total": np.abs(vt),
            "|h| total": htn,
            "|v|+|h| total": np.abs(vt) + htn,
            "norm_moon + norm_sun": m["n"] + su["n"],
            "|v_m|+|v_s|": np.abs(m["v"]) + np.abs(su["v"]),
            "|h_m|+|h_s|": m["hn"] + su["hn"],
            "|v_m|+|v_s|+|h_m|+|h_s|": np.abs(m["v"]) + np.abs(su["v"]) + m["hn"] + su["hn"],
            "elastic norm (1.16v, 0.69h)": np.sqrt((1.16 * vt) ** 2 + (0.69 * htn) ** 2),
            "moon norm only": m["n"],
            "v total (signed)": vt,
            "-v total": -vt,
        }
        li = hrs.tz_convert(tz).tz_localize(None)
        lu = hrs.tz_convert("UTC").tz_localize(None)
        for k, x in cand.items():
            best = None
            for lab, idx in (("local", li), ("utc", lu)):
                for agg in ("mean", "max", "ptp"):
                    grp = pd.Series(x).groupby(idx.normalize())
                    ser = grp.apply(lambda a: float(np.ptp(a.to_numpy()))) if agg == "ptp" else grp.agg(agg)
                    for lag in (-1, 0, 1):
                        jj = s.join(ser.shift(lag).rename("m"), how="inner").dropna()
                        r = float(np.corrcoef(jj.mean_Total_C, jj.m)[0, 1])
                        if best is None or r > best[0]:
                            best = (r, lab, agg, lag, float(jj.m.mean()), float(jj.m.std()))
            rows.append((c, k) + best)

    res = pd.DataFrame(rows, columns=["site", "candidate", "r", "day", "agg", "lag", "mean", "sd"])
    for c in sites:
        top = res[res.site == c].sort_values("r", ascending=False).drop(columns="site").head(7)
        OUT["candidates"][c] = dict(
            authors_mean=float(S[c].mean_Total_C.mean()),
            authors_sd=float(S[c].mean_Total_C.std()),
            top_matches=top.to_dict(orient="records"),
        )
        print(f"\n{c}: authors' series mean {S[c].mean_Total_C.mean():.1f}, SD {S[c].mean_Total_C.std():.1f}")
        print(top.to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    print("\nDominant periods (days) in the authors' Seattle series vs daily-mean vector norm:")
    s = S["Seattle"]
    idx = pd.date_range(s.index.min(), s.index.max(), freq="D")
    la, lo, tz = sites["Seattle"]
    hrs = pd.date_range(pd.Timestamp(idx[0], tz=tz), pd.Timestamp(idx[-1] + pd.Timedelta(days=1), tz=tz), freq="h")
    o = tides.tidal_components((hrs - epoch).total_seconds().to_numpy(), la, lo)
    mine = (
        pd.Series(o["tot"]["n"])
        .groupby(hrs.tz_convert(tz).tz_localize(None).normalize())
        .mean()
        .reindex(idx)
    )
    th_s = s.mean_Total_C.reindex(idx).interpolate()
    t = np.arange(len(idx))
    periods = (13.66, 14.19, 14.77, 27.32, 27.55, 29.53, 31.81, 182.6, 205.9, 365.25)
    for nm, x in (("authors", th_s.to_numpy()), ("mine", mine.to_numpy())):
        xc = x - x.mean()
        spec = {}
        for P in periods:
            c_, s_ = np.cos(2 * np.pi * t / P), np.sin(2 * np.pi * t / P)
            b = np.linalg.lstsq(np.column_stack([c_, s_]), xc, rcond=None)[0]
            spec[str(P)] = float(np.hypot(*b))
        OUT["spectrum_seattle"][nm] = spec
        print(f"   {nm:8s} amplitude (uGal): " + " | ".join(f"{k}: {v:.1f}" for k, v in spec.items()))

    out_path = core.BASE_DIR / "audit2_results.json"
    with open(out_path, "w") as fh:
        json.dump(OUT, fh, indent=1)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
