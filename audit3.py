"""Audit 3: Test whether the authors' series is a dusk-to-dawn (or other solar-event) mean,
using their own timestamps (persisted to audit3_results.json)."""
import json
import numpy as np
import pandas as pd

import core
import tides


def main():
    g = pd.read_csv(core.require_file(core.AUTHORS_CSV, "AUTHORS_GRAVITY_CSV"))
    g["date"] = pd.to_datetime(dict(year=g.Year, month=g.Month, day=g.Day))
    for col in ("Noon_DT", "Dusk_DT", "Midnite_DT", "Dawn_DT"):
        g[col] = pd.to_datetime(g[col], format="%m/%d/%Y %H:%M")

    sites = {
        "Seattle": (47.61, -122.33),
        "Davis": (38.54, -121.74),
        "Ingeniero Juarez": (-23.9, -61.85),
    }
    epoch = pd.Timestamp("1970-01-01")
    OUT = {}

    for c, (la, lo) in sites.items():
        s = g[g.city == c].drop_duplicates("date").sort_values("date").reset_index(drop=True)
        off = float(((s.Noon_DT.dt.hour + s.Noon_DT.dt.minute / 60.0) - (12.0 - lo / 15.0)).mean())
        print(f"\n{c}: authors' clock minus UTC inferred from solar noon = {off:+.2f} h")

        tzoff = 3  # timestamps + 3 h = UTC
        step = 600
        t0 = (s.date.min() - pd.Timedelta(days=2) - epoch).total_seconds()
        t1 = (s.date.max() + pd.Timedelta(days=3) - epoch).total_seconds()
        t = np.arange(t0, t1, step)
        o = tides.tidal_components(t, la, lo)
        m, su, tot = o["m"], o["s"], o["tot"]
        vt, htn = tot["v"], tot["hn"]
        cand = {
            "norm total": tot["n"],
            "|v| total": np.abs(vt),
            "|h| total": htn,
            "v signed": vt,
            "-v": -vt,
            "|v|+|h|": np.abs(vt) + htn,
            "norm_m+norm_s": m["n"] + su["n"],
            "|v_m|+|v_s|": np.abs(m["v"]) + np.abs(su["v"]),
            "|h_m|+|h_s|": m["hn"] + su["hn"],
            "all four abs": np.abs(m["v"]) + np.abs(su["v"]) + m["hn"] + su["hn"],
            "v_m - v_s": m["v"] - su["v"],
            "norm_m": m["n"],
            "norm_s": su["n"],
        }
        cs = {k: np.concatenate([[0.0], np.cumsum(x)]) for k, x in cand.items()}

        day = pd.Timedelta(days=1)
        wins = {
            "dusk->dawn": (s.Dusk_DT, s.Dawn_DT),
            "noon->next noon": (s.Noon_DT, s.Noon_DT + day),
            "midnight->next midnight": (s.Midnite_DT, s.Midnite_DT + day),
            "noon->midnight": (s.Noon_DT, s.Midnite_DT),
            "dawn->next dusk (daytime)": (s.Dawn_DT, s.Dusk_DT + day),
            "prev dawn->dusk (daytime)": (s.Dawn_DT - day, s.Dusk_DT),
            "midnight +-3h": (s.Midnite_DT - pd.Timedelta(hours=3), s.Midnite_DT + pd.Timedelta(hours=3)),
            "dusk->midnight": (s.Dusk_DT, s.Midnite_DT),
            "midnight->dawn": (s.Midnite_DT, s.Dawn_DT),
        }

        inverted_counts = {}
        best = []
        for wn, (a, b) in wins.items():
            ia = np.clip(((a - epoch).dt.total_seconds().to_numpy() + tzoff * 3600 - t0) / step, 0, len(t) - 1).astype(int)
            ib = np.clip(((b - epoch).dt.total_seconds().to_numpy() + tzoff * 3600 - t0) / step, 1, len(t)).astype(int)
            n_inv = int(np.sum(ib <= ia))
            if n_inv > 0:
                inverted_counts[wn] = n_inv
                print(f"   WARNING: window '{wn}' had {n_inv} inverted/empty rows (excluded from correlation)")
            valid = ib > ia
            if valid.sum() < 10:
                continue
            for k in cand:
                x = (cs[k][ib[valid]] - cs[k][ia[valid]]) / (ib[valid] - ia[valid])
                r = float(np.corrcoef(x, s.mean_Total_C.to_numpy()[valid])[0, 1])
                best.append((r, wn, k, float(x.mean()), float(x.std())))

        best.sort(reverse=True)
        print(f"   authors: mean {s.mean_Total_C.mean():.1f}, SD {s.mean_Total_C.std():.1f}")
        for r, wn, k, mu, sd in best[:6]:
            print(f"   r = {r:+.4f}  window {wn:26s} quantity {k:14s} mean {mu:6.1f} SD {sd:5.1f}")
        OUT[c] = dict(
            inferred_clock_minus_utc_h=off,
            authors_mean=float(s.mean_Total_C.mean()),
            authors_sd=float(s.mean_Total_C.std()),
            inverted_windows=inverted_counts,
            top_matches=[
                dict(r=r, window=wn, quantity=k, mean=mu, sd=sd) for r, wn, k, mu, sd in best[:10]
            ],
        )

    out_path = core.BASE_DIR / "audit3_results.json"
    with open(out_path, "w") as fh:
        json.dump(OUT, fh, indent=1)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
