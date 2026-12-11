"""Test whether the authors' series is a dusk-to-dawn (night) mean, using their own timestamps."""
import sys; sys.path.insert(0, "/home/claude/atus")
import numpy as np, pandas as pd, tides
D2R = np.pi / 180
g = pd.read_csv("/home/claude/untrusted_lunar/repo/data/Data_S4_meanDaily_Gravitational_variation.csv")
g["date"] = pd.to_datetime(dict(year=g.Year, month=g.Month, day=g.Day))
for c in ("Noon_DT", "Dusk_DT", "Midnite_DT", "Dawn_DT"):
    g[c] = pd.to_datetime(g[c], format="%m/%d/%Y %H:%M")
sites = {"Seattle": (47.61, -122.33), "Davis": (38.54, -121.74), "Ingeniero Juarez": (-23.9, -61.85)}
E = pd.Timestamp("1970-01-01")

def comps(t, la, lo):
    jd = tides.jd_from_unix(t); th = tides.gmst(jd); phi = la * D2R; ang = th + lo * D2R
    up = np.stack([np.cos(phi)*np.cos(ang), np.cos(phi)*np.sin(ang), np.full_like(ang, np.sin(phi))]); r = tides.R_E * up
    o = {}
    for nm, pos, GM in (("m", tides.moon_pos, tides.GM_MOON), ("s", tides.sun_pos, tides.GM_SUN)):
        lon, lat, dd, T = pos(jd); ra, dec = tides.ecl_to_eq(lon, lat, T)
        Dv = dd * np.stack([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)]); rel = Dv - r
        a = GM * (rel/np.linalg.norm(rel, axis=0)**3 - Dv/np.linalg.norm(Dv, axis=0)**3) * 1e8
        v = (a * up).sum(0); h = a - v * up
        o[nm] = dict(a=a, v=v, hn=np.linalg.norm(h, axis=0), n=np.linalg.norm(a, axis=0), h=h)
    return o

for c, (la, lo) in sites.items():
    s = g[g.city == c].drop_duplicates("date").sort_values("date").reset_index(drop=True)
    # their timestamps are UTC-3 (solar noon in Seattle shows as ~17:13); check
    off = ((s.Noon_DT.dt.hour + s.Noon_DT.dt.minute/60) - (12 - lo/15)).mean()
    print(f"\n{c}: authors' clock minus UTC inferred from solar noon = {off:+.2f} h")
    best = []
    for tzoff in (3,):                                     # timestamps + 3 h = UTC
        step = 600; t0 = (s.date.min() - pd.Timedelta(days=2) - E).total_seconds(); t1 = (s.date.max() + pd.Timedelta(days=3) - E).total_seconds()
        t = np.arange(t0, t1, step); o = comps(t, la, lo); m, su = o["m"], o["s"]
        vt = m["v"] + su["v"]; at = m["a"] + su["a"]; htn = np.linalg.norm(m["h"] + su["h"], axis=0)
        cand = {"norm total": np.linalg.norm(at, axis=0), "|v| total": np.abs(vt), "|h| total": htn, "v signed": vt, "-v": -vt,
                "|v|+|h|": np.abs(vt) + htn, "norm_m+norm_s": m["n"] + su["n"], "|v_m|+|v_s|": np.abs(m["v"]) + np.abs(su["v"]),
                "|h_m|+|h_s|": m["hn"] + su["hn"], "all four abs": np.abs(m["v"]) + np.abs(su["v"]) + m["hn"] + su["hn"],
                "v_m - v_s": m["v"] - su["v"], "norm_m": m["n"], "norm_s": su["n"]}
        cs = {k: np.concatenate([[0], np.cumsum(x)]) for k, x in cand.items()}
        def wmean(k, a, b):
            ia = np.clip(((a - E).dt.total_seconds().to_numpy() + tzoff*3600 - t0) / step, 0, len(t) - 1).astype(int)
            ib = np.clip(((b - E).dt.total_seconds().to_numpy() + tzoff*3600 - t0) / step, 1, len(t)).astype(int)
            ib = np.maximum(ib, ia + 1)
            return (cs[k][ib] - cs[k][ia]) / (ib - ia)
        day = pd.Timedelta(days=1)
        wins = {"dusk->dawn": (s.Dusk_DT, s.Dawn_DT), "noon->next noon": (s.Noon_DT, s.Noon_DT + day),
                "midnight->next midnight": (s.Midnite_DT, s.Midnite_DT + day), "noon->midnight": (s.Noon_DT, s.Midnite_DT),
                "dawn->next dusk (daytime)": (s.Dawn_DT, s.Dusk_DT + day), "prev dawn->dusk (daytime)": (s.Dawn_DT - day, s.Dusk_DT),
                "midnight +-3h": (s.Midnite_DT - pd.Timedelta(hours=3), s.Midnite_DT + pd.Timedelta(hours=3)),
                "dusk->midnight": (s.Dusk_DT, s.Midnite_DT), "midnight->dawn": (s.Midnite_DT, s.Dawn_DT)}
        for wn, (a, b) in wins.items():
            for k in cand:
                x = wmean(k, a, b); r = np.corrcoef(x, s.mean_Total_C)[0, 1]
                best.append((r, wn, k, x.mean(), x.std()))
    best.sort(reverse=True)
    print(f"   authors: mean {s.mean_Total_C.mean():.1f}, SD {s.mean_Total_C.std():.1f}")
    for r, wn, k, mu, sd in best[:6]:
        print(f"   r = {r:+.4f}  window {wn:26s} quantity {k:14s} mean {mu:6.1f} SD {sd:5.1f}")
