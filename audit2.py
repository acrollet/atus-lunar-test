"""What is the authors' 'mean_Total_C'? Try to reproduce it from first principles."""
import sys; sys.path.insert(0, "/home/claude/atus")
import numpy as np, pandas as pd, tides
D2R = np.pi / 180
g = pd.read_csv("/home/claude/untrusted_lunar/repo/data/Data_S4_meanDaily_Gravitational_variation.csv")
g["date"] = pd.to_datetime(dict(year=g.Year, month=g.Month, day=g.Day))
print("columns:", list(g.columns))
S = {c: g[g.city == c].drop_duplicates("date").set_index("date").sort_index() for c in g.city.unique()}
j = S["Seattle"].join(S["Davis"], rsuffix="_d", how="inner")
print(f"authors' Seattle vs Davis series on {len(j)} common dates: r = {np.corrcoef(j.mean_Total_C, j.mean_Total_C_d)[0,1]:.4f}; "
      f"SDs {j.mean_Total_C.std():.1f} / {j.mean_Total_C_d.std():.1f}; means {j.mean_Total_C.mean():.1f} / {j.mean_Total_C_d.mean():.1f}")

def comps(t, la, lo):
    jd = tides.jd_from_unix(t); th = tides.gmst(jd); phi = la * D2R; ang = th + lo * D2R
    up = np.stack([np.cos(phi)*np.cos(ang), np.cos(phi)*np.sin(ang), np.full_like(ang, np.sin(phi))]); r = tides.R_E * up
    o = {}
    for nm, pos, GM in (("m", tides.moon_pos, tides.GM_MOON), ("s", tides.sun_pos, tides.GM_SUN)):
        lon, lat, dd, T = pos(jd); ra, dec = tides.ecl_to_eq(lon, lat, T)
        Dv = dd * np.stack([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)]); rel = Dv - r
        a = GM * (rel/np.linalg.norm(rel, axis=0)**3 - Dv/np.linalg.norm(Dv, axis=0)**3) * 1e8
        v = (a * up).sum(0); h = a - v * up
        o[nm] = dict(a=a, v=v, h=h, hn=np.linalg.norm(h, axis=0), n=np.linalg.norm(a, axis=0))
    return o

E = pd.Timestamp("1970-01-01", tz="UTC")
sites = {"Seattle": (47.61, -122.33, "America/Los_Angeles"), "Davis": (38.54, -121.74, "America/Los_Angeles"),
         "Ingeniero Juarez": (-23.9, -61.85, "America/Argentina/Cordoba")}
rows = []
for c, (la, lo, tz) in sites.items():
    s = S[c]
    hrs = pd.date_range(pd.Timestamp(s.index.min() - pd.Timedelta(days=3), tz=tz), pd.Timestamp(s.index.max() + pd.Timedelta(days=3), tz=tz), freq="h")
    o = comps((hrs - E).total_seconds().to_numpy(), la, lo); m, su = o["m"], o["s"]
    vt = m["v"] + su["v"]; at = m["a"] + su["a"]; ht = m["h"] + su["h"]; htn = np.linalg.norm(ht, axis=0)
    cand = {"norm of total vector": np.linalg.norm(at, axis=0), "|v| total": np.abs(vt), "|h| total": htn,
            "|v|+|h| total": np.abs(vt) + htn, "norm_moon + norm_sun": m["n"] + su["n"],
            "|v_m|+|v_s|": np.abs(m["v"]) + np.abs(su["v"]), "|h_m|+|h_s|": m["hn"] + su["hn"],
            "|v_m|+|v_s|+|h_m|+|h_s|": np.abs(m["v"]) + np.abs(su["v"]) + m["hn"] + su["hn"],
            "elastic norm (1.16v, 0.69h)": np.sqrt((1.16*vt)**2 + (0.69*htn)**2),
            "moon norm only": m["n"], "v total (signed)": vt, "-v total": -vt}
    li = hrs.tz_convert(tz).tz_localize(None); lu = hrs.tz_convert("UTC").tz_localize(None)
    for k, x in cand.items():
        best = None
        for lab, idx in (("local", li), ("utc", lu)):
            for agg in ("mean", "max", "ptp"):
                ser = pd.Series(x).groupby(idx.normalize()).agg(np.ptp if agg == "ptp" else agg)
                for lag in (-1, 0, 1):
                    jj = s.join(ser.shift(lag).rename("m"), how="inner").dropna()
                    r = np.corrcoef(jj.mean_Total_C, jj.m)[0, 1]
                    if best is None or r > best[0]:
                        best = (r, lab, agg, lag, jj.m.mean(), jj.m.std())
        rows.append((c, k) + best)
res = pd.DataFrame(rows, columns=["site", "candidate", "r", "day", "agg", "lag", "mean", "sd"])
for c in sites:
    print(f"\n{c}: authors' series mean {S[c].mean_Total_C.mean():.1f}, SD {S[c].mean_Total_C.std():.1f}")
    print(res[res.site == c].sort_values("r", ascending=False).drop(columns="site").head(7).to_string(index=False, float_format=lambda v: f"{v:.3f}"))

# spectrum of their series vs the plain physical magnitude
print("\nDominant periods (days) in the authors' Seattle series vs my daily-mean vector norm:")
s = S["Seattle"]; idx = pd.date_range(s.index.min(), s.index.max(), freq="D")
la, lo, tz = sites["Seattle"]
hrs = pd.date_range(pd.Timestamp(idx[0], tz=tz), pd.Timestamp(idx[-1] + pd.Timedelta(days=1), tz=tz), freq="h")
o = comps((hrs - E).total_seconds().to_numpy(), la, lo)
mine = pd.Series(np.linalg.norm(o["m"]["a"] + o["s"]["a"], axis=0)).groupby(hrs.tz_convert(tz).tz_localize(None).normalize()).mean().reindex(idx)
th = s.mean_Total_C.reindex(idx).interpolate()
t = np.arange(len(idx))
for nm, x in (("authors", th.to_numpy()), ("mine", mine.to_numpy())):
    x = x - x.mean(); out = []
    for P in (13.66, 14.77, 27.32, 27.55, 29.53, 31.81, 182.6, 205.9, 365.25):
        c_, s_ = np.cos(2*np.pi*t/P), np.sin(2*np.pi*t/P)
        b = np.linalg.lstsq(np.column_stack([c_, s_]), x, rcond=None)[0]; out.append(f"{P:g}: {np.hypot(*b):.1f}")
    print(f"   {nm:8s} amplitude (uGal) at  " + " | ".join(out))
