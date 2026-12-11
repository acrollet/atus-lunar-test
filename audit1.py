import sys; sys.path.insert(0, "/home/claude/atus")
import numpy as np, pandas as pd, ephem, core
from states import ST
rng = np.random.default_rng(1)
d, V, M, AGE, day0 = core.load()
st = d.GESTFIPS.astype(int).to_numpy(); di = d.di.to_numpy()

print("A1. Is TUDIARYDATE the diary day? weekday(TUDIARYDATE) vs TUDIARYDAY (1 = Sunday)")
exp = (d.date.dt.dayofweek + 1) % 7 + 1
print(f"    match: {(exp == d.TUDIARYDAY).mean():.5f}  (interview-day dating would give 0)")
print("A2. Day index: day0 + di == date for all rows:", bool(((day0 + pd.to_timedelta(di, unit='D')) == d.date).all()),
      "| NaN exposures at used cells:", int(np.isnan(V[st, di]).sum() + np.isnan(M[st, di]).sum() + np.isnan(AGE[st, di]).sum()))
print(f"    diaries {len(d)}, dates {d.date.nunique()}, per year min/max {d.groupby(d.date.dt.year).size().min()}/{d.groupby(d.date.dt.year).size().max()}")

print("A3. Positive controls: do diaries register night-specific shifts? (minutes later than expected, 95% CI)")
mod = core.Model(d); y = d.y.to_numpy()
sb = ["2003-01-26","2004-02-01","2005-02-06","2006-02-05","2007-02-04","2008-02-03","2009-02-01","2010-02-07",
      "2011-02-06","2012-02-05","2013-02-03","2014-02-02","2015-02-01","2016-02-07","2017-02-05","2018-02-04",
      "2019-02-03","2020-02-02","2021-02-07","2022-02-13","2023-02-12","2024-02-11","2025-02-09"]
el = ["2004-11-02","2008-11-04","2012-11-06","2016-11-08","2020-11-03","2024-11-05"]
ev = {"Super Bowl Sunday": d.date.isin(pd.to_datetime(sb)),
      "Presidential election night": d.date.isin(pd.to_datetime(el)),
      "Halloween": (d.date.dt.month == 10) & (d.date.dt.day == 31),
      "July 3 (eve of holiday)": (d.date.dt.month == 7) & (d.date.dt.day == 3),
      "Dec 31": (d.date.dt.month == 12) & (d.date.dt.day == 31)}
for k, m in ev.items():
    if m.sum() < 30:
        print(f"    {k:28s} n={int(m.sum())} (too few)"); continue
    b, se = mod.slope(y, m.to_numpy(float))
    print(f"    {k:28s} n={int(m.sum()):5d}: {b*60:+6.1f} min  ({(b-1.96*se)*60:+.1f} to {(b+1.96*se)*60:+.1f})")

print("B. Independent recomputation of nightly exposures with PyEphem (positions + sidereal time)")
GMm, GMs, RE, AU = 4.9028e12, 1.32712e20, 6.371e6, 1.495978707e11
def night_ephem(f, date):
    la, lo, tz = ST[f]
    t0 = pd.Timestamp(date.strftime("%Y-%m-%d") + " 18:00", tz=tz).tz_convert("UTC")
    vs = []; ns = []
    for k in range(12):
        t = (t0 + pd.Timedelta(hours=k)).tz_localize(None).to_pydatetime()
        ob = ephem.Observer(); ob.lon = str(lo); ob.lat = str(la); ob.date = t; ob.pressure = 0
        lst = float(ob.sidereal_time()); phi = np.radians(la)
        up = np.array([np.cos(phi)*np.cos(lst), np.cos(phi)*np.sin(lst), np.sin(phi)]); r = RE * up; tot = np.zeros(3)
        for body, GM in ((ephem.Moon(t), GMm), (ephem.Sun(t), GMs)):
            ra, dec, dist = float(body.g_ra), float(body.g_dec), body.earth_distance * AU
            Dv = dist * np.array([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)]); rel = Dv - r
            tot += GM * (rel/np.linalg.norm(rel)**3 - Dv/np.linalg.norm(Dv)**3)
        vs.append(tot @ up * 1e8); ns.append(np.linalg.norm(tot) * 1e8)
    return np.mean(vs), np.mean(ns)
idx = rng.choice(len(d), 400, replace=False)
mine = np.array([(V[st[i], di[i]], M[st[i], di[i]]) for i in idx])
ind = np.array([night_ephem(st[i], d.date.iloc[i]) for i in idx])
for j, nm in enumerate(["vertical", "magnitude"]):
    diff = mine[:, j] - ind[:, j]
    print(f"    {nm:9s}: r = {np.corrcoef(mine[:, j], ind[:, j])[0,1]:.6f}; RMS difference {np.sqrt((diff**2).mean()):.2f} uGal "
          f"(max |diff| {np.abs(diff).max():.2f}); exposure SD {mine[:, j].std():.1f} uGal")
