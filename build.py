"""Builds (1) per-state nightly tidal exposures 2001-2028 and (2) the ATUS analysis file.
No outcome statistics are computed here."""
import sys; sys.path.insert(0, "/home/claude/atus")
import numpy as np, pandas as pd, tides
D2R = np.pi / 180
R = "/home/claude/atus/raw"

# FIPS: (approx. population centre lat, lon, tz)
ST = {1:(33.0,-86.8,'America/Chicago'),2:(61.4,-149.6,'America/Anchorage'),4:(33.4,-112.0,'America/Phoenix'),
5:(34.9,-92.4,'America/Chicago'),6:(35.5,-119.4,'America/Los_Angeles'),8:(39.5,-105.2,'America/Denver'),
9:(41.5,-72.8,'America/New_York'),10:(39.4,-75.6,'America/New_York'),11:(38.9,-77.0,'America/New_York'),
12:(27.8,-81.6,'America/New_York'),13:(33.3,-84.1,'America/New_York'),15:(21.3,-157.9,'Pacific/Honolulu'),
16:(43.6,-115.6,'America/Boise'),17:(41.3,-88.4,'America/Chicago'),18:(40.1,-86.3,'America/Indiana/Indianapolis'),
19:(41.9,-93.0,'America/Chicago'),20:(38.4,-97.1,'America/Chicago'),21:(37.8,-85.6,'America/Kentucky/Louisville'),
22:(30.7,-91.5,'America/Chicago'),23:(44.3,-69.9,'America/New_York'),24:(39.1,-76.8,'America/New_York'),
25:(42.3,-71.4,'America/New_York'),26:(42.9,-84.2,'America/Detroit'),27:(45.2,-93.6,'America/Chicago'),
28:(32.6,-89.6,'America/Chicago'),29:(38.4,-92.2,'America/Chicago'),30:(46.6,-111.3,'America/Denver'),
31:(41.3,-97.4,'America/Chicago'),32:(36.6,-116.4,'America/Los_Angeles'),33:(43.0,-71.4,'America/New_York'),
34:(40.4,-74.4,'America/New_York'),35:(34.6,-106.3,'America/Denver'),36:(41.5,-74.6,'America/New_York'),
37:(35.5,-79.6,'America/New_York'),38:(47.3,-99.2,'America/Chicago'),39:(40.5,-82.6,'America/New_York'),
40:(35.6,-96.8,'America/Chicago'),41:(44.7,-122.6,'America/Los_Angeles'),42:(40.5,-77.0,'America/New_York'),
44:(41.8,-71.4,'America/New_York'),45:(34.0,-81.0,'America/New_York'),46:(44.0,-98.9,'America/Chicago'),
47:(35.8,-86.4,'America/Chicago'),48:(30.8,-97.2,'America/Chicago'),49:(40.4,-111.9,'America/Denver'),
50:(44.1,-72.8,'America/New_York'),51:(37.9,-77.8,'America/New_York'),53:(47.3,-121.6,'America/Los_Angeles'),
54:(38.7,-80.8,'America/New_York'),55:(43.7,-89.0,'America/Chicago'),56:(42.4,-106.9,'America/Denver')}

def site_series(la, lo, t):
    jd = tides.jd_from_unix(t); th = tides.gmst(jd); phi = la * D2R; ang = th + lo * D2R
    up = np.stack([np.cos(phi)*np.cos(ang), np.cos(phi)*np.sin(ang), np.full_like(ang, np.sin(phi))])
    r = tides.R_E * up; tot = np.zeros_like(up)
    for pos, GM in ((tides.moon_pos, tides.GM_MOON), (tides.sun_pos, tides.GM_SUN)):
        lon, lat, d, T = pos(jd); ra, dec = tides.ecl_to_eq(lon, lat, T)
        Dv = d * np.stack([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)]); rel = Dv - r
        tot += GM * (rel/np.linalg.norm(rel, axis=0)**3 - Dv/np.linalg.norm(Dv, axis=0)**3)
    return (tot*up).sum(0)*1e8, np.linalg.norm(tot, axis=0)*1e8

E = pd.Timestamp("1970-01-01", tz="UTC")
hrs = pd.date_range("2000-12-31", "2028-01-03", freq="h", tz="UTC")
t = (hrs - E).total_seconds().to_numpy()
elong = np.degrees(tides.moon_elongation(t))
days = pd.date_range("2001-01-01", "2027-12-31", freq="D")
nd = len(days)
V = np.full((57, nd), np.nan); M = np.full((57, nd), np.nan); AGE = np.full((57, nd), np.nan)
for f, (la, lo, tz) in ST.items():
    v, m = site_series(la, lo, t)
    li = hrs.tz_convert(tz).tz_localize(None)
    sh = li - pd.Timedelta(hours=18); keep = sh.hour < 12           # 18:00 day D .. 05:59 day D+1
    key = sh[keep].normalize()
    nv = pd.Series(v[keep]).groupby(key).mean(); nm = pd.Series(m[keep]).groupby(key).mean()
    V[f] = nv.reindex(days).to_numpy(); M[f] = nm.reindex(days).to_numpy()
    mid = (li.hour == 0)                                          # local midnight after diary day
    e = pd.Series(elong[mid], index=li[mid].normalize() - pd.Timedelta(days=1))
    AGE[f] = e[~e.index.duplicated()].reindex(days).to_numpy()
np.savez_compressed("/home/claude/atus/exposure.npz", V=V, M=M, AGE=AGE, day0=np.datetime64(days[0].date()))
print("exposures:", np.nanstd(V[[f for f in ST]]), np.nanstd(M[[f for f in ST]]))

# ---------------- ATUS ----------------
act = pd.read_csv(f"{R}/act/atusact_0325.dat", usecols=["TUCASEID","TUACTDUR","TUCUMDUR","TRCODEP"])
act["start"] = act.TUCUMDUR - act.TUACTDUR                       # minutes after 04:00
sl = act[(act.TRCODEP == 10101) & (act.start >= 840) & (act.start < 1440)]
first = sl.sort_values("start").groupby("TUCASEID").start.first()
resp = pd.read_csv(f"{R}/resp/atusresp_0325.dat", usecols=["TUCASEID","TUDIARYDATE","TUDIARYDAY","TRHOLIDAY",
                   "TUFNWGTP","TU20FWGT","TELFS","TRCHILDNUM","TUYEAR"])
rost = pd.read_csv(f"{R}/rost/atusrost_0325.dat", usecols=["TUCASEID","TULINENO","TEAGE","TESEX"])
rost = rost[rost.TULINENO == 1].drop(columns="TULINENO")
cps = pd.read_csv(f"{R}/cps/atuscps_0325.dat", usecols=["TUCASEID","TULINENO","GESTFIPS"])
cps = cps[cps.TULINENO == 1].drop(columns="TULINENO").drop_duplicates("TUCASEID")
d = resp.merge(rost, on="TUCASEID", how="left").merge(cps, on="TUCASEID", how="left")
d["onset_min"] = d.TUCASEID.map(first)
d["date"] = pd.to_datetime(d.TUDIARYDATE.astype(str), format="%Y%m%d")
d["w"] = np.where(d.TUFNWGTP > 0, d.TUFNWGTP, d.TU20FWGT)
print("respondents:", len(d), "| with evening sleep onset:", d.onset_min.notna().sum(),
      "| missing state:", d.GESTFIPS.isna().sum(), "| bad weight:", (d.w <= 0).sum())
d.to_pickle("/home/claude/atus/atus.pkl")
