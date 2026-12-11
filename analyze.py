"""Preregistered ATUS analysis. Usage: analyze.py sanity | real"""
import sys, json, numpy as np, pandas as pd
from scipy import stats
MODE = sys.argv[1]
rng = np.random.default_rng(20261211)
SYN = 29.530589

d = pd.read_pickle("/home/claude/atus/atus.pkl")
ex = np.load("/home/claude/atus/exposure.npz")
V, M, AGE = ex["V"], ex["M"], ex["AGE"]; day0 = pd.Timestamp(ex["day0"].item())
d = d[d.onset_min.notna() & (d.onset_min < 1440)].copy()
d["y"] = (d.onset_min - 840) / 60.0                          # hours after 18:00
d["di"] = (d.date - day0).dt.days.astype(int)
st = d.GESTFIPS.astype(int).to_numpy(); di = d.di.to_numpy()
d["gV"] = V[st, di]; d["gM"] = M[st, di]; d["elong"] = AGE[st, di]
d = d.dropna(subset=["gV", "gM", "elong"]).reset_index(drop=True)
st = d.GESTFIPS.astype(int).to_numpy(); di = d.di.to_numpy()
n = len(d)

def dummies(s, drop_first=True):
    s = pd.Series(pd.Categorical(s))
    D = pd.get_dummies(s, drop_first=drop_first, dtype=float).to_numpy()
    return D
age = d.TEAGE.clip(15, 85)
X = np.column_stack([np.ones(n),
    dummies(d.date.dt.year * 100 + d.date.dt.month), dummies(d.TUDIARYDAY),
    (d.TRHOLIDAY == 1).astype(float), dummies(d.GESTFIPS), dummies((age // 5).astype(int)),
    (d.TESEX == 2).astype(float), dummies(d.TELFS), (d.TRCHILDNUM > 0).astype(float)])
w = d.w.to_numpy() / d.w.mean()
XtW = X.T * w
A = np.linalg.inv(XtW @ X)
date_codes, date_uni = pd.factorize(d.di)

def fit_extra(y, Z, sub=None):
    """WLS of y on [X, Z]; cluster-robust (by diary date) SEs for Z coefficients."""
    idx = np.arange(n) if sub is None else np.where(sub)[0]
    XX = np.column_stack([X[idx], Z[idx]]); ww = w[idx]; yy = y[idx]
    # drop all-zero columns in subset
    keep = np.abs(XX).sum(0) > 0; XX = XX[:, keep]
    k = Z.shape[1]
    XtWs = XX.T * ww; Ai = np.linalg.pinv(XtWs @ XX)
    b = Ai @ (XtWs @ yy); e = yy - XX @ b
    sc = XX * (ww * e)[:, None]
    G = pd.DataFrame(sc).groupby(date_codes[idx]).sum().to_numpy()
    Vc = Ai @ (G.T @ G) @ Ai
    G_ = G.shape[0]; Vc *= G_ / (G_ - 1)
    return b[-k:], Vc[-k:, -k:]

def slope_parts(y_r, g):
    """FWL pieces for slope of y on g given X; g can be (n, B)."""
    c = XtW @ g
    num = (g * (w * y_r)[:, None]).sum(0) if g.ndim == 2 else g @ (w * y_r)
    den = ((g ** 2) * w[:, None]).sum(0) - np.einsum("ib,ij,jb->b", c, A, c) if g.ndim == 2 else \
          (w * g) @ g - c @ A @ c
    return num / den

def surrogate_null(G, y_r, B=2000, any_date=False):
    out = []; nd = len(date_uni)
    for b0 in range(0, B, 100):
        nb = min(100, B - b0)
        if any_date:
            ks = rng.integers(-730, 731, size=(nb, nd)); ks[ks == 0] = 365
            sh = ks
        else:
            ks = rng.integers(1, 25, size=(nb, nd)) * rng.choice([-1, 1], size=(nb, nd))
            sh = np.rint(ks * SYN).astype(int)
        S = sh[:, date_codes]                                   # (nb, n)
        gi = di[None, :] + S
        gi = np.clip(gi, 0, G.shape[1] - 1)
        Gs = G[st[None, :], gi].T                               # (n, nb)
        out.append(slope_parts(y_r, Gs))
    return np.concatenate(out)

def p1(y, G, label, B=2000, extra_null=False):
    y_r = y - X @ (A @ (XtW @ y))
    g = G[st, di]
    b = slope_parts(y_r, g)
    bb, Vc = fit_extra(y, g[:, None])
    se = np.sqrt(Vc[0, 0])
    null = surrogate_null(G, y_r, B)
    p = (1 + np.sum(np.abs(null) >= abs(b))) / (1 + len(null))
    f = 50 * 60
    r = dict(label=label, n=int(n), effect_min_per_50uGal=float(b * f),
             ci95=[float((b - 1.96 * se) * f), float((b + 1.96 * se) * f)],
             null_median=float(np.median(null) * f), null_sd=float(null.std() * f),
             null_mid95=[float(np.quantile(null, .025) * f), float(np.quantile(null, .975) * f)], p_surrogate=float(p),
             effect_min_per_SD=float(b * g.std() * 60), exposure_sd=float(g.std()))
    if extra_null:
        nullA = surrogate_null(G, y_r, 1000, any_date=True)
        r["p_any_date_null"] = float((1 + np.sum(np.abs(nullA) >= abs(b))) / (1 + len(nullA)))
        r["any_date_null_mid95"] = [float(np.quantile(nullA, .025) * f), float(np.quantile(nullA, .975) * f)]
    return r

y_real = d.y.to_numpy()
el = np.radians(d.elong.to_numpy())

if MODE == "sanity":
    print(f"n = {n}; y SD = {y_real.std()*60:.1f} min")
    for G, nm in ((M, "magnitude"),):
        g = G[st, di]; Rg = 50.0
        for plant in (0, 10, 20):
            ps = []; effs = []
            for rep in range(8):
                ysh = rng.permutation(y_real) + plant / 60 * (g - g.mean()) / Rg
                r = p1(ysh, G, nm, B=300)
                ps.append(r["p_surrogate"]); effs.append(r["effect_min_per_50uGal"])
            print(f"  {nm}: planted {plant:2d} min/50uGal -> recovered {np.mean(effs):+5.1f} (sd {np.std(effs):.1f}); "
                  f"p values {np.round(ps,3).tolist()}; CI width ~{r['ci95'][1]-r['ci95'][0]:.1f}")
    sys.exit()

# ------------------------ REAL ------------------------
OUT = {}
print(f"n = {n} diaries, {len(date_uni)} diary dates, {d.date.min().date()} to {d.date.max().date()}; "
      f"onset mean {y_real.mean()*60/60+18:.2f}h SD {y_real.std()*60:.0f} min")
P1 = p1(y_real, V, "P1 vertical (prereg)", extra_null=True)
P1b = p1(y_real, M, "P1b magnitude (deviation 1)", extra_null=True)
ps = sorted([P1["p_surrogate"], P1b["p_surrogate"]])
for r in (P1, P1b):
    r["p_holm"] = float(min(1, r["p_surrogate"] * (2 if r["p_surrogate"] == ps[0] else 1))) if r["p_surrogate"] == ps[0] \
        else float(min(1, max(r["p_surrogate"], 2 * ps[0])))
    lo, hi = r["ci95"]
    r["verdict"] = ("PNAS-consistent" if (r["effect_min_per_50uGal"] >= 10 and r["p_holm"] < .05)
                    else "refuted (CI excludes +10)" if hi < 10 else "inconclusive")
    OUT[r["label"]] = r
    print(json.dumps(r, indent=1))

# S1 cosinor on moon age
Z = np.column_stack([np.cos(el), np.sin(el), np.cos(2*el), np.sin(2*el)])
b, Vc = fit_extra(y_real, Z)
for nm, sl in (("29.5-d", slice(0, 2)), ("14.8-d", slice(2, 4))):
    bb = b[sl]; VV = Vc[sl, sl]; amp = np.hypot(*bb) * 60
    chi = bb @ np.linalg.solve(VV, bb); p = stats.chi2.sf(chi, 2)
    peak = (np.degrees(np.arctan2(bb[1], bb[0])) % 360) / (1 if nm == "29.5-d" else 2)
    OUT[f"S1 {nm}"] = dict(amp_min=float(amp), peak_to_trough_min=float(2*amp), p=float(p), peak_elong_deg=float(peak))
    print(f"S1 {nm} rhythm in onset: amplitude {amp:.2f} min (peak-to-trough {2*amp:.2f}); p = {p:.3f}; peak at elongation {peak:.0f} deg")

# S2 gravity holding phase fixed (12 bins)
bins = np.floor(np.degrees(el) / 30).astype(int) % 12
PB = pd.get_dummies(bins, drop_first=True, dtype=float).to_numpy()
for G, nm in ((V, "vertical"), (M, "magnitude")):
    g = G[st, di]
    b, Vc = fit_extra(y_real, np.column_stack([g, PB]))
    eff = b[0] * 3000; se = np.sqrt(Vc[0, 0]) * 3000
    OUT[f"S2 {nm}"] = dict(effect=float(eff), ci=[float(eff - 1.96*se), float(eff + 1.96*se)], p=float(2*stats.norm.sf(abs(eff/se))))
    print(f"S2 {nm}, moon-phase bins held fixed: {eff:+.2f} min/50uGal (95% CI {eff-1.96*se:+.2f} to {eff+1.96*se:+.2f}); p = {2*stats.norm.sf(abs(eff/se)):.3f}")

# S3 moonlight
illum = (1 - np.cos(el)) / 2
b, Vc = fit_extra(y_real, illum[:, None]); eff = b[0]*60; se = np.sqrt(Vc[0, 0])*60
OUT["S3 illumination"] = dict(effect_full_vs_new_min=float(eff), ci=[float(eff-1.96*se), float(eff+1.96*se)])
print(f"S3 full vs new moon (illumination 1 vs 0): {eff:+.2f} min (95% CI {eff-1.96*se:+.2f} to {eff+1.96*se:+.2f})")

# S4 age 18-25
sub = ((d.TEAGE >= 18) & (d.TEAGE <= 25)).to_numpy()
for G, nm in ((V, "vertical"), (M, "magnitude")):
    g = G[st, di]; b, Vc = fit_extra(y_real, g[:, None], sub=sub)
    eff = b[0]*3000; se = np.sqrt(Vc[0, 0])*3000
    OUT[f"S4 age18-25 {nm}"] = dict(n=int(sub.sum()), effect=float(eff), ci=[float(eff-1.96*se), float(eff+1.96*se)])
    print(f"S4 ages 18-25 (n={sub.sum()}), {nm}: {eff:+.2f} min/50uGal (95% CI {eff-1.96*se:+.2f} to {eff+1.96*se:+.2f})")

# S5 (exploratory, not preregistered): Washington respondents with the authors' own Seattle series
g = pd.read_csv("/home/claude/untrusted_lunar/repo/data/Data_S4_meanDaily_Gravitational_variation.csv")
g = g[g.city == "Seattle"].copy(); g["date"] = pd.to_datetime(dict(year=g.Year, month=g.Month, day=g.Day))
gs = g.drop_duplicates("date").set_index("date").mean_Total_C
theirs = d.date.map(gs).to_numpy()
sub = (d.GESTFIPS == 53).to_numpy() & ~np.isnan(theirs)
if sub.sum() > 50:
    Zt = np.nan_to_num(theirs)[:, None]
    b, Vc = fit_extra(y_real, Zt, sub=sub); eff = b[0]*3000; se = np.sqrt(Vc[0, 0])*3000
    OUT["S5 WA, authors' series"] = dict(n=int(sub.sum()), effect=float(eff), ci=[float(eff-1.96*se), float(eff+1.96*se)])
    print(f"S5 Washington diaries on dates in the authors' Seattle series (n={sub.sum()}): {eff:+.2f} min/50uGal "
          f"(95% CI {eff-1.96*se:+.2f} to {eff+1.96*se:+.2f})")
json.dump(OUT, open("/home/claude/atus/results.json", "w"), indent=1)
