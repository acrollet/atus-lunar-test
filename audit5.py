import sys; sys.path.insert(0, "/home/claude/atus")
import json, numpy as np, pandas as pd, core
d, V, M, AGE, day0 = core.load()
em = np.load("/home/claude/atus/emulated.npz"); EM, SEA = em["EM"], em["SEA"]
st = d.GESTFIPS.astype(int).to_numpy(); di = d.di.to_numpy(); y = d.y.to_numpy()
mod = core.Model(d); OUT = {}
F = 50 * 60

def rep(tag, b, se, n, extra=""):
    OUT[tag] = dict(effect=b * F, lo=(b - 1.96 * se) * F, hi=(b + 1.96 * se) * F, n=int(n))
    print(f"   {tag:58s} n={n:6d}: {b*F:+6.2f} min per 50 uGal  (95% CI {(b-1.96*se)*F:+.2f} to {(b+1.96*se)*F:+.2f}) {extra}")

print("T. Tests in the authors' own units (their Seattle estimate from my rerun: +24.5 min per ~50 uGal)")
g = pd.read_csv("/home/claude/untrusted_lunar/repo/data/Data_S4_meanDaily_Gravitational_variation.csv")
g = g[g.city == "Seattle"].copy(); g["date"] = pd.to_datetime(dict(year=g.Year, month=g.Month, day=g.Day))
gs = g.drop_duplicates("date").set_index("date").mean_Total_C
theirs = d.date.map(gs).to_numpy()
has = ~np.isnan(theirs)
print(f"   emulator vs authors' actual values on ATUS diary dates 2020-25: r(Seattle-equivalent) = {np.corrcoef(SEA[di][has], theirs[has])[0,1]:.4f}; "
      f"r(per-state emulation) = {np.corrcoef(EM[st, di][has], theirs[has])[0,1]:.4f}")
for tag, sub in (("T1 authors' actual series, all states, 2020-25", has),
                 ("T1 authors' actual series, WA+OR+CA, 2020-25", has & np.isin(st, [53, 41, 6])),
                 ("T1 authors' actual series, WA only, 2020-25", has & (st == 53))):
    ds = d[sub].reset_index(drop=True); ms = core.Model(ds)
    b, se = ms.slope(ds.y.to_numpy(), theirs[sub]); rep(tag, b, se, sub.sum())
b, se = mod.slope(y, SEA[di]); rep("T2a emulated Seattle-equivalent series, 2003-25", b, se, len(d))
b, se = mod.slope(y, EM[st, di]); rep("T2b emulated per-state series, 2003-25", b, se, len(d))
young = ((d.TEAGE >= 18) & (d.TEAGE <= 25)).to_numpy()
ds = d[young].reset_index(drop=True); ms = core.Model(ds)
b, se = ms.slope(ds.y.to_numpy(), EM[st, di][young]); rep("T2b ages 18-25", b, se, young.sum())
mu = core.Model(d.assign(w=1.0)); b, se = mu.slope(y, EM[st, di]); rep("T2b unweighted", b, se, len(d))

print("\nD1. Global-shift null (whole exposure calendar moved by one offset for everyone; |shift| 10..725 d)")
yr = mod.resid(y); wy = mod.w * yr
def quick(z):
    c = mod.XtW @ z
    return (z @ wy) / ((mod.w * z) @ z - c @ mod.A @ c)
shifts = np.array([s for s in range(-725, 726) if abs(s) >= 10])
for nm, fn in (("prereg vertical (V)", lambda s: V[st, di + s]), ("prereg magnitude (M)", lambda s: M[st, di + s]),
               ("emulated authors' series (per state)", lambda s: EM[st, di + s])):
    obs = quick(fn(0)); nul = np.array([quick(fn(int(s))) for s in shifts])
    p = (1 + np.sum(np.abs(nul) >= abs(obs))) / (1 + len(nul))
    print(f"   {nm:38s}: observed {obs*F:+.2f}; null SD {nul.std()*F:.2f}, middle 95% {np.quantile(nul,.025)*F:+.2f} to {np.quantile(nul,.975)*F:+.2f}; p = {p:.3f}")
    OUT["gshift " + nm] = dict(obs=obs * F, null_sd=nul.std() * F, lo=np.quantile(nul, .025) * F, hi=np.quantile(nul, .975) * F, p=p)

print("\nD2. Lag scan (exposure on day D+lag vs onset on night D): effect in min per 50 uGal [t statistic]")
for nm, G in (("V", V), ("M", M), ("EM", EM)):
    res = [mod.slope(y, G[st, di + L]) for L in range(-7, 8)]
    ts = [b / se for b, se in res]
    print(f"   {nm:3s} " + " ".join(f"{L:+d}:{b*F:+.1f}[{t:+.1f}]" for L, (b, se), t in zip(range(-7, 8), res, ts)))
    OUT["lag " + nm] = dict(max_abs_t=float(np.max(np.abs(ts))), effects=[b * F for b, se in res])

print("\nE. Is the lunar month special in the spectrum of bedtime? (amplitude of a sine at each period, minutes)")
t = di.astype(float)
def amp_at(f):
    Z = np.column_stack([np.cos(2*np.pi*f*t), np.sin(2*np.pi*f*t)])
    C = mod.XtW @ Z; Sxx = Z.T @ (mod.w[:, None] * Z) - C.T @ mod.A @ C
    b = np.linalg.solve(Sxx, Z.T @ wy); return float(np.hypot(*b) * 60)
span = t.max() - t.min()
fgrid = np.arange(1/45, 1/11, 1/(2*span))
amps = np.array([amp_at(f) for f in fgrid]); per = 1 / fgrid
special = {"synodic 29.53": 29.530589, "semi-synodic 14.77": 14.765294, "anomalistic 27.55": 27.554550, "tropical 27.32": 27.321582}
excl = np.zeros(len(fgrid), bool)
for P in list(special.values()) + [14, 21, 28, 35, 42, 30.4369, 15.2184]:
    excl |= np.abs(fgrid - 1/P) < 3/span
bg = amps[~excl]
for k, P in special.items():
    a = amp_at(1/P)
    print(f"   {k:20s}: amplitude {a:.2f} min; share of {len(bg)} non-lunar periods (11-45 d) with a larger amplitude: {np.mean(bg >= a):.3f}")
    OUT["spectrum " + k] = dict(amp=a, share_bigger=float(np.mean(bg >= a)))
print(f"   background amplitudes: median {np.median(bg):.2f}, 95th percentile {np.quantile(bg,.95):.2f}, max {bg.max():.2f} min (at {per[~excl][bg.argmax()]:.2f} d)")

print("\nF. Alternative bedtime definition: start of the final activity of the diary day, if it is sleep")
act = pd.read_csv("/home/claude/atus/raw/act/atusact_0325.dat", usecols=["TUCASEID", "TUACTIVITY_N", "TUACTDUR", "TUCUMDUR", "TRCODEP"])
last = act.loc[act.groupby("TUCASEID").TUACTIVITY_N.idxmax()]
last = last.assign(start=last.TUCUMDUR - last.TUACTDUR)
last = last[(last.TRCODEP == 10101) & (last.start >= 840) & (last.start < 1440)].set_index("TUCASEID").start
alt = d.TUCASEID.map(last).to_numpy()
ok = ~np.isnan(alt)
print(f"   available for {ok.sum()} of {len(d)} diaries; identical to the original definition in {(alt[ok] == d.onset_min.to_numpy()[ok]).mean():.3f} of them")
ds = d[ok].reset_index(drop=True); ms = core.Model(ds); ya = (alt[ok] - 840) / 60
for nm, z in (("prereg vertical", V[st, di][ok]), ("prereg magnitude", M[st, di][ok]), ("emulated authors' series", EM[st, di][ok])):
    b, se = ms.slope(ya, z); rep("F " + nm, b, se, ok.sum())
json.dump(OUT, open("/home/claude/atus/audit_results.json", "w"), indent=1, default=float)
