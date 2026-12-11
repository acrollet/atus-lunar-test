"""Emulate the authors' daily gravity series (mean_Total_C) from tidal basis terms; validate across sites;
then compute it for every state and day 2001-2027."""
import sys; sys.path.insert(0, "/home/claude/atus")
import numpy as np, pandas as pd, tides
from states import ST
D2R = np.pi / 180
STEP = 1200                                   # 20-min grid
E = pd.Timestamp("1970-01-01")
days = pd.date_range("2001-01-01", "2027-12-31", freq="D")
t_utc = np.arange((days[0] - E).total_seconds() - 86400, (days[-1] - E).total_seconds() + 2 * 86400, STEP)
jd = tides.jd_from_unix(t_utc); TH = tides.gmst(jd)
POS = {}
for nm, pos, GM in (("m", tides.moon_pos, tides.GM_MOON), ("s", tides.sun_pos, tides.GM_SUN)):
    lon, lat, dd, T = pos(jd); ra, dec = tides.ecl_to_eq(lon, lat, T); POS[nm] = (ra, dec, dd, GM)

def daily_basis(la, lo, std_offset_h):
    """Daily means over the local standard-time calendar day of tidal basis terms. Returns (names, array[n_days, k])."""
    phi = la * D2R; ang = TH + lo * D2R
    up = np.stack([np.cos(phi)*np.cos(ang), np.cos(phi)*np.sin(ang), np.full_like(ang, np.sin(phi))]); r = tides.R_E * up
    B = {}; tot = np.zeros_like(up)
    for nm in ("m", "s"):
        ra, dec, dd, GM = POS[nm]
        c = np.sin(phi)*np.sin(dec) + np.cos(phi)*np.cos(dec)*np.cos(ang - ra)
        K = GM * tides.R_E / dd**3 * 1e8
        B.update({f"K{nm}": K, f"K{nm}c": K*c, f"K{nm}c2": K*c*c, f"K{nm}|c|": K*np.abs(c), f"K{nm}norm": K*np.sqrt(1+3*c*c),
                  f"K{nm}|v|": K*np.abs(3*c*c-1), f"K{nm}|h|": 1.5*K*np.abs(2*c*np.sqrt(np.clip(1-c*c, 0, 1))), f"K{nm}up": K*(c > 0)})
        Dv = dd * np.stack([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)]); rel = Dv - r
        tot += GM * (rel/np.linalg.norm(rel, axis=0)**3 - Dv/np.linalg.norm(Dv, axis=0)**3) * 1e8
    v = (tot * up).sum(0)
    B["normtot"] = np.linalg.norm(tot, axis=0); B["|vtot|"] = np.abs(v); B["htot"] = np.linalg.norm(tot - v * up, axis=0)
    per = 86400 // STEP
    start = per - int(round(std_offset_h * 3600 / STEP))          # index of local 00:00 on days[0]
    names = list(B)
    out = np.column_stack([B[k][start:start + per * len(days)].reshape(len(days), per).mean(1) for k in names])
    return names, out

if __name__ == "__main__":
    g = pd.read_csv("/home/claude/untrusted_lunar/repo/data/Data_S4_meanDaily_Gravitational_variation.csv")
    g["date"] = pd.to_datetime(dict(year=g.Year, month=g.Month, day=g.Day))
    sites = {"Seattle": (47.61, -122.33, -8), "Davis": (38.54, -121.74, -8), "Ingeniero Juarez": (-23.9, -61.85, -3)}
    F = {}; Y = {}
    for c, (la, lo, off) in sites.items():
        names, A = daily_basis(la, lo, off)
        s = g[g.city == c].drop_duplicates("date").set_index("date").mean_Total_C
        idx = days.get_indexer(s.index); F[c] = np.column_stack([np.ones(len(idx)), A[idx]]); Y[c] = s.to_numpy(); F[c + "_dates"] = s.index
    def fit(X, y, lam=1e-3):
        sc = X.std(0); sc[0] = 1
        Xs = X / sc; b = np.linalg.solve(Xs.T @ Xs + lam * np.eye(X.shape[1]), Xs.T @ y); return b / sc
    print("Emulator validation (correlation with the authors' published series; RMSE in uGal, their SD is ~15)")
    for c in sites:                                      # out-of-sample in time
        n = len(Y[c]); h = n // 2; b = fit(F[c][:h], Y[c][:h]); p = F[c][h:] @ b
        print(f"   {c:17s} train first half, test second half: r = {np.corrcoef(p, Y[c][h:])[0,1]:.4f}, RMSE {np.sqrt(np.mean((p-Y[c][h:])**2)):.2f}")
    for tr in (["Seattle"], ["Seattle", "Davis"], ["Seattle", "Davis", "Ingeniero Juarez"]):
        b = fit(np.vstack([F[c] for c in tr]), np.concatenate([Y[c] for c in tr]))
        msg = "; ".join(f"{c}: r={np.corrcoef(F[c] @ b, Y[c])[0,1]:.4f} rmse={np.sqrt(np.mean((F[c] @ b - Y[c])**2)):.1f}" for c in sites)
        print(f"   trained on {'+'.join(tr):40s} -> {msg}")
    # leave-one-site-out
    for hold in sites:
        tr = [c for c in sites if c != hold]
        b = fit(np.vstack([F[c] for c in tr]), np.concatenate([Y[c] for c in tr]))
        print(f"   leave out {hold:17s}: r = {np.corrcoef(F[hold] @ b, Y[hold])[0,1]:.4f}, RMSE {np.sqrt(np.mean((F[hold] @ b - Y[hold])**2)):.2f}")
    b_all = fit(np.vstack([F[c] for c in sites]), np.concatenate([Y[c] for c in sites]))
    b_sea = fit(F["Seattle"], Y["Seattle"])
    print("   universal-fit coefficients:", {k: round(float(v), 3) for k, v in zip(["const"] + names, b_all)})
    # Seattle-equivalent emulated series for all days, and per-state emulation with the universal fit
    names, A = daily_basis(47.61, -122.33, -8)
    sea = np.column_stack([np.ones(len(days)), A]) @ b_sea
    EM = np.full((57, len(days)), np.nan)
    OFF = {"America/New_York": -5, "America/Detroit": -5, "America/Indiana/Indianapolis": -5, "America/Kentucky/Louisville": -5,
           "America/Chicago": -6, "America/Denver": -7, "America/Boise": -7, "America/Phoenix": -7, "America/Los_Angeles": -8,
           "America/Anchorage": -9, "Pacific/Honolulu": -10}
    for f, (la, lo, tz) in ST.items():
        _, A = daily_basis(la, lo, OFF[tz]); EM[f] = np.column_stack([np.ones(len(days)), A]) @ b_all
    np.savez_compressed("/home/claude/atus/emulated.npz", EM=EM, SEA=sea)
    ok = [f for f in ST]
    print(f"   per-state emulated series: SD {np.nanstd(EM[ok]):.1f}; correlation of each state's series with Seattle-equivalent: "
          f"min {min(np.corrcoef(EM[f], sea)[0,1] for f in ok):.3f}, median {np.median([np.corrcoef(EM[f], sea)[0,1] for f in ok]):.3f}")
