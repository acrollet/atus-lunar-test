"""Emulate the authors' daily gravity series (mean_Total_C) from tidal basis terms;
validate across sites (testing both local standard-time and UTC-3 calendar days);
save per-state emulated series (emulated.npz, including day0) and validation metrics."""
import json
import numpy as np
import pandas as pd

import core
import tides
from states import ST, STD_OFFSET_H

D2R = np.pi / 180.0
STEP = 1200  # 20-min grid
EPOCH = pd.Timestamp("1970-01-01")


def daily_basis(la, lo, offset_h, days, th, bodies):
    """Daily means over a 24h calendar day at UTC+offset_h of tidal basis terms."""
    phi = la * D2R
    ang = th + lo * D2R
    up = np.stack([np.cos(phi) * np.cos(ang), np.cos(phi) * np.sin(ang), np.full_like(ang, np.sin(phi))])
    r = tides.R_E * up
    B = {}
    tot = np.zeros_like(up)
    for nm in ("m", "s"):
        ra, dec, dd, Dv, GM = bodies[nm]
        c = np.sin(phi) * np.sin(dec) + np.cos(phi) * np.cos(dec) * np.cos(ang - ra)
        K = GM * tides.R_E / dd ** 3 * 1e8
        B.update({
            f"K{nm}": K,
            f"K{nm}c": K * c,
            f"K{nm}c2": K * c * c,
            f"K{nm}|c|": K * np.abs(c),
            f"K{nm}norm": K * np.sqrt(1.0 + 3.0 * c * c),
            f"K{nm}|v|": K * np.abs(3.0 * c * c - 1.0),
            f"K{nm}|h|": 3.0 * K * np.abs(c) * np.sqrt(np.clip(1.0 - c * c, 0.0, 1.0)),
            f"K{nm}up": K * (c > 0),
        })
        rel = Dv - r
        tot += GM * (rel / np.linalg.norm(rel, axis=0) ** 3 - Dv / dd ** 3) * 1e8
    v = (tot * up).sum(0)
    B["normtot"] = np.linalg.norm(tot, axis=0)
    B["|vtot|"] = np.abs(v)
    B["htot"] = np.linalg.norm(tot - v * up, axis=0)

    per = 86400 // STEP
    start = per - int(round(offset_h * 3600 / STEP))  # index of 00:00 (UTC+offset_h) on days[0]
    names = list(B)
    out = np.column_stack(
        [B[k][start : start + per * len(days)].reshape(len(days), per).mean(1) for k in names]
    )
    return names, out


def ridge_fit(X, y, lam=1e-3):
    """Ridge regression with standardized features and unpenalized intercept (column 0)."""
    sc = X.std(0)
    sc[0] = 1.0
    sc[sc == 0] = 1.0
    Xs = X / sc
    pen = np.ones(X.shape[1])
    pen[0] = 0.0  # do not penalize intercept
    b = np.linalg.solve(Xs.T @ Xs + lam * np.diag(pen), Xs.T @ y)
    return b / sc


def evaluate_mode(g, days, th, bodies, sites, window_mode):
    F, Y = {}, {}
    names = None
    for c, (la, lo, local_off) in sites.items():
        off = -3 if window_mode == "utc-3" else local_off
        names, A = daily_basis(la, lo, off, days, th, bodies)
        s = g[g.city == c].drop_duplicates("date").set_index("date").mean_Total_C
        idx = days.get_indexer(s.index)
        F[c] = np.column_stack([np.ones(len(idx)), A[idx]])
        Y[c] = s.to_numpy()

    val = {"window_mode": window_mode, "time_split": {}, "loso": {}, "multi_site": {}}
    for c in sites:
        n = len(Y[c])
        h = n // 2
        b = ridge_fit(F[c][:h], Y[c][:h])
        p = F[c][h:] @ b
        val["time_split"][c] = dict(
            r=float(np.corrcoef(p, Y[c][h:])[0, 1]),
            rmse=float(np.sqrt(np.mean((p - Y[c][h:]) ** 2))),
        )
    for hold in sites:
        tr = [c for c in sites if c != hold]
        b = ridge_fit(np.vstack([F[c] for c in tr]), np.concatenate([Y[c] for c in tr]))
        p = F[hold] @ b
        val["loso"][hold] = dict(
            r=float(np.corrcoef(p, Y[hold])[0, 1]),
            rmse=float(np.sqrt(np.mean((p - Y[hold]) ** 2))),
        )
    for tr in (["Seattle"], ["Seattle", "Davis"], ["Seattle", "Davis", "Ingeniero Juarez"]):
        b = ridge_fit(np.vstack([F[c] for c in tr]), np.concatenate([Y[c] for c in tr]))
        val["multi_site"]["+".join(tr)] = {
            c: dict(
                r=float(np.corrcoef(F[c] @ b, Y[c])[0, 1]),
                rmse=float(np.sqrt(np.mean((F[c] @ b - Y[c]) ** 2))),
            )
            for c in sites
        }
    val["mean_loso_rmse"] = float(np.mean([v["rmse"] for v in val["loso"].values()]))
    b_all = ridge_fit(np.vstack([F[c] for c in sites]), np.concatenate([Y[c] for c in sites]))
    b_sea = ridge_fit(F["Seattle"], Y["Seattle"])
    val["universal_coefs"] = {k: round(float(v), 4) for k, v in zip(["const"] + names, b_all)}
    return val, b_all, b_sea


def main():
    days = pd.date_range("2001-01-01", "2027-12-31", freq="D")
    t_utc = np.arange(
        (days[0] - EPOCH).total_seconds() - 86400,
        (days[-1] - EPOCH).total_seconds() + 2 * 86400,
        STEP,
    )
    th, bodies = tides.precompute_ephem(t_utc)

    g = pd.read_csv(core.require_file(core.AUTHORS_CSV, "AUTHORS_GRAVITY_CSV"))
    g["date"] = pd.to_datetime(dict(year=g.Year, month=g.Month, day=g.Day))
    sites = {
        "Seattle": (47.61, -122.33, -8),
        "Davis": (38.54, -121.74, -8),
        "Ingeniero Juarez": (-23.9, -61.85, -3),
    }

    # Compare local standard calendar day vs UTC-3 calendar day (authors' timestamp timezone)
    modes = {}
    for mode in ("local_std", "utc-3"):
        val, b_all, b_sea = evaluate_mode(g, days, th, bodies, sites, mode)
        modes[mode] = (val, b_all, b_sea)
        print(
            f"Mode {mode:9s} | mean LOSO RMSE = {val['mean_loso_rmse']:.3f} uGal | "
            + "; ".join(f"{c}: r={v['r']:.4f} rmse={v['rmse']:.2f}" for c, v in val["loso"].items())
        )

    # Select whichever window achieves lower leave-one-site-out RMSE
    best_mode = min(modes, key=lambda m: modes[m][0]["mean_loso_rmse"])
    best_val, b_all, b_sea = modes[best_mode]
    print(f"Selected window mode: {best_mode} (mean LOSO RMSE {best_val['mean_loso_rmse']:.3f} uGal)")

    sea_off = -3 if best_mode == "utc-3" else -8
    _, A_sea = daily_basis(47.61, -122.33, sea_off, days, th, bodies)
    sea = np.column_stack([np.ones(len(days)), A_sea]) @ b_sea

    EM = np.full((57, len(days)), np.nan)
    for f, (la, lo, tz) in ST.items():
        off = -3 if best_mode == "utc-3" else STD_OFFSET_H[tz]
        _, A = daily_basis(la, lo, off, days, th, bodies)
        EM[f] = np.column_stack([np.ones(len(days)), A]) @ b_all

    out_npz = core.BASE_DIR / "emulated.npz"
    np.savez_compressed(
        out_npz,
        EM=EM,
        SEA=sea,
        day0=np.datetime64(days[0].date()),
        window_mode=np.array(best_mode),
    )

    ok = list(ST)
    corrs = [float(np.corrcoef(EM[f], sea)[0, 1]) for f in ok]
    summary = dict(
        selected_mode=best_mode,
        modes={m: v[0] for m, v in modes.items()},
        per_state_sd=float(np.nanstd(EM[ok])),
        corr_with_seattle_min=min(corrs),
        corr_with_seattle_median=float(np.median(corrs)),
    )
    out_json = core.BASE_DIR / "emulate_results.json"
    with open(out_json, "w") as fh:
        json.dump(summary, fh, indent=1)
    print(
        f"Saved {out_npz} and {out_json} | per-state SD {summary['per_state_sd']:.2f}; "
        f"corr with Seattle: min {summary['corr_with_seattle_min']:.3f}, "
        f"median {summary['corr_with_seattle_median']:.3f}"
    )


if __name__ == "__main__":
    main()
