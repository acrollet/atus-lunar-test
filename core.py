"""Shared paths, data loader, fast weighted FWL regression with Driscoll-Kraay HAC /
cluster-robust SEs, and calibrated season-matched month-block surrogate null."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = Path(os.environ.get("ATUS_DATA_DIR", Path(__file__).resolve().parent))
RAW_DIR = Path(os.environ.get("ATUS_RAW_DIR", BASE_DIR / "raw"))
AUTHORS_CSV = Path(
    os.environ.get(
        "AUTHORS_GRAVITY_CSV",
        BASE_DIR / "data" / "Data_S4_meanDaily_Gravitational_variation.csv",
    )
)


def require_file(path, env_hint=None):
    p = Path(path)
    if not p.exists():
        msg = f"Required file not found: {p}"
        if env_hint:
            msg += f" (set {env_hint} or place data in {p.parent})"
        raise FileNotFoundError(msg)
    return p


def load(weight_col="w", return_extra=False):
    """Load ATUS analysis DataFrame and tidal exposures, dropping missing/NaN rows consistently."""
    d = pd.read_pickle(require_file(BASE_DIR / "atus.pkl", "ATUS_DATA_DIR"))
    ex = np.load(require_file(BASE_DIR / "exposure.npz", "ATUS_DATA_DIR"))
    V, M, AGE = ex["V"], ex["M"], ex["AGE"]
    day0 = pd.Timestamp(ex["day0"].item())

    d = d[d.onset_min.notna() & (d.onset_min < 1440) & d.GESTFIPS.notna()].copy()
    if weight_col not in d.columns:
        weight_col = "w"
    d = d[d[weight_col].notna() & (d[weight_col] > 0)].copy()
    d["w_use"] = d[weight_col].astype(float)
    d["y"] = (d.onset_min - 840.0) / 60.0
    d["di"] = (d.date - day0).dt.days.astype(int)

    st = d.GESTFIPS.astype(int).to_numpy()
    di = d.di.to_numpy()
    in_bounds = (st >= 0) & (st < V.shape[0]) & (di >= 0) & (di < V.shape[1])
    d = d[in_bounds].copy()
    st = d.GESTFIPS.astype(int).to_numpy()
    di = d.di.to_numpy()
    valid = ~np.isnan(V[st, di]) & ~np.isnan(M[st, di]) & ~np.isnan(AGE[st, di])
    d = d[valid].reset_index(drop=True)
    d["w"] = d["w_use"]

    if return_extra:
        extra = {k: ex[k] for k in ("V24", "M24") if k in ex.files}
        return d, V, M, AGE, day0, extra
    return d, V, M, AGE, day0


def dummies(s):
    return pd.get_dummies(pd.Series(pd.Categorical(s)), drop_first=True, dtype=float).to_numpy()


def t_crit(df, alpha=0.05):
    return float(stats.t.ppf(1.0 - alpha / 2.0, max(int(df), 1)))


class Model:
    """Weighted FWL linear model with date-clustered, Driscoll-Kraay HAC, and year-month clustered SEs."""

    def __init__(self, d, drop=(), extra_X=None, weight_col="w"):
        n = len(d)
        age = d.TEAGE.clip(15, 85)
        ym = d.date.dt.year * 100 + d.date.dt.month
        blocks = {
            "const": np.ones((n, 1)),
            "ym": dummies(ym),
            "dow": dummies(d.TUDIARYDAY),
            "hol": (d.TRHOLIDAY == 1).astype(float).to_numpy()[:, None],
            "state": dummies(d.GESTFIPS),
            "age": dummies((age // 5).astype(int)),
            "sex": (d.TESEX == 2).astype(float).to_numpy()[:, None],
            "lfs": dummies(d.TELFS),
            "kids": (d.TRCHILDNUM > 0).astype(float).to_numpy()[:, None],
        }
        parts = [v for k, v in blocks.items() if k not in drop and v.shape[1] > 0]
        if extra_X is not None:
            ex = np.asarray(extra_X, dtype=float)
            parts.append(ex[:, None] if ex.ndim == 1 else ex)
        X = np.column_stack(parts)
        keep = np.abs(X).sum(0) > 0
        self.X = X[:, keep]

        w_raw = d[weight_col].to_numpy(dtype=float)
        self.w = w_raw / w_raw.mean()
        self.XtW = self.X.T * self.w
        XtWX = self.XtW @ self.X
        self.rank_X = int(np.linalg.matrix_rank(XtWX))
        self.A = np.linalg.pinv(XtWX)

        self.di = d.di.to_numpy(dtype=int)
        self.di_min = int(self.di.min())
        self.di_max = int(self.di.max())
        self.t_idx = self.di - self.di_min
        self.T_cal = self.di_max - self.di_min + 1
        self.codes, self.uni = pd.factorize(self.di)
        self.ym_codes, self.ym_uni = pd.factorize(ym)
        self.n_ym = len(self.ym_uni)
        self.n = n

    def resid(self, v):
        return v - self.X @ (self.A @ (self.XtW @ v))

    def slope_batch(self, y_r, G_mat):
        """Fast FWL slopes for (n,) or (n, B) regressor matrix G_mat given residualized y_r."""
        G_mat = np.asarray(G_mat, dtype=float)
        c = self.XtW @ G_mat
        if G_mat.ndim == 2:
            num = (G_mat * (self.w * y_r)[:, None]).sum(0)
            den = ((G_mat ** 2) * self.w[:, None]).sum(0) - np.einsum("ib,ij,jb->b", c, self.A, c)
        else:
            num = G_mat @ (self.w * y_r)
            den = (self.w * G_mat) @ G_mat - c @ self.A @ c
        return num / den

    def fit(self, y, Z, hac_lags=14, cluster="date"):
        """WLS of y on [X, Z] with Driscoll-Kraay HAC (hac_lags>0), date-clustered (hac_lags=0),
        or year-month clustered (cluster='ym') covariance and finite-sample DoF correction.

        Returns (b, Vc, df).
        """
        Z = np.asarray(Z, dtype=float)
        if Z.ndim == 1:
            Z = Z[:, None]
        k = Z.shape[1]
        if Z.shape[0] != self.n:
            raise ValueError(f"Z has {Z.shape[0]} rows; expected {self.n}")
        if np.any(np.abs(Z).sum(0) == 0):
            raise ValueError("One or more columns of Z are identically zero in this sample")

        yr = self.resid(np.asarray(y, dtype=float))
        Zr = self.resid(Z)
        ZtW = Zr.T * self.w
        Szz = ZtW @ Zr
        if np.linalg.matrix_rank(Szz) < k:
            raise ValueError("Z is rank-deficient after partialling out X")

        Bi = np.linalg.inv(Szz)
        b = Bi @ (ZtW @ yr)
        e = yr - Zr @ b
        sc = Zr * (self.w * e)[:, None]

        p = self.rank_X + k
        dof_adj = (self.n - 1.0) / max(self.n - p, 1.0)

        if cluster == "ym":
            G = np.column_stack([np.bincount(self.ym_codes, sc[:, j], self.n_ym) for j in range(k)])
            meat = G.T @ G
            ng = self.n_ym
            df = max(ng - 1, 1)
        elif cluster == "date":
            Gd = np.column_stack([np.bincount(self.t_idx, sc[:, j], self.T_cal) for j in range(k)])
            meat = Gd.T @ Gd
            if hac_lags and hac_lags > 0:
                L = min(int(hac_lags), self.T_cal - 1)
                for h in range(1, L + 1):
                    wt = 1.0 - h / (L + 1.0)
                    cross = Gd[h:].T @ Gd[:-h]
                    meat = meat + wt * (cross + cross.T)
            ng = len(self.uni)
            # Conservative df: use month clusters under HAC, date clusters under lag-0
            df = max((self.n_ym if (hac_lags and hac_lags > 0) else ng) - 1, 1)
        else:
            raise ValueError(f"Unknown cluster mode: {cluster}")

        Vc = Bi @ meat @ Bi * (ng / max(ng - 1.0, 1.0)) * dof_adj
        return b, Vc, df

    def slope(self, y, z, hac_lags=14, cluster="date"):
        b, Vc, df = self.fit(y, z, hac_lags=hac_lags, cluster=cluster)
        se = float(np.sqrt(max(Vc[0, 0], 0.0)))
        return float(b[0]), se, df

    def block_surrogate_null(self, G, st, y_r, B=2000, rng=None, batch=100):
        """Season-matched year-month block-shift surrogate null.

        Each calendar year-month block receives an independent shift of +-1 or +-2 years
        (+-365 or +-710 d) plus uniform jitter in [-15, +15] days (max |shift| = 725 d).
        This preserves within-month temporal smoothness, serial correlation, and year-month
        FE variance absorption while completely randomizing all lunar cycles (including 14.77 d
        spring-neap and 29.53 d synodic).
        """
        if rng is None:
            rng = np.random.default_rng(20261211)
        out = []
        clipped = False
        for b0 in range(0, B, batch):
            nb = min(batch, B - b0)
            base = rng.choice(np.array([-710, -365, 365, 710]), size=(nb, self.n_ym))
            jit = rng.integers(-15, 16, size=(nb, self.n_ym))
            sh = base + jit
            S = sh[:, self.ym_codes]
            gi = self.di[None, :] + S
            if gi.min() < 0 or gi.max() >= G.shape[1]:
                clipped = True
                gi = np.clip(gi, 0, G.shape[1] - 1)
            Gs = G[st[None, :], gi].T
            out.append(self.slope_batch(y_r, Gs))
        null = np.concatenate(out)
        if clipped:
            print("WARNING: block_surrogate_null clipped out-of-range dates; check exposure padding.")
        return null


def centered_surrogate_p(b, null):
    """Two-sided empirical p-value centered on the surrogate median."""
    med = float(np.median(null))
    return float((1 + np.sum(np.abs(null - med) >= abs(b - med))) / (1 + len(null)))
