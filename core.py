"""Shared loader + fast weighted FWL regression with date-clustered SEs (audit code)."""
import numpy as np, pandas as pd

def load(extra_cols=False):
    d = pd.read_pickle("/home/claude/atus/atus.pkl")
    ex = np.load("/home/claude/atus/exposure.npz")
    V, M, AGE = ex["V"], ex["M"], ex["AGE"]; day0 = pd.Timestamp(ex["day0"].item())
    d = d[d.onset_min.notna() & (d.onset_min < 1440)].copy()
    d["y"] = (d.onset_min - 840) / 60.0
    d["di"] = (d.date - day0).dt.days.astype(int)
    d = d.reset_index(drop=True)
    return d, V, M, AGE, day0

def dummies(s):
    return pd.get_dummies(pd.Series(pd.Categorical(s)), drop_first=True, dtype=float).to_numpy()

class Model:
    def __init__(self, d, drop=()):
        n = len(d); age = d.TEAGE.clip(15, 85)
        blocks = {"const": np.ones((n, 1)),
                  "ym": dummies(d.date.dt.year * 100 + d.date.dt.month),
                  "dow": dummies(d.TUDIARYDAY), "hol": (d.TRHOLIDAY == 1).astype(float).to_numpy()[:, None],
                  "state": dummies(d.GESTFIPS), "age": dummies((age // 5).astype(int)),
                  "sex": (d.TESEX == 2).astype(float).to_numpy()[:, None], "lfs": dummies(d.TELFS),
                  "kids": (d.TRCHILDNUM > 0).astype(float).to_numpy()[:, None]}
        self.X = np.column_stack([v for k, v in blocks.items() if k not in drop])
        self.w = (d.w / d.w.mean()).to_numpy()
        self.XtW = self.X.T * self.w
        self.A = np.linalg.pinv(self.XtW @ self.X)
        self.codes, self.uni = pd.factorize(d.di)
        self.n = n

    def resid(self, v):
        return v - self.X @ (self.A @ (self.XtW @ v))

    def fit(self, y, Z):
        """Coefs of Z (n,k) in WLS y ~ X + Z, with date-clustered covariance."""
        Z = Z.reshape(self.n, -1)
        yr = self.resid(y); Zr = self.resid(Z)
        ZtW = Zr.T * self.w
        Bi = np.linalg.inv(ZtW @ Zr); b = Bi @ (ZtW @ yr)
        e = yr - Zr @ b
        sc = Zr * (self.w * e)[:, None]
        G = np.column_stack([np.bincount(self.codes, sc[:, j], len(self.uni)) for j in range(Z.shape[1])])
        ng = len(self.uni)
        Vc = Bi @ (G.T @ G) @ Bi * ng / (ng - 1)
        return b, Vc

    def slope(self, y, z):
        b, Vc = self.fit(y, z)
        return float(b[0]), float(np.sqrt(Vc[0, 0]))
