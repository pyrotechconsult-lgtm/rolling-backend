"""Guarded hybrid residual on roll force. Synthetic demonstration: proves data flow, not plant accuracy."""
from __future__ import annotations
import hashlib, math
from functools import lru_cache
import numpy as np
from .physics import CORRECTION_CAP

FEATURES = ("T_norm", "reduction", "speed", "friction")

def features(mat, p, T):
    lo, span = (800.0, 300.0) if mat.route == "hot" else (20.0, 130.0)
    return np.array([(T - lo) / span, (p.h_in - p.h_out) / p.h_in, p.speed, p.friction])

def true_residual(X, rng=None):
    """The hidden 'plant' bias used to generate the synthetic labels."""
    y = 0.03 * (0.5 - X[:, 0]) + 0.10 * (X[:, 1] - 0.25) - 0.0015 * (X[:, 2] - 8) + 0.08 * (X[:, 3] - 0.18) + 0.05 * (X[:, 1] - 0.25) * (X[:, 0] - 0.5)
    return y + (rng.normal(0, 0.006, len(y)) if rng is not None else 0)

class ResidualModel:
    def __init__(self, seed=20261218, coils=120, per=6, alpha=1.0):
        rng = np.random.default_rng(seed); n = coils * per; g = np.repeat(np.arange(coils), per)
        hot = np.repeat(rng.random(coils) < .5, per)
        X = np.column_stack([rng.uniform(0, 1, n), rng.uniform(.10, .42, n), rng.uniform(1.5, 20, n), np.where(hot, rng.uniform(.2, .34, n), rng.uniform(.03, .12, n))])
        y = true_residual(X, rng) + rng.normal(0, .004, coils)[g]
        # coils are in time order: 60 % train, 20 % conformal calibration, latest 20 % untouched test
        tr, ca, te = g < .6 * coils, (g >= .6 * coils) & (g < .8 * coils), g >= .8 * coils
        self.mu, self.sd = X[tr].mean(0), X[tr].std(0); self.lo, self.hi = X[tr].min(0), X[tr].max(0)
        def ridge(D, yy, a): 
            A = np.column_stack([np.ones(len(D)), D]); I = np.eye(A.shape[1]); I[0, 0] = 0
            return np.linalg.solve(A.T @ A + a * I, A.T @ yy)
        self.w = ridge(self._z(X[tr]), y[tr], alpha); wq = ridge(self._quad(self._z(X[tr])), y[tr], alpha)
        self.predict_raw = lambda Xq: np.column_stack([np.ones(len(Xq)), self._z(Xq)]) @ self.w
        lin = self.predict_raw(X); quad = np.column_stack([np.ones(n), self._quad(self._z(X))]) @ wq
        self.q = float(np.quantile(np.abs(y[ca] - lin[ca]), min(1, .9 * (1 + 1 / ca.sum()))))
        def met(p): 
            e = y[te] - p[te]; return dict(mae=float(abs(e).mean()), rmse=float((e ** 2).mean() ** .5), p95=float(np.quantile(abs(e), .95)), bias=float(e.mean()), r2=float(1 - (e ** 2).sum() / ((y[te] - y[te].mean()) ** 2).sum()))
        base = float((y[te] ** 2).mean() ** .5); blocks = np.array([abs(y[te][g[te] == c]).mean() - abs((y - lin)[te][g[te] == c]).mean() for c in np.unique(g[te])])
        self.stats = dict(physics_only_rmse=base, hybrid_linear=met(lin), challenger_quadratic=met(quad), conformal_halfwidth=self.q,
                          coverage_test=float((abs(y[te] - lin[te]) <= self.q).mean()), improvement_mae_per_coil=dict(mean=float(blocks.mean()), se=float(blocks.std(ddof=1) / len(blocks) ** .5)),
                          n=dict(train=int(tr.sum()), calibration=int(ca.sum()), test=int(te.sum()), coils=coils), selected="linear ridge",
                          test_points=[[float(a), float(b)] for a, b in zip(y[te][:120], lin[te][:120])])
        self.groups = dict(train=set(g[tr].tolist()), cal=set(g[ca].tolist()), test=set(g[te].tolist()))
        self.checksum = hashlib.sha256(np.round(self.w, 12).tobytes()).hexdigest()[:16]
    def _z(self, X): return (X - self.mu) / self.sd
    @staticmethod
    def _quad(Z): return np.column_stack([Z, Z ** 2] + [Z[:, i] * Z[:, j] for i in range(Z.shape[1]) for j in range(i)])

    def predict(self, mat, p, T) -> dict:
        x = features(mat, p, T); bad = [FEATURES[i] for i in range(4) if not (self.lo[i] - 1e-9 <= x[i] <= self.hi[i] + 1e-9)]
        if bad: return dict(delta=0.0, valid=False, reason="outside training range: " + ", ".join(bad), interval=None)
        raw = float(self.predict_raw(x[None])[0]); d = max(-CORRECTION_CAP, min(CORRECTION_CAP, raw))
        return dict(delta=d, valid=True, reason="capped" if d != raw else "ok", interval=[d - self.q, d + self.q])

    def card(self) -> dict:
        return dict(name="force-residual-ridge", version="demo-1", data="SYNTHETIC, generated in learning.py with a fixed seed", label="(F_meas - F_base)/F_base", features=FEATURES,
                    domain={f: [float(a), float(b)] for f, a, b in zip(FEATURES, self.lo, self.hi)}, cap=CORRECTION_CAP, weights=[float(v) for v in self.w], checksum=self.checksum,
                    metrics=self.stats, approver=None, status="NOT APPROVED: demonstration only, off by default", rollback="set hybrid=false; the physics base is reproduced exactly")

@lru_cache(maxsize=1)
def active_model() -> ResidualModel:
    """Built on first use, never at import."""
    return ResidualModel()
