"""Extended Kalman filter for a stand: strength multiplier, gap offset, temperature bias, entry-gauge bias. Unobservable states are frozen."""
from __future__ import annotations
import numpy as np
from .dynamics import gains

STATES = ("strength_multiplier", "gap_offset_um", "temp_bias_C", "entry_gauge_bias_um")

def demo(r, stand=None, n=160, seed=5, stale=(60, 72), modulus=5.5, entry_gauge=True, outliers=(100,)) -> dict:
    G, _ = gains(r); i = (len(G) if stand is None else stand) - 1
    if not 0 <= i < len(G): raise ValueError(f"stand must be within [1, {len(G)}]")
    g = G[i]; hot = r["mode"] == "hot"; D = 1 - g["dh"] / modulus; rng = np.random.default_rng(seed)
    # x = [m-1, dg mm, dT degC, dH mm] ; linear stand response around the setup
    dh = np.array([g["F"] / modulus, 1.0, g["dT"] / modulus, g["dH"] / modulus]) / D; dF = np.array([g["F"], 0, g["dT"], g["dH"]]) + g["dh"] * dh; C = np.vstack([dF, dh, [0, 0, 1, 0], [0, 0, 0, 1]]); names = ["force", "exit gauge", "pyrometer", "entry gauge"]
    if not entry_gauge: C = C[:3]; names = names[:3]
    s = np.array([.02 * g["F"], 1.5e-3 if hot else .8e-3, 4.0 if hot else 2.0, .004 * g["H"]])[:len(C)]; truth = np.array([.04, .03 if hot else .006, -8.0 if hot else 3.0, .02 if hot else .004]); sc = np.array([.05, .05 if hot else .01, 10.0, .05 if hot else .01])
    Os = (C / s[:, None]) * sc; sv = np.linalg.svd(Os, compute_uv=False); rank = int((sv > .3).sum()); frozen = []
    if rank < 4: frozen = [STATES[3]] if not entry_gauge else [STATES[1]]
    act = np.array([q not in frozen for q in STATES]); x = np.zeros(4); P = np.diag(np.where(act, sc, 1e-9) ** 2); Q = np.diag(np.where(act, sc * .01, 0) ** 2); tr = []; rej = 0; mode = "running"; fresh = 0
    for k in range(n):
        xt = truth * (1 + .1 * np.sin(k / 25)); y = C @ xt + rng.normal(0, s)
        if k in outliers: y[0] += 15 * s[0]
        P = P + Q; why = "ok"
        if stale[0] <= k < stale[1]: mode, why, fresh = "degraded", "stale data", 0
        else:
            fresh += 1
            if mode == "degraded" and fresh < 4: why = f"recovering: {fresh}/4 fresh samples"
            else:
                mode = "running"; nu = y - C @ x; S = C @ P @ C.T + np.diag(s ** 2); d2 = float(nu @ np.linalg.solve(S, nu))
                if d2 > 18.5: rej += 1; why = f"innovation rejected (chi2 {d2:.0f})"
                else: K = P @ C.T @ np.linalg.inv(S); x = x + K @ nu; IK = np.eye(4) - K @ C; P = IK @ P @ IK.T + K @ np.diag(s ** 2) @ K.T; x = np.clip(x, -5 * sc, 5 * sc)
        u = np.array([1, 1e3, 1, 1e3]); tr.append(dict(k=k, est=((x * u) + [1, 0, 0, 0]).tolist(), sd=(np.sqrt(np.diag(P)) * u).tolist(), truth=((xt * u) + [1, 0, 0, 0]).tolist(), mode=mode, reason=why))
    return dict(states=STATES, measurements=names, stand=i + 1, trace=tr, singular_values=sv.tolist(), observable_rank=rank, frozen=frozen, rejected=rej, min_eig_P=float(np.linalg.eigvalsh(P).min()), label="SIMULATED measurements")
