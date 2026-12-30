"""Bounded weighted least-squares fit of K and beta. The candidate material is never promoted automatically."""
from __future__ import annotations
import csv, io, logging, math
import numpy as np
from scipy.optimize import least_squares
from .materials import Material
from .stages import RollingPass
from . import physics as ph

HEADER = ["h_in", "h_out", "width", "roll_radius", "speed", "friction", "back", "front", "roll_temp", "T_in", "force_MN", "T_out"]
S_F, S_T, MIN_ROWS, MAX_ROWS, MAX_BYTES = 0.1, 2.0, 8, 2000, 400_000
log = logging.getLogger("metaltwin.calibration")

def parse(text: str) -> tuple[list[dict], list[dict]]:
    if len(text.encode()) > MAX_BYTES: raise ValueError(f"CSV must be <= {MAX_BYTES} bytes")
    rd = csv.reader(io.StringIO(text.lstrip("\ufeff"))); head = next(rd, None)
    if head is None or [c.strip() for c in head] != HEADER: raise ValueError("CSV header must be exactly: " + ",".join(HEADER))
    rows, errs, seen = [], [], set()
    for i, r in enumerate(rd, 2):
        if not any(c.strip() for c in r): continue
        if len(rows) >= MAX_ROWS: raise ValueError(f"CSV must have <= {MAX_ROWS} rows")
        if len(r) != len(HEADER): errs.append(dict(row=i, field="*", error=f"expected {len(HEADER)} columns, got {len(r)}")); continue
        try:
            d = {}
            for k, v in zip(HEADER, r):
                x = float(v)
                if not math.isfinite(x): raise ValueError(f"{k} must be finite")
                d[k] = x
        except ValueError as e: errs.append(dict(row=i, field=k, error=str(e))); continue
        try: d["pass"] = RollingPass(d["h_in"], d["h_out"], d["width"], d["roll_radius"], d["speed"], d["friction"], d["back"], d["front"], d["roll_temp"])
        except ValueError as e: errs.append(dict(row=i, field=str(e).split()[0], error=str(e))); continue
        if not 0 < d["force_MN"] < 100: errs.append(dict(row=i, field="force_MN", error="must be within (0, 100) MN")); continue
        if not -50 < d["T_out"] < 1500: errs.append(dict(row=i, field="T_out", error="must be within (-50, 1500) degC")); continue
        key = tuple(d[k] for k in HEADER)
        if key in seen: errs.append(dict(row=i, field="*", error="duplicate row")); continue
        seen.add(key); rows.append(d)
    return rows, errs

def predict(mat, d):
    f = ph.rolling_force(mat, d["pass"], d["T_in"]); th = ph.thermal_update(mat, d["pass"], d["T_in"], f["flow_stress"], f["strain"], f["contact_time"])
    return f["force"], th["T_out"]

def _r2(y, p):
    ss = float(((y - y.mean()) ** 2).sum()); return None if ss < 1e-12 else float(1 - ((y - p) ** 2).sum() / ss)

def fit_csv(mat: Material, text: str) -> tuple[Material, dict]:
    rows, errs = parse(text)
    if errs: raise ValueError("CSV rejected: " + "; ".join(f"row {e['row']} {e['field']}: {e['error']}" for e in errs[:10]))
    return fit(mat, rows)

def fit(mat: Material, rows: list[dict]) -> tuple[Material, dict]:
    if len(rows) < MIN_ROWS: raise ValueError(f"at least {MIN_ROWS} rows are required, got {len(rows)}")
    if len({(round(d['h_in'], 3), round(d['h_out'], 3), round(d['T_in'])) for d in rows}) < 4: raise ValueError("rows must cover at least 4 distinct operating conditions")
    F, T = np.array([d["force_MN"] for d in rows]), np.array([d["T_out"] for d in rows])
    def model(x):
        m = mat.with_(K=float(x[0] * mat.K), beta=float(x[1])); a = np.array([predict(m, d) for d in rows]); return a[:, 0], a[:, 1]
    def res(x): f, t = model(x); return np.concatenate([(f - F) / S_F, (t - T) / S_T])
    sol = least_squares(res, [1.0, mat.beta], bounds=([0.3, 0.3], [3.0, 1.0]), x_scale=[1, 1])
    f, t = model(sol.x); J = sol.jac; rank = int(np.linalg.matrix_rank(J)); dof = max(1, 2 * len(rows) - 2)
    ci = None
    if rank == 2:
        cov = np.linalg.inv(J.T @ J) * max(1.0, float(2 * sol.cost / dof)); se = np.sqrt(np.diag(cov)); K = sol.x[0] * mat.K
        ci = dict(K=[float(K - 1.96 * se[0] * mat.K), float(K + 1.96 * se[0] * mat.K)], beta=[float(sol.x[1] - 1.96 * se[1]), float(min(1, sol.x[1] + 1.96 * se[1]))], correlation=float(cov[0, 1] / (se[0] * se[1])))
    r2F, r2T = _r2(F, f), _r2(T, t); warns = []
    for n, r in (("force", r2F), ("temperature", r2T)):
        if r is None: warns.append(f"R2 undefined for {n}: constant target")
        elif r < 0.70: warns.append(f"low R2 for {n}: {r:.3f} < 0.70")
    for w in warns: log.warning(w)
    if min(abs(sol.x[1] - .3), abs(sol.x[1] - 1)) < 1e-3: warns.append("beta is at its bound; check roll-contact HTC confounding")
    stats = dict(n=len(rows), K=float(sol.x[0] * mat.K), beta=float(sol.x[1]), K_start=mat.K, beta_start=mat.beta, r2_force=r2F, r2_temp=r2T, rmse_force_MN=float(((f - F) ** 2).mean() ** .5),
                 rmse_temp_C=float(((t - T) ** 2).mean() ** .5), rank=rank, condition=float(np.linalg.cond(J)), confidence95=ci, noise_scales=dict(force_MN=S_F, temp_C=S_T), warnings=warns,
                 parity=dict(force=[[float(a), float(b)] for a, b in zip(F, f)], temp=[[float(a), float(b)] for a, b in zip(T, t)]), residuals=[float(v) for v in sol.fun], applied=False)
    return mat.with_(name=mat.name + "_candidate", K=stats["K"], beta=stats["beta"], note="fitted candidate, not approved"), stats

def synthetic_csv(route: str, n: int = 24, k_factor: float = 1.08, beta: float = 0.82, seed: int = 7, noise: float = 1.0) -> str:
    """Labelled synthetic passes with known, perturbed parameters."""
    from .materials import load_material
    m = load_material(route); m = m.with_(K=m.K * k_factor, beta=beta); r = np.random.default_rng(seed); out = [",".join(HEADER)]
    for _ in range(n):
        hot = route == "hot"; H = r.uniform(4, 25) if hot else r.uniform(1.0, 3.0); red = r.uniform(.15, .38)
        p = RollingPass(round(H, 4), round(H * (1 - red), 4), 1250 if hot else 1150, 350 if hot else 240, round(r.uniform(2, 12), 3), round(r.uniform(.24, .32) if hot else r.uniform(.05, .10), 4),
                        *((round(r.uniform(3, 10), 2),) * 2 if hot else (round(r.uniform(60, 110), 2),) * 2), 60 if hot else 25)
        T = round(r.uniform(900, 1120) if hot else r.uniform(25, 70), 2); d = dict(T_in=T); d["pass"] = p; F, To = predict(m, d)
        out.append(",".join(str(v) for v in [p.h_in, p.h_out, p.width, p.roll_radius, p.speed, p.friction, p.back_tension, p.front_tension, p.roll_temp, T, round(F + noise * r.normal(0, .05), 5), round(To + noise * r.normal(0, 1.0), 4)]))
    return "\n".join(out) + "\n"
