"""Section 8.3 multivariable supervisory MPC benchmark: linear offset-free model with transport delay, bounded QP (Hildreth), compared against
no action, a PI baseline, and MPC with physics or hybrid gains on a distinct nonlinear virtual plant. Same seeds and faults for every controller."""
from __future__ import annotations
import time
import numpy as np
from .control import FinalStand, SC
from .validation import between

SCEN = ("nominal", "entry_ramp", "temp_drop", "hardness_step", "friction_drift", "force_bias", "failed_spray", "gauge_freeze", "saturation", "unknown_grade")

def hildreth(H, f, A, b, itmax=400, tol=1e-9):
    """min 0.5 x'Hx + f'x  s.t. Ax <= b."""
    Hi = np.linalg.inv(H); x = -Hi @ f
    if (A @ x <= b + 1e-10).all(): return x, 0, True
    P = A @ Hi @ A.T; d = b + A @ Hi @ f; lam = np.zeros(len(b))
    for k in range(itmax):
        old = lam.copy()
        for i in range(len(b)):
            if P[i, i] > 1e-14: lam[i] = max(0.0, -(d[i] + P[i] @ lam - P[i, i] * lam[i]) / P[i, i])
        if abs(lam - old).max() < tol: break
    x = -Hi @ (f + A.T @ lam); return x, k + 1, bool((A @ x <= b + 1e-5).all())

def linear_model(st: FinalStand, dt, tau=(.35, 1.2)):
    """States: gap position, cooling position. y = [gauge err um, T err degC]. Analytical gains checked against finite differences in tests."""
    e = .002; g = lambda a, c: (lambda o: np.array([(o["h"] - st.h0) * 1e3, o["T"]]))(st.solve(a, c, 0.0)); C = np.column_stack([(g(e, 1) - g(-e, 1)) / (2 * e * 1e3), (g(0, 1.02) - g(0, .98)) / .04])
    A = np.diag(np.exp(-dt / np.array(tau))); B = np.eye(2) - A; return dict(A=A, B=B, C=C, D=np.zeros((2, 2)), y0=g(0, 1), dt=dt, inputs=["gap trim [um]", "cooling ratio [-]"], outputs=["gauge error [um]", "cooled temperature [degC]"])

def compare(r: dict, scenario="nominal", ticks=60, dt=.5, delay=2, Np=12, Nm=4, seed=3, q=(1.0, 1.0), rr=(.15, .15), stiffness=8.0, deadline_ms=200.0) -> dict:
    if scenario not in SCEN: raise ValueError(f"scenario must be one of {SCEN}")
    between("ticks", ticks, 10, 200); sc = SC[r["mode"]]; tgt = sc["target"]; plant = FinalStand(dict(r, hybrid=False), stiffness * .92); out = {}; hy = dict(r, hybrid=True)
    umax = np.array([6 * sc["gap"] * 1e3 * (0.4 if scenario == "saturation" else 1), .4]); dmax = np.array([sc["gap"] * 1e3 * 1.5, .10]); W = np.array([sc["wg"], sc["wt"]])
    def dist(k):
        t = k * dt; d = sc["bias"] * .5e-3; dT = 0.0; hd = 1.0; cool = 1.0
        if scenario == "entry_ramp": d += sc["bias"] * 1e-3 * min(1, t / 20)
        if scenario == "temp_drop" and t > 10: dT = -.03 * abs(tgt)
        if scenario == "hardness_step" and t > 10: d += .05 * plant.F0 / plant.M
        if scenario == "friction_drift": d += .04 * plant.F0 / plant.M * min(1, t / 25)
        if scenario == "failed_spray" and t > 10: cool = .8
        return d, dT, cool
    base0 = plant.solve(0, 1, 0)["T"]
    for name in ("no action", "PI baseline", "physics MPC", "hybrid MPC"):
        rng = np.random.default_rng(seed); x = np.array([0.0, 1.0]); u = np.array([0.0, 1.0]); xm = x.copy(); buf = []; I = np.zeros(2); tr = []; ms = []; fb = 0; dh = np.zeros(2); reasons = {}; hist = []; frozen = None
        if "MPC" in name:
            mdl = linear_model(FinalStand(hy if name.startswith("hybrid") else dict(r, hybrid=False), stiffness), dt); A, B, C = mdl["A"], mdl["B"], mdl["C"]; AA = [np.eye(2)]
            for _ in range(Np + delay): AA.append(AA[-1] @ A)
            step = [C @ sum((AA[i] for i in range(j + 1)), np.zeros((2, 2))) @ B for j in range(Np + delay)]
            Gm = np.zeros((2 * Np, 2 * Nm))
            for i in range(Np):
                for j in range(min(Nm, i + 1)): Gm[2 * i:2 * i + 2, 2 * j:2 * j + 2] = step[i - j]
            Q = np.kron(np.eye(Np), np.diag(np.array(q) / W ** 2)); Q[-2:, -2:] *= 2; Rm = np.kron(np.eye(Nm), np.diag(np.array(rr) / dmax ** 2)); H = 2 * (Gm.T @ Q @ Gm + Rm); H = (H + H.T) / 2
            T = np.kron(np.tril(np.ones((Nm, Nm))), np.eye(2)); Ac = np.vstack([np.eye(2 * Nm), -np.eye(2 * Nm), T, -T])
        for k in range(ticks):
            d, dT, cool = dist(k); o = plant.solve(x[0] * 1e-3, x[1] * cool, d); y = np.array([(o["h"] - plant.h0) * 1e3, o["T"] + dT]) if o.get("h") else np.array([np.nan, np.nan]); ym = y + rng.normal(0, [.08 * sc["wg"], .08 * sc["wt"]])
            if scenario == "force_bias" and k * dt > 10: ym = ym + np.array([.5 * sc["wg"], 0])
            buf.append(ym); meas = buf[max(0, k - delay)].copy(); q_ok = True
            if scenario == "gauge_freeze" and k * dt > 10:
                frozen = meas[0] if frozen is None else frozen; meas[0] = frozen
            hist.append(meas[0]); q_ok = not (len(hist) >= 5 and len(set(np.round(hist[-5:], 9))) == 1)
            tr.append(dict(t=k * dt, h_err=float(y[0]), T=float(y[1]), gap=float(x[0]), cooling=float(x[1]), force=o.get("force"), feasible=bool(o["ok"]), blocked=False)); du = np.zeros(2); a0 = time.perf_counter()
            if name == "PI baseline": 
                e = np.array([-meas[0], -(meas[1] - tgt)]); I += e * dt * np.array([.25, -.0012 * (640 / abs(tgt)) ** .5]); un = np.array([0, 1]) + I + e * np.array([.15, -.0006]); un = np.clip(un, [-umax[0], .6], [umax[0], 1.4]); I = np.clip(I, [-umax[0], -.4], [umax[0], .4]); du = np.clip(un - u, -dmax, dmax)
            elif "MPC" in name:
                why = None
                if scenario == "unknown_grade": why = "unknown grade: no approved model"
                elif not q_ok: why = "measurement frozen for five samples"
                elif not np.isfinite(meas).all(): why = "missing critical measurement"
                past = tr_x[k - delay] if (k >= delay) else np.array([0.0, 1.0])
                yhat = mdl["y0"] + C @ (past - np.array([0, 1.0])) ; dh += .35 * (meas - yhat - dh)
                if why: fb += 1; reasons[why] = reasons.get(why, 0) + 1; tr[-1]["blocked"] = True
                else:
                    f = np.concatenate([mdl["y0"] + dh + C @ (AA[i + 1] @ (xm - np.array([0, 1.0])) + (np.eye(2) - AA[i + 1]) @ (u - np.array([0, 1.0]))) - np.array([0, tgt]) for i in range(Np)]); bc = np.concatenate([np.tile(dmax, 2 * Nm), np.tile(umax - (u - [0, 1]), Nm), np.tile(umax + (u - [0, 1]), Nm)]); sol, itn, okq = hildreth(H, 2 * Gm.T @ Q @ f, Ac, bc)
                    el = (time.perf_counter() - a0) * 1e3
                    if not okq or el > deadline_ms: fb += 1; w = "solver failed" if not okq else "deadline overrun"; reasons[w] = reasons.get(w, 0) + 1; tr[-1]["blocked"] = True
                    else:
                        du = sol[:2]; chk = plant_check(mdl, u + du, r)
                        if chk: fb += 1; reasons[chk] = 1 + reasons.get(chk, 0); du = np.zeros(2); tr[-1]["blocked"] = True
                ms.append((time.perf_counter() - a0) * 1e3)
            u = np.clip(u + du, [-umax[0], 1 - umax[1]], [umax[0], 1 + umax[1]]); tr[-1]["du"] = du.tolist()
            if k == 0: tr_x = []
            tr_x.append(xm.copy())
            a = np.exp(-dt / np.array([.35, 1.2]) * np.array([.9, 1.1])); x = a * x + (1 - a) * u; am = np.exp(-dt / np.array([.35, 1.2])); xm = am * xm + (1 - am) * u
        E = np.array([z["h_err"] for z in tr]); TT = np.array([z["T"] for z in tr]) - tgt; D = np.array([z["du"] for z in tr]); inb = abs(E) <= sc["wg"]; settle = next((k * dt for k in range(ticks) if inb[k:].all()), None)
        out[name] = dict(trace=tr, metrics=dict(gauge_rms_um=float((E ** 2).mean() ** .5), gauge_p95_um=float(np.quantile(abs(E), .95)), temp_rms_C=float((TT ** 2).mean() ** .5), outside_temp_band_s=float((abs(TT) > sc["wt"]).sum() * dt), off_gauge_s=float((~inb).sum() * dt), settling_s=settle, gap_travel_um=float(abs(D[:, 0]).sum()), cooling_travel=float(abs(D[:, 1]).sum()), fallbacks=fb, constraint_violations=int(sum(not z["feasible"] for z in tr)), reasons=reasons,
                         solver_ms=dict(p50=float(np.quantile(ms, .5)), p95=float(np.quantile(ms, .95)), p99=float(np.quantile(ms, .99)), max=float(max(ms))) if ms else None))
    m = linear_model(FinalStand(dict(r, hybrid=False), stiffness), dt)
    return dict(scenario=scenario, controllers=out, model={k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in m.items()}, settings=dict(Np=Np, Nm=Nm, dt=dt, delay=delay, seed=seed, Q=list(q), R=list(rr), gauge_scale=sc["wg"], temp_scale=sc["wt"], target_C=tgt), simulation_only=True, label="SIMULATED: plant is a perturbed nonlinear model, not a mill")

def plant_check(mdl, u, r):
    y = mdl["y0"] + mdl["C"] @ (u - np.array([0, 1.0])); return "forecast leaves the validated gauge range" if abs(y[0]) > 350 else None
