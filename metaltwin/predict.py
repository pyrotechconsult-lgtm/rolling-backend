"""Prediction mode (gap in, gauge and force out) and Monte Carlo uncertainty with dominant causes."""
from __future__ import annotations
import numpy as np
from . import physics as ph
from .mechanics import solve_gap
from .recipe import build
from .stages import RollingPass, CoolingSection, ProcessSequence
from .twin import DigitalTwin

def setup_gaps(r, modulus): return [p["h_out"] - p["force"] / modulus for p in build(r).run()["history"] if p["kind"] == "pass"]

def predict(r, gaps=None, modulus=5.5, entry_error_mm=0.0, temp_error_C=0.0, hardness=1.0):
    """gaps are zeroed loaded-reference gaps [mm]; negative values mean stands pressed below face contact."""
    tw = build(r); m = tw.material.with_(K=tw.material.K * hardness); gaps = gaps or setup_gaps(r, modulus); P = tw.sequence.passes
    if len(gaps) != len(P): raise ValueError("gaps must have one value per pass")
    H = P[0].h_in + entry_error_mm; T = tw.initial_temp + temp_error_C; eps = 0.0; out = []; st = tw.sequence.stages; i = 0
    vol = P[-1].speed * P[-1].h_out
    for s in st:
        if isinstance(s, CoolingSection): T = ph.cooling_update(T, H, s.htc, s.seconds, s.coolant, m.rho, m.cp); continue
        mk = lambda h: RollingPass(H, h, s.width, s.roll_radius, vol / h, s.friction, s.back_tension, s.front_tension, s.roll_temp, s.contact_htc); f = lambda h: ph.rolling_force(m, mk(h), T, 0 if m.softens else eps)["force"]; q = solve_gap(f, gaps[i], modulus, H)
        if not q["ok"]: return dict(status="NO_PREDICTION", reason=f"pass {i+1}: {q['reason']}", passes=out)
        h = q["h"]; z = ph.rolling_force(m, mk(h), T, 0 if m.softens else eps); th = ph.thermal_update(m, mk(h), T, z["flow_stress"], z["strain"], z["contact_time"]); out.append(dict(pass_no=i + 1, gap=gaps[i], h_scheduled=s.h_out, h_predicted=h, error_um=(h - s.h_out) * 1e3, force=z["force"], T_out=th["T_out"], residual_mm=q["residual"], iterations=q["iterations"])); eps += z["strain"]; T = th["T_out"]; H = h; i += 1
    return dict(status="OK", passes=out, final_temp_C=T, modulus=modulus, gauge_basis="predicted from gap")

SRC = dict(strength=.05, friction=.10, entry_temperature=None, heat_transfer=.15, heat_fraction=.05)
def uncertainty(r, n=300, seed=4):
    g = np.random.default_rng(seed); base = build(r); sT = 12.0 if r["mode"] == "hot" else 4.0; keys = list(SRC)
    def one(z):
        m = base.material; m = m.with_(K=m.K * (1 + .05 * z[0]), beta=min(1.0, m.beta * (1 + .05 * z[4]))); st = [RollingPass(s.h_in, s.h_out, s.width, s.roll_radius, s.speed, min(1.0, s.friction * max(.1, 1 + .1 * z[1])), s.back_tension, s.front_tension, s.roll_temp, s.contact_htc * max(.2, 1 + .15 * z[3])) if isinstance(s, RollingPass) else CoolingSection(s.seconds, s.htc * max(.2, 1 + .15 * z[3]), s.coolant) for s in base.sequence.stages]
        o = DigitalTwin(m, ProcessSequence(tuple(st)), r["temp"] + sT * z[2], r["grid"]).run(); P = [p for p in o["history"] if p["kind"] == "pass"]; return [p["force"] for p in P], [p["T_out"] for p in P], [o["summary"]["peak_force_MN"], o["summary"]["cooled_temp_C"], o["summary"]["energy_kWh_per_tonne"]]
    Z = np.clip(g.normal(size=(n, 5)), -3, 3); R = [one(z) for z in Z]; F, T, S = (np.array([q[i] for q in R]) for i in range(3)); b = one(np.zeros(5)); eff = {}
    for j, nm in enumerate(("peak_force_MN", "cooled_temp_C", "energy_kWh_per_tonne")): eff[nm] = sorted(({"cause": k, "effect_1sd": one(np.eye(5)[i])[2][j] - b[2][j]} for i, k in enumerate(keys)), key=lambda d: -abs(d["effect_1sd"]))
    q = lambda A: dict(p05=np.quantile(A, .05, 0).tolist(), p50=np.quantile(A, .5, 0).tolist(), p95=np.quantile(A, .95, 0).tolist())
    return dict(n=n, seed=seed, force=q(F), T_out=q(T), summary=dict(zip(("peak_force_MN", "cooled_temp_C", "energy_kWh_per_tonne"), ({k: v[i] for k, v in q(S).items()} for i in range(3)))), causes=eff, inputs=dict(strength="5 %", friction="10 %", entry_temperature=f"{sT} degC", heat_transfer="15 %", heat_fraction="5 %"), note="Assumed 1-sd inputs, independent normal, clipped at 3 sd; replace with measured spreads")
