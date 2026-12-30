"""Section 8.2 finite-control-set receding horizon demonstration on the final stand. Simulation only; there is no output path."""
from __future__ import annotations
import itertools, math
from . import physics as ph
from .recipe import build
from .stages import RollingPass
from .twin import EFFICIENCY

SC = dict(hot=dict(gap=.025, wg=12.0, wt=10.0, bias=60.0, target=640.0), cold=dict(gap=.00625, wg=3.0, wt=2.5, bias=15.0, target=39.0))
PLANS = [((a, b), (c, d)) for a, b, c, d in itertools.product((0, -1, 1), repeat=4)]     # zero move first: stable tie-breaking
N_PRED, N_MOVE = 4, 2

class FinalStand:
    def __init__(self, r, stiffness):
        tw = build(r); res = tw.run(); P = [x for x in res["history"] if x["kind"] == "pass"]; self.r, self.mat, self.M = r, tw.material, stiffness; self.p0 = tw.sequence.passes[-1]; self.T = P[-1]["T_in"]; self.eps = 0.0 if tw.material.softens else P[-1]["cum_strain"] - P[-1]["strain"]
        self.h0, self.F0, self.v0 = self.p0.h_out, None, self.p0.speed; self.valid_reason = None; self.model = None
        if r["hybrid"]:
            from .learning import active_model; self.model = active_model()
        self.cache = {}; self.F0 = self.load(self.h0)["force"]
    def load(self, h):
        p = self.p0; q = RollingPass(p.h_in, h, p.width, p.roll_radius, self.v0 * self.h0 / h, p.friction, p.back_tension, p.front_tension, p.roll_temp, p.contact_htc); c = 0.0; ok = True
        if self.model: m = self.model.predict(self.mat, q, self.T); c, ok = m["delta"], m["valid"]
        f = ph.rolling_force(self.mat, q, self.T, self.eps, c); f["ml_valid"] = ok; f["pass"] = q; return f
    def solve(self, zg, zc, d):
        key = (round(zg, 9), round(zc, 9), round(d, 9))
        if key in self.cache: return self.cache[key]
        H = self.p0.h_in; g = lambda h: h - self.h0 - zg - d - (self.load(h)["force"] - self.F0) / self.M; lo, hi = max(.6 * self.h0, .3 * H), .995 * H; a = g(lo); bad = None
        if a * g(hi) > 0: out = dict(ok=False, reason="no physical gauge root")
        else:
            for _ in range(40):
                m = (lo + hi) / 2; c = g(m)
                if a * c <= 0: hi = m
                else: lo, a = m, c
            h = (lo + hi) / 2; f = self.load(h); th = ph.thermal_update(self.mat, f["pass"], self.T, f["flow_stress"], f["strain"], f["contact_time"]); T = ph.cooling_update(th["T_out"], h, self.r["cool_htc"] * zc, self.r["cool_time"], 25.0, self.mat.rho, self.mat.cp); pw = f["power"] / 1e3; rs = abs(g(h))
            for cond, why in ((f["force"] > self.r["limit_MN"], "force limit"), (pw > self.r["limit_MW"], "power limit"), (not f["bite_ok"], "bite limit"), (not f["pressure_ok"], "negative pressure"), (th["T_out"] >= min(1500, self.mat.melt_point), "temperature domain"), (not f["ml_valid"], "hybrid correction outside its domain"), (rs > 1e-6, "gauge residual"), (abs(h / self.h0 - 1) > .35, "gauge range")):
                if cond: bad = why; break
            out = dict(ok=bad is None, reason=bad, h=h, T=T, force=f["force"], power_MW=pw, residual=rs, speed=f["pass"].speed, energy=f["power"] / EFFICIENCY / (3.6 * self.mat.rho * self.p0.width * h * 1e-6 * f["pass"].speed))
        self.cache[key] = out; return out

def run_mpc(r: dict, bias_um=None, target_C=None, stiffness=8.0, ticks=8) -> dict:
    s = SC[r["mode"]]; bias = s["bias"] if bias_um is None else bias_um; tgt = s["target"] if target_C is None else target_C; d = bias * 1e-3; st = FinalStand(r, stiffness); base = st.solve(0.0, 1.0, d)
    meta = dict(horizons=dict(prediction=N_PRED, move=N_MOVE, candidates=len(PLANS)), scales=s, target=dict(gauge_mm=st.h0, temp_C=tgt), bias_um=bias, stiffness=stiffness, note="Known-bias demonstration. Omits sensor transport, real actuator dynamics and plant qualification.", simulation_only=True)
    if not base["ok"] and base.get("h") is None: return dict(meta, status="NO_PROPOSAL", reasons=[base["reason"]], baseline=None, first_move=None, trace=[], horizon=None)
    zg, zc, ug, uc = 0.0, 1.0, 0.0, 1.0; trace = []; first = None; hz = None
    def cost(o, term): return ((o["h"] - st.h0) * 1e3 / s["wg"]) ** 2 * (2 if term else 1) + ((o["T"] - tgt) / s["wt"]) ** 2 * (2 if term else 1)
    for k in range(ticks):
        best = None; why = {}
        for plan in PLANS:
            g, c, a, b = ug, uc, zg, zc; J = 0.0; seq = []; ok = True
            for j in range(N_PRED):
                if j < N_MOVE:
                    dg, dc = plan[j]; g += dg * s["gap"]; c += dc * .08; J += .08 * (dg * dg + dc * dc)
                    if abs(g) > 6 * s["gap"] + 1e-9 or not .6 - 1e-9 <= c <= 1.4 + 1e-9: ok = False; why["actuator range"] = 1; break
                a += .65 * (g - a); b += .55 * (c - b); o = st.solve(a, b, d)
                if not o["ok"]: ok = False; why[o["reason"]] = 1; break
                J += cost(o, j == N_PRED - 1); seq.append(dict(h=o["h"], T=o["T"], force=o["force"], gap_um=a * 1e3, cooling=b))
            if ok and (best is None or J < best[0] - 1e-12): best = (J, plan, seq)
        if best is None: return dict(meta, status="NO_PROPOSAL", reasons=sorted(why) or ["infeasible"], baseline=base, first_move=None, trace=trace, horizon=None)
        J, plan, seq = best; dg, dc = plan[0]; ug += dg * s["gap"]; uc += dc * .08; zg += .65 * (ug - zg); zc += .55 * (uc - zc); o = st.solve(zg, zc, d)
        mv = dict(gap_um=dg * s["gap"] * 1e3, cooling_ratio=dc * .08); trace.append(dict(tick=k + 1, cost=J, move=mv, gap_ref_um=ug * 1e3, cooling_ref=uc, gap_um=zg * 1e3, cooling=zc, h=o["h"], h_err_um=(o["h"] - st.h0) * 1e3, T=o["T"], force=o["force"], power_MW=o["power_MW"], residual=o["residual"], baseline_err_um=(base["h"] - st.h0) * 1e3, baseline_T=base["T"]))
        if first is None: first = mv; hz = dict(optimal=seq, no_change=[dict(h=base["h"], T=base["T"])] * N_PRED, cost=J, cost_no_change=sum(cost(base, j == N_PRED - 1) for j in range(N_PRED)))
    e = trace[-1]; met = abs(e["h_err_um"]) <= s["wg"] and abs(e["T"] - tgt) <= s["wt"]
    return dict(meta, status="FEASIBLE", reasons=[] if met else ["feasible plan, but the target is not reached inside the actuator range or tick count"], target_met=met, baseline=base, first_move=first, trace=trace, horizon=hz)
