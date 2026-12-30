"""Constrained setup optimization on the reduced model, then an independent replay on the industrial branch. Local solution, never called global."""
from __future__ import annotations
import math
import numpy as np
from scipy.optimize import minimize
from .recipe import build, violations
from .route import study

W = dict(energy=1.0, time=.4, target=1.0, balance=.8, deviation=.3)

def optimize(r: dict, target_C=None, weights=None, allow_extra_stand=False, speed_range=(.7, 1.2), replay=True) -> dict:
    w = {**W, **(weights or {})}; hot = r["mode"] == "hot"; base = build(r).run(); b0 = base["summary"]; tgt = target_C if target_C is not None else (640.0 if hot else 60.0); sT = 10.0 if hot else 5.0; res = []
    def terms(rr, o, dev):
        P = [x for x in o["history"] if x["kind"] == "pass"]; u = np.array([max(x["force"] / rr["limit_MN"], x["power"] / 1e3 / rr["limit_MW"]) for x in P]); s = o["summary"]
        return dict(energy=s["energy_kWh_per_tonne"] / b0["energy_kWh_per_tonne"], time=b0["mass_rate_t_h"] / s["mass_rate_t_h"], target=min(4.0, ((s["cooled_temp_C"] - tgt) / sT) ** 2 / 4), balance=float(u.std() / u.mean()) if len(u) > 1 else 0.0, deviation=dev), u
    base_terms, ub = terms(r, base, 0.0); J0 = sum(w[k] * v for k, v in base_terms.items()); n0 = len(r["exits"])
    for n in sorted({max(1, n0 - 1), n0} | ({n0 + 1} if allow_extra_stand else set())):
        tot = math.log(r["entry"] / r["exits"][-1]); ref = np.interp(np.linspace(0, 1, n), np.linspace(0, 1, n0), -np.diff(np.log([r["entry"]] + list(r["exits"])))) if n0 > 1 else np.full(n, tot / n); ref = ref / ref.sum()
        def rec(x):
            s = np.maximum(x[:n], 1e-3); s = s / s.sum(); ex = (r["entry"] * np.exp(-np.cumsum(s) * tot)).tolist(); ex[-1] = r["exits"][-1]
            return dict(r, exits=ex, speed=r["speed"] * float(x[n]), cool_htc=r["cool_htc"] * float(x[n + 1]), hybrid=r["hybrid"], radii=None)
        def ev(x):
            rr = rec(x); o = build(rr).run(); s = x[:n] / x[:n].sum(); return rr, o, terms(rr, o, float(((s - ref) ** 2).sum() * n + (x[n] - 1) ** 2))
        f = lambda x: (lambda a: sum(w[k] * v for k, v in a[2][0].items()))(ev(x))
        def con(x):
            _, o, _ = ev(x); P = [q for q in o["history"] if q["kind"] == "pass"]; return np.array([v for q in P for v in (.97 - q["force"] / r["limit_MN"], .97 - q["power"] / 1e3 / r["limit_MW"], .95 - math.tan(math.radians(q["bite_angle_deg"])) / max(r["friction"], 1e-9))])
        try: s = minimize(f, np.concatenate([ref, [1.0, 1.0]]), method="SLSQP", bounds=[(.3 / n, 2.2 / n)] * n + [speed_range, (.3, 2.5)], constraints=[dict(type="ineq", fun=con)], options=dict(maxiter=40, ftol=1e-5)); x = s.x
        except ValueError as e: res.append(dict(passes=n, feasible=False, reason=str(e))); continue
        rr, o, (tm, u) = ev(x); v = violations(rr, o); feas = bool(not v and con(x).min() > -1e-3); res.append(dict(passes=n, feasible=feas, J=float(f(x)), recipe=rr, terms=tm, summary=o["summary"], utilisation=u.tolist(), iterations=int(s.nit), active=[f"stand {i//3+1} {('force','power','bite')[i%3]}" for i, c in enumerate(con(x)) if c < .01], reason=None if feas else ("; ".join(sorted({q['limit'] for q in v})) or "constraint margin not met")))
    good = [q for q in res if q["feasible"]]; best = min(good, key=lambda q: q["J"]) if good else None; out = dict(target_C=tgt, weights=w, baseline=dict(J=J0, terms=base_terms, summary=b0, utilisation=ub.tolist(), violations=violations(r, base)), candidates=res, best=best, status="FEASIBLE" if best else "INFEASIBLE", note="Best verified local solution over the pass counts tried; not a global optimum. Machine limits are never relaxed.")
    if best and replay:
        i = study(best["recipe"], profiles=False); out["replay"] = dict(summary=i["summary"], warnings=i["warnings"], force=[p["force"] for p in i["passes"]], power=[p["power"] for p in i["passes"]], within_limits=bool(i["summary"]["valid"] and all(p["force"] <= r["limit_MN"] and p["power"] / 1e3 <= r["limit_MW"] and p["bite_ok"] for p in i["passes"])))
        gap = (i["summary"]["final_temp_C"] or 0) - tgt
        if abs(gap) > 3 * sT: out["replay"]["warnings"] = i["warnings"] + [f"industrial branch puts the final temperature {gap:+.0f} °C from target; retune cooling before use"]
        if not out["replay"]["within_limits"]: out["status"] = "REJECTED_BY_REPLAY"
    return out
