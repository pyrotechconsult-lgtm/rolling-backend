"""Published operating windows and energy ranges used as sanity checks. They are not targets and not acceptance limits."""
from __future__ import annotations
MAKEUP = 0.05      # share of circulating water replaced, assumption
def _w(name, v, lo, hi, unit, src, basis): return dict(name=name, value=v, lo=lo, hi=hi, unit=unit, source=src, basis=basis, inside=None if v is None else bool(lo <= v <= hi))
def windows(r, P, s, met):
    T = "indicative textbook window"
    if not P: return []
    f, v, F = r["friction"], r["speed"], s["peak_force_MN"]; red = 1 - r["exits"][-1] / r["entry"]
    if r["mode"] == "hot": return [_w("Friction coefficient", f, .25, .40, "", "S6, S12", "published range"), _w("Peak force", F, 10, 40, "MN", T, "finishing stands"), _w("Exit speed", v, 2, 20, "m/s", T, "finishing"), _w("Finishing delivery temperature", s["exit_temp_C"], 820, 920, "°C", T, "low-carbon strip"), _w("Coiling temperature", s["final_temp_C"], 500, 750, "°C", T, "grade dependent"), _w("Roll contact heat transfer", P[0]["contact_htc"] / 1e3, 15, 26, "kW/m²K", "S14", "pilot-mill range; all published values span 2 to 200")]
    return [_w("Friction coefficient", f, .02, .10, "", T, "emulsion"), _w("Total reduction", red * 100, 50, 90, "%", T, "tandem or reversing"), _w("Exit speed", v, 2, 30, "m/s", T, "tandem")]
def plant_energy(U, T):
    """U: solved unit rows. Energy per tonne through each step, final energy basis."""
    out = []; g = lambda ks: [u for u in U if u["type"] in ks]; e = lambda L: sum(u["fuel_GJ_h"] + u["electricity_kWh_h"] * .0036 for u in L); eu, lb = "S16", "S17"; plate = bool(g({"plate_mill"}))
    L = g({"reheating_furnace"}); hotc = bool(L) and max(u["T_in"] or 25 for u in L) > 200; mark = lambda d: dict(d, inside=None, basis=d["basis"] + ". Not comparable here: slabs are charged hot") if hotc else d
    if L: t = sum(u["t_out"] for u in L); lo, hi = (1.4, 2.0) if plate else (1.2, 1.5); out += [_w("Reheating, " + ("heavy plate" if plate else "hot-rolled coil"), e(L) / t, lo, hi, "GJ/t", eu, "yearly average, heat and electricity"), _w("Metal lost to furnace scale", sum(u["kpi"]["scale_loss_pct"] * u["t_out"] for u in L) / t, 1, 2, "%", "S11", "reheating only")]
    L = g({"batch_annealing", "continuous_annealing"})
    if L: out.append(_w("Annealing after cold rolling", e(L) / sum(u["t_out"] for u in L), .6, 1.2, "GJ/t", eu, "yearly average"))
    L = g({"galvanizing_line"})
    if L: out.append(_w("Heating before hot-dip coating", sum(u["fuel_GJ_h"] for u in L) / sum(u["t_in"] for u in L), .7, 1.1, "GJ/t", eu, "yearly average"))
    for a, n, hi in (("Hot rolling", "Fresh water, hot rolling", 5), ("Cold rolling", "Fresh water, cold rolling", 10)):
        L = [u for u in U if u["area"] == a]
        if L: out.append(_w(n, sum(u["water_m3_h"] for u in L) * MAKEUP / max(u["t_in"] for u in L), .5, hi, "m³/t", eu, f"make-up taken as {MAKEUP*100:.0f} % of circulation"))
    L = [u for u in U if u["area"] == "Hot rolling"]
    if L and g({"reheating_furnace"}) and not plate: out.append(dict(_w("Hot strip mill, final energy", e(L) / max(u["t_in"] for u in L), 1.55, 3.0, "GJ/t", lb, "1.55 is best practice, cold charging; upper mark is only a display limit"), best=1.55))
    out = [mark(b) if b["name"].startswith(("Reheating", "Hot strip mill")) else b for b in out]
    L = g({"pickling_line", "tandem_cold_mill", "reversing_cold_mill"})
    if L: out.append(dict(_w("Pickling and cold rolling, electricity", sum(u["electricity_kWh_h"] for u in L) / max(u["t_in"] for u in L), 87, 180, "kWh/t", lb, "87 is best practice; upper mark is only a display limit"), best=87))
    return out
