"""Configurable plant flowsheet. Any DAG of unit processes from hot metal, scrap or slab to finished flat product.

Every unit returns explicit element inputs and outputs; closure is computed afterwards from those numbers, not assumed.
Rolling, furnace, cooling, pickling and annealing units call the physics modules. Steelmaking and coating units are
balance-level blocks (stoichiometry and enthalpy, no bath kinetics). All defaults and prices are placeholders to be replaced.
"""
from __future__ import annotations
import copy, math
import numpy as np
from . import oxidation as ox, metallurgy as me, physics as ph
from .furnace import reheat, FUELS
from .materials import load_material
from .recipe import auto_schedule, bite_draft, build
from .thermal import enthalpy, T_of_h

MW = ox.M; EL = ["Fe", "C", "Mn", "Si", "P", "S", "Al", "N", "O", "Cr", "Ni", "Cu", "Nb", "Ti", "Ca", "Zn", "Sn", "Cl", "H"]
PRICES = dict(electricity_per_kWh=.09, fuel_per_GJ=9.0, hot_metal_per_t=380.0, scrap_per_t=340.0, slab_per_t=500.0, coil_per_t=580.0, alloy_per_t=1400.0, zinc_per_t=2800.0, tin_per_t=28000.0, acid_per_t=140.0, lime_per_t=120.0, oxygen_per_t=70.0, water_per_m3=.35, byproduct_credit_per_t=150.0, co2_per_t=0.0)
EMBODIED = dict(hot_metal=1450.0, scrap=20.0, slab=1900.0, coil=2050.0, alloy=3000.0, zinc=2900.0, tin=9000.0, lime=1000.0, acid=700.0, oxygen=0.0)   # kg CO2/t, placeholders
P_ = lambda d, lo, hi, u, label: dict(default=d, min=lo, max=hi, unit=u, label=label)
COMMON = dict(availability=P_(.88, .1, 1, "-", "Availability"), parallel=P_(1, 1, 8, "-", "Parallel lines"), buffer_t=P_(3000, 0, 200000, "t", "Buffer after unit"), fixed_cost=P_(8, 0, 500, "/t", "Conversion cost, fixed"))
LIB, FN = {}, {}
def unit(t, label, area, basis, **params):
    def deco(f): LIB[t] = dict(label=label, area=area, basis=basis, params={**params, **COMMON}); FN[t] = f; return f
    return deco

class S:      # material stream, t/h by element
    def __init__(s, m, T, h=0.0, w=0.0, form="liquid", **st): s.m, s.T, s.h, s.w, s.form, s.st = dict(m), T, h, w, form, st
    @property
    def t(s): return sum(s.m.values())
    def cp(s): return copy.deepcopy(s)
    def scale(s, f): q = s.cp(); q.m = {k: v * f for k, v in s.m.items()}; return q
def steel(tph, chem): m = {k: tph * v / 100 for k, v in chem.items()}; m["Fe"] = tph - sum(m.values()); return m
class R:      # result builder
    def __init__(r): r.add, r.by, r.elec, r.fuel, r.water, r.co2, r.emb, r.cost, r.cap, r.kpi, r.warn, r.heat, r.trace = {}, {}, 0.0, {}, 0.0, 0.0, 0.0, 0.0, None, {}, [], {}, []
    def inp(r, name, m, price=0.0, emb=0.0): r.add[name] = m; t = sum(m.values()); r.cost += t * price; r.emb += t * emb
    def out(r, name, m): 
        d = r.by.setdefault(name, {})
        for k, v in m.items(): d[k] = d.get(k, 0) + v
def take(s, frac):  # proportional loss
    l = {k: v * frac for k, v in s.m.items()}; s.m = {k: v - l[k] for k, v in s.m.items()}; return l
def oxide_fe(kg_fe_t, s, r, name="scale"):
    fe = s.t * kg_fe_t / 1000; fe = min(fe, s.m["Fe"]); o = fe * (1 / ox.FE_IN_FEO - 1); s.m["Fe"] -= fe; r.inp("oxygen from air/water", {"O": o}); r.out(name, {"Fe": fe, "O": o})
def hm(s): return float(enthalpy(min(s.T, 1500))) / 1e6 + (.27 if s.form == "liquid" else 0)     # GJ/t
def area_m2_t(h, w, rho=7850): return 2 / (rho * h * 1e-3) * 1000          # both faces

# ------------------------------------------------------------------ sources
@unit("hot_metal", "Blast furnace hot metal", "Ironmaking", "balance", C=P_(4.5, 3, 5, "%", "Carbon"), Si=P_(.5, .1, 1.5, "%", "Silicon"), Mn=P_(.3, .1, 1, "%", "Manganese"), P=P_(.09, .02, .3, "%", "Phosphorus"), S=P_(.03, .005, .1, "%", "Sulphur"), T=P_(1420, 1250, 1550, "degC", "Tap temperature"), capacity=P_(450, 20, 2500, "t/h", "Rated capacity"))
def _(s, p, c, r): s = S(steel(c.feed, {k: p[k] for k in ("C", "Si", "Mn", "P", "S")}), p["T"]); r.cost += s.t * c.pr["hot_metal_per_t"]; r.emb += s.t * EMBODIED["hot_metal"]; r.cap = p["capacity"]; return s
@unit("scrap_dri", "Scrap and DRI yard", "Ironmaking", "balance", C=P_(.25, .02, 3, "%", "Mean carbon"), Cu=P_(.12, 0, .6, "%", "Tramp copper"), P=P_(.025, .005, .1, "%", "Phosphorus"), S=P_(.03, .005, .1, "%", "Sulphur"), capacity=P_(300, 20, 1500, "t/h", "Handling capacity"))
def _(s, p, c, r): s = S(steel(c.feed, {"C": p["C"], "Si": .2, "Mn": .5, "P": p["P"], "S": p["S"], "Cu": p["Cu"]}), 25, form="solid"); r.cost += s.t * c.pr["scrap_per_t"]; r.emb += s.t * EMBODIED["scrap"]; r.cap = p["capacity"]; return s
@unit("slab_yard", "Slab yard", "Slab supply", "balance", thickness=P_(230, 50, 350, "mm", "Slab thickness"), length=P_(10, 4, 14, "m", "Slab length"), T=P_(25, 20, 900, "degC", "Charging temperature"), capacity=P_(600, 20, 2500, "t/h", "Handling capacity"))
def _(s, p, c, r):
    r.cap = p["capacity"]
    if s is None: s = S(steel(c.feed, c.chem), p["T"], p["thickness"], c.width, "slab", length=p["length"]); r.cost += s.t * c.pr["slab_per_t"]; r.emb += s.t * EMBODIED["slab"]
    else: s.st["length"] = p["length"]; r.heat["cooling in yard"] = -(hm(s)); s.T = min(s.T, p["T"]); r.heat["cooling in yard"] += hm(s)
    return s
@unit("coil_yard", "Purchased hot coil", "Slab supply", "balance", thickness=P_(2.4, 1.2, 12, "mm", "Coil thickness"), scale=P_(8, 1, 25, "um", "Scale thickness"), capacity=P_(400, 10, 2500, "t/h", "Handling capacity"))
def _(s, p, c, r):
    r.cap = p["capacity"]
    if s is None: s = S(steel(c.feed, c.chem), 25, p["thickness"], c.width, "coil", scale=p["scale"]); r.cost += s.t * c.pr["coil_per_t"]; r.emb += s.t * EMBODIED["coil"]
    s.T = 25; return s
# ------------------------------------------------------------------ steelmaking (stoichiometric balances)
def refine(s, r, end, fe_loss, lime_basicity, co2_frac=.12):
    o = 0; slag = {}; gas = {}
    for e, val, prod in (("C", 1 + co2_frac, gas), ("Si", 2, slag), ("Mn", 1, slag), ("P", 2.5, slag), ("Al", 1.5, slag)):
        rem = max(0.0, s.m.get(e, 0) - end.get(e, 0) / 100 * s.t); s.m[e] = s.m.get(e, 0) - rem; ox_ = rem * val * MW["O"] / MW[e]; prod[e] = prod.get(e, 0) + rem; prod["O"] = prod.get("O", 0) + ox_; o += ox_
    fe = s.m["Fe"] * fe_loss; s.m["Fe"] -= fe; slag["Fe"] = fe; q = fe * MW["O"] / MW["Fe"]; slag["O"] = slag.get("O", 0) + q; o += q
    sio2 = slag.get("Si", 0) * 60.08 / 28.086; cao = lime_basicity * max(sio2, .004 * s.t); ca = cao * MW["Ca"] / 56.077; r.inp("lime", {"Ca": ca, "O": cao - ca}, r.pr["lime_per_t"], EMBODIED["lime"]); slag["Ca"] = ca; slag["O"] += cao - ca
    ds = max(0.0, s.m.get("S", 0) * .35); s.m["S"] = s.m.get("S", 0) - ds; slag["S"] = ds
    r.inp("oxygen", {"O": o}, r.pr["oxygen_per_t"]); r.out("slag", slag); r.out("off-gas", gas); r.co2 += gas.get("C", 0) * 1000 * 44.01 / 12.011      # t C/h -> kg CO2/h after full combustion
    q = {"C": 10.1, "Si": 31.0, "Mn": 7.0, "P": 24.0}; return sum((gas if k == "C" else slag).get(k, 0) * v for k, v in q.items()) + fe * 4.8        # GJ/h, order-of-magnitude oxidation heats
@unit("bof", "Basic oxygen furnace", "Steelmaking", "balance", scrap_ratio=P_(.18, 0, .35, "-", "Scrap share of charge"), end_C=P_(.045, .02, .2, "%", "End carbon"), end_P=P_(.012, .004, .03, "%", "End phosphorus"), fe_loss=P_(.014, .005, .04, "-", "Iron to slag"), heat_size=P_(180, 30, 400, "t", "Heat size"), tap_to_tap=P_(38, 25, 70, "min", "Tap to tap"), elec=P_(25, 5, 60, "kWh/t", "Electricity"))
def _(s, p, c, r):
    x = s.t * p["scrap_ratio"] / (1 - p["scrap_ratio"]); sc = steel(x, {"C": .15, "Mn": .5, "Si": .2, "P": .02, "S": .02, "Cu": .08}); r.inp("scrap", sc, c.pr["scrap_per_t"], EMBODIED["scrap"]); h0 = s.t * hm(s)
    for k, v in sc.items(): s.m[k] = s.m.get(k, 0) + v
    s.T = 1650; q = refine(s, r, {"C": p["end_C"], "Si": .005, "Mn": .1, "P": p["end_P"], "Al": 0}, p["fe_loss"], 3.2); s.form = "liquid"; r.heat["reactions"] = q / s.t; r.heat["charge sensible"] = h0 / s.t; r.elec = p["elec"] * s.t; r.cap = p["heat_size"] / p["tap_to_tap"] * 60
    r.heat["slag, gas and shell"] = -(r.heat["reactions"] + r.heat["charge sensible"] - hm(s)); return s
@unit("eaf", "Electric arc furnace", "Steelmaking", "balance", elec=P_(410, 250, 700, "kWh/t", "Electricity"), end_C=P_(.05, .02, .3, "%", "End carbon"), fe_loss=P_(.03, .01, .08, "-", "Iron to slag"), carbon=P_(8, 0, 25, "kg/t", "Injected carbon"), heat_size=P_(150, 20, 350, "t", "Heat size"), tap_to_tap=P_(48, 30, 90, "min", "Tap to tap"))
def _(s, p, c, r):
    cb = p["carbon"] / 1000 * s.t; r.inp("injected carbon", {"C": cb}, 250, 300); s.m["C"] = s.m.get("C", 0) + cb; s.T = 1640; s.form = "liquid"; q = refine(s, r, {"C": p["end_C"], "Si": .01, "Mn": .1, "P": .012, "Al": 0}, p["fe_loss"], 2.4, .25); r.elec = p["elec"] * s.t; r.cap = p["heat_size"] / p["tap_to_tap"] * 60; r.heat.update(electric=p["elec"] * .0036, reactions=q / s.t); r.heat["slag, gas and shell"] = -(p["elec"] * .0036 + q / s.t - hm(s)); return s
@unit("ladle_furnace", "Ladle furnace and alloying", "Steelmaking", "balance", elec=P_(38, 10, 120, "kWh/t", "Electricity"), heat_size=P_(180, 20, 400, "t", "Heat size"), cycle=P_(38, 20, 90, "min", "Cycle"))
def _(s, p, c, r):
    tot = s.t; al, sl = {}, {}
    for k in set(c.chem) | {e for e in s.m if e not in ("Fe", "O")}:
        d = c.chem.get(k, 0) / 100 * tot - s.m.get(k, 0)
        if d > 0: al[k] = d; s.m[k] = s.m.get(k, 0) + d
        elif k in ("S", "P", "C", "N", "Al", "Si", "Mn"): sl[k] = -d; s.m[k] = s.m.get(k, 0) + d
    r.inp("alloys", al, c.pr["alloy_per_t"], EMBODIED["alloy"]); r.out("slag", sl); r.elec = p["elec"] * s.t; s.T = 1580; r.cap = p["heat_size"] / p["cycle"] * 60
    if s.m.get("Cu", 0) / s.t > .002: r.warn.append("residual copper above 0.20 %: hot-shortness risk")
    return s
def cast(s, p, r, h, form):
    r.out("cast crops and scrap", take(s, 1 - p["yield_"])); oxide_fe(p["scale"], s, r); s.h, s.w, s.form = h, r.width, form; r.cap = p["strands"] * h * 1e-3 * r.width * 1e-3 * p["speed"] * 60 * 7.4; r.water = p["water"] * s.t; r.elec = 12 * s.t; q = hm(s); s.T = p["T"]; r.heat["mould, sprays, radiation"] = hm(s) - q; s.st["length"] = p.get("length", 10)
@unit("slab_caster", "Continuous slab caster", "Casting", "balance", thickness=P_(230, 150, 320, "mm", "Slab thickness"), speed=P_(1.3, .5, 2.5, "m/min", "Casting speed"), strands=P_(2, 1, 4, "-", "Strands"), length=P_(10, 5, 14, "m", "Cut length"), T=P_(850, 500, 1000, "degC", "Cut-off mean temperature"), yield_=P_(.978, .9, 1, "-", "Yield"), scale=P_(3, 0, 15, "kg Fe/t", "Scale loss"), water=P_(2.5, .5, 8, "m3/t", "Circulating water"))
def _(s, p, c, r): cast(s, p, r, p["thickness"], "slab"); return s
@unit("thin_slab_caster", "Thin slab caster", "Casting", "balance", thickness=P_(60, 40, 120, "mm", "Slab thickness"), speed=P_(5.0, 2, 8, "m/min", "Casting speed"), strands=P_(2, 1, 3, "-", "Strands"), length=P_(38, 10, 60, "m", "Cut length"), T=P_(980, 800, 1100, "degC", "Exit mean temperature"), yield_=P_(.985, .9, 1, "-", "Yield"), scale=P_(2, 0, 15, "kg Fe/t", "Scale loss"), water=P_(3, .5, 8, "m3/t", "Circulating water"))
def _(s, p, c, r): cast(s, p, r, p["thickness"], "slab"); return s
# ------------------------------------------------------------------ hot rolling
ZN = {"z1": P_(1000, 700, 1350, "degC", "Preheat zone gas"), "z2": P_(1200, 800, 1380, "degC", "Heating zone 1 gas"), "z3": P_(1290, 900, 1400, "degC", "Heating zone 2 gas"), "z4": P_(1260, 900, 1350, "degC", "Soak zone gas")}
def heat_unit(s, p, c, r, fuel):
    n = p["parallel"]; q = reheat(s.h, s.w, s.st.get("length", 10), max(s.t / n, 1.0), s.T, (p["z1"], p["z2"], p["z3"], p["z4"]), p["length"], p["width"], fuel, p["excess_air"], p["air_preheat"], skid_loss=p["skid_loss"], scale_anchor=p["scale_anchor"], si=c.chem.get("Si", 0)); a = hm(s); oxide_fe(q["fe_loss_kg_t"], s, r); s.T = q["T_drop"]; r.fuel[fuel] = q["energy_GJ_t"] * s.t; r.co2 += q["co2_kg_t"] * s.t; r.elec = 9 * s.t; r.cap = p["rated"]
    r.heat.update(fuel=q["energy_GJ_t"], air_preheat=q["heat"]["air_preheat"], wall=-q["heat"]["wall"], openings=-q["heat"]["openings"], skids=-q["heat"]["skids"], flue=-q["heat"]["flue"]); r.warn += q["warnings"]
    if s.T < 1100: r.warn.append(f"discharge mean {s.T:.0f} degC is low for hot rolling")
    r.kpi.update(discharge_C=s.T, residence_min=q["residence_min"], scale_um=q["scale_um"], carbon_diffusion_um=q["decarb_um"], efficiency=q["efficiency"], shell_C=q["shell_temp"], scale_loss_pct=q["scale_loss_pct"], fayalite_min=q["fayalite_min"]); s.st["scale"] = q["scale_um"]; r.trace = q["path"]; r.profile = q["profile"]; return s
@unit("reheating_furnace", "Walking-beam reheating furnace", "Hot rolling", "physics", length=P_(42, 15, 70, "m", "Effective length"), width=P_(12, 5, 16, "m", "Inside width"), rated=P_(280, 20, 600, "t/h", "Rated output, each"), fuel=dict(default="natural_gas", options=sorted(FUELS), unit="", label="Fuel"), excess_air=P_(.10, 0, .6, "-", "Excess air"), air_preheat=P_(450, 25, 650, "degC", "Air preheat"), skid_loss=P_(.12, 0, .3, "-", "Skid cooling, share of fuel"), scale_anchor=P_(ox.FURNACE_ANCHOR, .1, 5, "-", "Scale growth factor"), **ZN)
def _(s, p, c, r): return heat_unit(s, p, c, r, p["fuel"])
@unit("tunnel_furnace", "Tunnel furnace", "Hot rolling", "physics", length=P_(190, 60, 300, "m", "Length"), width=P_(3.2, 1.5, 6, "m", "Inside width"), rated=P_(200, 20, 500, "t/h", "Rated output, each"), fuel=dict(default="natural_gas", options=sorted(FUELS), unit="", label="Fuel"), excess_air=P_(.08, 0, .6, "-", "Excess air"), air_preheat=P_(400, 25, 650, "degC", "Air preheat"), skid_loss=P_(.04, 0, .3, "-", "Roller cooling, share of fuel"), scale_anchor=P_(ox.FURNACE_ANCHOR, .1, 5, "-", "Scale growth factor"), z1=P_(1120, 900, 1250, "degC", "Zone 1 gas"), z2=P_(1150, 900, 1250, "degC", "Zone 2 gas"), z3=P_(1160, 900, 1250, "degC", "Zone 3 gas"), z4=P_(1160, 900, 1250, "degC", "Zone 4 gas"))
def _(s, p, c, r):
    L = s.st.get("length", 38); q = s.cp(); w = s.w; q.w, q.st["length"] = L * 1000, w / 1000      # strand travels lengthwise
    q = heat_unit(q, p, c, r, p["fuel"]); q.w, q.st["length"] = w, L; return q
@unit("descaler", "High-pressure descaler", "Hot rolling", "physics", pressure=P_(200, 80, 400, "bar", "Water pressure"), flow=P_(320, 50, 900, "m3/h", "Water flow"), htc=P_(18000, 2000, 60000, "W/(m2.K)", "Impact HTC"), speed=P_(1.2, .2, 4, "m/s", "Strip speed"), efficiency=P_(.97, .5, 1, "-", "Scale removal"))
def _(s, p, c, r): T = ph.cooling_update(s.T, s.h, p["htc"], .12 / p["speed"], 25, 7850, 650); r.heat["descaling water"] = -(hm(s)); s.T = T; r.heat["descaling water"] += hm(s); s.st["scale"] = s.st.get("scale", 0) * (1 - p["efficiency"]); r.water = p["flow"] * min(1.0, s.t / 300); r.elec = p["flow"] / 3600 * p["pressure"] * 1e5 / .78 / 1000 * min(1.0, s.t / 300); r.cap = p["speed"] * s.h * s.w * 1e-6 * 7850 * 3.6; r.kpi["drop_C"] = -r.heat["descaling water"] / 6.5e-4; return s
def mill(s, p, c, r, ex, mode, R, speed, mu, tension, dwell, htc, limF, limP, T=None):
    rec = dict(mode=mode, entry=s.h, exits=ex, width=s.w, radius=R, speed=speed, friction=mu, temp=s.T if T is None else T, tension=tension, dwell=dwell, inter_htc=htc, cool_time=0.0, cool_htc=0.0, grid=c.grid, hybrid=False, limit_MN=limF, limit_MW=limP, material=c.mat[mode]); tw = build(rec); o = tw.run(); H = [x for x in o["history"] if x["kind"] == "pass"]; q = o["summary"]; a = hm(s)
    r.kpi.update(peak_force_MN=q["peak_force_MN"], peak_power_MW=q["peak_power_kW"] / 1e3, exit_C=q["bite_exit_temp_C"], kWh_t=q["energy_kWh_per_tonne"], passes=len(ex)); r.elec += q["energy_kWh_per_tonne"] * s.t; r.cost += .9 * s.t
    if q["peak_force_MN"] > limF: r.warn.append(f"rolling force {q['peak_force_MN']:.1f} MN exceeds the {limF:.0f} MN limit")
    if q["peak_power_kW"] / 1e3 > limP: r.warn.append(f"stand power {q['peak_power_kW']/1e3:.1f} MW exceeds the {limP:.0f} MW limit")
    r.warn += [w for w in o["warnings"]]; r.trace = [dict(t=x["pass_no"], h=x["h_out"], T=x["T_out"], force=x["force"], power=x["power"] / 1e3, speed=x["speed"], reduction=x["reduction"]) for x in H]; r.recipe = rec
    s.h, s.T = ex[-1], q["bite_exit_temp_C"]; s.st["strain"] = (s.st.get("strain", 0) if mode == "cold" else 0) + q["total_strain"]; r.heat["deformation less roll and air loss"] = hm(s) - a; return q
MP = lambda F, P, R: dict(limit_MN=P_(F, 2, 120, "MN", "Force limit"), limit_MW=P_(P, .5, 40, "MW", "Power limit per stand"), radius=P_(R, 50, 700, "mm", "Work roll radius"))
@unit("roughing_mill", "Reversing roughing mill", "Hot rolling", "physics", exit=P_(32, 15, 80, "mm", "Transfer bar thickness"), passes=P_(7, 1, 15, "-", "Passes"), speed=P_(4.0, 1, 8, "m/s", "Last pass speed"), reversal=P_(5, 1, 20, "s", "Reversal time"), secondary_scale=P_(2.0, 0, 10, "kg Fe/t", "Secondary scale loss"), **MP(50, 14, 600))
def _(s, p, c, r):
    n = int(p["passes"]); 
    if p["exit"] >= s.h: raise ValueError(f"roughing exit {p['exit']} mm must be thinner than its {s.h:.1f} mm feed")
    ex = auto_schedule(s.h, p["exit"], n, .1, .93 * bite_draft(.32, p["radius"])); L0 = s.st.get("length", 10); H = s.h; piece = s.h * s.w * L0 * 1e-9 * 7850 * 1e3 / 1e3; tt = 0
    for h in ex: tt += L0 * H / h / min(p["speed"], max(1.5, p["speed"] * h / 60 + 1.5)) + p["reversal"]
    mill(s, p, c, r, ex, "hot", p["radius"], p["speed"], .32, 0, p["reversal"], 190, p["limit_MN"], p["limit_MW"]); oxide_fe(p["secondary_scale"], s, r); s.st["length"] = L0 * H / s.h; s.form = "transfer bar"; r.cap = piece * 1e-0 / tt * 3600 / 1 ; r.water = 1.2 * s.t; r.kpi["cycle_s"] = tt; return s
@unit("transfer_table", "Transfer table and heat covers", "Hot rolling", "physics", seconds=P_(35, 5, 180, "s", "Transfer time"), cover=P_(.5, 0, 1, "-", "Heat-cover effectiveness"))
def _(s, p, c, r): a = hm(s); s.T = ph.cooling_update(s.T, s.h, 170 * (1 - .75 * p["cover"]), p["seconds"], 30, 7850, 650); r.heat["radiation and convection"] = hm(s) - a; r.elec = .6 * s.t; r.kpi["exit_C"] = s.T; return s
@unit("coilbox", "Coilbox", "Hot rolling", "physics", seconds=P_(60, 10, 300, "s", "Hold time"), effectiveness=P_(.85, 0, 1, "-", "Heat retention"))
def _(s, p, c, r): a = hm(s); s.T = ph.cooling_update(s.T, s.h, 150 * (1 - p["effectiveness"]), p["seconds"], 30, 7850, 650); r.heat["radiation and convection"] = hm(s) - a; r.elec = 1.0 * s.t; r.kpi["exit_C"] = s.T; return s
@unit("crop_shear", "Crop shear", "Hot rolling", "balance", crop=P_(.4, 0, 3, "%", "Head and tail crop"))
def _(s, p, c, r): r.out("crops", take(s, p["crop"] / 100)); r.elec = .5 * s.t; return s
@unit("finishing_mill", "Hot finishing mill", "Hot rolling", "physics", exit=P_(2.6, 1.0, 25, "mm", "Strip thickness"), stands=P_(6, 1, 8, "-", "Stands"), speed=P_(12, 1, 24, "m/s", "Exit speed"), friction=P_(.27, .1, .5, "-", "Friction"), tension=P_(8, 0, 30, "MPa", "Interstand tension"), taper=P_(.6, 0, .9, "-", "Draft taper"), gap_time=P_(25, 0, 120, "s", "Gap between bars"), aux_elec=P_(40, 0, 150, "kWh/t", "Pumps and auxiliaries, whole hot mill"), **MP(38, 14, 350))
def _(s, p, c, r):
    if p["exit"] >= s.h: raise ValueError(f"finishing exit {p['exit']} mm must be thinner than its {s.h:.1f} mm feed")
    c.hot_exit = p["exit"]; mill(s, p, c, r, auto_schedule(s.h, p["exit"], int(p["stands"]), p["taper"], .93 * bite_draft(p["friction"], p["radius"])), "hot", p["radius"], p["speed"], p["friction"], p["tension"], .6, 320, p["limit_MN"], p["limit_MW"]); L = c.coil_t * 1000 / (7850 * s.h * s.w * 1e-6); roll = L / p["speed"] / .85; r.cap = c.coil_t / (roll + p["gap_time"]) * 3600; oxide_fe(.8, s, r); s.form = "strip"; s.st["scale"] = 7.0; r.water = 6 * s.t; r.elec += p["aux_elec"] * s.t; r.kpi["rolling_time_s"] = roll; return s
@unit("steckel_mill", "Steckel mill", "Hot rolling", "physics", exit=P_(5, 2, 25, "mm", "Strip thickness"), passes=P_(7, 3, 13, "-", "Passes"), speed=P_(8, 1, 12, "m/s", "Last pass speed"), reversal=P_(14, 4, 40, "s", "Reversal and thread"), coil_furnace_GJ=P_(.12, 0, .5, "GJ/t", "Coiling-furnace fuel"), aux_elec=P_(40, 0, 120, "kWh/t", "Pumps, tables and auxiliaries"), **MP(45, 14, 400))
def _(s, p, c, r):
    ex = auto_schedule(s.h, p["exit"], int(p["passes"]), .4, .93 * bite_draft(.28, p["radius"])); L = c.coil_t * 1000 / (7850 * s.h * s.w * 1e-6); H = s.h; tt = sum(L * H / h / (p["speed"] * .7) + p["reversal"] for h in ex); mill(s, p, c, r, ex, "hot", p["radius"], p["speed"], .28, 5, p["reversal"], 60, p["limit_MN"], p["limit_MW"]); r.cap = c.coil_t / tt * 3600; oxide_fe(4, s, r); r.elec += p["aux_elec"] * s.t; r.fuel["natural_gas"] = p["coil_furnace_GJ"] * s.t; r.co2 += p["coil_furnace_GJ"] * s.t * 55; s.form = "strip"; s.st["scale"] = 9; r.water = 5 * s.t; return s
@unit("plate_mill", "Reversing plate mill", "Hot rolling", "physics", exit=P_(20, 5, 150, "mm", "Plate thickness"), passes=P_(13, 3, 25, "-", "Passes"), speed=P_(4.5, 1, 7, "m/s", "Last pass speed"), reversal=P_(6, 2, 20, "s", "Reversal time"), hold=P_(0, 0, 300, "s", "Controlled-rolling hold"), aux_elec=P_(30, 0, 120, "kWh/t", "Pumps, tables and auxiliaries"), **MP(80, 12, 550))
def _(s, p, c, r):
    if p["exit"] >= s.h: raise ValueError("plate exit must be thinner than its feed")
    L0 = s.st.get("length", 4); H = s.h; piece = H * s.w * L0 * 1e-6 * 7.85; ex = auto_schedule(H, p["exit"], int(p["passes"]), .15, .93 * bite_draft(.32, p["radius"])); tt = p["hold"] + sum(L0 * H / h / (p["speed"] * .6) + p["reversal"] for h in ex); mill(s, p, c, r, ex, "hot", p["radius"], p["speed"], .32, 0, p["reversal"], 190, p["limit_MN"], p["limit_MW"]); r.cap = piece / tt * 3600; r.elec += p["aux_elec"] * s.t; oxide_fe(4, s, r); s.form = "plate"; r.kpi["spread_note"] = "width spread is not modelled"; r.water = 4 * s.t; return s
def cool_to(s, r, T, label, c):
    a = hm(s); T = min(T, s.T); s.T = T; q = a - hm(s); r.heat[label] = -q; r.water = q * 1e3 / 4.186 / 12 * s.t; r.kpi.update(exit_C=T, water_m3_t=r.water / s.t)
@unit("runout_table", "Run-out table laminar cooling", "Hot rolling", "physics", coiling=P_(640, 150, 800, "degC", "Coiling temperature"), length=P_(110, 40, 200, "m", "Cooling length"), max_htc=P_(1800, 300, 6000, "W/(m2.K)", "Maximum mean HTC"))
def _(s, p, c, r):
    v = c.nodespeed or 12; t = p["length"] / v; T0 = s.T; need = 7850 * 650 * s.h * 1e-3 / 2 / t * math.log((T0 - 25) / max(p["coiling"] - 25, 1)) if T0 > p["coiling"] else 0
    Tc = p["coiling"] if need <= p["max_htc"] else ph.cooling_update(T0, s.h, p["max_htc"], t, 25, 7850, 650)
    if need > p["max_htc"]: r.warn.append(f"cooling length is short: coiling at {Tc:.0f} degC instead of {p['coiling']:.0f}")
    cr = (T0 - Tc) / t if t else 0; cool_to(s, r, Tc, "laminar water, radiation", c); r.elec = 5 * s.t; tr = me.Transformation(c.chem, 25, .1); T = T0; n = 200
    for i in range(n): T = T0 - (T0 - Tc) * (i + 1) / n; tr.step(T, t / n)
    k = 0
    while tr.f["austenite"] > 1e-3 and k < 3000: tr.step(Tc, 2.0); k += 1
    da = me.ferrite_grain(c.chem, 25, max(cr, .1), .1); pr = me.properties(c.chem, da, tr.f); r.kpi.update(htc_required=need, cooling_rate=cr, ferrite_um=da, YS_MPa=pr["YS"], TS_MPa=pr["TS"], ferrite=tr.f["ferrite"], pearlite=tr.f["pearlite"], bainite=tr.f["bainite"]); s.st.update(YS=pr["YS"], TS=pr["TS"]); return s
@unit("accelerated_cooling", "Accelerated plate cooling", "Hot rolling", "balance", exit=P_(450, 100, 750, "degC", "Finish cooling temperature"))
def _(s, p, c, r): cool_to(s, r, p["exit"], "water cooling", c); r.elec = 6 * s.t; return s
@unit("coiler", "Down coiler and coil cooling", "Hot rolling", "balance", loss=P_(.2, 0, 3, "%", "Off-gauge head and tail"), tertiary_scale=P_(.4, 0, 5, "kg Fe/t", "Tertiary scale loss"))
def _(s, p, c, r): r.out("off-gauge", take(s, p["loss"] / 100)); oxide_fe(p["tertiary_scale"], s, r, "retained scale"); a = hm(s); s.T = 40; r.heat["coil yard cooling"] = hm(s) - a; s.form = "coil"; r.elec = 2 * s.t; return s
@unit("leveller", "Hot leveller", "Hot rolling", "balance", elec=P_(4, 1, 20, "kWh/t", "Electricity"))
def _(s, p, c, r): r.elec = p["elec"] * s.t; return s
@unit("plate_shear", "Plate shearing line", "Hot rolling", "balance", trim=P_(7, 0, 20, "%", "Side and end trim"), capacity=P_(200, 5, 800, "t/h", "Capacity"))
def _(s, p, c, r): r.out("trim", take(s, p["trim"] / 100)); a = hm(s); s.T = 40; r.heat["cooling bed"] = hm(s) - a; r.elec = 6 * s.t; r.cap = p["capacity"]; return s
# ------------------------------------------------------------------ cold rolling and finishing
@unit("pickling_line", "Continuous pickling line", "Cold rolling", "physics", hcl=P_(150, 40, 220, "g/L", "HCl"), T=P_(82, 50, 90, "degC", "Acid temperature"), tanks=P_(90, 20, 150, "m", "Total tank length"), speed=P_(180, 20, 400, "m/min", "Process speed"), inhibitor=P_(.92, 0, .99, "-", "Inhibitor efficiency"), regeneration=P_(.97, 0, 1, "-", "Acid regeneration"), trim=P_(1.2, 0, 5, "%", "Side trim"))
def _(s, p, c, r):
    q = ox.pickling(s.st.get("scale", 8), p["hcl"], p["T"], p["tanks"], p["speed"] / 60, inhibitor=p["inhibitor"]); a = area_m2_t(s.h, s.w) * s.t; fe = (q["fe_base"]) * a / 1000; o = q["o_removed"] * a / 1000; feo = q["fe_oxide"] * a / 1000; cl = q["hcl"] * a / 1000
    r.inp("scale carried on strip", {"Fe": feo, "O": o}); hcl_h = cl * MW["H"] / (MW["H"] + MW["Cl"]); r.inp("hydrochloric acid reacted", {"Cl": cl - hcl_h, "H": hcl_h}, c.pr["acid_per_t"] * (1 - p["regeneration"]), EMBODIED["acid"] * (1 - p["regeneration"])); s.m["Fe"] -= fe; r.out("iron chloride liquor", {"Fe": feo + fe, "Cl": cl - hcl_h, "O": o, "H": hcl_h}); r.out("side trim", take(s, p["trim"] / 100)); r.fuel["natural_gas"] = .14 * s.t + 3.0 * cl * p["regeneration"]; r.co2 += r.fuel["natural_gas"] * 55; r.elec = 14 * s.t; r.water = 5 * s.t; r.cap = p["speed"] / 60 * s.h * s.w * 1e-6 * 7850 * 3.6
    if q["removed"] < .999: r.warn.append(f"under-pickling: {q['removed']*100:.0f} % of scale removed; speed limit is {q['max_speed_m_min']:.0f} m/min")
    r.kpi.update(scale_removed=q["removed"], time_required_s=q["time_required_s"], time_available_s=q["time_available_s"], max_speed_m_min=q["max_speed_m_min"], HCl_kg_t=cl / s.t * 1000); s.st["scale"] = s.st.get("scale", 8) * (1 - q["removed"]); s.T = 35; return s
@unit("tandem_cold_mill", "Tandem cold mill", "Cold rolling", "physics", exit=P_(.65, .15, 3, "mm", "Strip thickness"), stands=P_(5, 1, 6, "-", "Stands"), speed=P_(18, 1, 35, "m/s", "Exit speed"), friction=P_(.06, .02, .15, "-", "Friction"), tension=P_(85, 10, 250, "MPa", "Interstand tension"), taper=P_(.45, 0, .9, "-", "Draft taper"), utilisation=P_(.72, .2, 1, "-", "Speed utilisation"), aux_elec=P_(35, 0, 120, "kWh/t", "Pumps, reels and auxiliaries"), **MP(26, 8, 240))
def _(s, p, c, r):
    if p["exit"] >= s.h: raise ValueError(f"cold mill exit {p['exit']} mm must be thinner than its {s.h:.2f} mm feed")
    mill(s, p, c, r, auto_schedule(s.h, p["exit"], int(p["stands"]), p["taper"], .93 * bite_draft(p["friction"], p["radius"])), "cold", p["radius"], p["speed"], p["friction"], p["tension"], .5, 2400, p["limit_MN"], p["limit_MW"], 35); r.cap = p["speed"] * p["utilisation"] * s.h * s.w * 1e-6 * 7850 * 3.6; r.out("off-gauge", take(s, .006)); r.elec += p["aux_elec"] * s.t; r.water = 8 * s.t; a = hm(s); s.T = 60; r.heat["emulsion"] = hm(s) - a; s.form = "full-hard coil"; return s
@unit("reversing_cold_mill", "Reversing cold mill", "Cold rolling", "physics", exit=P_(.6, .1, 3, "mm", "Strip thickness"), passes=P_(5, 1, 9, "-", "Passes"), speed=P_(14, 1, 25, "m/s", "Last pass speed"), friction=P_(.055, .02, .15, "-", "Friction"), tension=P_(100, 10, 250, "MPa", "Reel tension"), reversal=P_(60, 10, 300, "s", "Reversal time"), aux_elec=P_(35, 0, 120, "kWh/t", "Pumps, reels and auxiliaries"), **MP(20, 7, 210))
def _(s, p, c, r):
    if p["exit"] >= s.h: raise ValueError("cold mill exit must be thinner than its feed")
    ex = auto_schedule(s.h, p["exit"], int(p["passes"]), .45, .93 * bite_draft(p["friction"], p["radius"])); H = s.h; L = c.coil_t * 1000 / (7850 * H * s.w * 1e-6); tt = sum(L * H / h / (p["speed"] * .65) + p["reversal"] for h in ex); mill(s, p, c, r, ex, "cold", p["radius"], p["speed"], p["friction"], p["tension"], 30, 60, p["limit_MN"], p["limit_MW"], 35); r.cap = c.coil_t / tt * 3600; r.out("off-gauge", take(s, .012)); r.elec += p["aux_elec"] * s.t; r.water = 6 * s.t; s.T = 50; s.form = "full-hard coil"; return s
@unit("electrolytic_cleaning", "Electrolytic cleaning line", "Cold rolling", "balance", elec=P_(22, 5, 60, "kWh/t", "Electricity"), capacity=P_(150, 5, 500, "t/h", "Capacity"))
def _(s, p, c, r): r.elec = p["elec"] * s.t; r.fuel["natural_gas"] = .08 * s.t; r.co2 += .08 * s.t * 55; r.water = .5 * s.t; r.cap = p["capacity"]; return s
def ann(s, r, c, T, sec, rate):
    q = me.anneal(s.st.get("strain", 1.0), T, sec, rate, c.chem); r.kpi.update(recrystallised=q["X"], grain_um=q["grain"], YS_MPa=q["YS"], soak_C=T); r.trace = [dict(t=a, T=b, X=x) for a, b, x in q["path"]]
    if q["X"] < .95: r.warn.append(f"recrystallisation is incomplete ({q['X']*100:.0f} %)")
    s.st["strain"] = s.st.get("strain", 0) * (1 - q["X"]); s.st["YS"] = q["YS"]
@unit("batch_annealing", "Batch annealing (H2 bell)", "Cold rolling", "physics", T=P_(690, 550, 760, "degC", "Soak temperature"), soak=P_(12, 2, 40, "h", "Soak time"), cycle=P_(42, 15, 90, "h", "Base cycle"), charge=P_(90, 20, 160, "t", "Charge per base"), bases=P_(60, 1, 200, "-", "Bases"), eff=P_(.55, .2, .8, "-", "Thermal efficiency"))
def _(s, p, c, r): ann(s, r, c, p["T"], p["soak"] * 3600, .012); u = (float(enthalpy(p["T"])) - float(enthalpy(s.T))) / 1e6; f = u / p["eff"]; r.fuel["natural_gas"] = f * s.t; r.co2 += f * s.t * 55; r.elec = 18 * s.t; r.heat.update(fuel=f, **{"strip heat then cooled": -u, "flue and base loss": -(f - u)}); r.cap = p["charge"] * p["bases"] / p["cycle"]; s.T = 60; s.form = "annealed coil"; return s
@unit("continuous_annealing", "Continuous annealing line", "Cold rolling", "physics", T=P_(790, 600, 880, "degC", "Soak temperature"), soak=P_(60, 10, 200, "s", "Soak time"), heat_rate=P_(15, 2, 100, "degC/s", "Heating rate"), speed=P_(240, 40, 500, "m/min", "Process speed"), eff=P_(.6, .2, .85, "-", "Thermal efficiency"), dew=P_(-45, -70, 20, "degC", "Dew point"), h2=P_(5, 1, 100, "%", "Hydrogen in atmosphere"))
def _(s, p, c, r):
    ann(s, r, c, p["T"], p["soak"], p["heat_rate"]); u = (float(enthalpy(p["T"])) - float(enthalpy(s.T))) / 1e6; f = u / p["eff"]; r.fuel["natural_gas"] = f * s.t; r.co2 += f * s.t * 55; r.elec = 45 * s.t; r.heat.update(fuel=f, **{"strip heat then cooled": -u, "flue and shell loss": -(f - u)}); r.cap = p["speed"] / 60 * s.h * s.w * 1e-6 * 7850 * 3.6
    pw = 611.2 * math.exp(22.46 * p["dew"] / (272.6 + p["dew"])) / 101325 if p["dew"] < 0 else 611.2 * math.exp(17.62 * p["dew"] / (243.1 + p["dew"])) / 101325; ratio = pw / (p["h2"] / 100); lim = ox.h2o_h2_limit("2Fe + O2 = 2FeO", p["T"]); r.kpi.update(pH2O_pH2=ratio, FeO_limit=lim)
    if ratio > lim: r.warn.append("annealing atmosphere is oxidizing to iron")
    s.T = 60; s.form = "annealed coil"; return s
@unit("temper_mill", "Temper mill", "Cold rolling", "balance", elongation=P_(.8, .1, 3, "%", "Elongation"), capacity=P_(200, 10, 600, "t/h", "Capacity"))
def _(s, p, c, r): s.h /= 1 + p["elongation"] / 100; r.elec = 9 * s.t; r.cap = p["capacity"]; r.out("off-gauge", take(s, .004)); r.kpi["note"] = "skin-pass contact mechanics not modelled"; return s
@unit("galvanizing_line", "Continuous galvanizing line", "Coating", "balance", coating=P_(180, 40, 600, "g/m2", "Zinc, both sides"), speed=P_(130, 20, 220, "m/min", "Process speed"), T=P_(780, 460, 880, "degC", "Anneal temperature"), eff=P_(.55, .2, .85, "-", "Thermal efficiency"), dross=P_(6, 0, 20, "%", "Zinc to dross"))
def _(s, p, c, r):
    ann(s, r, c, p["T"], 45, 15); a = area_m2_t(s.h, s.w) / 2 * s.t; zn = p["coating"] * a / 1e6; dr = zn * p["dross"] / 100; r.inp("zinc", {"Zn": zn + dr}, c.pr["zinc_per_t"], EMBODIED["zinc"]); s.m["Zn"] = s.m.get("Zn", 0) + zn; r.out("dross", {"Zn": dr}); u = (float(enthalpy(p["T"])) - float(enthalpy(s.T))) / 1e6; f = u / p["eff"]; r.fuel["natural_gas"] = f * s.t; r.co2 += f * s.t * 55; r.elec = 60 * s.t; r.cap = p["speed"] / 60 * s.h * s.w * 1e-6 * 7850 * 3.6; r.kpi["zinc_kg_t"] = zn / s.t * 1000; s.T = 40; s.form = "galvanized coil"; return s
@unit("tinning_line", "Electrolytic tinning line", "Coating", "balance", coating=P_(5.6, 1, 25, "g/m2", "Tin, both sides"), capacity=P_(50, 2, 200, "t/h", "Capacity"))
def _(s, p, c, r): a = area_m2_t(s.h, s.w) / 2 * s.t; sn = p["coating"] * a / 1e6; r.inp("tin", {"Sn": sn}, c.pr["tin_per_t"], EMBODIED["tin"]); s.m["Sn"] = s.m.get("Sn", 0) + sn; r.elec = 110 * s.t; r.cap = p["capacity"]; s.form = "tinplate"; return s
@unit("slitter", "Slitting, inspection and recoiling", "Finishing", "balance", trim=P_(1.5, 0, 8, "%", "Trim and rejects"), capacity=P_(120, 5, 500, "t/h", "Capacity"))
def _(s, p, c, r): r.out("trim", take(s, p["trim"] / 100)); r.elec = 6 * s.t; r.cap = p["capacity"]; return s
@unit("custom", "Custom unit process", "Any", "balance", yield_=P_(.99, .3, 1, "-", "Yield"), elec=P_(10, 0, 2000, "kWh/t", "Electricity"), fuel_GJ=P_(0, 0, 20, "GJ/t", "Fuel"), co2_factor=P_(55, 0, 120, "kg/GJ", "Fuel CO2 factor"), direct_co2=P_(0, 0, 3000, "kg/t", "Other direct CO2"), water=P_(0, 0, 50, "m3/t", "Water"), T_out=P_(-1, -1, 1650, "degC", "Exit temperature (-1 keeps)"), h_out=P_(0, 0, 400, "mm", "Exit thickness (0 keeps)"), capacity=P_(300, 1, 5000, "t/h", "Capacity"))
def _(s, p, c, r):
    if s is None: s = S(steel(c.feed, c.chem), 25, 230, c.width, "solid")
    r.out("losses", take(s, 1 - p["yield_"])); r.elec = p["elec"] * s.t; r.fuel["custom"] = p["fuel_GJ"] * s.t; r.co2 += (p["fuel_GJ"] * p["co2_factor"] + p["direct_co2"]) * s.t; r.water = p["water"] * s.t; r.cap = p["capacity"]
    if p["T_out"] >= 0: a = hm(s); s.T = p["T_out"]; r.heat["exchange"] = hm(s) - a
    if p["h_out"] > 0: s.h = p["h_out"]
    return s
SOURCES = {"hot_metal", "scrap_dri", "slab_yard", "coil_yard", "custom"}

# ------------------------------------------------------------------ solver
def chain(*nodes, start=None):
    out = []; prev = start
    for n in nodes:
        t, p = n if isinstance(n, tuple) else (n, {}); p = dict(p); i = p.pop("id", t); share = p.pop("share", 1.0); src = p.pop("from", prev); out.append(dict(id=i, type=t, params=p, inputs=[dict(id=src, share=share)] if src else [])); prev = i
    return out
HSM = ["reheating_furnace", "descaler", "roughing_mill", "transfer_table", "crop_shear", ("descaler", {"id": "finishing_descaler"}), "finishing_mill", "runout_table", "coiler"]
CRM = [("pickling_line", {"from": "coiler", "share": .6}), "tandem_cold_mill", ("continuous_annealing", {"share": .4}), "temper_mill", ("batch_annealing", {"from": "tandem_cold_mill", "share": .4}), ("temper_mill", {"id": "temper_mill_2"}), ("galvanizing_line", {"from": "tandem_cold_mill", "share": .2})]
TEMPLATES = {
    "hsm_crm": dict(name="Hot strip mill with cold complex", target_mtpa=2.0, nodes=chain("slab_yard", ("reheating_furnace", {"parallel": 2}), *HSM[1:], *CRM)),
    "hsm": dict(name="Conventional hot strip mill", target_mtpa=3.0, nodes=chain("slab_yard", ("reheating_furnace", {"parallel": 3}), *HSM[1:])),
    "integrated": dict(name="Integrated works, hot metal to galvanized", target_mtpa=2.4, nodes=chain("hot_metal", ("bof", {"parallel": 2}), ("ladle_furnace", {"parallel": 2}), ("slab_caster", {"speed": 1.6}), ("reheating_furnace", {"parallel": 2}), *HSM[1:], *CRM)),
    "thin_slab": dict(name="Mini-mill, EAF and thin slab", target_mtpa=1.1, nodes=chain("scrap_dri", "eaf", "ladle_furnace", "thin_slab_caster", ("tunnel_furnace", {"parallel": 2}), "descaler", ("finishing_mill", {"speed": 10}), "runout_table", "coiler")),
    "plate": dict(name="Plate mill", target_mtpa=.8, width=2500, nodes=chain(("slab_yard", {"thickness": 250, "length": 4}), ("reheating_furnace", {"parallel": 2, "rated": 140}), "descaler", "plate_mill", "accelerated_cooling", "leveller", "plate_shear")),
    "steckel": dict(name="Steckel mill", target_mtpa=.7, nodes=chain("slab_yard", "reheating_furnace", "descaler", ("roughing_mill", {"passes": 7}), "crop_shear", "steckel_mill", "runout_table", "coiler")),
    "cold_reroller": dict(name="Cold re-rolling plant", target_mtpa=.3, nodes=chain("coil_yard", ("pickling_line", {"speed": 90, "tanks": 60}), ("reversing_cold_mill", {"parallel": 2}), "electrolytic_cleaning", ("batch_annealing", {"bases": 30}), "temper_mill", "slitter")),
}
DEFAULTS = dict(target_mtpa=2.0, hours=7500.0, width=1250.0, coil_t=22.0, grade="low_carbon", grid=.4)
GRADES = {"silicon": ("hot_si", "cold_si"), "low_carbon": ("hot", "cold"), "ulc": ("hot_ulc", "cold_ulc"), "hsla": ("hot_hsla_nb", "cold_hsla"), "structural": ("hot_structural", "cold")}
def template(k): t = copy.deepcopy(TEMPLATES[k]); return {**DEFAULTS, **t, "prices": dict(PRICES)}

class Ctx: pass
def order(nodes):
    ids = [n["id"] for n in nodes]
    if len(set(ids)) != len(ids): raise ValueError("nodes must have unique ids")
    by = {n["id"]: n for n in nodes}; done, out = set(), []
    use = {}
    for n in nodes:
        if n["type"] not in LIB: raise ValueError(f"unknown unit type {n['type']!r}")
        if not n.get("inputs") and n["type"] not in SOURCES: raise ValueError(f"{n['id']} has no feed; connect it to an upstream unit")
        for q in n.get("inputs", []):
            if q["id"] not in by: raise ValueError(f"{n['id']} is fed from unknown unit {q['id']!r}")
            if not 0 < q.get("share", 1) <= 1: raise ValueError(f"{n['id']} share must be within (0, 1]")
            use[q["id"]] = use.get(q["id"], 0) + q.get("share", 1)
    for k, v in use.items():
        if v > 1 + 1e-6: raise ValueError(f"branches take {v*100:.0f} % of {k}; shares must total 100 % or less")
    while len(out) < len(nodes):
        k = len(out)
        for n in nodes:
            if n["id"] not in done and all(q["id"] in done for q in n.get("inputs", [])): out.append(n); done.add(n["id"])
        if len(out) == k: raise ValueError("the flowsheet contains a loop")
    return out, use
def params(n):
    spec = LIB[n["type"]]["params"]; p = {k: v["default"] for k, v in spec.items()}
    for k, v in (n.get("params") or {}).items():
        if k not in spec: raise ValueError(f"{n['id']}.{k} is not a parameter of {n['type']}")
        q = spec[k]
        if "options" in q:
            if v not in q["options"]: raise ValueError(f"{n['id']}.{k} must be one of {q['options']}")
        elif isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) or not q["min"] <= v <= q["max"]: raise ValueError(f"{n['id']}.{k} must be within [{q['min']}, {q['max']}] {q['unit']}, got {v}")
        p[k] = v
    return p
def mix(L):
    if len(L) == 1: return L[0], []
    a = L[0].cp(); t = sum(x.t for x in L); w = []; H = sum(float(enthalpy(min(x.T, 1500))) * x.t for x in L) / t; a.T = float(T_of_h(H)); a.m = {k: sum(x.m.get(k, 0) for x in L) for x_ in L for k in x_.m}
    if max(x.h for x in L) - min(x.h for x in L) > 1e-6: w.append("merged feeds differ in thickness; the first feed's dimensions are used")
    return a, w

def plain(o):
    return {k: plain(v) for k, v in o.items()} if isinstance(o, dict) else [plain(v) for v in o] if isinstance(o, (list, tuple)) else o.item() if isinstance(o, np.generic) else o
def simulate(cfg: dict) -> dict: return plain(_simulate(cfg))
def campaign(cfg, **k) -> dict: return plain(_campaign(cfg, **k))
def _simulate(cfg: dict) -> dict:
    cfg = {**DEFAULTS, **cfg}; 
    if not cfg["nodes"] or len(cfg["nodes"]) > 60: raise ValueError("nodes must contain 1 to 60 units")
    seq, use = order(cfg["nodes"]); P = {n["id"]: params(n) for n in seq}; c = Ctx(); c.pr = {**PRICES, **(cfg.get("prices") or {})}; c.width, c.coil_t, c.grid = cfg["width"], cfg["coil_t"], cfg["grid"]; h, cd = GRADES[cfg["grade"]]; c.mat = dict(hot=h, cold=cd); c.chem = load_material(h).chem; target = cfg["target_mtpa"] * 1e6 / cfg["hours"]; nsrc = sum(not n.get("inputs") for n in seq); feed = target * 1.08 / nsrc
    for it in range(4):
        out, res = {}, []; prod = 0.0
        for n in seq:
            p = P[n["id"]]; r = R(); r.pr, r.width = c.pr, c.width; c.feed = feed; ins = [out[q["id"]].scale(q.get("share", 1)) for q in n.get("inputs", [])]; s, w = mix(ins) if ins else (None, []); c.nodespeed = P.get("finishing_mill", {}).get("speed"); fin = s.cp() if s else None
            try: o = FN[n["type"]](s, p, c, r)
            except ValueError as e: raise ValueError(f"{n['id']}: {e}") from None
            out[n["id"]] = o; a = dict(fin.m) if fin else {}
            if not fin: r.add["purchased feed"] = dict(o.m); 
            I = {k: a.get(k, 0) + sum(m.get(k, 0) for m in r.add.values()) for k in EL}; O = {k: o.m.get(k, 0) + sum(m.get(k, 0) for m in r.by.values()) for k in EL}
            tin = fin.t if fin else o.t; cap = (r.cap or 0) * p["parallel"]; eff = cap * p["availability"] if r.cap else None; fuel = sum(r.fuel.values()); sold = 1 - use.get(n["id"], 0)
            el_h = r.elec; cost = r.cost + el_h * c.pr["electricity_per_kWh"] + fuel * c.pr["fuel_per_GJ"] + r.water * c.pr["water_per_m3"] * .05 + p["fixed_cost"] * o.t - sum(sum(m.values()) for k, m in r.by.items() if k in ("crops", "trim", "side trim", "off-gauge", "cast crops and scrap", "crops")) * c.pr["byproduct_credit_per_t"]
            co2_1, co2_2 = r.co2, el_h * c.grid; cost += (co2_1 + co2_2) / 1000 * c.pr["co2_per_t"]; prod += o.t * max(0, sold) if sold > 1e-9 else 0
            res.append(dict(id=n["id"], type=n["type"], label=LIB[n["type"]]["label"], area=LIB[n["type"]]["area"], basis=LIB[n["type"]]["basis"], inputs=n.get("inputs", []), t_in=tin, t_out=o.t, sold_tph=o.t * max(0, sold) if sold > 1e-9 else 0.0, yield_=o.t / tin if tin else 1, T_in=fin.T if fin else None, T_out=o.T, h_in=fin.h if fin else None, h_out=o.h, width=o.w, form=o.form, capacity_tph=cap or None, effective_tph=eff, utilisation=tin / eff if eff else None, electricity_kWh_h=el_h, fuel_GJ_h=fuel, water_m3_h=r.water, scope1_kg_h=co2_1, scope2_kg_h=co2_2, scope3_kg_h=r.emb, cost_per_h=cost, kpi=r.kpi, warnings=w + r.warn, heat_GJ_t=r.heat, trace=r.trace, recipe=getattr(r, "recipe", None),
                            additions={k: sum(v.values()) for k, v in r.add.items()}, byproducts={k: sum(v.values()) for k, v in r.by.items()}, byproduct_elements=r.by, elements_in=I, elements_out=O, residual_t_h=sum(I.values()) - sum(O.values()), composition={k: 100 * v / o.t for k, v in o.m.items() if v > 1e-12}, state={k: v for k, v in o.st.items()}))
        if abs(prod / target - 1) < 1e-6: break
        feed *= target / prod
    ut = [x for x in res if x["utilisation"]]; bn = max(ut, key=lambda x: x["utilisation"]) if ut else None; tot = lambda k: sum(x[k] for x in res); warn = [f"{x['label']}: {w}" for x in res for w in x["warnings"]]
    for x in ut:
        if x["utilisation"] > 1: warn.append(f"{x['label']}: demand is {x['utilisation']*100:.0f} % of effective capacity")
    src = {}; bye = {}; pr = {}
    for x in res:
        for k, m in ((k, v) for k, v in x["additions"].items()): src[k] = src.get(k, 0) + m
        for k, m in x["byproducts"].items(): bye[k] = bye.get(k, 0) + m
    ein = {k: 0.0 for k in EL}; eout = {k: 0.0 for k in EL}
    for x in res:
        o = out[x["id"]]; up = {k: sum(out[q["id"]].m.get(k, 0) * q.get("share", 1) for q in x["inputs"]) for k in EL}
        for k in EL: ein[k] += x["elements_in"][k] - up[k]; eout[k] += sum(m.get(k, 0) for m in x["byproduct_elements"].values()) + (o.m.get(k, 0) * x["sold_tph"] / o.t if o.t else 0)
        if x["sold_tph"] > 1e-9: pr[x["id"]] = dict(label=x["label"], form=o.form, t_h=x["sold_tph"], thickness=o.h, width=o.w, composition=x["composition"], YS=o.st.get("YS"))
    s = dict(target_tph=target, product_tph=prod, feed_tph=sum(x["t_out"] for x in res if not x["inputs"]), yield_=prod / max(1e-9, sum(v for k, v in src.items() if k in ("purchased feed", "scrap"))), electricity_kWh_t=tot("electricity_kWh_h") / prod, fuel_GJ_t=tot("fuel_GJ_h") / prod, water_m3_t=tot("water_m3_h") / prod, scope1_kg_t=tot("scope1_kg_h") / prod, scope2_kg_t=tot("scope2_kg_h") / prod, scope3_kg_t=tot("scope3_kg_h") / prod, cost_per_t=tot("cost_per_h") / prod,
             bottleneck=bn and bn["id"], bottleneck_label=bn and bn["label"], bottleneck_utilisation=bn and bn["utilisation"], max_mtpa=cfg["target_mtpa"] / bn["utilisation"] if bn else None, mass_residual_t_h=sum(ein.values()) - sum(eout.values()), worst_unit_residual_t_h=max(abs(x["residual_t_h"]) for x in res), element_residual_max=max(abs(ein[k] - eout[k]) for k in EL))
    from .benchmarks import plant_energy
    return dict(benchmarks=plant_energy(res, prod), config={**{k: cfg[k] for k in DEFAULTS}, "name": cfg.get("name", "Custom plant"), "nodes": cfg["nodes"], "prices": c.pr}, summary=s, units=res, inputs=src, byproducts=bye, products=pr, elements=[dict(element=k, in_t_h=ein[k], out_t_h=eout[k], residual=ein[k] - eout[k]) for k in EL if ein[k] > 1e-9], warnings=warn, label="SIMULATED plant; placeholder unit costs and embodied-carbon factors")

def _campaign(cfg, hours=72.0, dt=.1, seed=2, mtbf=30.0, mttr=1.2) -> dict:
    """Discrete-time buffer simulation: stops, starvation, blocking; cumulative weights, energy and CO2 at every step."""
    if hours / dt > 5000: raise ValueError("hours/dt must be <= 5000 steps")
    r = simulate(cfg); U = r["units"]; ix = {u["id"]: i for i, u in enumerate(U)}; n = len(U); g = np.random.default_rng(seed); P = [params(x) for x in cfg["nodes"]]; P = {x["id"]: params(x) for x in cfg["nodes"]}; rate = np.array([u["effective_tph"] / P[u["id"]]["availability"] if u["effective_tph"] else u["t_in"] * 1.6 for u in U]); nom = np.array([u["t_in"] for u in U]); rate = np.minimum(rate, nom * 1.35)
    y = np.array([u["yield_"] for u in U]); buf = np.array([P[u["id"]]["buffer_t"] * .5 for u in U]); cap = np.array([max(P[u["id"]]["buffer_t"], 1.0) for u in U]); up = np.ones(n, bool); left = g.exponential(mtbf, n); rows = []; cum = np.zeros(n); prod = E = F = C = 0.0; down = np.zeros(n); starve = np.zeros(n); block = np.zeros(n); feedc = 0.0; ev = []; ec = np.array([(u["electricity_kWh_h"]) / u["t_in"] for u in U]); fc = np.array([u["fuel_GJ_h"] / u["t_in"] for u in U]); cc = np.array([(u["scope1_kg_h"] + u["scope2_kg_h"]) / u["t_in"] for u in U]); add = np.array([u["t_out"] - u["t_in"] for u in U]); b0 = buf.sum(); byp = 0.0; addm = 0.0; N = int(hours / dt); every = max(1, N // 400); sold = np.array([u["sold_tph"] / u["t_out"] for u in U]); seq = range(n)
    for k in range(N):
        left -= dt
        for i in seq:
            if left[i] <= 0: up[i] = not up[i]; left[i] = g.exponential(mtbf if up[i] else mttr); ev.append(dict(t=k * dt, unit=U[i]["label"], state="running" if up[i] else "stopped"))
        q = np.zeros(n)
        for i in reversed(seq):
            m = rate[i] * dt if up[i] else 0.0; room = max(0.0, cap[i] - buf[i]) / max(y[i], 1e-9) if sold[i] < .999 else 1e9; av = min((buf[ix[z["id"]]] * z.get("share", 1) / max(1e-9, sum(w.get("share", 1) for u2 in U for w in u2["inputs"] if w["id"] == z["id"])) for z in U[i]["inputs"]), default=1e9)
            if up[i] and av < m * .5: starve[i] += dt
            elif up[i] and room < m * .5: block[i] += dt
            elif not up[i]: down[i] += dt
            q[i] = max(0.0, min(m, room, av)); tw = sum(nom[ix[z["id"]]] * y[ix[z["id"]]] * z.get("share", 1) for z in U[i]["inputs"])
            for z in U[i]["inputs"]: buf[ix[z["id"]]] -= q[i] * nom[ix[z["id"]]] * y[ix[z["id"]]] * z.get("share", 1) / tw
            made = q[i] * y[i]; s_ = made * sold[i]; prod += s_; buf[i] += made - s_; byp += q[i] - made
            if not U[i]["inputs"]: feedc += q[i]
        cum += q; E += float(q @ ec); F += float(q @ fc); C += float(q @ cc)
        if k % every == 0 or k == N - 1: rows.append(dict(t=(k + 1) * dt, product=prod, feed=feedc, stock=float(buf.sum()), rate=[float(v / dt) for v in q], buffers=[float(v) for v in buf], electricity_MWh=E / 1e3, fuel_GJ=F, co2_t=C / 1e3, net_loss=byp, residual=feedc + b0 - prod - float(buf.sum()) - byp, up=[bool(v) for v in up]))
    comp = {}
    for v in r["products"].values():
        for k, w in v["composition"].items(): comp[k] = comp.get(k, 0) + w * v["t_h"] / r["summary"]["product_tph"]
    return dict(units=[dict(id=u["id"], label=u["label"], processed_t=float(cum[i]), down_h=float(down[i]), starved_h=float(starve[i]), blocked_h=float(block[i])) for i, u in enumerate(U)], trace=rows, events=ev[:200], product_composition=comp, summary=dict(hours=hours, product_t=prod, feed_t=feedc, average_tph=prod / hours, target_tph=r["summary"]["target_tph"], electricity_kWh_t=E / max(prod, 1e-9), co2_kg_t=C / max(prod, 1e-9), residual_t=rows[-1]["residual"]), label="SIMULATED campaign, random stops from the stated MTBF and MTTR")
