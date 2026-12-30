import math
import numpy as np, pytest
from metaltwin import load_material, mechanics as mx, metallurgy as me, oxidation as ox, rolls
from metaltwin.thermal import Slab, enthalpy, T_of_h
from metaltwin.furnace import reheat
from metaltwin.route import study
from metaltwin.recipe import HOT, COLD
from metaltwin.dynamics import simulate, gains, FAULTS
K = lambda s: (lambda e, r: s)
@pytest.mark.parametrize("H,h", [(30, 20), (18, 12), (8, 5.6), (3.25, 2.6)])
def test_slab_vs_sims(H, h): r = mx.slab_pass(H, h, 1250, 350, .3, 0, 0, K(120), 5, flatten=False); assert r["force"] == pytest.approx(mx.sims_force(H, h, 1250, 350, 120)[0], rel=.06) and .3 < r["torque_each"] / r["force"] / r["contact_length"] < .55
@pytest.mark.parametrize("H,h", [(2.4, 1.75), (.77, .65)])
def test_slab_vs_bland_ford(H, h): m = load_material("cold"); f = lambda e, r: m.flow_stress(e, 100, 60); r = mx.slab_pass(H, h, 1150, 240, .06, 85, 85, f, 10, hot=False, flatten=False, n=241); assert r["force"] - r["elastic_exit_MN"] == pytest.approx(mx.bland_ford_force(H, h, 1150, 240, .06, 85, 85, lambda e: f(e, 0)), rel=.06)
def test_front_tension_moves_neutral_and_cuts_force(): a = mx.slab_pass(2.4, 1.75, 1150, 240, .06, 60, 40, K(450), 10, hot=False); b = mx.slab_pass(2.4, 1.75, 1150, 240, .06, 60, 140, K(450), 10, hot=False); assert b["force"] < a["force"] and b["forward_slip"] > a["forward_slip"]
def test_flattening(): r = mx.slab_pass(.8, .7, 1150, 240, .05, 85, 85, K(550), 10, hot=False); assert r["r_eff"] > 240 and r["force_residual"] < 1e-3
def test_flattening_refuses(): r = mx.slab_pass(.12, .11, 1000, 300, .12, 0, 0, K(900), 10, hot=False); assert not r["ok"] and r["reason"]
def test_skid_reported(): r = mx.slab_pass(10, 7, 1000, 300, .05, 0, 0, K(100), 5, flatten=False); assert "skidding" in r["reason"] or not r["ok"]
def test_gap_solution(): f = lambda h: 5 + 3 * (10 - h) / 2; r = mx.solve_gap(f, 7.0, 8.0, 10); assert r["ok"] and abs(r["residual"]) < 1e-6
def test_gap_no_root(): assert not mx.solve_gap(lambda h: 0, 20, 5, 10)["ok"]
def test_enthalpy_roundtrip(): T = np.linspace(0, 1450, 50); assert np.allclose(T_of_h(enthalpy(T)), T, atol=1e-6)
def test_slab_heat_closure(): s = Slab(20, 1000); s.advance(10, [("rad", .8, 25), ("h", 50, 25)], [("rad", .8, 25)]); assert s.max_resid < 1e-6
def test_slab_refinement():
    v = []
    for n, dt in ((7, .2), (15, .05), (31, .0125)): s = Slab(30, 1100, n); s.advance(8, [("h", 3000, 25)], [("h", 3000, 25)], dt=dt); v.append(s.mean)
    assert abs(v[2] - v[1]) < abs(v[1] - v[0]) and abs(v[2] - v[1]) < 3
def test_slab_lumped_limit(): s = Slab(1, 300, 9); s.advance(1, [("h", 200, 25)], [("h", 200, 25)], dt=.005); c = float((enthalpy(300) - enthalpy(s.mean)) / (300 - s.mean)); assert s.mean == pytest.approx(25 + 275 * math.exp(-2 * 200 / (7850 * c * 1e-3)), abs=1)
def test_cold_stock_heats(): s = Slab(5, 20); s.advance(1, [("h", 1000, 60)], [("h", 1000, 60)]); assert 20 < s.mean < 60
def test_jmak_half(): r = me.softening(60, .2, 10, 1000, 1000, 1); q = me.softening(60, .2, 10, 1000, 1000, r["t50"]); assert q["X"] == pytest.approx(.5)
def test_softening_trend(): assert me.softening(60, .2, 10, 1100, 1100, .5)["X"] > me.softening(60, .2, 10, 900, 900, .5)["X"]
def test_nb_retards(): assert me.softening(60, .2, 10, 920, 920, 1, .04)["X"] < me.softening(60, .2, 10, 920, 920, 1)["X"]
def test_phase_closure():
    t = me.Transformation(load_material("hot").chem, 25)
    for T in np.linspace(950, 80, 400): t.step(T, .05); assert abs(sum(t.f.values()) - 1) < 1e-9 and min(t.f.values()) >= 0
def test_oxide_thermo(): assert ox.dG("2Fe + O2 = 2FeO", 1000) == pytest.approx(-529780 + 130.7 * 1273.15) and ox.h2o_h2_limit("2Fe + O2 = 2FeO", 800) == pytest.approx(.45, abs=.25)
def test_scale_parabolic(): assert ox.grow_scale(0, 1000, 40) == pytest.approx(2 * ox.grow_scale(0, 1000, 10))
def test_pickling_stoichiometry(): r = ox.pickling(8, 150, 80, 90, 1); assert r["hcl"] == pytest.approx((r["fe_oxide"] + r["fe_base"]) * 2 * 36.461 / 55.845)
def test_bending_reduces_crown(): f = lambda b: rolls.stack(10, 1250, 700, 1450, 1550, b)["crown_C40_mm"]; assert f(800) < f(0)
def test_shape_quality_withheld(): assert rolls.stack(10, 1250, 700, 1450, 1550)["quality"].startswith("unavailable")
def test_furnace(): r = reheat(230, 1250, 10, 250); assert r["flux_residual"] < 1e-3 and 1100 < r["T_drop"] < 1300; h = r["heat"]; assert h["fuel"] + h["air_preheat"] == pytest.approx(h["steel"] + h["wall"] + h["openings"] + h["skids"] + h["flue"], rel=.01)
def test_study(recipe):
    s = study(recipe); assert s["summary"]["valid"] and s["summary"]["heat_residual_max_kJ_kg"] < 1e-6 and abs(s["balance"]["residual"]) < 1e-9 and len(s["passes"]) == len(recipe["exits"])
    shaft = s["summary"]["energy_kWh_per_tonne"] * .93 * 3.6; b = load_material(recipe["mode"]).beta; heat = sum(l["deformation"] / b + 2 * l["friction"] for l in s["ledger"]); assert heat == pytest.approx(shaft, rel=.12)
def test_cold_has_no_austenite_grain(): assert all(p["grain"] is None for p in study(dict(COLD))["passes"])
def test_ml_changes_force_and_off_reproduces():
    a, b, c = (study(dict(HOT, hybrid=h), profiles=False) for h in (False, True, False)); assert a["passes"][0]["force"] != b["passes"][0]["force"] and a["passes"][0]["force"] == c["passes"][0]["force"]
def test_dynamics_mass(recipe): r = simulate(recipe, seconds=40); s = r["summary"]; assert s["completed"] and s["mass_closure_max"] < .005 and abs(sum(s["elements"].values()) - s["mass_out_t"]) < 1e-9
def test_tension_sign(recipe):
    """More downstream draw in isolation must raise tension in the last span, and less must lower it."""
    f = lambda d: next(x["tension"][-1] for x in simulate(recipe, seconds=20, draw_step=d, max_points=400)["trace"] if x["t"] >= 15.1); assert f(-.002) < f(0) < f(.002)
def test_virtual_trip(): r = simulate(dict(COLD), fault="looper_loss", fault_at=10, draw_step=-.06, monitor=False); assert not r["summary"]["completed"] and any("trip" in e["text"] for e in r["events"])
def test_dynamics_faults():
    with pytest.raises(ValueError): simulate(dict(HOT), fault="bogus")
    assert all(simulate(dict(HOT), seconds=30, fault=f, fault_at=15)["trace"] for f in FAULTS)
def test_gauge_gain_against_nonlinear():
    g, _ = gains(dict(HOT)); assert all(x["dh"] < 0 < x["dH"] and x["dT"] < 0 and x["ds"] < 0 for x in g)
def test_long_coil_stays_stable(recipe):
    """Regression: span tension must not grow over a long coil."""
    t = simulate(recipe, seconds=200)["trace"]; f = lambda a, b: max(max(abs(v - recipe["tension"]) for v in x["tension"]) for x in t if a < x["t"] < b); assert f(140, 185) < 1.3 * f(30, 75) + .5
