"""Version 2: changes taken from the literature study, each tested against the source's own numbers where possible."""
import math, pytest
from metaltwin import load_material, metallurgy as me, mechanics as mx, oxidation as ox, science, plant, replay
from metaltwin.dynamics import simulate, gains
from metaltwin.furnace import reheat
from metaltwin.recipe import HOT, PRESETS, PRESET_EQUIP
from metaltwin.route import study
def test_scale_unit_from_paper_data(): assert ox.kp_um2_s(1000) == pytest.approx(200 ** 2 / 7200, rel=.4) and ox.kp_um2_s(1000, 1, "average") == pytest.approx(7.6, abs=.1)
def test_scale_law_nearly_continuous(): assert ox.kp_um2_s(949.9) == pytest.approx(ox.kp_um2_s(950.1), rel=.15) and ox.kp_um2_s(1049.9) == pytest.approx(ox.kp_um2_s(1050.1), rel=.01)
def test_scale_monotonic(): v = [ox.kp_um2_s(t) for t in range(951, 1300, 10)]; assert v == sorted(v)
def test_excess_air_effect(): assert 1 - math.sqrt(ox.furnace_factor(.2) / ox.furnace_factor(.7)) == pytest.approx(.35, abs=.005)
def test_ar3_ouchi(): c = dict(C=.1, Mn=1.5, Cu=.1, Cr=.2, Ni=.3, Mo=.1); assert me.critical_temps(c, 20)["Ar3"] == pytest.approx(910 - 31 - 120 - 2 - 3 - 16.5 - 8 + 4.2)
def test_sellars_value(): RT = 8.314462618 * 1273.15; t, k = me.srx_t50(60, .2, 1000, 0, "sellars"); assert t == pytest.approx(2.5e-19 * 3600 * .2 ** -4 * math.exp(3e5 / RT)) and k == 1.7
def test_srx_laws_agree_within_factor_two(): 
    for e in (.2, .3): assert .4 < me.srx_t50(60, e, 1000)[0] / me.srx_t50(60, e, 1000, 0, "sellars")[0] < 2.1
def test_nb_much_slower(): assert 7 < me.srx_t50(60, .2, 1000, .04)[0] / me.srx_t50(60, .2, 1000, 0, "sellars")[0] < 10
def test_precipitation(): 
    a = me.precipitation_start(.3, 10, 900, 900, .07, .005, .04); b = me.precipitation_start(.3, 10, 900, 900, .07, .005, .04, 6e-6); assert .5 < a < 10 and b == pytest.approx(2 * a) and me.precipitation_start(.3, 10, 1250, 1250, .07, .005, .02) is None
def test_precipitation_stops_softening(): f = me.softening(40, .25, 10, 900, 900, 30, .04); assert f["pinned"] and f["X"] < .9
def test_misaka_value(): assert mx.misaka(.1, 1000, .3, 50) == pytest.approx(9.80665 * math.exp(.126 - .175 + .00594 + (2851 + 296.8 - 11.2) / 1273.15) * .3 ** .21 * 50 ** .13)
def test_flow_laws_agree(): assert mx.misaka(.1, 1000, .3, 50) == pytest.approx(mx.shida(.1, 1000, .3, 50), rel=.2)
def test_range_flags(): assert len(mx.law_flags("shida", .05, 650, .8, 200)) == 4 and mx.law_flags("shida", .1, 1000, .3, 50) == []
def test_hitchcock_constant(): assert 16 * (1 - mx.NU_ROLL ** 2) / (math.pi * mx.E_ROLL) == pytest.approx(2.2e-5, rel=.01)
def test_wustite_limit(): assert ox.scale_phases(600)["FeO"] > .9 > ox.scale_phases(450)["FeO"]
def test_fayalite(): assert ox.fayalite(.8, 1200) == "liquid" and ox.fayalite(.02, 1250) == "not expected"; r = reheat(230, 1250, 10, 250, si=.8); assert r["fayalite_min"] > 0 and "fayalite" in r["warnings"][0]
def test_furnace_ledger_and_skid(): r = reheat(230, 1250, 10, 250); h = r["heat"]; assert h["skids"] == pytest.approx(.12 * h["fuel"]) and h["fuel"] + h["air_preheat"] == pytest.approx(sum(h[k] for k in ("steel", "wall", "openings", "skids", "flue")), rel=.01)
@pytest.mark.parametrize("m,k", [(m, k) for m in PRESETS for k in PRESETS[m] if k != "reference"])
def test_typical_cases_inside_windows(m, k): s = study(dict(PRESETS[m][k]), PRESET_EQUIP[m][k]); assert s["summary"]["valid"] and all(w["inside"] for w in s["windows"]), s["windows"]
@pytest.mark.parametrize("law", ["shida", "misaka"])
@pytest.mark.parametrize("srx", ["hodgson", "sellars"])
def test_model_choices(law, srx): assert study(dict(HOT), dict(flow_law=law, srx_model=srx), profiles=False)["summary"]["valid"]
def test_bad_choice():
    with pytest.raises(ValueError, match="flow_law"): study(dict(HOT), dict(flow_law="x"))
def test_scale_resistance_warms_strip(): a, b = (study(dict(HOT), dict(scale_resistance=v, initial_scale_um=100), profiles=False)["passes"][0]["T_out"] for v in (True, False)); assert a > b
def test_gap_transfer(): s = study(dict(HOT), profiles=False); g = gains(dict(HOT))[0]; assert all(p["gap_transfer"] == pytest.approx(5.5 / (5.5 - x["dh"])) and 0 < p["gap_transfer"] < 1 for p, x in zip(s["passes"], g))
def test_groups(): p = study(dict(HOT), profiles=False)["passes"][0]["groups"]; assert p["shape_factor"] == pytest.approx(46.5 / 15, rel=.03) and p["biot"] > 1 and p["regime"] == "uniform deformation"
def test_roundoff_strain_regression():
    """v1.0 rejected valid cold schedules when round-off made the bite-entry strain -3e-16."""
    import random; g = random.Random(3)
    for _ in range(150):
        H = g.uniform(.8, 3); h = H * g.uniform(.7, .9); mx.slab_pass(H, h, 1000, 240, .06, 50, 50, lambda e, r: load_material("cold").flow_stress(e, r, 40), 8, hot=False)
def test_benchmarks(): r = plant.simulate(plant.template("hsm_crm")); assert len(r["benchmarks"]) == 8 and all(b["inside"] for b in r["benchmarks"]); q = plant.simulate(plant.template("integrated"))["benchmarks"][0]; assert q["inside"] is None and "hot" in q["basis"]
def test_silicon_plant_warns(): t = plant.template("hsm"); t["grade"] = "silicon"; assert any("fayalite" in w for w in plant.simulate(t)["warnings"])
def test_zones(): z = simulate(dict(HOT), seconds=60)["zones"]; assert set(z) == {"head", "body", "tail"} and all(v["sd_um"] >= 0 for v in z.values())
def test_drift_kpi(): r = replay.replay(dict(HOT), replay.synthetic_history(dict(HOT)), .01); assert any(d["alarm"] for d in r["drift"]) and not any(d["alarm"] for d in replay.replay(dict(HOT), replay.synthetic_history(dict(HOT)), .3)["drift"])
def test_register(): s = science.register(); ids = {r["id"] for r in s["references"]}; assert all(r["url"].startswith("https://") for r in s["references"]) and all(x.strip() in ids for e in s["equations"] for x in e["refs"].split(",") if x.strip()); assert all(r["doi"] for r in s["references"] if r["status"] == "record checked")
