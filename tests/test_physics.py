"""A3 physics, A4 robustness, A6 energy, A7 sweep, A8 calibration, A10 benchmark."""
import logging, math, random, time
import pytest
from metaltwin import *
from metaltwin import physics as ph, calibration as cal
from metaltwin.recipe import HOT, COLD, build
from metaltwin.__main__ import bench
M, C = load_material("hot"), load_material("cold"); P = RollingPass(10, 8, 1200, 350, 6, .27)
def F(T=1000, m=M, **k): return ph.rolling_force(m, RollingPass(**{**dict(h_in=10, h_out=8, width=1200, roll_radius=350, speed=6, friction=.27), **k}), T)
def test_reference_hot(): s = build(HOT).run()["summary"]; assert s["peak_force_MN"] == pytest.approx(11.004, rel=.005) and s["cooled_temp_C"] == pytest.approx(672.23, rel=.005) and s["energy_kWh_per_tonne"] == pytest.approx(19.377, rel=.005)
def test_reference_cold(): s = build(COLD).run()["summary"]; assert s["peak_force_MN"] == pytest.approx(9.178, rel=.005) and s["cooled_temp_C"] == pytest.approx(42.74, rel=.005) and s["energy_kWh_per_tonne"] == pytest.approx(41.848, rel=.005)
def test_hand_contact_length(): assert ph.geometry(P)["contact_length"] == pytest.approx(26.4575, abs=1e-3); assert 200 * 1200 * ph.geometry(P)["contact_length"] / 1e6 == pytest.approx(6.350, abs=1e-3)
def test_flow_independent(): assert M.flow_stress(.2, 50, 950) == pytest.approx(165 * .24 ** .16 * 5 ** .095 * math.exp(.13), rel=1e-12)
def test_flow_temp(): assert M.flow_stress(.2, 10, 900) > M.flow_stress(.2, 10, 1100)
def test_flow_rate(): assert M.flow_stress(.2, 100, 1000) > M.flow_stress(.2, 1, 1000)
def test_flow_strain(): assert C.flow_stress(1, 10, 25) > C.flow_stress(.1, 10, 25)
def test_zero_rate(): assert 0 < M.flow_stress(.2, 0, 1000) < M.flow_stress(.2, 1, 1000)
def test_zero_strain(): assert M.flow_stress(0, 10, 1000) == pytest.approx(165 * .04 ** .16)
def test_above_melt(): assert M.flow_stress(.2, 10, 1600) == 0
def test_flow_negative_strain():
    with pytest.raises(ValueError, match="strain"): M.flow_stress(-.1, 1, 1000)
def test_exponent_cap(): assert math.isfinite(Material(a=1.0, melt_point=1e5).flow_stress(.1, 1, -200))
def test_force_width(): assert F(width=2400)["force"] == pytest.approx(2 * F()["force"])
def test_force_temp(): assert F(900)["force"] > F(1100)["force"]
def test_force_draft(): assert F(h_out=7)["force"] > F()["force"]
def test_force_tension(): assert F(front_tension=20)["force"] < F()["force"]
def test_force_friction(): assert F(friction=.35)["force"] > F()["force"]
def test_torque_power(): r = F(); assert r["torque_each"] == pytest.approx(.45 * r["force"] * r["contact_length"]) and r["power"] == pytest.approx(2 * r["torque_each"] * 6 / .35)
def test_bite(): assert not F(h_in=80, h_out=40, friction=.1)["bite_ok"] and F()["bite_ok"]
def test_correction_once_and_capped(): a = ph.rolling_force(M, P, 1000, 0, .05); b = F(); assert a["force"] == pytest.approx(1.05 * b["force"]) and a["power"] == pytest.approx(1.05 * b["power"]); assert ph.rolling_force(M, P, 1000, 0, .5)["correction"] == .08
def test_thermal_def_heat(): r = F(); q = ph.thermal_update(M, P, 1000, r["flow_stress"], r["strain"], 0); assert q["dT_def"] == pytest.approx(.9 * r["flow_stress"] * 1e6 * r["strain"] / 7850 / 675) and q["dT_roll"] == 0
def test_thermal_roll_direction(): assert ph.thermal_update(M, P, 20, 100, .2, .01)["dT_roll"] > 0 > ph.thermal_update(M, P, 1000, 100, .2, .01)["dT_roll"]
def test_cooling_zero_time(): assert ph.cooling_update(900, 3, 500, 0, 25, 7850, 675) == 900
def test_cooling_independent(): assert ph.cooling_update(900, 3, 500, 2, 25, 7850, 675) == pytest.approx(25 + 875 * math.exp(-2 * 500 * 2 / (7850 * 675 * .003)))
def test_cooling_no_overshoot(): assert ph.cooling_update(900, .1, 1e6, 1e3, 25, 7850, 675) == pytest.approx(25) and ph.cooling_update(10, 1, 1e5, 100, 25, 7850, 675) <= 25
def test_cooling_monotonic(): v = [ph.cooling_update(900, 3, h, 2, 25, 7850, 675) for h in (0, 100, 500, 2000)]; assert v == sorted(v, reverse=True)
def test_grain_proxy(): a = ph.microstructure_update(55, .4, 50, 900); b = ph.microstructure_update(55, .4, 50, 1100); assert 2 <= a["grain"] < b["grain"] <= 150
def test_grain_zero_strain(): assert ph.microstructure_update(55, 0, 50, 1000)["grain"] == pytest.approx(55)
def test_empty(): r = DigitalTwin(M, ProcessSequence(), 1000).run(); assert r["history"] == [] and r["summary"]["cooled_temp_C"] == 1000
def test_mass(recipe): r = build(recipe).run(); assert all(abs(p["mass_residual"]) < 1e-12 for p in r["history"] if p["kind"] == "pass")
def finite(o):
    if isinstance(o, dict): return all(map(finite, o.values()))
    if isinstance(o, list): return all(map(finite, o))
    return math.isfinite(o) if isinstance(o, float) else True
def test_a4_fuzz():
    g = random.Random(42)
    for i in range(1000):
        hot = g.random() < .5; h = g.uniform(1, 250) if hot else g.uniform(.3, 6); st = []; R = g.uniform(100, 700)
        for _ in range(g.randint(0, 10)):
            n = h * g.uniform(.5, .97); st.append(RollingPass(h, n, g.uniform(200, 5000), R, g.uniform(.01, 40), g.uniform(0, 1), g.uniform(0, 100), g.uniform(0, 100), g.uniform(20, 200), g.uniform(0, 1e5))); h = n
            if g.random() < .7: st.append(CoolingSection(g.uniform(0, 1000), g.uniform(0, 5e4), g.uniform(0, 90)))
        assert finite(DigitalTwin(M if hot else C, ProcessSequence(tuple(st)), g.uniform(600, 1400) if hot else g.uniform(0, 300), hybrid=g.random() < .2).run()), i
@pytest.mark.parametrize("v,T", [(1e-6, 1000), (500, 1470), (40, -100)])
def test_a4_extremes(v, T): assert finite(DigitalTwin(M, ProcessSequence((RollingPass(10, .01, 1200, 350, v, 1),)), T).run())
def test_a4_melting_flagged(): r = DigitalTwin(M.with_(K=2000, beta=1.0), ProcessSequence((RollingPass(10, 1, 1200, 350, 30),)), 1400).run(); assert not r["summary"]["valid"] and any("solid domain" in w for w in r["warnings"])
def test_a6_energy():
    r = build(HOT).run(); s = r["summary"]; md = 7850 * 1.25 * .0026 * 12
    for p in (x for x in r["history"] if x["kind"] == "pass"):
        kw = 4 * math.pi * p["rpm"] / 60 * .45 * p["force"] * p["contact_length"]; e = kw / .93 / (md * 3.6); assert p["energy_kWh_per_tonne"] == pytest.approx(e, rel=.01) and p["co2_kg_per_tonne"] == pytest.approx(.4 * e, rel=.01)
    assert s["co2_kg_per_tonne"] == pytest.approx(.4 * s["energy_kWh_per_tonne"])
def test_a7_sweep():
    t = build(HOT); a = time.perf_counter(); r = t.sweep({"initial_temp": [1000 + 5 * i for i in range(10)], "speed_factor": [.8 + .04 * i for i in range(10)]}); assert len(r) == 100 and time.perf_counter() - a < 5
    with pytest.raises(ValueError, match="unknown"): t.sweep({"bogus": [1]})
@pytest.mark.parametrize("mode,k,b", [("hot", 1.08, .82), ("cold", .93, .95)])
def test_a8_recovery(mode, k, b, tmp_path):
    f = tmp_path / "c.csv"; f.write_text(cal.synthetic_csv(mode, k_factor=k, beta=b)); m0 = load_material(mode); t = build(HOT if mode == "hot" else COLD); before = t.to_dict(); m, s = t.calibrate(f)
    assert (m.K - m0.K) * (k - 1) > 0 and (m.beta - m0.beta) * (b - m0.beta) > 0 and s["r2_force"] > .9 and s["rank"] == 2 and not s["applied"] and t.to_dict() == before
    rows, _ = cal.parse(cal.synthetic_csv(mode, 16, k, b, seed=99)); e = [abs(cal.predict(m, d)[0] / d["force_MN"] - 1) for d in rows]; assert sum(e) / len(e) < .03
def test_a8_low_r2(caplog):
    L = cal.synthetic_csv("hot").splitlines(); g = random.Random(1); rows = [x.split(",") for x in L[1:]]; sh = [r[10] for r in rows]; g.shuffle(sh)
    for r, v in zip(rows, sh): r[10] = v
    with caplog.at_level(logging.WARNING): _, s = cal.fit_csv(M, "\n".join([L[0]] + [",".join(r) for r in rows]))
    assert s["r2_force"] < .7 and "low R2" in caplog.text
def test_a8_rejects():
    t = cal.synthetic_csv("hot").splitlines()
    for bad, msg in (("a,b\n1,2", "header"), ("\n".join(t[:4]), "at least"), ("\n".join(t + ["10,12," + ",".join(t[1].split(",")[2:])]), "h_out"), ("\n".join(t + [t[1]]), "duplicate"), ("\n".join(t + [t[1].replace(",1250.0,", ",nan,").replace(",1250,", ",nan,")]), "finite")):
        with pytest.raises(ValueError, match=msg): cal.fit_csv(M, bad)
def test_a10_bench(): assert bench(30)["pass"]
