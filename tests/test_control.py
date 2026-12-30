import numpy as np, pytest
from metaltwin.control import run_mpc, FinalStand, PLANS
from metaltwin.mpc_linear import compare, hildreth, linear_model, SCEN
from metaltwin.recipe import HOT, COLD, build
from metaltwin.learning import active_model, ResidualModel
from metaltwin.stages import RollingPass
from metaltwin import load_material, estimator, optimizer, replay, predict
def test_mpc_reference(recipe):
    r = run_mpc(recipe); assert len(PLANS) == 81 and r["status"] == "FEASIBLE" and len(r["trace"]) == 8 and r["target_met"] and r["first_move"]["gap_um"] < 0 and all(t["residual"] < 1e-6 for t in r["trace"]); assert run_mpc(recipe) == r
def test_mpc_blocks(): r = run_mpc(dict(HOT, limit_MN=2)); assert r["status"] == "NO_PROPOSAL" and r["first_move"] is None and "force limit" in r["reasons"]
def test_mpc_feasible_but_missed(): r = run_mpc(dict(HOT), target_C=1000); assert r["status"] == "FEASIBLE" and not r["target_met"] and r["reasons"]
def test_mpc_bounds(recipe): r = run_mpc(recipe, bias_um=300); s = r["scales"]["gap"] * 1e3; assert all(abs(t["gap_ref_um"]) <= 6 * s + 1e-6 and .6 <= t["cooling_ref"] <= 1.4 for t in r["trace"])
def test_hildreth_vs_scipy():
    from scipy.optimize import minimize
    g = np.random.default_rng(0)
    for _ in range(5): A = g.normal(size=(4, 4)); H = A @ A.T + np.eye(4); f = g.normal(size=4) * 3; G = np.vstack([np.eye(4), -np.eye(4)]); b = np.full(8, .3); x, _, ok = hildreth(H, f, G, b); y = minimize(lambda z: .5 * z @ H @ z + f @ z, np.zeros(4), bounds=[(-.3, .3)] * 4).x; assert ok and np.allclose(x, y, atol=1e-3)
def test_linear_gain_fd(recipe): st = FinalStand(recipe, 8); m = linear_model(st, .5); h = .001; d = (st.solve(h, 1, 0)["h"] - st.solve(-h, 1, 0)["h"]) / (2 * h); assert m["C"][0, 0] == pytest.approx(d, rel=.02) and 0 < d < 1
def test_compare_better_than_none(recipe): c = compare(recipe)["controllers"]; assert c["physics MPC"]["metrics"]["gauge_rms_um"] < c["no action"]["metrics"]["gauge_rms_um"]
def test_withdrawn_on_freeze_and_unknown_grade(): 
    assert compare(dict(HOT), "gauge_freeze")["controllers"]["physics MPC"]["metrics"]["fallbacks"] > 0; q = compare(dict(HOT), "unknown_grade", ticks=20)["controllers"]["hybrid MPC"]; assert q["metrics"]["fallbacks"] == 20 and all(t["du"] == [0, 0] for t in q["trace"])
def test_deadline_overrun_withdraws(): q = compare(dict(HOT), ticks=10, deadline_ms=0.0)["controllers"]["physics MPC"]["metrics"]; assert q["fallbacks"] == 10 and "deadline overrun" in q["reasons"]
@pytest.mark.parametrize("s", SCEN)
def test_scenarios_repeat(s): a, b = compare(dict(COLD), s, ticks=15), compare(dict(COLD), s, ticks=15); assert a["controllers"]["physics MPC"]["trace"] == b["controllers"]["physics MPC"]["trace"]
def test_ml_no_leakage(): g = active_model().groups; assert not (g["train"] & g["cal"] or g["train"] & g["test"] or g["cal"] & g["test"])
def test_ml_domain_fallback(): m = load_material("hot"); r = active_model().predict(m, RollingPass(10, 8, 1200, 350, 39), 1000); assert not r["valid"] and r["delta"] == 0 and "speed" in r["reason"]
def test_ml_cap_and_repro(): m = active_model(); assert m.checksum == ResidualModel().checksum and all(abs(p.get("correction", 0)) <= .08 for p in build(dict(HOT, hybrid=True)).run()["history"])
def test_ml_beats_base(): s = active_model().stats; assert s["hybrid_linear"]["rmse"] < s["physics_only_rmse"] and .75 < s["coverage_test"] <= 1
def test_estimator(recipe): r = estimator.demo(recipe); t = r["trace"][-1]; assert r["observable_rank"] == 4 and r["min_eig_P"] >= -1e-12 and r["rejected"] >= 1 and abs(t["est"][0] - t["truth"][0]) < .02
def test_estimator_freezes(): r = estimator.demo(dict(HOT), entry_gauge=False); assert r["frozen"] == ["entry_gauge_bias_um"] and abs(r["trace"][-1]["est"][3]) < 1e-6
def test_estimator_recovery(): m = [t["mode"] for t in estimator.demo(dict(HOT))["trace"]]; assert m[60] == "degraded" and m[74] == "degraded" and m[75] == "running"
def test_optimizer(recipe): r = optimizer.optimize(recipe); assert r["best"] and r["best"]["J"] <= r["baseline"]["J"] and r["best"]["recipe"]["exits"][-1] == recipe["exits"][-1] and "replay" in r
def test_optimizer_infeasible(): assert optimizer.optimize(dict(HOT, limit_MN=1))["status"] == "INFEASIBLE"
def test_replay(recipe): r = replay.replay(recipe, replay.synthetic_history(recipe)); assert r["metrics"]["adapted"]["mae"] < r["metrics"]["physics"]["mae"] and r["reordered"] > 0 and any("unit" in k for k in r["decisions"]) and r["plant_write"] is False
def test_replay_causal():
    r = dict(HOT); L = replay.synthetic_history(r).splitlines(); a = replay.replay(r, "\n".join(L[:200]))["points"]; b = replay.replay(r, "\n".join(L))["points"]; assert [x["adapted"] for x in a[:150]] == [x["adapted"] for x in b[:150]]
def test_predict(recipe): z = predict.predict(recipe); assert all(abs(p["error_um"]) < .1 for p in z["passes"]); y = predict.predict(recipe, hardness=1.05); assert y["passes"][0]["error_um"] > 0
def test_uncertainty(recipe): u = predict.uncertainty(recipe, 80); assert all(a < b for a, b in zip(u["force"]["p05"], u["force"]["p95"])) and u == predict.uncertainty(recipe, 80)
