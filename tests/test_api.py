import concurrent.futures as cf, re
import pytest
from fastapi.testclient import TestClient
from app import main
c = TestClient(main.app, raise_server_exceptions=False); V = "/api/v1/"
@pytest.fixture(autouse=True)
def reset(): main.hits.clear()
def R(m="hot"): return c.get(V + "presets").json()[m]
def test_health(): r = c.get("/healthz").json(); assert r["status"] == "ready" and r["plant_write"] is False
def test_no_write_routes(): p = " ".join(c.get("/openapi.json").json()["paths"]); assert not re.search(r"write|actuat|setpoint|command|shell|file", p)
@pytest.mark.parametrize("m", ["hot", "cold"])
@pytest.mark.parametrize("p", ["mpc", "mpc/compare", "study", "uncertainty", "predict", "dynamics", "optimize", "estimator", "replay"])
def test_routes(m, p): r = c.post(V + p, json=dict(recipe=R(m))); assert r.status_code == 200 and r.json()["simulated"] and r.json()["plant_write"] is False
def test_simulate(): r = c.post(V + "simulate", json=R()).json(); assert r["summary"]["peak_force_MN"] == pytest.approx(11.004, rel=.005) and r["feasible"]
def test_sweep(): r = c.post(V + "sweep", json=dict(recipe=R(), temperatures=[1050, 1070], speeds=[10, 12, 14])); assert len(r.json()["cases"]) == 6; assert c.post(V + "sweep", json=dict(recipe=R(), temperatures=[1000 + i for i in range(11)], speeds=[1 + i for i in range(10)])).status_code == 422
@pytest.mark.parametrize("k,v", [("width", -1), ("exits", [20]), ("exits", []), ("friction", 2), ("mode", "warm"), ("material", "cold"), ("bogus", 1), ("speed", "nan")])
def test_422(k, v): r = c.post(V + "simulate", json={**R(), k: v}); assert r.status_code == 422 and r.json()["error"]
def test_calibrate():
    t = c.get(V + "samples/calibration/hot").text; r = c.post(V + "calibrate", json=dict(mode="hot", csv_text=t)).json(); assert r["applied"] is False and r["stats"]["r2_force"] > .9
    b = c.post(V + "calibrate", json=dict(mode="hot", csv_text=t + "1,2,3\n")); assert b.status_code == 422 and b.json()["errors"][0]["row"] == 26
def test_mpc_blocked_is_200(): r = c.post(V + "mpc", json=dict(recipe={**R(), "limit_MN": 2})); assert r.status_code == 200 and r.json()["status"] == "NO_PROPOSAL" and r.json()["first_move"] is None
def test_cors():
    h = {"Access-Control-Request-Method": "POST", "Access-Control-Request-Headers": "content-type"}; a = c.options(V + "simulate", headers={"Origin": "https://desk.example", **h}); assert a.status_code == 200 and a.headers["access-control-allow-origin"] == "https://desk.example"
    b = c.options(V + "simulate", headers={"Origin": "https://evil.example", **h}); assert b.status_code == 400 and "access-control-allow-origin" not in b.headers
def test_rate_limit(monkeypatch): monkeypatch.setattr(main, "RATE", 3); assert [c.get(V + "presets").status_code for _ in range(4)] == [200, 200, 200, 429]
def test_payload(): assert c.post(V + "replay", content=b"x" * 2_300_000, headers={"content-type": "application/json"}).status_code == 413
def test_isolation():
    a, b = R("hot"), R("cold"); ref = [c.post(V + "simulate", json=x).json()["summary"] for x in (a, b)]
    with cf.ThreadPoolExecutor(8) as ex: out = list(ex.map(lambda i: (i % 2, c.post(V + "simulate", json=(a, b)[i % 2]).json()["summary"]), range(40)))
    assert all(s == ref[i] for i, s in out)
def test_plant(): L = c.get(V + "plant/library").json(); t = L["templates"]["hsm_crm"]; assert c.post(V + "plant/simulate", json=t).status_code == 200 and c.post(V + "plant/campaign", json=dict(plant=t, hours=12)).status_code == 200; t["nodes"][1]["inputs"] = [dict(id="nope", share=1)]; assert c.post(V + "plant/simulate", json=t).status_code == 422
def test_replay_bad_header(): assert c.post(V + "replay", json=dict(recipe=R(), csv_text="a,b\n1,2")).status_code == 422
def test_commissioning_flags(): r = c.get(V + "capabilities").json(); s = {x["feature"]: x["status"] for x in r["capabilities"]}; assert s["Supervisory writes to a mill"] == "excluded" and all("accepted" not in g["status"] for g in r["gates"])
@pytest.mark.parametrize("p", ["materials", "model-card", "chemistry", "chemistry?material=hot_hsla_nb"])
def test_get(p): assert c.get(V + p).status_code == 200
