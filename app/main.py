"""FastAPI service. Simulation and read-only analysis only: there is no tag writer, file loader or actuator route."""
from __future__ import annotations
import logging, math, os, time, uuid
from collections import defaultdict, deque
import numpy as np
from fastapi import FastAPI, Request
from fastapi.exceptions import RequestValidationError
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse, PlainTextResponse
import metaltwin
from metaltwin import MATERIAL_LIBRARY, load_material, calibration, chemistry, control, dynamics, estimator, mpc_linear, optimizer, plant, predict, replay, route, science
from metaltwin.learning import active_model
from metaltwin.recipe import HOT, COLD, PRESETS, PRESET_EQUIP, build, violations
from metaltwin.units import UNITS
from . import schemas as sc
from .capabilities import CAPABILITIES, GATES

log = logging.getLogger("rolling"); logging.basicConfig(level=os.getenv("LOG_LEVEL", "INFO"))
ORIGINS = [o.strip().rstrip("/") for o in os.getenv("ALLOWED_ORIGINS", "").split(",") if o.strip()]
RATE, MAX_BODY = int(os.getenv("RATE_PER_MINUTE", "240")), 2_200_000
if "*" in ORIGINS: raise RuntimeError("ALLOWED_ORIGINS must list exact origins; * is refused")
app = FastAPI(title="Rolling digital twin", version=metaltwin.__version__, description="Offline simulator, replay and shadow analysis. plant_write is always false.")
app.add_middleware(CORSMiddleware, allow_origins=ORIGINS, allow_methods=["GET", "POST"], allow_headers=["content-type"], expose_headers=["x-request-id", "x-elapsed-ms"], max_age=600)
hits: dict[str, deque] = defaultdict(deque)

def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, np.generic): o = o.item()
    if isinstance(o, np.ndarray): return clean(o.tolist())
    if isinstance(o, float) and not math.isfinite(o): return None
    return o
def ok(d): return JSONResponse(clean(dict(d, api_version="v1", engine=metaltwin.__version__, simulated=True, plant_write=False)))
def problem(code, msg, **k): return JSONResponse(dict(error=msg, status=code, **k), status_code=code)

@app.middleware("http")
async def guard(req: Request, nxt):
    t = time.perf_counter(); rid = uuid.uuid4().hex[:12]
    if req.url.path.startswith("/api/") and req.method != "OPTIONS":
        if int(req.headers.get("content-length") or 0) > MAX_BODY: return problem(413, f"payload must be <= {MAX_BODY} bytes")
        q = hits[req.client.host if req.client else "-"]; now = time.monotonic()
        while q and now - q[0] > 60: q.popleft()
        if len(q) >= RATE: return problem(429, "rate limit reached; retry in a minute")
        q.append(now)
        if len(hits) > 5000: hits.clear()
    r = await nxt(req); r.headers.update({"x-request-id": rid, "x-elapsed-ms": f"{(time.perf_counter()-t)*1e3:.1f}", "x-content-type-options": "nosniff", "cache-control": "no-store"})
    log.info("%s %s %s %s %.1fms", rid, req.method, req.url.path, r.status_code, (time.perf_counter() - t) * 1e3); return r
@app.exception_handler(RequestValidationError)
async def bad(_, e): return problem(422, "; ".join(f"{'.'.join(str(x) for x in q['loc'][1:]) or 'body'}: {q['msg']}" for q in e.errors()[:6]))
@app.exception_handler(ValueError)
async def bad2(_, e): return problem(422, str(e))
@app.exception_handler(KeyError)
async def bad3(_, e): return problem(422, str(e).strip("'\""))
@app.exception_handler(Exception)
async def bad4(_, e): log.exception("unhandled"); return problem(500, "internal error; quote x-request-id from the server log")

@app.get("/")
def root(): return ok(dict(service="rolling digital twin", docs="/docs", health="/healthz"))
@app.get("/healthz")
def health(): return dict(status="ready", version=metaltwin.__version__, plant_write=False, origins_configured=len(ORIGINS))
P = "/api/v1"
@app.get(P + "/presets")
def presets(): return ok(dict(hot=HOT, cold=COLD, cases={m: {k: dict(recipe=r, equipment=PRESET_EQUIP[m][k]) for k, r in D.items()} for m, D in PRESETS.items()}, units=UNITS, faults=dynamics.FAULTS, scenarios=mpc_linear.SCEN))
@app.get(P + "/materials")
def materials(): return ok(dict(materials={k: m.to_dict() for k, m in MATERIAL_LIBRARY.items()}))
@app.get(P + "/science")
def sci(): return ok(science.register())
@app.get(P + "/capabilities")
def caps(): return ok(dict(capabilities=CAPABILITIES, gates=GATES))
@app.get(P + "/model-card")
def card(): return ok(active_model().card())
@app.get(P + "/chemistry")
def chem(material: str = "hot"): return ok(chemistry.curves(material))
@app.get(P + "/samples/{kind}/{mode}", response_class=PlainTextResponse)
def sample(kind: str, mode: str):
    if mode not in ("hot", "cold"): raise ValueError("mode must be hot or cold")
    if kind == "calibration": return calibration.synthetic_csv(mode)
    if kind == "history": return replay.synthetic_history(dict(HOT if mode == "hot" else COLD))
    raise ValueError("kind must be calibration or history")

@app.post(P + "/simulate")
def simulate(r: sc.Recipe):
    d = r.d(); o = build(d).run(); v = violations(d, o); u = [max(p["force"] / d["limit_MN"], p["power"] / 1e3 / d["limit_MW"], math.tan(math.radians(p["bite_angle_deg"])) / max(d["friction"], 1e-9)) for p in o["history"] if p["kind"] == "pass"]; i = int(np.argmax(u))
    return ok(dict(o, violations=v, feasible=not v, first_limit=dict(pass_no=i + 1, utilisation=u[i]), ml=dict(enabled=d["hybrid"], status=active_model().card()["status"] if d["hybrid"] else "off"), twin=build(d).to_dict()))
@app.post(P + "/sweep")
def sweep(q: sc.Sweep):
    if len(q.temperatures) * len(q.speeds) > 100: raise ValueError("temperatures x speeds must be <= 100 cases")
    out = []
    for T in q.temperatures:
        for v in q.speeds:
            d = sc.Recipe(**{**q.recipe.d(), "temp": T, "speed": v}).d(); o = build(d).run(); out.append(dict(temp=T, speed=v, **o["summary"], violations=violations(d, o), warnings=o["warnings"]))
    return ok(dict(cases=out))
@app.post(P + "/calibrate")
def calibrate(q: sc.Calibrate):
    rows, errs = calibration.parse(q.csv_text)
    if q.preview or errs: 
        body = dict(applied=False, rows=len(rows), errors=errs, preview=[{k: v for k, v in x.items() if k != "pass"} for x in rows[:30]])
        return ok(body) if q.preview else JSONResponse(clean(dict(body, error=f"CSV rejected: {len(errs)} bad row(s)", status=422)), status_code=422)
    m, s = calibration.fit(load_material(q.mode), rows); return ok(dict(material=m.to_dict(), stats=s, warnings=s["warnings"], applied=False))
@app.post(P + "/mpc")
def mpc(q: sc.Mpc): return ok(control.run_mpc(q.recipe.d(), q.bias_um, q.target_C, q.stiffness, q.ticks))
@app.post(P + "/mpc/compare")
def compare(q: sc.Compare): return ok(mpc_linear.compare(q.recipe.d(), q.scenario, q.ticks, seed=q.seed, rr=(q.r_gap, q.r_cool)))
@app.post(P + "/study")
def study(q: sc.Study): return ok(route.study(q.recipe.d(), q.equipment.model_dump() if q.equipment else None))
@app.post(P + "/uncertainty")
def unc(q: sc.Unc): return ok(predict.uncertainty(q.recipe.d(), q.n))
@app.post(P + "/predict")
def pred(q: sc.Pred): return ok(predict.predict(q.recipe.d(), q.gaps, q.modulus, q.entry_error_mm, q.temp_error_C, q.hardness))
@app.post(P + "/dynamics")
def dyn(q: sc.Dyn): d = q.model_dump(); r = d.pop("recipe"); return ok(dynamics.simulate(r, **d))
@app.post(P + "/optimize")
def opt(q: sc.Opt): return ok(optimizer.optimize(q.recipe.d(), q.target_C, q.weights, q.allow_extra_stand))
@app.post(P + "/estimator")
def est(q: sc.Est): return ok(estimator.demo(q.recipe.d(), q.stand, entry_gauge=q.entry_gauge))
@app.post(P + "/replay")
def rep(q: sc.Replay): d = q.recipe.d(); return ok(dict(replay.replay(d, q.csv_text or replay.synthetic_history(d), q.drift_limit), source="uploaded" if q.csv_text else "SYNTHETIC history"))
@app.get(P + "/plant/library")
def lib(): return ok(dict(units=plant.LIB, sources=sorted(plant.SOURCES), templates={k: plant.template(k) for k in plant.TEMPLATES}, grades=list(plant.GRADES), prices=plant.PRICES))
@app.post(P + "/plant/simulate")
def psim(q: sc.Plant): return ok(plant.simulate(q.model_dump()))
@app.post(P + "/plant/campaign")
def pcamp(q: sc.Camp): return ok(plant.campaign(q.plant.model_dump(), hours=q.hours, dt=max(.1, q.hours / 2000), seed=q.seed, mtbf=q.mtbf, mttr=q.mttr))
