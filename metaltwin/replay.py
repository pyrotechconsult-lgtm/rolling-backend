"""Causal historian replay: ordering by availability, quality decisions, encoder alignment, scoring. Read-only; raw records are never changed."""
from __future__ import annotations
import csv, io, math
from datetime import datetime, timezone
import numpy as np
from .recipe import build

FIELDS = "plant_id,line_id,coil_id,heat_id,stand_id,parcel_id,direction,event_utc,available_utc,sequence_no,tag,source,value,unit,quality,measurement_uncertainty,calibration_id,grade_id,recipe_id,operating_state".split(",")
UNIT = dict(force="MN", exit_gauge="mm", temp="degC", speed="m/s"); RANGE = dict(force=(0, 100), exit_gauge=(.1, 400), temp=(-20, 1450), speed=(-40, 40)); MAX_BYTES = 2_000_000

def ts(s):
    d = datetime.fromisoformat(s.replace("Z", "+00:00"))
    if d.tzinfo is None: raise ValueError("timestamp needs a UTC offset")
    return d.timestamp()

def ingest(text):
    if len(text.encode()) > MAX_BYTES: raise ValueError(f"historian CSV must be <= {MAX_BYTES} bytes")
    rd = csv.DictReader(io.StringIO(text.lstrip("\ufeff")))
    if rd.fieldnames != FIELDS: raise ValueError("historian header must be exactly: " + ",".join(FIELDS))
    out = []; seen = set(); last = {}; run = {}
    for i, d in enumerate(rd, 2):
        q = "good"; v = None; e = a = None
        try:
            e, a = ts(d["event_utc"]), ts(d["available_utc"]); v = float(d["value"])
            key = (d["coil_id"], d["stand_id"], d["tag"], d["sequence_no"])
            if d["quality"].lower() not in ("good", "192"): q = "source flagged"
            elif not math.isfinite(v): q = "not finite"
            elif d["tag"] not in UNIT: q = "unmapped tag"
            elif d["unit"] != UNIT[d["tag"]]: q = f"unit {d['unit']!r}, expected {UNIT[d['tag']]}"
            elif a < e - .002: q = "available before event: clock fault"
            elif key in seen: q = "duplicate packet"
            elif not RANGE[d["tag"]][0] <= v <= RANGE[d["tag"]][1]: q = "outside physical range"
            else:
                k = key[:3]; n = run.get(k, (None, 0)); run[k] = (v, n[1] + 1 if n[0] == v else 1)
                if run[k][1] >= 6: q = "frozen value"
            seen.add(key)
        except (ValueError, KeyError, TypeError) as ex: q = f"unreadable: {ex}"
        out.append(dict(row=i, event=e, available=a, value=v, decision=q, **{k: d.get(k) for k in ("coil_id", "stand_id", "tag", "direction", "operating_state")}))
    return out

def replay(r, text, drift_limit=.10):
    rows = ingest(text); ok = sorted((x for x in rows if x["decision"] == "good"), key=lambda x: (x["available"], x["row"])); P = [p for p in build(r).run()["history"] if p["kind"] == "pass"]; n = len(P); out = []; reo = sum(b["event"] < a["event"] for a, b in zip(ok, ok[1:])); mult = {}
    for x in ok:                                    # adaptation uses only records already available and only the same coil
        if x["tag"] != "force" or x["operating_state"] != "run": continue
        i = int(x["stand_id"]) - 1
        if not 0 <= i < n: continue
        key = (x["coil_id"], i); m = mult.get(key, 1.0); base = P[i]["force"]; out.append(dict(t=x["event"], stand=i + 1, coil=x["coil_id"], measured=x["value"], physics=base, adapted=base * m, coefficient=m)); mult[key] = m + .2 * (x["value"] / base - m)
    t0 = min((o["t"] for o in out), default=0); [o.update(t=o["t"] - t0) for o in out]; dec = {}
    for x in rows: k = x["decision"].split(":")[0]; dec[k] = dec.get(k, 0) + 1
    last = {}; [last.__setitem__((o['coil'], o['stand']), o['coefficient']) for o in out]; dr = {}
    for (c, st), v in last.items(): dr.setdefault(st, []).append(v)
    drift = [dict(stand=st, mean=float(np.mean(v)), spread=float(max(v) - min(v)), alarm=bool(abs(np.mean(v) - 1) > drift_limit)) for st, v in sorted(dr.items())]
    met = lambda k: None if not out else dict(mae=float(np.mean([abs(o[k] - o["measured"]) for o in out])), bias=float(np.mean([o[k] - o["measured"] for o in out])), p95=float(np.quantile([abs(o[k] - o["measured"]) for o in out], .95)))
    return dict(records=len(rows), used=len(ok), reordered=reo, decisions=dec, points=out[:3000], metrics=dict(physics=met("physics"), adapted=met("adapted")), drift=drift, drift_limit=drift_limit, rejected=[x for x in rows if x["decision"] != "good"][:50], note="One-step-ahead scoring. Passive replay cannot show a causal plant improvement.", plant_write=False)

def synthetic_history(r, coils=3, per=40, seed=11):
    P = [p for p in build(r).run()["history"] if p["kind"] == "pass"]; g = np.random.default_rng(seed); L = [",".join(FIELDS)]; t = 1_790_000_000.0; f = lambda x: datetime.fromtimestamp(x, timezone.utc).isoformat(timespec="milliseconds"); sq = 0
    for c in range(coils):
        bias = g.normal(.03, .02)
        for k in range(per):
            t += .5
            for i, p in enumerate(P):
                sq += 1; v = p["force"] * (1 + bias + .01 * math.sin(k / 6) + g.normal(0, .008)); un, q = "MN", "good"
                if sq % 97 == 0: v *= 9.80665; un = "tf"
                if sq % 131 == 0: q = "bad"
                L.append(",".join(map(str, ["Industry-X", "L1", f"C{c+1:03d}", f"H{c//2+1:02d}", i + 1, k, "+1", f(t), f(t + .05 + (1.2 if sq % 53 == 0 else 0)), sq, "force", "SYNTHETIC", round(v, 4), un, q, .02, "cal-01", r["mode"], "R1", "run"])))
                if sq % 89 == 0: L.append(L[-1])
        t += 20
    return "\n".join(L) + "\n"
