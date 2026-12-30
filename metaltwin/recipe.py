"""Compact recipe -> DigitalTwin, plus automatic pass scheduling used by the plant flowsheet and optimizer."""
from __future__ import annotations
import math
from .materials import load_material, Material
from .stages import RollingPass, CoolingSection, ProcessSequence
from .twin import DigitalTwin

HOT = dict(mode="hot", entry=18, exits=[12, 8, 5.6, 4.15, 3.25, 2.6], width=1250, radius=350, speed=12, friction=.27, temp=1070, tension=8, dwell=.85, inter_htc=320, cool_time=4, cool_htc=700, grid=.4, hybrid=False, limit_MN=32, limit_MW=19)
COLD = dict(mode="cold", entry=2.4, exits=[1.75, 1.3, .98, .77, .65], width=1150, radius=240, speed=18, friction=.085, temp=35, tension=85, dwell=.55, inter_htc=2400, cool_time=1.2, cool_htc=1400, grid=.4, hybrid=False, limit_MN=24, limit_MW=12)
# Cases inside published operating windows. Synthetic; the two reference fixtures above stay unchanged for regression.
HOT_TYPICAL = dict(HOT, entry=32, exits=[19.2, 12.0, 8.0, 5.6, 4.15, 3.25, 2.6], temp=970, speed=11, friction=.30, cool_time=9, cool_htc=330, limit_MN=40, limit_MW=14)
COLD_TYPICAL = dict(COLD, entry=2.6, exits=[2.05, 1.55, 1.15, .85, .68], speed=20, friction=.05, tension=120)
HOT_NB = dict(HOT_TYPICAL, material="hot_hsla_nb", exits=[20, 13, 9, 6.6, 5.1, 4.2, 3.6], speed=8, cool_htc=480, limit_MN=45)
TYPICAL_EQUIP = dict(interstand_spray_htc=220.0)
PRESET_EQUIP = dict(hot=dict(reference={}, typical=TYPICAL_EQUIP, niobium=dict(interstand_spray_htc=200.0)), cold=dict(reference={}, typical={}))
PRESETS = dict(hot=dict(reference=HOT, typical=HOT_TYPICAL, niobium=HOT_NB), cold=dict(reference=COLD, typical=COLD_TYPICAL))
ROLL_TEMP = dict(hot=60.0, cold=25.0)

def material_of(r) -> Material:
    m = load_material(r.get("material") or r["mode"])
    if m.route != r["mode"]: raise ValueError(f"material {m.name} belongs to the {m.route} route")
    return m

def build(r: dict, material: Material | None = None) -> DigitalTwin:
    ex = list(r["exits"]); H = r["entry"]; st = []; vf = r["speed"]; R = r.get("radii") or [r["radius"]] * len(ex)
    if len(R) != len(ex): raise ValueError("radii must have one value per pass")
    for i, h in enumerate(ex):
        st.append(RollingPass(H, h, r["width"], R[i], vf * ex[-1] / h, r["friction"], r["tension"], r["tension"], ROLL_TEMP[r["mode"]]))
        last = i == len(ex) - 1
        st.append(CoolingSection(r["cool_time"], r["cool_htc"]) if last else CoolingSection(r["dwell"], r["inter_htc"])); H = h
    return DigitalTwin(material or material_of(r), ProcessSequence(tuple(st)), r["temp"], r["grid"], r["hybrid"])

def violations(r: dict, res: dict) -> list[dict]:
    v = []
    for p in (x for x in res["history"] if x["kind"] == "pass"):
        n = p["pass_no"]
        if p["force"] > r["limit_MN"]: v.append(dict(pass_no=n, limit="force", value=p["force"], bound=r["limit_MN"], unit="MN"))
        if p["power"] / 1e3 > r["limit_MW"]: v.append(dict(pass_no=n, limit="power", value=p["power"] / 1e3, bound=r["limit_MW"], unit="MW"))
        if not p["bite_ok"]: v.append(dict(pass_no=n, limit="bite", value=p["bite_angle_deg"], bound=math.degrees(math.atan(r["friction"])), unit="deg"))
    if not res["summary"]["valid"]: v.append(dict(pass_no=None, limit="material domain", value=None, bound=None, unit=""))
    return v

def bite_draft(mu, R): return 2 * R * (1 - math.cos(math.atan(mu)))
def auto_schedule(entry, exit_, n, taper=0.55, dmax=None):
    """Log-reduction split tapering toward the last stand; optional draft ceiling [mm] with the remainder pushed downstream."""
    w = [1 - taper * i / max(1, n - 1) for i in range(n)]; h = entry; out = []
    for i, x in enumerate(w):
        t = h * math.exp(-math.log(h / exit_) * x / sum(w[i:]))
        if dmax and i < n - 1: t = max(t, h - dmax)
        h = t; out.append(h)
    out[-1] = exit_; return out
