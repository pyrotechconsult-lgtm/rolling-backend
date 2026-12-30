"""Industrial-fidelity route study: slab-equilibrium bite + through-thickness heat + metallurgy + scale + ledgers, tracked in time."""
from __future__ import annotations
import math
import numpy as np
from . import mechanics as mx, metallurgy as me, oxidation as ox, rolls
from .thermal import Slab, biot
from .physics import SQ
from .recipe import material_of, ROLL_TEMP
from .twin import EFFICIENCY
from .stages import RollingPass

EQUIP = dict(span_m=None, contact_htc=None, emissivity=0.80, conv_htc=60.0, interstand_spray_htc=0.0, emulsion_htc=6000.0, mill_modulus=None, high=4, bur_dia=None, barrel=None, bend_kN=None, bend_limit_kN=1200.0, roll_crown=0.0,
             thermal_crown=None, entry_crown=0.0, initial_scale_um=12.0, d_gamma0=60.0, coolant=25.0, contact_friction_split=0.5, stand_limits_torque=None, rot_bottom_ratio=0.9, flow_law="shida", srx_model="hodgson", nb_prefactor=3e-6, scale_resistance=True, k_scale=3.0, cold_mu_speed=0.0)
def equip(r, e=None):
    q = dict(EQUIP); q.update({k: v for k, v in (e or {}).items() if v is not None}); hot = r["mode"] == "hot"
    q["span_m"] = q["span_m"] or (5.5 if hot else 4.5); q["contact_htc"] = q["contact_htc"] or (20000.0 if hot else 12000.0); q["mill_modulus"] = q["mill_modulus"] or (5.5 if hot else 5.0)
    q["bur_dia"] = q["bur_dia"] or (1450.0 if hot else 1400.0); q["barrel"] = q["barrel"] or r["width"] + 300.0; q["entry_crown"] = q["entry_crown"] if e and e.get("entry_crown") is not None else (.0035 if hot else .010) * r["entry"]
    if q["thermal_crown"] is None: q["thermal_crown"] = .03 if hot else .07
    return q

def stress_fn(r, mat, prior, T, law="shida"):
    if r["mode"] == "hot":
        C = mat.chem.get("C", .05); f = 1.0 + 4.0 * mat.chem.get("Nb", 0) + .06 * max(0, mat.chem.get("Mn", 0) - .5)
        g = mx.FLOW[law]; return lambda e, rate: f * g(C, T, min(prior + e, 0.7), rate)
    return lambda e, rate: mat.flow_stress(prior + e, rate, T)

def groups(R, Rf, H, h, L, mu, hc, T, tc, Q, M, met, hold):
    """Dimensionless groups that say which simplifications are safe in this pass."""
    from .thermal import k_steel, cp_steel
    hm = (H + h) / 2; a = float(k_steel(T)) / (7850 * float(cp_steel(T))); t50 = met.get("t50")
    return dict(shape_factor=L / hm, R_over_h=Rf / h, friction_hill=mu * L / hm, biot=biot(hm, hc, T), fourier=a * tc / (hm * 5e-4) ** 2, stiffness_ratio=Q / M, hold_over_t50=hold / t50 if t50 else None,
                regime="uniform deformation" if L / hm >= 1 else "inhomogeneous, slab method is weak" if L / hm < .5 else "partly inhomogeneous")

def study(r: dict, equipment: dict | None = None, material=None, profiles=True) -> dict:
    mat = material or material_of(r); q = equip(r, equipment); hot = r["mode"] == "hot"; ch = mat.chem; b = r["width"]; ex = r["exits"]; vf = r["speed"]
    if q["flow_law"] not in mx.FLOW: raise ValueError(f"flow_law must be one of {sorted(mx.FLOW)}")
    if q["srx_model"] not in ("hodgson", "sellars"): raise ValueError("srx_model must be hodgson or sellars")
    s = Slab(r["entry"], r["temp"], 15, mat.rho); Tr = ROLL_TEMP[r["mode"]]; Tc = q["coolant"]; R = r.get("radii") or [r["radius"]] * len(ex)
    ml = None
    if r["hybrid"]:
        from .learning import active_model; ml = active_model()
    mdot = mat.rho * b * ex[-1] * 1e-6 * vf; t = x = 0.0; scale = q["initial_scale_um"] if hot else 0.0; d = q["d_gamma0"]; er = 0.0; eps = 0.0; warn = []; P = []; path = []; led = []; ok = True
    from .dynamics import gains
    Qs = [-g["dh"] for g in gains(dict(r, hybrid=False))[0]]
    c_prev = q["entry_crown"]; fe_ox = 0.0; Etot = 0.0; H = r["entry"]
    def pt(v, h, where, **k): path.append(dict(t=t, x=x, T_mean=s.mean, T_surf=s.surf()[0], T_bottom=s.surf()[1], T_core=float(s.T[7]), h=h, v=v, scale=scale, grain=d if hot else None, retained=er if hot else eps, energy=Etot, zone=where, T=[round(float(v), 1) for v in s.T], **k))
    def add(zone, r_, kinds, extra=None, dH0=None, latent=0.0):
        m = mat.rho * s.h; row = dict(zone=zone, radiation=0.0, convection=0.0, spray=0.0, roll=0.0, deformation=0.0, friction=0.0, latent=latent / 1e3)
        for a, nm in zip(r_["top"], kinds): row[nm] -= a / m / 1e3
        for a, nm in zip(r_["bot"], kinds): row[nm] -= a / m / 1e3
        row.update(extra or {}); row["dH"] = (s.Hm - dH0) / 1e3; row["residual"] = row["dH"] - sum(v for k, v in row.items() if k not in ("zone", "dH", "residual")); led.append(row)
    pt(vf * ex[-1] / H, H, "entry")
    for i, h in enumerate(ex):
        T = s.mean; Ts = s.surf()[0]; v = vf * ex[-1] / h; prior = er if hot else eps; fn = stress_fn(r, mat, prior, T, q["flow_law"]); mu = r["friction"] if hot else r["friction"] * (1 - q["cold_mu_speed"] * (1 - math.exp(-v / 10.0))); sl = 0.03; m = None; corr = 0.0
        if T >= mat.melt_point: ok = False; warn.append(f"pass {i+1}: solid domain left"); break
        for _ in range(3):            # roll surface speed consistent with forward slip
            m = mx.slab_pass(H, h, b, R[i], mu, r["tension"], r["tension"], fn, v / (1 + sl), hot=hot)
            if not m["ok"]: break
            sl = m["forward_slip"]
        if not m["ok"]: ok = False; warn.append(f"pass {i+1}: {m['reason']}; prediction withheld from here on"); break
        if m["reason"] != "ok": warn.append(f"pass {i+1}: {m['reason']}")
        g_alpha = math.acos(1 - (H - h) / (2 * R[i])); bite = math.tan(g_alpha) <= r["friction"]
        if not bite: warn.append(f"pass {i+1}: bite needs assistance")
        if ml:
            pr = ml.predict(mat, RollingPass(H, h, b, R[i], v, r["friction"]), T); corr = pr["delta"]
            if not pr["valid"]: warn.append(f"pass {i+1}: hybrid correction withheld ({pr['reason']})")
        F, M, Pw = m["force"] * (1 + corr), m["torque_each"] * (1 + corr), m["power"] * (1 + corr); de = SQ * math.log(H / h); L = m["contact_length"]; vm = v * (1 + h / H) / 2; tc = L * 1e-3 / vm; rate = de / tc
        # heat in the bite: plastic work, friction split, roll contact
        w_pl = mat.beta * m["mean_flow_stress"] * (1 + corr) * 1e6 * de          # J/m3
        q_f = m["friction_heat_w_per_m"] * q["contact_friction_split"] / (v * 1.0)  # J/m2 of strip face
        s.thin((H + h) / 2); H0 = s.Hm; hc = 1 / (1 / q["contact_htc"] + (scale * 1e-6 / q["k_scale"] if hot and q["scale_resistance"] else 0)); bc = [("h", hc, Tr + (25 if hot else 15))]
        qv = np.full(s.n, w_pl / tc); dx = s.h / s.n; qv[0] += q_f / dx / tc; qv[-1] += q_f / dx / tc
        rr = s.advance(tc, bc, bc, qv, dt=tc / 6); mm = mat.rho * s.h
        add(f"Stand {i+1}", rr, ["roll"], dict(deformation=w_pl / mat.rho / 1e3, friction=2 * q_f / mm / 1e3), H0); s.thin(h); t += tc; x += L * 1e-3; scale *= h / H
        e_kwh = Pw / EFFICIENCY / (3.6 * mdot); Etot += e_kwh; To = s.mean
        met = {}
        if hot: er += de; lz = me.lnZ(rate, T)
        else: eps += de
        bend = q["bend_kN"]
        if bend is None:          # secant solve for proportional crown (flat strip) inside the bending range
            fl = lambda B: rolls.stack(F, b, 2 * R[i], q["bur_dia"], q["barrel"], B, q["roll_crown"], 0.0, q["thermal_crown"], 0.0, h, H, c_prev, high=q["high"])["flatness_IU"]
            f0, f1 = fl(0.0), fl(500.0); lim = q["bend_limit_kN"]; bend = max(-lim, min(lim, -f0 * 500.0 / (f1 - f0))) if f1 != f0 else 0.0
        st = rolls.stack(F, b, 2 * R[i], q["bur_dia"], q["barrel"], bend, q["roll_crown"], 0.0, q["thermal_crown"], 0.0, h, H, c_prev, high=q["high"]); c_prev = st["crown_C40_mm"]
        dc = rolls.design_checks(F, M, b, 2 * R[i], q["bur_dia"], q["barrel"], 1.2 * R[i], m["rpm"], high=q["high"])
        pt(v, h, f"Stand {i+1}")
        last = i == len(ex) - 1; dw = r["cool_time"] if last else q["span_m"] / v; H1 = s.Hm; retained_in = er; d_in = d
        if hot:
            soft = me.softening(d, er, rate, T, To, min(dw, q["span_m"] / v), ch.get("Nb", 0.0), ch.get("C", .07), ch.get("N", .005), q["srx_model"], q["nb_prefactor"]); met = {k: soft.get(k) for k in ("mode", "X", "t50", "critical", "d_rex", "t_precip", "pinned")}; d, er_new = soft["d"], soft["strain_left"]
        rec = dict(pass_no=i + 1, h_in=H, h_out=h, T_in=T, T_out=To, T_surf_in=Ts, speed=v, roll_speed=v / (1 + m["forward_slip"]), strain=de, strain_rate=rate, contact_time=tc, force=F, correction=corr, torque_each=M, power=Pw, bite_ok=bite,
                   lever_arm=m["torque_each"] / (m["force"] * L), gap_setup=h - F / q["mill_modulus"], stretch=F / q["mill_modulus"], energy_kWh_per_tonne=e_kwh, co2_kg_per_tonne=e_kwh * r["grid"], biot=biot((H + h) / 2, hc, T), contact_htc=hc, friction_used=mu, law_flags=mx.law_flags(q["flow_law"], ch.get("C", .05), T, de, rate) if hot else [], groups=groups(R[i], m["r_eff"], H, h, L, mu, hc, T, tc, Qs[i], q["mill_modulus"], met, dw if last else q["span_m"] / v), gap_transfer=q["mill_modulus"] / (q["mill_modulus"] + Qs[i]), plastic_stiffness=Qs[i], metallurgy=met, retained_strain=er if hot else eps,
                   grain=d if hot else None, scale_um=scale, bend_kN=bend, bend_at_limit=abs(bend) >= q["bend_limit_kN"] - 1e-6, crown=st["crown_C40_mm"], flatness=st["flatness_IU"], shape=st["shape"], shape_profile=dict(y=st["y"], h=st["h"], limits=st["limits_IU"]), roll_checks=dc,
                   **{k: m[k] for k in ("r_eff", "contact_length", "neutral_mm", "forward_slip", "peak_pressure", "mean_pressure", "elastic_exit_MN", "iterations", "force_residual", "mean_flow_stress", "rpm")})
        rec["margins"] = dict(force=1 - F / r["limit_MN"], power=1 - Pw / 1e3 / r["limit_MW"], bite=1 - math.tan(g_alpha) / r["friction"] if r["friction"] else -1, hertz=1 - 1 / dc["sf_hertz"] if dc["sf_hertz"] else None)
        if profiles: rec["bite_profile"] = m["profile"]
        P.append(rec); H = h
        if last: break
        # interstand
        if hot:
            sp = q["interstand_spray_htc"]; bc = [("rad", q["emissivity"], 30.0), ("h", q["conv_htc"], 30.0), ("h", sp, Tc)]; kinds = ["radiation", "convection", "spray"]
        else: bc = [("h", q["emulsion_htc"] * .35, 50.0), ("h", 40.0, 30.0)]; kinds = ["spray", "convection"]
        n = 6; tt = np.zeros(len(bc)); bb = tt.copy()
        for j in range(n):
            a = s.advance(dw / n, bc, bc, dt=dw / n); tt += a["top"]; bb += a["bot"]; t += dw / n; x += q["span_m"] / n
            if hot:
                old = scale; scale = ox.grow_scale(scale, s.surf()[0], dw / n); fe_ox += ox.fe_loss(scale - old) * 2 / (mat.rho * h * 1e-3) * 1e3
            pt(v, h, f"Span {i+1}-{i+2}")
        add(f"Span {i+1}-{i+2}", dict(top=tt, bot=bb), kinds, None, H1)
        if hot: er = er_new
    out_met = None
    if ok:
        dw = r["cool_time"]; H1 = s.Hm; n = max(40, int(dw / .08)); dt = dw / n; Tfd = s.mean; lat = 0.0; tt, bb = np.zeros(3), np.zeros(3); trf = me.Transformation(ch, d, er) if hot else None; T0 = s.mean; ph = []
        for j in range(n):
            if hot:
                Ts = s.surf()[0]; boil = 1.0 if Ts > 550 else 1.0 + 1.2 * (550 - max(Ts, 300)) / 250      # film to transition boiling trend
                z = j / n; on = .08 < z < .85; sp = r["cool_htc"] * boil * (1.0 if on else 0.05)
                top = [("rad", q["emissivity"], 30.0), ("h", q["conv_htc"], 30.0), ("h", sp, Tc)]; bot = [("rad", q["emissivity"], 30.0), ("h", q["conv_htc"], 30.0), ("h", sp * q["rot_bottom_ratio"], Tc)]
                dX = trf.step(s.mean, dt); qv = dX * trf.LATENT * mat.rho / dt; lat += dX * trf.LATENT
                a = s.advance(dt, top, bot, qv, dt=dt); old = scale; scale = ox.grow_scale(scale, s.surf()[0], dt); fe_ox += ox.fe_loss(scale - old) * 2 / (mat.rho * H * 1e-3) * 1e3
            else:
                bc = [("h", r["cool_htc"], 25.0), ("h", 40.0, 30.0), ("h", 0.0, 25.0)]; a = s.advance(dt, bc, bc, dt=dt)
            tt += a["top"]; bb += a["bot"]; t += dt; x += vf * dt
            if j % 2 == 1: pt(vf, H, "Run-out table" if hot else "Exit cooling", **({"phases": dict(trf.f)} if hot else {}))
        add("Run-out table" if hot else "Exit cooling", dict(top=tt, bot=bb), ["radiation", "convection", "spray"] if hot else ["spray", "convection", "radiation"], None, H1, lat)
        cr = (Tfd - s.mean) / dw if dw else 0
        if hot:
            at_coiler = dict(trf.f); tc_ = 0.0
            while trf.f["austenite"] > 1e-3 and tc_ < 7200: dtc = 0.5 + tc_ * .05; trf.step(s.mean, dtc); tc_ += dtc
            f = trf.f; da = me.ferrite_grain(ch, d, cr, er); fc = dict(f)
            pr = me.properties(ch, da, f); ct = me.critical_temps(ch, H)
            out_met = dict(austenite_grain=d, retained_strain=er, ferrite_grain=da, phases_at_coiler=at_coiler, phases_final=fc, coil_transformation_s=tc_, cooling_rate=cr, YS=pr["YS"], TS=pr["TS"], basis=pr["basis"], critical_temps=ct, coiling_temp=s.mean, delivery_temp=Tfd, fayalite=ox.fayalite(ch.get("Si", 0), r["temp"]),
                           solution_temps=dict(NbCN=me.nb_solution_temp(ch.get("C", .05), ch.get("N", .004), ch.get("Nb", 0)), AlN=me.aln_solution_temp(ch.get("Al", 0), ch.get("N", 0)), MnS=me.mns_solution_temp(ch.get("Mn", 0), ch.get("S", 0))))
            if s.mean > ct["Ar3"]: warn.append("strip is still above Ar3 at the coiler")
            if Tfd < ct["Ar3"]: warn.append("finishing delivery temperature is below the Ar3 estimate: two-phase rolling")
        else: out_met = dict(total_strain=eps, YS_as_rolled=mat.flow_stress(eps, 1e-3, 25), note="hardening-curve value at the exit strain; hot-austenite models are suppressed for cold rolling")
    seen = {}
    for p in P:
        for f in p["law_flags"]: seen.setdefault(f if "carbon" in f else ("strain rate is above 100 1/s" if "rate" in f else "temperature or strain is outside the fitted range"), []).append(str(p["pass_no"]))
    for k, v in seen.items(): warn.append(f"{q['flow_law'].title()} flow-stress law is extrapolated: {k}" + ("" if "carbon" in k else f" (stand {', '.join(v)})"))
    for p in P:
        if p["metallurgy"].get("pinned"): warn.append(f"pass {p['pass_no']}: Nb(C,N) precipitation starts after {p['metallurgy']['t_precip']:.1f} s and stops softening")
        if p["groups"]["shape_factor"] < .5: warn.append(f"pass {p['pass_no']}: contact length is below half the mean thickness; use an inhomogeneous model")
    o_in = fe_ox * (1 / ox.FE_IN_FEO - 1); bal = dict(basis="kg per tonne entering the mill", steel_in=1000.0, oxygen_in=o_in, steel_out=1000 - fe_ox, scale_out=fe_ox + o_in, residual=0.0, elements=[dict(element=k, in_kg=v * 10, out_kg=v * 10) for k, v in ch.items()])
    bal["elements"].insert(0, dict(element="Fe", in_kg=1000 - 10 * sum(ch.values()), out_kg=1000 - 10 * sum(ch.values()) - fe_ox)); bal["residual"] = bal["steel_in"] + o_in - bal["steel_out"] - bal["scale_out"]
    summ = dict(fidelity="industrial, uncalibrated", valid=ok, peak_force_MN=max((p["force"] for p in P), default=0), peak_power_kW=max((p["power"] for p in P), default=0), peak_pressure_MPa=max((p["peak_pressure"] for p in P), default=0), energy_kWh_per_tonne=Etot, co2_kg_per_tonne=Etot * r["grid"], mass_rate_t_h=mdot * 3.6,
                exit_temp_C=P[-1]["T_out"] if P else None, final_temp_C=s.mean if ok else None, scale_um=scale, heat_residual_max_kJ_kg=max((abs(l["residual"]) for l in led), default=0), elapsed_s=t, equipment=q)
    from .benchmarks import windows
    return dict(windows=windows(r, P, summ, out_met), passes=P, path=path, ledger=led, metallurgy=out_met, balance=bal, summary=summ, warnings=warn)
