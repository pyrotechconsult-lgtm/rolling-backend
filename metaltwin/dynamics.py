"""Time-domain multi-stand simulator (distinct virtual plant). Span tension, transport delay, mill spring, looper relief,
speed ramps, thread-in and tail-out, local gauge/tension loops, disturbances, and a mass/element/energy ledger at every step.

Loads use a linearization of the reduced model about each scheduled pass, with a deliberate parameter mismatch.
Span tension is solved implicitly:  dsigma/dt = (E/L)(v_in,next - v_out)  with  v_out = v_roll (1 + s0 + c(sig_f - sig_b)).
"""
from __future__ import annotations
import math
import numpy as np
from . import physics as ph
from .recipe import build
from .stages import RollingPass

FAULTS = ("none", "force_bias", "failed_spray", "gauge_freeze", "looper_loss")

def gains(r):
    tw = build(r); mat = tw.material; T = tw.initial_temp; eps = 0.0; h = tw.run()["history"]; P = [x for x in h if x["kind"] == "pass"]; out = []
    for p, s in zip(P, tw.sequence.passes):
        pe = 0 if mat.softens else p["cum_strain"] - p["strain"]; f = lambda **k: ph.rolling_force(mat, RollingPass(**{**dict(h_in=s.h_in, h_out=s.h_out, width=s.width, roll_radius=s.roll_radius, speed=s.speed, friction=s.friction, back_tension=s.back_tension, front_tension=s.front_tension), **{a: b for a, b in k.items() if a != "T"}}), k.get("T", p["T_in"]), pe)["force"]
        d = .005 * s.h_in; F = p["force"]
        out.append(dict(F=F, dH=(f(h_in=s.h_in + d) - f(h_in=s.h_in - d)) / 2 / d, dh=(f(h_out=s.h_out + d) - f(h_out=s.h_out - d)) / 2 / d, dT=(f(T=p["T_in"] + 5) - f(T=p["T_in"] - 5)) / 10, ds=(f(back_tension=s.back_tension + 5, front_tension=s.front_tension) - F) / 5, H=s.h_in, h=s.h_out, v=s.speed, T=p["T_in"], Tout=p["T_out"], power=p["power"], L=p["contact_length"]))
    return out, tw

def simulate(r: dict, seconds=60.0, dt=0.05, thread_frac=0.35, accel=1.0, modulus=None, span=None, entry_amp=None, entry_period=9.0, skid_amp=12.0, skid_period=7.0, ecc_um=None, hardness=None, agc=True, monitor=True, looper_mpa_per_m=60.0, draw_step=0.0, draw_at=15.0, fault="none", fault_at=30.0, seed=1, coil_t=None, tail=True, max_points=500) -> dict:
    if fault not in FAULTS: raise ValueError(f"fault must be one of {FAULTS}")
    if seconds / dt > 12000: raise ValueError("seconds/dt must be <= 12000 steps")
    G, tw = gains(r); n = len(G); hot = r["mode"] == "hot"; modulus = modulus or (5.5 if hot else 5.0); entry_amp = (.10 if hot else .012) if entry_amp is None else entry_amp; ecc_um = (4.0 if hot else .8) if ecc_um is None else ecc_um; hardness = hardness or (1.03 if hot else 1.005); Ls = span or (5.5 if hot else 4.5); E = 1.2e5 if hot else 2.05e5; b = r["width"] * 1e-3; rho = tw.material.rho; rng = np.random.default_rng(seed)
    A = {k: np.array([g[k] for g in G]) for k in G[0]}; Kt = looper_mpa_per_m if hot else E / Ls; It = np.zeros(max(n - 1, 0)); dTd = np.array([x["dT_def"] for x in tw.run()["history"] if x["kind"] == "pass"]); A["F"] = A["F"] * hardness; c = 2.0e-4 if hot else 1.5e-4; s0 = .04; sig_ref = float(r["tension"]); vmax = A["v"]
    N = int(seconds / dt) + 1; gap = np.zeros(n); h = A["h"].copy(); Hin = A["H"].copy(); sig = np.full(n + 1, sig_ref); vtrim = np.zeros(n); eccw = vmax / (r["radius"] * 1e-3) * .5
    S_out = np.zeros(n); S_hist = [np.zeros(N + 1) for _ in range(n)]; H_hist = [np.zeros(N + 1) for _ in range(n)]; T_hist = np.zeros((n, N + 1)); 
    for i in range(n): H_hist[i][:] = A["h"][i]; T_hist[i][:] = 0
    m_in = m_out = Eel = 0.0; inv0 = None; rows = []; mon = 0.0; vlast = 0.0; monv = np.eye(n)[-1]; freeze = None; cum_good = cum_off = 0.0; tol = .015 * A["h"][-1]; sp0 = np.arange(n)
    t_acc0 = 6.0 if thread_frac < 1 else 0.0; ramp = max(1e-6, (1 - thread_frac) * vmax[-1] / max(accel, 1e-6)); every = max(1, N // max_points); hx_meas = []; gdelay = max(1, int(round(2.0 / (vmax[-1]) / dt))); maxres = 0.0; ev = []; trip = None
    t_dec = seconds - ramp - 4 if tail else 1e9
    for k in range(N):
        t = k * dt; f = thread_frac if t < t_acc0 else min(1.0, thread_frac + (1 - thread_frac) * (t - t_acc0) / ramp)
        if t > t_dec: f = max(thread_frac, 1 - (1 - thread_frac) * (t - t_dec) / ramp)
        dH0 = entry_amp * math.sin(2 * math.pi * t / entry_period) + rng.normal(0, .0003 * A["H"][0]); dT0 = -skid_amp * max(0, math.sin(2 * math.pi * t / skid_period)) ** 2 if hot else 0.0
        if fault == "failed_spray" and t >= fault_at: dT0 += 15.0 if hot else 8.0
        dTi = np.empty(n); dTi[0] = dT0; Hin[0] = A["H"][0] + dH0
        for i in range(1, n):         # length-based transport between stands
            x = S_out[i - 1] - Ls
            if x > 0: lo = max(0, k - int(Ls / max(vmax[i - 1] * thread_frac * .5, .1) / dt) - 2); Hin[i] = np.interp(x, S_hist[i - 1][lo:k + 1], H_hist[i - 1][lo:k + 1]); dTi[i] = .85 * np.interp(x, S_hist[i - 1][lo:k + 1], T_hist[i - 1][lo:k + 1])
            else: Hin[i] = A["h"][i - 1]; dTi[i] = 0.0
        spd = (np.maximum(f, .05)) ** (.095 if hot else .016) * (1 + (0 if hot else .03 * (1 - f)))
        ecc = ecc_um * 1e-3 * np.sin(eccw * f * t + sp0)
        # loaded gauge: h - h0 = gap + (F-F0)/M, linear in h
        dF0 = A["F"] * (spd - 1) + (A["F"] - A["F"] / hardness) + A["dH"] * (Hin - A["H"]) + A["dT"] * dTi + A["ds"] * ((sig[:-1] - sig_ref) + (sig[1:] - sig_ref))
        h = A["h"] + (gap + ecc + dF0 / modulus - monv * mon) / (1 - A["dh"] / modulus); F = A["F"] / hardness + dF0 + A["dh"] * (h - A["h"])
        gs = A["ds"] / modulus / (1 - A["dh"] / modulus)          # gauge response to tension [mm/MPa], kept implicit below
        # implicit span tensions, end tensions held by reels/pinch
        vr = vmax * f / (1 + s0) * (1 + vtrim); m = n - 1; vr[-1] *= 1 + vlast
        if draw_step and t >= draw_at: vr[-1] *= 1 + draw_step          # isolated extra downstream draw, for sign tests
        # v_out,i = vr_i (1+s0+c(sig_{i+1}-sig_i)); v_in,i = v_out,i h_i/H_i
        if m > 0:
            kk = Kt * dt; M = np.eye(m); rhs = sig[1:-1].copy(); q = h / Hin
            ag = vr * (1 + s0) * gs / Hin; so = sig.copy()
            for j in range(m):         # span j between stand j and j+1, unknown sig[j+1]
                rhs[j] += kk * (vr[j + 1] * q[j + 1] * (1 + s0) - vr[j] * (1 + s0)); M[j, j] += kk * c * (vr[j + 1] * q[j + 1] + vr[j])
                if j + 1 < m: M[j, j + 1] -= kk * c * vr[j + 1] * q[j + 1]
                else: rhs[j] += kk * c * vr[j + 1] * q[j + 1] * sig[n]
                M[j, j] -= kk * ag[j + 1]; rhs[j] -= kk * ag[j + 1] * so[j + 1]
                if j + 1 < m: M[j, j + 1] -= kk * ag[j + 1]; rhs[j] -= kk * ag[j + 1] * so[j + 2]
                if j > 0: M[j, j - 1] -= kk * c * vr[j]
                else: rhs[j] += kk * c * vr[j] * sig[0]
            sig[1:-1] = np.linalg.solve(M, rhs)
            ds_ = (sig - so); dh_ = gs * (ds_[:-1] + ds_[1:]); h = h + dh_; F = F + dh_ * modulus
        if m > 0 and (sig[1:-1].min() <= 0 or sig[1:-1].max() > (60 if hot else 350)):
            trip = "slack strip" if sig[1:-1].min() <= 0 else "tension above the strip-break guard"; ev.append((t, f"virtual trip: {trip}; run stopped, results after this time are withheld"))
        vo = vr * (1 + s0 + c * (sig[1:] - sig[:-1])); vi = vo * h / Hin
        # local loops: looper-angle / tension speed cascade (upstream stands move together) and gaugemeter AGC
        if m > 0:
            err = sig[1:-1] - sig_ref; on = not (fault == "looper_loss" and t >= fault_at)
            if on:
                if hot: kp = 4.0 / (Kt * vmax[:-1]); It += dt * 1.5 * kp * err; adj = kp * err + It
                else: gap[1:] -= dt * .002 * err; adj = It          # cold: the downstream gap holds span tension
            else: adj = It
            vtrim[:-1] = np.cumsum(adj[::-1])[::-1]
        Fm = F * (1.06 if fault == "force_bias" and t >= fault_at else 1.0)
        if agc and t > 1:
            dg = dt / .3 * .65 * ((Fm - A["F"] / hardness) / modulus + gap)
            if hot: gap -= dg
            else: gap[0] -= dg[0]                             # cold: gaugemeter on stand 1, mass flow sets the exit gauge
        hx_meas.append(h[-1]); zz = hx_meas[max(0, k - gdelay)]
        if fault == "gauge_freeze" and t >= fault_at: freeze = freeze if freeze is not None else zz; zz = freeze
        if monitor and t > 1:
            if hot: mon += dt * .8 * (zz - A["h"][-1])
            else: vlast += dt * .5 * (zz - A["h"][-1]) / A["h"][-1]          # cold: last-stand speed ratio trims exit gauge
            vlast = max(-.05, min(.05, vlast))
        S_out += vo * dt
        for i in range(n): S_hist[i][k + 1] = S_out[i]; H_hist[i][k] = h[i]; H_hist[i][k + 1] = h[i]; T_hist[i][k] = dTi[i] + dTd[i] * (F[i] / A["F"][i] * hardness - 1); T_hist[i][k + 1] = T_hist[i][k]
        # ledgers [kg, kWh]
        mi = rho * b * Hin[0] * 1e-3 * vi[0] * dt; mo = rho * b * h[-1] * 1e-3 * vo[-1] * dt; m_in += mi; m_out += mo
        Pw = A["power"] * f * F / (A["F"] / hardness) * 1.0; Eel += Pw.sum() / .93 * dt / 3600; hx = (h[-1] - A["h"][-1])
        if abs(hx) <= tol: cum_good += mo
        else: cum_off += mo
        inv = 0.0
        if k % every == 0 or k == N - 1 or trip:
            for i in range(n - 1):
                g = np.linspace(max(0, S_out[i] - Ls), S_out[i], 40); lo = max(0, k - 400 - int(Ls / max(vmax[i] * thread_frac * .5, .1) / dt)); prof = np.interp(g, S_hist[i][lo:k + 2], H_hist[i][lo:k + 2]); inv += rho * b * 1e-3 * (float(np.trapezoid(prof, g)) + max(0.0, Ls - S_out[i]) * A["h"][i])
            if inv0 is None: inv0 = inv - (mi - mo)
            res = (m_in - m_out - (inv - inv0)); maxres = max(maxres, abs(res) / max(m_in, inv))
            rows.append(dict(t=t, speed=float(vo[-1]), h_exit=float(h[-1]), h_err_um=float(hx * 1e3), h=[float(v) for v in h], H_in=float(Hin[0]), force=[float(v) for v in F], tension=[float(v) for v in sig[1:-1]], power=[float(v) for v in Pw], gap=[float(v) * 1e3 for v in gap - monv * mon], T_exit=float(G[-1]["Tout"] + T_hist[-1][k]), mass_in=m_in / 1e3, mass_out=m_out / 1e3, inventory=inv / 1e3, mass_residual=res / 1e3, energy_kWh=Eel, kWh_t=Eel / max(m_out / 1e3, 1e-6), good=cum_good / 1e3, off=cum_off / 1e3))
        if trip: break
    e = np.array([x["h_err_um"] for x in rows if t_acc0 + ramp < x["t"] < t_dec] or [0]); ten = np.array([x["tension"] for x in rows]) if n > 1 else np.zeros((1, 1)); ch = tw.material.chem; fe = 1 - sum(ch.values()) / 100
    zone = lambda x: "head" if x["t"] < t_acc0 + ramp else "tail" if x["t"] > t_dec else "body"; Z = {}
    for x in rows: Z.setdefault(zone(x), []).append(x["h_err_um"])
    zones = {k: dict(n=len(v), bias_um=float(np.mean(v)), sd_um=float(np.std(v)), p95_um=float(np.quantile(np.abs(v), .95))) for k, v in Z.items()}
    fl = lambda o: {k: fl(v) for k, v in o.items()} if isinstance(o, dict) else [fl(v) for v in o] if isinstance(o, list) else float(o) if isinstance(o, np.floating) else o
    return fl(dict(trace=rows, zones=zones, summary=dict(steps=k + 1, completed=trip is None, trip=trip, dt=dt, stands=n, gauge_rms_um=float((e ** 2).mean() ** .5), gauge_p95_um=float(np.quantile(abs(e), .95)), tension_min=float(ten.min()), tension_max=float(ten.max()), mass_in_t=m_in / 1e3, mass_out_t=m_out / 1e3, mass_closure_max=maxres, energy_kWh_per_good_t=Eel / max(cum_good / 1e3, 1e-6), off_gauge_t=cum_off / 1e3, good_t=cum_good / 1e3, tolerance_um=tol * 1e3,
                elements=dict(Fe=fe * m_out / 1e3, **{k: v / 100 * m_out / 1e3 for k, v in ch.items()})), events=[dict(t=a, text=b_) for a, b_ in ev] + ([dict(t=fault_at, text=f"injected fault: {fault}")] if fault != "none" else []), target_mm=A["h"].tolist(), label="SIMULATED virtual plant"))
