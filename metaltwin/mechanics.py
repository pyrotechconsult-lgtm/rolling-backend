"""Industrial-fidelity roll bite: numerical slab equilibrium with neutral point, shear-yield cap,
Hitchcock flattening and an elastic exit zone. Closed forms (Sims; Bland-Ford) are kept as independent benchmarks.

Equilibrium (Orowan homogeneous form), f = h*sigma_comp per unit width, phi from the exit plane:
    exit side   df/dphi = 2 R' p sin(phi) + 2 R' tau cos(phi)
    entry side  df/dphi = 2 R' p sin(phi) - 2 R' tau cos(phi)
    yield       p = f/h + S,  S = 2/sqrt(3) * flow stress,  tau = min(mu p, S/2)
"""
from __future__ import annotations
import math
import numpy as np
from .physics import SQ

E_ROLL, NU_ROLL = 210e3, 0.30      # MPa
E_STRIP_COLD, NU_STRIP = 205e3, 0.30

def _march(f0, phis, h, S, R, mu, sign):
    f = f0; n = len(phis); p = np.empty(n); tau = np.empty(n)
    ph, sn, cs, H, SS = phis.tolist(), np.sin(phis).tolist(), np.cos(phis).tolist(), h.tolist(), S.tolist()
    def slope(i, f):
        pi = f / H[i] + SS[i]; t = min(mu * pi, SS[i] / 2); return 2 * R * (pi * sn[i] + sign * t * cs[i]), pi, t
    k1, p[0], tau[0] = slope(0, f)
    for i in range(1, n):
        d = ph[i] - ph[i - 1]; k2, _, _ = slope(i, f + d * k1); f += d * (k1 + k2) / 2
        k1, p[i], tau[i] = slope(i, f)
    return p, tau

def slab_pass(H, h, width, R, mu, back, front, stress_fn, speed, n=121, hot=True, flatten=True, tol=1e-4, itmax=60):
    """stress_fn(strain_in_pass, rate) -> flow stress [MPa]. Lengths mm, speed is roll surface speed [m/s]."""
    dh = H - h; Rf = R; F = 0.0; ok = False; it = 0; hist = []
    if mu <= 0: mu = 1e-4
    for it in range(1, itmax + 1):
        a = math.sqrt(dh / Rf); ph = np.linspace(0, a, n); hh = h + Rf * ph ** 2
        eps = np.maximum(SQ * np.log(H / hh), 0.0); L = math.sqrt(Rf * dh)
        rate = np.maximum(SQ * 2 * speed * 1e3 * ph / hh * (h * 1.0 / hh), 0.05 * SQ * math.log(H / h) * speed * 1e3 / L)
        s = np.array([stress_fn(float(e), float(r)) for e, r in zip(eps, rate)]) if n <= 41 else np.interp(ph, ph[::4], [stress_fn(float(e), float(r)) for e, r in zip(eps[::4], rate[::4])])
        S = SQ * s
        if front >= S[0] or back >= S[-1]: return dict(ok=False, reason="tension reaches yield", iterations=it)
        pe, te = _march(-front * h, ph, hh, S, Rf, mu, +1)
        pi, ti = _march(-back * H, ph[::-1], hh[::-1], S[::-1], Rf, mu, -1); pi, ti = pi[::-1], ti[::-1]
        d = pe - pi; exit_side = d < 0
        # neutral point where the two hills cross
        if d[0] >= 0: phn = 0.0
        elif d[-1] <= 0: phn = a
        else:
            j = int(np.argmax(d >= 0)); phn = float(ph[j - 1] + (ph[j] - ph[j - 1]) * (-d[j - 1]) / (d[j] - d[j - 1]))
        p = np.minimum(pe, pi); tau = np.where(exit_side, -te, ti)       # + drives the strip forward
        P = float(np.trapezoid(p * np.cos(ph) + tau * np.sin(ph), ph)) * Rf
        Pel = 0.0
        if not hot:     # elastic exit recovery arc (Ford, Ellis and Bland form)
            Pel = 2 / 3 * math.sqrt(R * h * (1 - NU_STRIP ** 2) / E_STRIP_COLD) * max(S[0] - front, 0) ** 1.5
        Fn = (P + Pel) * width / 1e6
        Rn = R * (1 + 16 * (1 - NU_ROLL ** 2) * Fn * 1e6 / (math.pi * E_ROLL * width * dh)) if flatten else R
        hist.append(Fn)
        if abs(Fn - F) <= tol * Fn and abs(Rn - Rf) <= tol * Rf: ok = True; F = Fn; break
        F = Fn; Rf = Rf + 0.6 * (Rn - Rf)
        if Rf > 25 * R: return dict(ok=False, reason="flattening diverged: thin/hard strip needs a non-circular contact model", iterations=it)
        if not flatten: ok = True; break
    if not ok: return dict(ok=False, reason="flattening iteration cap reached", iterations=it)
    G = float(np.trapezoid(tau, ph)) * R * Rf * width * 1e-6                 # N.mm to kN.m, per roll
    hn = h + Rf * phn ** 2; slip = hn * math.cos(phn) / h - 1; w = speed / (R * 1e-3)
    reason = "ok"
    if phn <= 0: reason = "no neutral point: backward slip over the whole arc (skidding)"
    elif phn >= a: reason = "neutral point at entry: forward slip over the whole arc"
    q_fric = float(np.trapezoid(np.abs(tau * speed * (1 - hn / hh)), ph)) * Rf * 1e-3 * 1e6      # W per m width, one face
    out = dict(ok=True, reason=reason, force=F, torque_each=G, power=2 * G * w, r_eff=Rf, contact_length=math.sqrt(Rf * dh), neutral_mm=Rf * phn, forward_slip=slip,
                peak_pressure=float(p.max()), mean_pressure=F * 1e6 / (width * math.sqrt(Rf * dh)), elastic_exit_MN=Pel * width / 1e6, iterations=it, force_residual=abs(hist[-1] - hist[-2]) / F if len(hist) > 1 else 0.0,
                mean_flow_stress=float(s.mean()), friction_heat_w_per_m=q_fric, v_exit=speed * (1 + slip), v_entry=speed * (1 + slip) * h / H, omega=w, rpm=60 * w / (2 * math.pi),
                profile=dict(x=(Rf * ph).tolist(), p=p.tolist(), tau=tau.tolist(), h=hh.tolist(), S=S.tolist()))
    return {k: (float(v) if isinstance(v, np.floating) else v) for k, v in out.items()}

def sims_force(H, h, width, R, sigma_mean):
    """Sims (1954) hot rolling geometry factor Qp with sticking friction. Force [MN]."""
    r = (H - h) / H; a = math.sqrt(r / (1 - r)); X = math.sqrt(R / h)
    phn_t = math.pi / 8 * math.log(1 - r) / X + 0.5 * math.atan(a)          # sqrt(R/h)*phi_n = tan(phn_t)
    hn = h * (1 + math.tan(phn_t) ** 2)
    Q = math.pi / (2 * a) * math.atan(a) - math.pi / 4 - X / a * math.log(hn / h) + X / (2 * a) * math.log(1 / (1 - r))
    return SQ * sigma_mean * width * math.sqrt(R * (H - h)) * Q / 1e6, Q

def bland_ford_force(H, h, width, R, mu, back, front, sigma_fn, n=2001):
    """Bland and Ford (1948) closed-form pressure for slipping friction. Force [MN], R already flattened."""
    a = math.sqrt((H - h) / R); ph = np.linspace(0, a, n); hh = h + R * ph ** 2; S = SQ * np.array([sigma_fn(SQ * math.log(H / v)) for v in hh])
    HH = 2 * math.sqrt(R / h) * np.arctan(math.sqrt(R / h) * ph)
    pe = S * hh / h * (1 - front / S[0]) * np.exp(mu * HH); pi = S * hh / H * (1 - back / S[-1]) * np.exp(mu * (HH[-1] - HH))
    return float(np.trapezoid(np.minimum(pe, pi), ph)) * R * width / 1e6

def shida(C, T, strain, rate):
    """Shida (1969) carbon-steel hot flow stress [MPa]. T degC. Published validity: C 0.07-1.2 %, 700-1200 degC, strain < 0.7, rate < 100 /s; law_flags() reports any use outside it."""
    C = max(C, 0.01); t = (T + 273.15) / 1000; Td = 0.95 * (C + 0.41) / (C + 0.32); n = 0.41 - 0.07 * C
    e = max(strain, 1e-3) / 0.2; f = 1.3 * e ** n - 0.3 * e; rr = max(rate, 0.1) / 10
    if t >= Td: sf = 0.28 * math.exp(5 / t - 0.01 / (C + 0.05)); m = (-0.019 * C + 0.126) * t + 0.075 * C - 0.05
    else:
        g = 30 * (C + 0.9) * (t - 0.95 * (C + 0.49) / (C + 0.42)) ** 2 + (C + 0.06) / (C + 0.09)
        sf = 0.28 * g * math.exp(5 / Td - 0.01 / (C + 0.05)); m = (0.081 * C - 0.154) * t - 0.019 * C + 0.207 + 0.027 / (C + 0.32)
    return 9.80665 * sf * max(f, 0.2) * rr ** m

def misaka(C, T, strain, rate):
    """Misaka (1967) austenite flow stress [MPa], C-Mn steels, T degC. Coefficients are a textbook reproduction (no DOI)."""
    K = T + 273.15; return 9.80665 * math.exp(0.126 - 1.75 * C + 0.594 * C ** 2 + (2851 + 2968 * C - 1120 * C ** 2) / K) * max(strain, 1e-3) ** 0.21 * max(rate, 0.1) ** 0.13
FLOW = dict(shida=shida, misaka=misaka)
def law_flags(law, C, T, strain, rate):
    f = []
    if law == "shida" and C < .07: f.append(f"carbon {C:g} % is below 0.07 %")
    if not 700 <= T <= 1200: f.append(f"{T:.0f} degC is outside 700-1200 degC")
    if strain > .7: f.append(f"strain {strain:.2f} is above 0.7")
    if rate > 100: f.append(f"strain rate {rate:.0f} 1/s is above 100 1/s")
    return f

def solve_gap(force_of_h, gap, modulus, H, lo=None, hi=None, tol=1e-7):
    """Prediction mode: find exit gauge h with h = gap + F(h)/M. Returns h, residual, iterations or a reason."""
    lo = lo or max(0.45 * H, 1e-3); hi = hi or 0.999 * H; r = lambda h: h - gap - force_of_h(h) / modulus
    a, b = r(lo), r(hi)
    if a * b > 0: return dict(ok=False, reason="no physical root in the bracket", residual=None)
    for i in range(80):
        m = (lo + hi) / 2; c = r(m)
        if a * c <= 0: hi = m
        else: lo, a = m, c
        if hi - lo < tol: break
    m = (lo + hi) / 2; return dict(ok=True, h=m, residual=r(m), iterations=i + 1)
