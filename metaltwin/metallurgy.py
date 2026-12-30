"""Hot-strip metallurgy: recrystallization, grain growth, precipitation potential, transformation, properties; cold annealing.

Recrystallization/grain/property forms: Hodgson and Gibbs, ISIJ Int. 32 (1992) 1329 (C-Mn steels), coefficients as
commonly reproduced; re-verify against the paper before any site use. Transformation is a generic additive JMAK PROXY.
"""
from __future__ import annotations
import math
from .units import R_GAS as R, KELVIN
Qd = 312e3

def lnZ(rate, T): return math.log(max(rate, 1e-6)) + Qd / (R * (T + KELVIN))
def peak_strain(d0, lz): return 5.6e-4 * d0 ** 0.3 * math.exp(0.17 * lz)

Q_PPT = 400e3     # J/mol in Z for Nb precipitation. Not stated in the source consulted; 312e3 gives start times about 90x longer. Verify.
def nb_supersaturation(C, N, nb, T): return nb * (C + 12 / 14 * N) / 10 ** (2.26 - 6770 / (T + KELVIN))
def precipitation_start(strain, rate, T_pass, T_hold, C, N, nb, prefactor=3e-6):
    """Dutta and Sellars (1987) time for 5 % strain-induced Nb(C,N) precipitation [s]. Hodgson uses prefactor 6e-6. None when not supersaturated."""
    if nb <= 0 or strain <= .02: return None
    ks = nb_supersaturation(C, N, nb, T_hold); K = T_hold + KELVIN
    if ks <= 1.05: return None
    Z = math.log(max(rate, 1e-6)) + Q_PPT / (R * (T_pass + KELVIN)); return prefactor / nb / strain * math.exp(-.5 * Z + 270e3 / (R * K) + min(60.0, 2.5e10 / (K ** 3 * math.log(ks) ** 2)))
def srx_t50(d0, strain, T, nb=0.0, model="hodgson"):
    """Static recrystallization half time [s] and Avrami exponent. hodgson: C-Mn form; sellars: 2.5e-19 d0^2 e^-4 exp(300 kJ/RT), k = 1.7.
    With nb >= 0.012 % both use the Nb form (-5.24 + 550 Nb)e-18 d0^2 e^(-4 + 77 Nb) exp(330 kJ/RT)."""
    K = T + KELVIN
    if nb >= .012: return (-5.24 + 550 * nb) * 1e-18 * d0 ** 2 * strain ** (-4 + 77 * nb) * math.exp(330e3 / (R * K)), 1.0
    if model == "sellars": return 2.5e-19 * d0 ** 2 * strain ** -4 * math.exp(300e3 / (R * K)), 1.7
    return 2.3e-15 * strain ** -2.5 * d0 ** 2 * math.exp(230e3 / (R * K)), 1.0

def softening(d0, strain, rate, T_pass, T_hold, seconds, nb=0.0, C=0.07, N=0.005, model="hodgson", prefactor=3e-6):
    """Interpass softening of retained strain. d0 um, seconds, T degC. In Nb steels softening stops when precipitation starts."""
    lz = lnZ(rate, T_pass); ep = peak_strain(d0, lz); ec = 0.8 * ep; Tk = T_hold + KELVIN; Tp = T_pass + KELVIN
    if strain < 0.02: return dict(mode="none", X=0.0, t50=None, d_rex=d0, d=d0, strain_left=strain, critical=ec)
    if strain > ec:
        mode = "MRX"; t50 = 1.1 * math.exp(-0.8 * lz) * math.exp(230e3 / (R * Tk)); dr = 2.6e4 * math.exp(-0.23 * lz); n = 1.5
    else:
        mode = "SRX"; t50, n = srx_t50(d0, strain, T_hold, nb, model); dr = min(d0, 343 * strain ** -0.5 * d0 ** 0.4 * math.exp(-45e3 / (R * Tp)))
    tp = precipitation_start(strain, rate, T_pass, T_hold, C, N, nb, prefactor); held = tp is not None and tp < seconds
    if held: seconds = tp
    X = 1 - math.exp(-math.log(2) * (seconds / t50) ** n) if seconds > 0 else 0.0
    d = X ** (4 / 3) * dr + (1 - X) ** 2 * d0 if X < 0.95 else grow(dr, max(0.0, seconds - 4.3 * t50), T_hold, mode)
    return dict(mode=mode, X=X, t50=t50, d_rex=dr, d=max(d, 3.0), strain_left=strain * (1 - X), critical=ec, t_precip=tp, pinned=held)

def grow(d, seconds, T, mode="SRX"):
    Tk = T + KELVIN; a, b = (4.0e7, 1.5e27) if mode == "SRX" else (1.2e7, 8.2e25)
    t1 = min(seconds, 1.0); d = math.sqrt(d * d + a * t1 * math.exp(-113e3 / (R * Tk)))
    if seconds > 1: d = (d ** 7 + b * (seconds - 1) * math.exp(-400e3 / (R * Tk))) ** (1 / 7)
    return d

def nb_solution_temp(C, N, nb):
    """Irvine: log[Nb][C + 12N/14] = 2.26 - 6770/T(K). degC."""
    if nb <= 0: return 0.0
    return 6770 / (2.26 - math.log10(nb * (C + 12 * N / 14))) - KELVIN
def aln_solution_temp(al, n): return 6770 / (1.03 - math.log10(al * n)) - KELVIN if al > 0 and n > 0 else 0.0
def mns_solution_temp(mn, s): return 9020 / (2.929 - math.log10(mn * s)) - KELVIN if mn > 0 and s > 0 else 0.0

def critical_temps(ch, thickness=8.0):
    """Andrews (1965) Ae3 and Ms; Ar3 of Ouchi et al. (1982) with Mo and thickness terms (fitted to controlled-rolled plate; strip is an extrapolation). degC."""
    g = ch.get; C = g("C", 0)
    ae3 = 910 - 203 * math.sqrt(C) - 15.2 * g("Ni", 0) + 44.7 * g("Si", 0) - 30 * g("Mn", 0) + 700 * g("P", 0) + 400 * g("Al", 0) * 0.5 - 11 * g("Cr", 0) - 20 * g("Cu", 0)
    ae1 = 723 - 10.7 * g("Mn", 0) - 16.9 * g("Ni", 0) + 29.1 * g("Si", 0) + 16.9 * g("Cr", 0)
    ar3 = 910 - 310 * C - 80 * g("Mn", 0) - 20 * g("Cu", 0) - 15 * g("Cr", 0) - 55 * g("Ni", 0) - 80 * g("Mo", 0) + 0.35 * (thickness - 8)
    ms = 539 - 423 * C - 30.4 * g("Mn", 0) - 17.7 * g("Ni", 0) - 12.1 * g("Cr", 0)
    return dict(Ae3=ae3, Ae1=ae1, Ar3=ar3, Ms=ms)

class Transformation:
    """Additive JMAK proxy for austenite to ferrite, pearlite, bainite, martensite. Fractions always close to 1."""
    LATENT = 82e3     # J/kg austenite decomposed, effective
    def __init__(self, ch, d_gamma, retained=0.0):
        self.ch, self.d, self.er = ch, d_gamma, retained; self.ct = critical_temps(ch)
        self.f = dict(austenite=1.0, ferrite=0.0, pearlite=0.0, bainite=0.0, martensite=0.0)
        C = ch.get("C", 0); self.feq = max(0.05, min(0.999, (0.77 - C) / (0.77 - 0.02))) if C < .77 else 0.05; self.X = 0.0
    def step(self, T, dt):
        a = self.f["austenite"]
        if a <= 1e-9 or dt <= 0: return 0.0
        ct = self.ct; Mn = self.ch.get("Mn", 0); C = self.ch.get("C", 0); Nb = self.ch.get("Nb", 0); start = a
        def go(target, nose, width, tmin, n=2.0):       # C-curve: time for half transformation at T
            t50 = tmin * (self.d / 20) ** 0.8 * (1 + 1.2 * Mn + 3 * C + 12 * Nb) / (1 + 2 * self.er) * math.exp(((T - nose) / width) ** 2); b = math.log(2) / t50 ** n
            X = 1 - self.f["austenite"]; X = min(max(X, 1e-4), 0.999999); te = (-math.log(1 - X) / b) ** (1 / n); Xn = 1 - math.exp(-b * (te + dt) ** n)
            return max(0.0, min(self.f["austenite"], Xn - X))
        if ct["Ms"] >= T: 
            m = a * (1 - math.exp(-0.011 * (ct["Ms"] - T))); d = max(0.0, m - self.f["martensite"]); d = min(d, a); self.f["martensite"] += d
        elif T < 560: d = go("bainite", 480, 90, 1.2); self.f["bainite"] += d
        elif T < ct["Ae3"]:
            d = go("ferrite", 660, 60, 0.9); room = max(0.0, self.feq - self.f["ferrite"]); df = min(d, room); self.f["ferrite"] += df; dp = d - df
            if T < ct["Ae1"]: self.f["pearlite"] += dp
            else: dp = 0
            d = df + dp
        else: d = 0.0
        self.f["austenite"] = max(0.0, 1 - sum(v for k, v in self.f.items() if k != "austenite")); return start - self.f["austenite"]

def ferrite_grain(ch, d_gamma, cr, retained):
    ce = ch.get("C", 0) + ch.get("Mn", 0) / 6; d = (-0.4 + 6.37 * ce) + (24.2 - 59 * ce) * max(cr, 0.1) ** -0.5 + 22 * (1 - math.exp(-0.015 * d_gamma))
    return max(2.0, d * (1 - 0.45 * math.sqrt(min(max(retained, 0), 1))))

def properties(ch, d_alpha, f):
    g = ch.get; k = (d_alpha * 1e-3) ** -0.5; N = g("N", 0)
    N = max(0.0, N - g("Al", 0) * 14 / 27)
    ys = 62.6 + 26.1 * g("Mn", 0) + 60.2 * g("Si", 0) + 759 * g("P", 0) + 212.9 * g("Cu", 0) + 3286 * N + 19.7 * k
    ts = 164.9 + 634.7 * g("C", 0) + 53.6 * g("Mn", 0) + 99.7 * g("Si", 0) + 651.9 * g("P", 0) + 472.6 * g("Ni", 0) + 3339 * N + 11 * k
    hard = 180 * f.get("bainite", 0) + 600 * f.get("martensite", 0) + 3000 * g("Nb", 0) ** 0.5 * 0.1
    return dict(YS=ys + 0.8 * hard, TS=max(ts + hard, 1.05 * (ys + .8 * hard)), basis="C-Mn regression plus labelled second-phase offset; not a certificate")

def anneal(strain, T_soak, seconds, heat_rate, ch, d0=12.0):
    """Cold-strip recrystallization on annealing, JMAK with Arrhenius rate integrated over heating and soak. Proxy coefficients."""
    X = 0.0; b = 0.0; T = 400.0; Q = 260e3 + 6e5 * (ch.get("Ti", 0) + ch.get("Nb", 0)); path = []
    def rate(T): return 6e11 * max(strain, .05) ** 1.5 * math.exp(-Q / (R * (T + KELVIN)))
    n = 120; dT = (T_soak - T) / n; dt = dT / heat_rate; t = 0
    for i in range(n): T += dT; b += rate(T) * dt; t += dt; path.append((t, T, 1 - math.exp(-b ** 1.2)))
    for i in range(n): b += rate(T) * seconds / n; t += seconds / n; path.append((t, T, 1 - math.exp(-min(b, 1e6) ** 1.2)))
    X = path[-1][2]; d = 6 + 9 / (1 + strain) if X > .95 else d0; d = (d ** 2 + 1.4e8 * seconds * math.exp(-190e3 / (R * (T_soak + KELVIN)))) ** .5 if X > .95 else d
    return dict(X=X, grain=d, YS=X * (properties(ch, d, {})["YS"] * .72) + (1 - X) * (560 + 90 * min(strain, 2)), path=path)
