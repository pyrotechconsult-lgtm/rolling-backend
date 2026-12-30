"""Oxide thermodynamics, scale growth, decarburization, descaling, pickling dissolution and acid balance."""
from __future__ import annotations
import math
from .units import R_GAS as R, KELVIN

M = dict(Fe=55.845, O=15.999, C=12.011, H=1.008, Cl=35.453, Zn=65.38, Mn=54.938, Si=28.086, P=30.974, S=32.06, Al=26.982, N=14.007, Cr=51.996, Ni=58.693, Cu=63.546, Nb=92.906, Ti=47.867, Ca=40.078, Mg=24.305, Sn=118.71)
RHO_SCALE = 5700.0
FE_IN_FEO = M["Fe"] / (M["Fe"] + M["O"])
# dG = A + B T [J per mol O2], standard linear fits
ELLINGHAM = {"2Fe + O2 = 2FeO": (-529780, 130.7), "6FeO + O2 = 2Fe3O4": (-624420, 250.2), "4Fe3O4 + O2 = 6Fe2O3": (-498900, 281.4),
             "2C + O2 = 2CO": (-228800, -171.5), "2CO + O2 = 2CO2": (-565160, 172.0), "2H2 + O2 = 2H2O": (-492880, 109.6),
             "2Mn + O2 = 2MnO": (-769860, 147.6), "Si + O2 = SiO2": (-905840, 175.7), "4/3Al + O2 = 2/3Al2O3": (-1121900, 215.0)}
def dG(rx, T): a, b = ELLINGHAM[rx]; return a + b * (T + KELVIN)
def log_pO2(rx, T): return dG(rx, T) / (R * (T + KELVIN) * math.log(10))
def h2o_h2_limit(rx, T):
    """pH2O/pH2 above which the metal of rx oxidizes."""
    return math.exp((dG(rx, T) - dG("2H2 + O2 = 2H2O", T)) / (2 * R * (T + KELVIN)))
def co2_co_limit(rx, T): return math.exp((dG(rx, T) - dG("2CO + O2 = 2CO2", T)) / (2 * R * (T + KELVIN)))

def kp_um2_s(T, o2_factor=1.0, law="two_stage"):
    """Parabolic constant k in X^2 = k t [um2/s] for low-C steel in air, Arreola-Villa et al., Metals 12 (2022) 147.
    two_stage: 3e-5 exp(-71 kJ/RT) below 950 degC, 7.2e4 exp(-292 kJ/RT) for 950-1050 degC, cm2/s. Above 1050 degC the 140 kJ/mol slope is carried on (extrapolation).
    average: 0.0421 exp(-140 kJ/RT). The paper prints no units; cm2/s is confirmed by its own data point (200 um after 7200 s at 1000 degC = 5.6 um2/s)."""
    if T <= 550: return 0.0
    if law == "average": return kp_average(T, o2_factor)
    K = T + KELVIN; e = lambda k0, q, k=K: k0 * math.exp(-q / (R * k)) * 1e8
    if T < 950: return e(3e-5, 71e3) * o2_factor
    if T <= 1050: return e(7.2e4, 292e3) * o2_factor
    return e(7.2e4, 292e3, 1323.15) * math.exp(140e3 / R * (1 / 1323.15 - 1 / K)) * o2_factor
FURNACE_ANCHOR = 3.8       # The kinetics source used a 0.83 % Si steel in dry-ish still air. This factor brings the default furnace case into the
                           # published 1-2 % scale loss. It is an anchor to a range, not a measurement: replace it with weighed scale.
def furnace_factor(excess_air, anchor=FURNACE_ANCHOR): return anchor * (1 + 6.03 * excess_air) / 1.603     # 6.03: cutting excess air from 70 to 20 % saves 35 % of scale (Abuluwefa)
T_FAYALITE = 1173.0
def fayalite(si, T):
    """State of the FeO-Fe2SiO4 eutectic at the scale/steel interface. Phosphorus can lower the melting range strongly (Yuan et al. 2017)."""
    if si < .2: return "not expected"
    return ("liquid" if T >= T_FAYALITE else "solid, strong adhesion") if si >= .5 else ("possible liquid films" if T >= T_FAYALITE else "minor")
def kp_average(T, o2_factor=1.0):
    """Parabolic scale constant X^2 = k t. k = 0.0421 exp(-140 kJ/RT): Arreola-Villa et al., Metals 12 (2022) 147, 800-1050 degC average fit.
    Units confirmed as cm2/s from the paper's own thickness data. Extrapolated outside that range."""
    return 0.0421 * math.exp(-140e3 / (R * (T + KELVIN))) * 1e8 * o2_factor if T > 550 else 0.0
def grow_scale(x_um, T, seconds, o2_factor=1.0): return math.sqrt(x_um ** 2 + kp_um2_s(T, o2_factor) * seconds)
def scale_mass(x_um): return x_um * 1e-6 * RHO_SCALE                    # kg oxide per m2 of face
def fe_loss(x_um): return scale_mass(x_um) * FE_IN_FEO
def scale_phases(T):
    """Screening split of layered scale: wustite is stable only above about 570 degC; below it 4FeO = Fe3O4 + Fe."""
    if T >= 570: return dict(FeO=.95, Fe3O4=.04, Fe2O3=.01)
    w = max(0.0, min(1.0, (T - 300) / 270)); return dict(FeO=.25 + .70 * w, Fe3O4=.70 - .66 * w, Fe2O3=.05 - .04 * w)
def decarb_depth(T_C, seconds):
    """Carbon diffusion length 2 sqrt(D t) [um] in austenite, D = 0.2 exp(-136 kJ/RT) cm2/s order-of-magnitude form."""
    D = 2.0e-5 * math.exp(-136e3 / (R * (T_C + KELVIN))); return 2 * math.sqrt(D * seconds) * 1e6

def pickling(scale_um, hcl_g_l, T_acid, tanks_m, speed_m_s, fe_g_l=80.0, inhibitor=0.9, passes_scale_break=0.25):
    """HCl line. Dissolution front rate r = k0 C exp(-E/RT) f(Fe) [um/s]; scale breaker shortens the job. Proxy constants, exact stoichiometry."""
    r = 5.0e5 * (hcl_g_l / 100) * math.exp(-42e3 / (R * (T_acid + KELVIN))) * max(0.3, 1 - fe_g_l / 250)
    need = scale_um * (1 - passes_scale_break) / r; t = tanks_m / speed_m_s; done = min(1.0, t / need); over = max(0.0, t - need)
    fe_ox = fe_loss(scale_um) * done; base = 0.02 * (1 - inhibitor) * over * 1e-3 * 5      # kg Fe/m2 of face, base-metal attack
    o = scale_mass(scale_um) * done * (1 - FE_IN_FEO)
    hcl = 2 * (M["H"] + M["Cl"]) / M["Fe"] * (fe_ox + base)
    return dict(rate_um_s=r, time_required_s=need, time_available_s=t, removed=done, fe_oxide=fe_ox, fe_base=base, o_removed=o, hcl=hcl, h2=2 * M["H"] / M["Fe"] * base, max_speed_m_min=60 * tanks_m / need)
