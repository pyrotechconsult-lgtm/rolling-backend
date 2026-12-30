"""Reduced (reference) model. Pure functions. Fidelity label: 'reduced'.

Equations are section 4.1 and 5 of the master specification. This is a screening surrogate, not a Sims,
Orowan or Bland-Ford solution; those live in mechanics.py.
"""
from __future__ import annotations
import math
from .units import R_GAS, KELVIN
from .validation import finite, nonneg
from .materials import Material, RATE_FLOOR
from .stages import RollingPass, CoolingSection

LAMBDA = 0.45
Q_HOT = 280e3
CORRECTION_CAP = 0.08
SQ = 2 / math.sqrt(3)

def geometry(p: RollingPass, r_eff: float | None = None) -> dict:
    R = r_eff or p.roll_radius; dh = p.h_in - p.h_out
    L = math.sqrt(R * dh); alpha = math.acos(max(-1.0, 1 - dh / (2 * R)))
    de = SQ * math.log(p.h_in / p.h_out); t = L * 1e-3 / p.speed
    return dict(draft=dh, reduction=dh / p.h_in, contact_length=L, bite_angle_deg=math.degrees(alpha), strain=de,
                contact_time=t, strain_rate=max(de / t, RATE_FLOOR), bite_ok=math.tan(alpha) <= p.friction, bite_margin=p.friction - math.tan(alpha))

def rolling_force(mat: Material, p: RollingPass, T: float, prior_strain: float = 0.0, correction: float = 0.0) -> dict:
    """Force [MN], torque per roll [kN.m] and pair power [kW]. correction is a bounded fractional force residual."""
    T = finite("T", T); prior_strain = nonneg("prior_strain", prior_strain)
    c = max(-CORRECTION_CAP, min(CORRECTION_CAP, finite("correction", correction)))
    g = geometry(p); L = g["contact_length"]
    s = mat.flow_stress(prior_strain + g["strain"] / 2, g["strain_rate"], T)
    hill = 1 + p.friction * L / (p.h_in + p.h_out); ten = (p.back_tension + p.front_tension) / 2
    pbar = SQ * s * hill - ten
    F0 = pbar * p.width * L / 1e6; F = F0 * (1 + c)
    M = LAMBDA * F * L; w = p.speed / (p.roll_radius * 1e-3)
    return dict(g, flow_stress=s, friction_hill=hill, tension_relief=ten, mean_pressure=pbar, force_base=F0, force=F, correction=c,
                torque_each=M, omega=w, rpm=60 * w / (2 * math.pi), power=2 * M * w, pressure_ok=pbar > 0)

def cooling_update(T: float, h: float, htc: float, seconds: float, coolant: float, rho: float, cp: float) -> float:
    """Two-sided lumped cooling; h in mm. Exponential form cannot overshoot the coolant temperature."""
    for n, v in (("htc", htc), ("seconds", seconds)): nonneg(n, v)
    return coolant + (finite("T", T) - coolant) * math.exp(-2 * htc * seconds / (rho * cp * h * 1e-3))

def thermal_update(mat: Material, p: RollingPass, T: float, flow_stress: float, strain: float, contact_time: float) -> dict:
    """Bite: roll contact exchange at mean thickness, then deformation heating."""
    Tc = cooling_update(T, (p.h_in + p.h_out) / 2, p.contact_htc, contact_time, p.roll_temp, mat.rho, mat.cp)
    dT = mat.beta * flow_stress * 1e6 * strain / (mat.rho * mat.cp)
    return dict(T_out=Tc + dT, dT_roll=Tc - T, dT_def=dT)

def zener_ln(rate: float, T: float, Q: float = Q_HOT) -> float:
    return math.log(max(rate, RATE_FLOOR)) + min(Q / (R_GAS * max(T + KELVIN, 200.0)), 300.0)

def microstructure_update(d: float, strain: float, rate: float, T: float) -> dict:
    """Z-based austenite grain PROXY [um]. Not a calibrated grain-size model."""
    lnZ = zener_ln(rate, T)
    target = min(150.0, max(2.0, 14 * math.exp(max(-50, min(50, -0.13 * (lnZ - 30))))))
    return dict(grain=target + (d - target) * math.exp(-2.8 * nonneg("strain", strain)), lnZ=lnZ, target=target)

def energy_and_co2(power_kw: float, mass_kg_s: float, efficiency: float, grid: float) -> tuple[float, float]:
    e = power_kw / efficiency / (3.6 * mass_kg_s)
    return e, e * grid
