"""Walking-beam / pusher / tunnel reheating furnace: slab conduction, gas radiation, scale, decarburization, wall and flue losses."""
from __future__ import annotations
import math
import numpy as np
from .thermal import Slab, enthalpy
from .units import SIGMA_SB, KELVIN
from . import oxidation as ox

# LHV MJ/Nm3, CO2 kg/Nm3, stoichiometric air and dry-ish flue Nm3/Nm3, H2O fraction of flue
FUELS = {"natural_gas": (35.9, 1.97, 9.6, 10.6), "coke_oven_gas": (17.6, 0.79, 4.2, 4.9), "mixed_gas": (9.0, 0.92, 2.0, 2.8), "blast_furnace_gas": (3.3, 0.87, 0.65, 1.5), "hydrogen": (10.8, 0.0, 2.38, 2.88)}

def reheat(thickness, width, length, tph, T_charge=25.0, zones=(1000, 1200, 1280, 1250), furnace_len=40.0, furnace_wid=12.0, fuel="natural_gas", excess_air=0.10, air_preheat=450.0,
           wall_mm=350.0, k_wall=0.35, emiss=0.65, gap=0.05, rho=7850.0, n=15, C0=0.05, skid_loss=0.12, scale_anchor=ox.FURNACE_ANCHOR, si=0.0):
    """mm, m, t/h, degC. Slabs lie across the furnace; residence time follows from throughput and hearth load."""
    if fuel not in FUELS: raise ValueError(f"fuel must be one of {sorted(FUELS)}")
    m_slab = rho * thickness * width * length * 1e-9 * 1e0 if length > 100 else rho * thickness * width * 1e-6 * length    # length m (or mm)
    rows = max(1, int((furnace_wid - 0.5) // (length if length < 100 else length / 1000))); slabs = furnace_len / (width / 1000 + gap) * rows
    tau = slabs * m_slab / (tph / 3.6); dt = tau / 240; s = Slab(thickness, T_charge, n); scale = 0.0; dec = 0.0; path = []; H0 = s.Hm; qtot = 0.0; warn = []; t_fa = 0.0
    for i in range(240):
        x = (i + .5) / 240; Tg = float(np.interp(x, np.linspace(.05, .95, len(zones)), zones)); Ts = s.T[0]
        r = s.step(dt, [("rad", emiss, Tg), ("h", 15.0, Tg)], [("rad", emiss * .72, Tg), ("h", 10.0, Tg)]); qtot -= sum(r["top"]) + sum(r["bot"])
        scale = ox.grow_scale(scale, s.T[0], dt, ox.furnace_factor(excess_air, scale_anchor)); t_fa += dt if s.T[0] >= ox.T_FAYALITE else 0; dec = math.hypot(dec, ox.decarb_depth(s.T[0], dt)) if s.T[0] > 750 else dec
        if i % 4 == 3: path.append(dict(t=(i + 1) * dt, x=x * furnace_len, gas=Tg, top=float(s.T[0]), core=float(s.T[n // 2]), bottom=float(s.T[-1]), mean=s.mean, scale=scale, decarb=dec))
    useful = (s.Hm - H0) / 1e3                                               # kJ/kg steel
    A = 2 * furnace_len * (furnace_wid + 2.5) + 2 * furnace_wid * 2.5; Tin = float(np.mean(zones)); Tsh = 60.0
    for _ in range(40): q = k_wall / (wall_mm / 1000) * (Tin - Tsh); Tsh += (25 + q / (10 + 4 * .85 * SIGMA_SB * ((Tsh + 298.15 + KELVIN - 0) / 2) ** 3 * 1.0) - Tsh) * .3
    open_kw = 0.9 * SIGMA_SB * (Tin + KELVIN) ** 4 * 1.0 * furnace_wid * .25 / 1000 * .35; loss_kw = q * A / 1000 + open_kw; need_kw = useful * tph / 3.6 + loss_kw
    lhv, co2, air, flue = FUELS[fuel]; Vf = flue + excess_air * air; T_flue = max(700.0, zones[0] - 150); cp_f, cp_a = 1.50, 1.36      # kJ/Nm3K
    avail = lhv * 1e3 * (1 - skid_loss) + air * (1 + excess_air) * cp_a * (air_preheat - 25) - Vf * cp_f * (T_flue - 25)
    fuel_nm3_h = need_kw * 3600 / avail; E = fuel_nm3_h * lhv / tph / 1000                                                  # GJ/t
    area = 2 * (width * 1e-3 + thickness * 1e-3) * (length if length < 100 else length / 1000) / m_slab * 1000               # m2/t
    ox_kg = ox.scale_mass(scale) * area
    if s.T.max() - s.T.min() > 60: warn.append("through-thickness spread at discharge exceeds 60 degC; residence is short for this thickness")
    skid = skid_loss * fuel_nm3_h * lhv / 3.6
    if si >= .5 and t_fa > 0: warn.append(f"Si {si:g} %: liquid fayalite for {t_fa/60:.0f} min; expect sticky scale and red-scale risk. Descale above {ox.T_FAYALITE:.0f} degC")
    g = lambda kw: kw / tph * 3.6 / 1000
    return dict(residence_min=tau / 60, slabs_in_furnace=slabs, slab_mass_t=m_slab / 1000, T_drop=s.mean, T_top=float(s.T[0]), T_core=float(s.T[n // 2]), profile=s.T.tolist(), scale_um=scale, scale_loss_kg_t=ox_kg, fe_loss_kg_t=ox_kg * ox.FE_IN_FEO, decarb_um=dec, scale_loss_pct=ox_kg * ox.FE_IN_FEO / 10, fayalite_min=t_fa / 60, fayalite=ox.fayalite(si, float(s.T[0])),
                fuel=fuel, fuel_nm3_t=fuel_nm3_h / tph, energy_GJ_t=E, co2_kg_t=fuel_nm3_h * co2 / tph, efficiency=useful / 1e3 / E, shell_temp=Tsh, warnings=warn, path=path,
                heat=dict(fuel=E, air_preheat=fuel_nm3_h * air * (1 + excess_air) * cp_a * (air_preheat - 25) / 3600 / tph * 3.6 / 1000 , steel=useful / 1e3, wall=g(q * A / 1000), openings=g(open_kw), skids=g(skid), flue=fuel_nm3_h * Vf * cp_f * (T_flue - 25) / 3600 / tph * 3.6 / 1000),
                flux_residual=abs(qtot - (s.Hm - H0) * rho * thickness * 1e-3) / max(qtot, 1))
