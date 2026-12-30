"""Unit dictionary and conversions. Engineering units at the boundary, SI inside equations."""
UNITS = {
    "thickness": "mm", "width": "mm", "roll_radius": "mm", "gap": "mm", "speed": "m/s",
    "temperature": "degC", "tension_stress": "MPa", "pressure": "MPa", "force": "MN",
    "torque_per_roll": "kN.m", "power": "kW", "time": "s", "htc": "W/(m2.K)",
    "energy": "kWh/t", "co2": "kg/t", "density": "kg/m3", "heat_capacity": "J/(kg.K)",
    "strain_rate": "1/s", "scale": "um", "grain": "um", "mass_rate": "t/h", "flatness": "I-unit",
    "mill_modulus": "MN/mm", "heat_flux": "W/m2", "enthalpy": "kJ/kg",
}
KELVIN = 273.15
R_GAS = 8.314462618
SIGMA_SB = 5.670374419e-8

def mm_to_m(x): return x * 1e-3
def um_to_mm(x): return x * 1e-3
def c_to_k(t): return t + KELVIN
def k_to_c(t): return t - KELVIN
def rad_s(speed_m_s, radius_mm): return speed_m_s / (radius_mm * 1e-3)
def rpm(omega): return 60.0 * omega / (2 * 3.141592653589793)
def iunits(relative_elongation): return relative_elongation * 1e5
