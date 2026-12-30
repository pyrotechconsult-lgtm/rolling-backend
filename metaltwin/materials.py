"""Material property packs. Reference packs 'hot' and 'cold' are software fixtures, not mill data."""
from __future__ import annotations
import math
from dataclasses import dataclass, asdict, field, replace
from .validation import finite, positive, nonneg, between

RATE_FLOOR = 1e-6
EXP_CAP = 50.0

@dataclass(frozen=True)
class Material:
    """sigma = K (0.04+eps)^n (rate/10)^m exp[a (T_ref - T)]  [MPa]; beta = plastic work to heat fraction."""
    name: str = "custom"
    route: str = "hot"
    K: float = 165.0
    n: float = 0.16
    m: float = 0.095
    a: float = 0.0026
    T_ref: float = 1000.0
    beta: float = 0.90
    rho: float = 7850.0
    cp: float = 675.0
    melt_point: float = 1480.0
    softens: bool = True          # complete interpass softening of hot stress (reference assumption)
    chemistry: tuple = (("C", 0.05), ("Mn", 0.35), ("Si", 0.02), ("P", 0.012), ("S", 0.008), ("Al", 0.035), ("N", 0.004))
    note: str = "synthetic fixture"

    def __post_init__(self):
        if self.route not in ("hot", "cold"): raise ValueError("route must be 'hot' or 'cold'")
        for f in ("K", "T_ref", "rho", "cp", "melt_point"): object.__setattr__(self, f, positive(f, getattr(self, f)))
        for f in ("n", "m", "a"): object.__setattr__(self, f, between(f, getattr(self, f), 0, 1))
        object.__setattr__(self, "beta", between("beta", self.beta, 0, 1))
        chem = self.chemistry.items() if isinstance(self.chemistry, dict) else self.chemistry
        object.__setattr__(self, "chemistry", tuple(sorted((str(k), between(f"chemistry.{k}", v, 0, 40)) for k, v in chem)))

    def flow_stress(self, strain: float, rate: float, T: float) -> float:
        """Flow stress [MPa] at total effective strain [-], rate [1/s], T [degC]. Zero at or above melt_point."""
        strain, rate, T = nonneg("strain", strain), nonneg("rate", rate), finite("T", T)
        if T >= self.melt_point: return 0.0
        ex = max(-EXP_CAP, min(EXP_CAP, self.a * (self.T_ref - T)))
        return self.K * (0.04 + strain) ** self.n * (max(rate, RATE_FLOOR) / 10.0) ** self.m * math.exp(ex)

    @property
    def chem(self): return dict(self.chemistry)
    def to_dict(self):
        d = asdict(self); d["chemistry"] = dict(self.chemistry); return d
    @classmethod
    def from_dict(cls, d): return cls(**d)
    def with_(self, **kw): return replace(self, **kw)

_COLD = dict(route="cold", T_ref=25.0, softens=False, cp=490.0, m=0.016, a=0.00085, beta=0.88)
MATERIAL_LIBRARY = {
    "hot": Material(name="hot"),
    "cold": Material(name="cold", K=630.0, n=0.22, **_COLD),
    # The packs below are illustrative starting points for screening. Replace with fitted site data.
    "hot_ulc": Material(name="hot_ulc", K=150, n=0.17, m=0.10, a=0.0025, note="illustrative ultra-low carbon", chemistry={"C": 0.003, "Mn": 0.12, "Si": 0.01, "P": 0.01, "S": 0.007, "Al": 0.04, "N": 0.003, "Ti": 0.05}),
    "hot_structural": Material(name="hot_structural", K=178, n=0.17, m=0.10, a=0.0028, note="illustrative C-Mn structural", chemistry={"C": 0.16, "Mn": 0.9, "Si": 0.2, "P": 0.018, "S": 0.01, "Al": 0.03, "N": 0.005}),
    "hot_hsla_nb": Material(name="hot_hsla_nb", K=205, n=0.18, m=0.09, a=0.0031, note="illustrative Nb HSLA", chemistry={"C": 0.07, "Mn": 1.3, "Si": 0.2, "P": 0.012, "S": 0.004, "Al": 0.035, "N": 0.005, "Nb": 0.04}),
    "hot_si": Material(name="hot_si", K=190, n=0.18, m=0.095, a=0.0029, note="illustrative Si-bearing C-Mn, for fayalite studies", chemistry={"C": 0.08, "Mn": 1.4, "Si": 0.8, "P": 0.012, "S": 0.003, "Al": 0.035, "N": 0.004}),
    "cold_ulc": Material(name="cold_ulc", K=560, n=0.24, note="illustrative IF steel", chemistry={"C": 0.003, "Mn": 0.12, "Si": 0.01, "P": 0.01, "S": 0.007, "Al": 0.04, "N": 0.003, "Ti": 0.05}, **_COLD),
    "cold_si": Material(name="cold_si", K=760, n=0.19, note="illustrative Si-bearing C-Mn hot band", chemistry={"C": 0.08, "Mn": 1.4, "Si": 0.8, "P": 0.012, "S": 0.003, "Al": 0.035, "N": 0.004}, **_COLD),
    "cold_hsla": Material(name="cold_hsla", K=820, n=0.17, note="illustrative HSLA hot band", chemistry={"C": 0.07, "Mn": 1.3, "Si": 0.2, "P": 0.012, "S": 0.004, "Al": 0.035, "N": 0.005, "Nb": 0.04}, **_COLD),
}

def load_material(name: str) -> Material:
    if name not in MATERIAL_LIBRARY: raise KeyError(f"unknown material {name!r}; choose from {sorted(MATERIAL_LIBRARY)}")
    return MATERIAL_LIBRARY[name]
