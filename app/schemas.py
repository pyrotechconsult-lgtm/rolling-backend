from __future__ import annotations
import math
from typing import Literal
from pydantic import BaseModel, ConfigDict, Field, model_validator
from metaltwin.materials import MATERIAL_LIBRARY
F = Field
class Strict(BaseModel): model_config = ConfigDict(extra="forbid", allow_inf_nan=False)
class Recipe(Strict):
    mode: Literal["hot", "cold"]
    material: str | None = None
    entry: float = F(gt=0, le=400); exits: list[float] = F(min_length=1, max_length=20); width: float = F(ge=100, le=5500); radius: float = F(ge=20, le=900); radii: list[float] | None = F(None, max_length=20)
    speed: float = F(gt=0, le=45); friction: float = F(ge=0, le=1); temp: float = F(ge=-20, le=1450); tension: float = F(ge=0, le=600); dwell: float = F(ge=0, le=600); inter_htc: float = F(ge=0, le=60000); cool_time: float = F(ge=0, le=3600); cool_htc: float = F(ge=0, le=60000)
    grid: float = F(.4, ge=0, le=3); hybrid: bool = False; limit_MN: float = F(gt=0, le=200); limit_MW: float = F(gt=0, le=60)
    @model_validator(mode="after")
    def check(self):
        h = self.entry
        for i, x in enumerate(self.exits):
            if not (0 < x < h): raise ValueError(f"exits[{i}] must be > 0 and thinner than its entry {h}")
            h = x
        if self.material and self.material not in MATERIAL_LIBRARY: raise ValueError(f"material must be one of {sorted(MATERIAL_LIBRARY)}")
        if self.radii and (len(self.radii) != len(self.exits) or min(self.radii) < 20 or max(self.radii) > 900): raise ValueError("radii needs one value per pass within [20, 900] mm")
        return self
    def d(self): return self.model_dump()
class Sweep(Strict): recipe: Recipe; temperatures: list[float] = F(min_length=1, max_length=100); speeds: list[float] = F(min_length=1, max_length=100)
class Calibrate(Strict): mode: Literal["hot", "cold"]; csv_text: str = F(max_length=400_000); preview: bool = False
class Mpc(Strict): recipe: Recipe; bias_um: float | None = F(None, ge=-500, le=500); target_C: float | None = F(None, ge=0, le=1200); stiffness: float = F(8.0, ge=1, le=60); ticks: int = F(8, ge=1, le=20)
class Compare(Strict): recipe: Recipe; scenario: str = "nominal"; ticks: int = F(60, ge=10, le=120); seed: int = F(3, ge=0, le=10**6); r_gap: float = F(.15, ge=.001, le=20); r_cool: float = F(.15, ge=.001, le=20)
class Equip(Strict):
    span_m: float | None = F(None, ge=1, le=20); contact_htc: float | None = F(None, ge=100, le=150000); emissivity: float | None = F(None, ge=0, le=1); conv_htc: float | None = F(None, ge=0, le=500); interstand_spray_htc: float | None = F(None, ge=0, le=20000); emulsion_htc: float | None = F(None, ge=0, le=40000); mill_modulus: float | None = F(None, ge=.5, le=30); high: Literal[2, 4, 6] | None = None
    bur_dia: float | None = F(None, ge=200, le=2500); barrel: float | None = F(None, ge=100, le=6000); bend_kN: float | None = F(None, ge=-3000, le=3000); bend_limit_kN: float | None = F(None, ge=0, le=3000); roll_crown: float | None = F(None, ge=-1, le=1); thermal_crown: float | None = F(None, ge=0, le=.5); entry_crown: float | None = F(None, ge=-1, le=3); initial_scale_um: float | None = F(None, ge=0, le=500); d_gamma0: float | None = F(None, ge=5, le=400)
    flow_law: Literal["shida", "misaka"] | None = None; srx_model: Literal["hodgson", "sellars"] | None = None; nb_prefactor: float | None = F(None, ge=1e-7, le=1e-4); scale_resistance: bool | None = None; k_scale: float | None = F(None, ge=.5, le=10); cold_mu_speed: float | None = F(None, ge=0, le=.8)
class Study(Strict): recipe: Recipe; equipment: Equip | None = None
class Dyn(Strict):
    recipe: Recipe; seconds: float = F(60, ge=10, le=300); dt: float = F(.05, ge=.02, le=.2); entry_amp: float | None = F(None, ge=0, le=2); skid_amp: float = F(12, ge=0, le=80); ecc_um: float | None = F(None, ge=0, le=60); hardness: float | None = F(None, ge=.8, le=1.2); modulus: float | None = F(None, ge=1, le=30); agc: bool = True; monitor: bool = True; fault: str = "none"; fault_at: float = F(30, ge=0, le=300); seed: int = F(1, ge=0, le=10**6)
class Opt(Strict): recipe: Recipe; target_C: float | None = F(None, ge=0, le=1200); allow_extra_stand: bool = False; weights: dict[Literal["energy", "time", "target", "balance", "deviation"], float] | None = None
class Est(Strict): recipe: Recipe; stand: int | None = F(None, ge=1, le=20); entry_gauge: bool = True
class Pred(Strict): recipe: Recipe; gaps: list[float] | None = F(None, max_length=20); modulus: float = F(5.5, ge=1, le=60); entry_error_mm: float = F(0, ge=-20, le=20); temp_error_C: float = F(0, ge=-200, le=200); hardness: float = F(1, ge=.5, le=1.5)
class Unc(Strict): recipe: Recipe; n: int = F(300, ge=50, le=1000)
class Replay(Strict): recipe: Recipe; csv_text: str | None = F(None, max_length=2_000_000); drift_limit: float = F(.10, ge=.01, le=.5)
class Node(Strict): id: str = F(min_length=1, max_length=60, pattern=r"^[A-Za-z0-9_\-]+$"); type: str = F(max_length=60); params: dict[str, float | str] = {}; inputs: list[dict[Literal["id", "share"], str | float]] = F([], max_length=6)
class Plant(Strict):
    name: str = F("Custom plant", max_length=120); target_mtpa: float = F(gt=0, le=30); hours: float = F(ge=100, le=8784); width: float = F(ge=200, le=5500); coil_t: float = F(ge=1, le=60); grade: Literal["low_carbon", "ulc", "hsla", "structural", "silicon"]; grid: float = F(ge=0, le=3); prices: dict[str, float] = {}; nodes: list[Node] = F(min_length=1, max_length=60)
class Camp(Strict): plant: Plant; hours: float = F(72, ge=4, le=400); mtbf: float = F(30, ge=1, le=2000); mttr: float = F(1.2, ge=.05, le=100); seed: int = F(2, ge=0, le=10**6)
