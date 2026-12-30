"""DigitalTwin: deterministic run, sweep, calibration, versioned serialization."""
from __future__ import annotations
import itertools, json
from .materials import Material
from .stages import ProcessSequence, RollingPass, CoolingSection
from .validation import finite, nonneg, positive
from . import physics as ph

SCHEMA_VERSION = 1
EFFICIENCY = 0.93
T_CEILING = 1500.0

def canonical_json(obj) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode("utf-8")

class DigitalTwin:
    """Holds only immutable configuration; run() never mutates the instance."""
    def __init__(self, material: Material, sequence: ProcessSequence, initial_temp: float, grid_intensity: float = 0.4,
                 hybrid: bool = False, initial_grain: float = 55.0):
        if not isinstance(material, Material): raise ValueError("material must be a Material")
        if not isinstance(sequence, ProcessSequence): raise ValueError("sequence must be a ProcessSequence")
        self.material, self.sequence = material, sequence
        self.initial_temp = finite("initial_temp", initial_temp)
        if self.initial_temp <= -273.15: raise ValueError("initial_temp must be > -273.15")
        if self.initial_temp >= material.melt_point: raise ValueError(f"initial_temp must be < melt_point ({material.melt_point}); solid stock only")
        self.grid_intensity = nonneg("grid_intensity", grid_intensity)
        self.hybrid = bool(hybrid)
        self.initial_grain = positive("initial_grain", initial_grain)

    def run(self) -> dict:
        mat = self.material; T = self.initial_temp; eps = 0.0; d = self.initial_grain; t = 0.0
        hist, warn = [], []; domain = True; P = 0.0; k = 0; mdot0 = None; ml_info = None
        h_cur = self.sequence.passes[0].h_in if self.sequence.passes else None
        if self.hybrid:
            from .learning import active_model
            model = active_model()
        for i, s in enumerate(self.sequence.stages):
            if isinstance(s, RollingPass):
                k += 1; corr = 0.0; ml = None
                if self.hybrid:
                    ml = model.predict(mat, s, T); corr = ml["delta"]
                    if not ml["valid"]: warn.append(f"pass {k}: hybrid correction withheld ({ml['reason']}); physics base used")
                f = ph.rolling_force(mat, s, T, 0.0 if mat.softens else eps, corr)
                th = ph.thermal_update(mat, s, T, f["flow_stress"], f["strain"], f["contact_time"])
                To = th["T_out"]
                if not f["bite_ok"]: warn.append(f"pass {k}: bite angle exceeds the no-assist friction limit")
                if not f["pressure_ok"]: warn.append(f"pass {k}: mean pressure is not positive"); domain = False
                if To >= min(mat.melt_point, T_CEILING):
                    warn.append(f"pass {k}: predicted {To:.0f} degC is outside the solid domain"); domain = False; To = min(mat.melt_point, T_CEILING) - 1
                mdot = mat.rho * s.width * s.h_out * 1e-6 * s.speed; mdot0 = mdot0 or mdot
                e, c = ph.energy_and_co2(max(f["power"], 0.0), mdot, EFFICIENCY, self.grid_intensity)
                rec = dict(stage=i, kind="pass", pass_no=k, t=t + f["contact_time"], h_in=s.h_in, h_out=s.h_out, width=s.width, speed=s.speed,
                           speed_in=s.speed * s.h_out / s.h_in, T_in=T, T_out=To, dT_roll=th["dT_roll"], dT_def=th["dT_def"],
                           mass_rate=mdot * 3.6, mass_residual=mdot / mdot0 - 1, energy_kWh_per_tonne=e, co2_kg_per_tonne=c, **f)
                eps += f["strain"]; rec["cum_strain"] = eps
                if mat.route == "hot":
                    mu = ph.microstructure_update(d, f["strain"], f["strain_rate"], T); d = mu["grain"]
                    rec.update(grain_proxy=d, lnZ=mu["lnZ"])
                if ml: rec["ml"] = ml
                P += max(f["power"], 0.0); T = To; t += f["contact_time"]; h_cur = s.h_out
            else:
                T2 = ph.cooling_update(T, h_cur, s.htc, s.seconds, s.coolant, mat.rho, mat.cp) if h_cur else T
                if not h_cur and s.seconds: warn.append(f"stage {i}: cooling before any pass has no thickness; skipped")
                t += s.seconds
                rec = dict(stage=i, kind="cool", t=t, T_in=T, T_out=T2, h=h_cur, seconds=s.seconds, htc=s.htc, coolant=s.coolant); T = T2
            hist.append(rec)
        ps = [r for r in hist if r["kind"] == "pass"]
        summ = dict(passes=len(ps), peak_force_MN=max((r["force"] for r in ps), default=0.0), peak_power_kW=max((r["power"] for r in ps), default=0.0),
                    total_power_kW=P, bite_exit_temp_C=ps[-1]["T_out"] if ps else T, cooled_temp_C=T,
                    energy_kWh_per_tonne=sum(r["energy_kWh_per_tonne"] for r in ps), co2_kg_per_tonne=sum(r["co2_kg_per_tonne"] for r in ps),
                    mass_rate_t_h=ps[-1]["mass_rate"] if ps else 0.0, final_thickness_mm=ps[-1]["h_out"] if ps else None,
                    total_strain=eps, elapsed_s=t, valid=domain, fidelity="reduced", gauge_basis="scheduled")
        if mat.route == "hot" and ps: summ["grain_proxy_um"] = d
        return dict(history=hist, summary=summ, warnings=warn)

    # -- sweep ------------------------------------------------------------------------------------------
    def sweep(self, param_grid: dict) -> list[dict]:
        """Cartesian sweep. Keys: initial_temp [degC], speed_factor, friction_factor, tension_factor, grid_intensity."""
        ok = {"initial_temp", "speed_factor", "friction_factor", "tension_factor", "grid_intensity"}
        bad = set(param_grid) - ok
        if bad: raise ValueError(f"unknown sweep parameter(s) {sorted(bad)}; allowed {sorted(ok)}")
        keys = list(param_grid); out = []
        for combo in itertools.product(*(param_grid[k] for k in keys)):
            c = dict(zip(keys, combo)); st = []
            for s in self.sequence.stages:
                if isinstance(s, RollingPass):
                    s = RollingPass(s.h_in, s.h_out, s.width, s.roll_radius, s.speed * c.get("speed_factor", 1), s.friction * c.get("friction_factor", 1),
                                    s.back_tension * c.get("tension_factor", 1), s.front_tension * c.get("tension_factor", 1), s.roll_temp, s.contact_htc)
                st.append(s)
            tw = DigitalTwin(self.material, ProcessSequence(tuple(st)), c.get("initial_temp", self.initial_temp), c.get("grid_intensity", self.grid_intensity), self.hybrid, self.initial_grain)
            r = tw.run(); out.append(dict(c, **r["summary"], warnings=r["warnings"]))
        return out

    def calibrate(self, csv_path):
        """Fit K and beta from a local CSV. Returns (new Material, stats); never changes this twin."""
        from .calibration import fit_csv
        with open(csv_path, encoding="utf-8") as fh: return fit_csv(self.material, fh.read())

    # -- serialization ------------------------------------------------------------------------------------
    def to_dict(self) -> dict:
        return dict(schema_version=SCHEMA_VERSION, material=self.material.to_dict(), initial_temp=self.initial_temp, grid_intensity=self.grid_intensity,
                    hybrid=self.hybrid, initial_grain=self.initial_grain, stages=self.sequence.to_list())

    @classmethod
    def from_dict(cls, d: dict) -> "DigitalTwin":
        d = migrate(d)
        return cls(Material.from_dict(d["material"]), ProcessSequence.from_list(d["stages"]), d["initial_temp"], d["grid_intensity"], d["hybrid"], d.get("initial_grain", 55.0))

def migrate(d: dict) -> dict:
    """v0 (no schema_version) to v1: named material allowed, stage kind inferred, grid 0.4 and hybrid off by default."""
    d = dict(d)
    if "schema_version" not in d:
        from .materials import load_material
        m = d["material"]; d["material"] = load_material(m).to_dict() if isinstance(m, str) else m
        d["stages"] = [dict(s, kind=s.get("kind") or ("pass" if "h_in" in s else "cool")) for s in d["stages"]]
        d.setdefault("grid_intensity", 0.4); d.setdefault("hybrid", False); d["schema_version"] = 1
    if d["schema_version"] != SCHEMA_VERSION: raise ValueError(f"schema_version {d['schema_version']!r} is not supported; this build reads v0 and v{SCHEMA_VERSION}")
    return d
