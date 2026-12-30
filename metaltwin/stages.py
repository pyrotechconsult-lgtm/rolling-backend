"""Immutable process stages: rolling passes, cooling sections and their ordered sequence."""
from __future__ import annotations
from dataclasses import dataclass, asdict
from .validation import finite, positive, nonneg, between

@dataclass(frozen=True)
class RollingPass:
    h_in: float                    # mm
    h_out: float                   # mm
    width: float                   # mm
    roll_radius: float             # mm
    speed: float                   # strip exit speed, m/s
    friction: float = 0.27
    back_tension: float = 0.0      # MPa, positive pulls upstream
    front_tension: float = 0.0     # MPa, positive pulls downstream
    roll_temp: float = 60.0        # degC
    contact_htc: float = 18000.0   # W/(m2.K)

    def __post_init__(self):
        for f in ("h_in", "h_out", "width", "roll_radius", "speed"): object.__setattr__(self, f, positive(f, getattr(self, f)))
        if self.h_out >= self.h_in: raise ValueError(f"h_out must be < h_in, got {self.h_out} >= {self.h_in}")
        object.__setattr__(self, "friction", between("friction", self.friction, 0, 1))
        for f in ("back_tension", "front_tension", "contact_htc"): object.__setattr__(self, f, nonneg(f, getattr(self, f)))
        object.__setattr__(self, "roll_temp", between("roll_temp", self.roll_temp, -50, 900))
        if self.h_in - self.h_out >= 2 * self.roll_radius: raise ValueError("roll_radius must be > (h_in - h_out)/2 for a real bite")

@dataclass(frozen=True)
class CoolingSection:
    seconds: float
    htc: float                     # effective, already includes radiation
    coolant: float = 25.0          # degC

    def __post_init__(self):
        object.__setattr__(self, "seconds", nonneg("seconds", self.seconds))
        object.__setattr__(self, "htc", nonneg("htc", self.htc))
        object.__setattr__(self, "coolant", between("coolant", self.coolant, -50, 900))

@dataclass(frozen=True)
class ProcessSequence:
    stages: tuple = ()
    MAX = 200

    def __post_init__(self):
        st = tuple(self.stages)
        if len(st) > self.MAX: raise ValueError(f"stages must contain <= {self.MAX} items, got {len(st)}")
        prev = None
        for i, s in enumerate(st):
            if not isinstance(s, (RollingPass, CoolingSection)): raise ValueError(f"stages[{i}] must be RollingPass or CoolingSection")
            if isinstance(s, RollingPass):
                if prev is not None and abs(s.h_in - prev.h_out) > 1e-6 * prev.h_out + 1e-9:
                    raise ValueError(f"stages[{i}].h_in must equal the previous h_out ({prev.h_out}), got {s.h_in}")
                prev = s
        object.__setattr__(self, "stages", st)

    @property
    def passes(self): return tuple(s for s in self.stages if isinstance(s, RollingPass))
    def to_list(self):
        return [dict(kind="pass" if isinstance(s, RollingPass) else "cool", **asdict(s)) for s in self.stages]
    @classmethod
    def from_list(cls, items):
        out = []
        for i, d in enumerate(items):
            d = dict(d); kind = d.pop("kind", None)
            if kind == "pass": out.append(RollingPass(**d))
            elif kind == "cool": out.append(CoolingSection(**d))
            else: raise ValueError(f"stages[{i}].kind must be 'pass' or 'cool', got {kind!r}")
        return cls(tuple(out))
