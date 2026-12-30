"""Field validation. Every failure is a ValueError naming the field and the broken constraint."""
import math

def finite(name, v):
    if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
        raise ValueError(f"{name} must be a finite number, got {v!r}")
    return float(v)

def positive(name, v):
    v = finite(name, v)
    if v <= 0: raise ValueError(f"{name} must be > 0, got {v}")
    return v

def nonneg(name, v):
    v = finite(name, v)
    if v < 0: raise ValueError(f"{name} must be >= 0, got {v}")
    return v

def between(name, v, lo, hi):
    v = finite(name, v)
    if not lo <= v <= hi: raise ValueError(f"{name} must be within [{lo}, {hi}], got {v}")
    return v
