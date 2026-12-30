"""A1 public API, A2 validation, A5 schema, A9 determinism."""
import inspect, math, json, subprocess, sys
import pytest, metaltwin
from metaltwin import *
from metaltwin.twin import canonical_json
SNAP = {"Material": "(name: 'str' = 'custom', route: 'str' = 'hot', K: 'float' = 165.0, n: 'float' = 0.16, m: 'float' = 0.095, a: 'float' = 0.0026, T_ref: 'float' = 1000.0, beta: 'float' = 0.9, rho: 'float' = 7850.0, cp: 'float' = 675.0, melt_point: 'float' = 1480.0, softens: 'bool' = True,",
        "RollingPass": "(h_in: 'float', h_out: 'float', width: 'float', roll_radius: 'float', speed: 'float', friction: 'float' = 0.27, back_tension: 'float' = 0.0, front_tension: 'float' = 0.0, roll_temp: 'float' = 60.0, contact_htc: 'float' = 18000.0)",
        "CoolingSection": "(seconds: 'float', htc: 'float', coolant: 'float' = 25.0)", "ProcessSequence": "(stages: 'tuple' = ())", "load_material": "(name: 'str')",
        "DigitalTwin": "(material: 'Material', sequence: 'ProcessSequence', initial_temp: 'float', grid_intensity: 'float' = 0.4, hybrid: 'bool' = False, initial_grain: 'float' = 55.0)"}
def test_a1_exports():
    assert metaltwin.__all__ == ["Material", "RollingPass", "CoolingSection", "ProcessSequence", "DigitalTwin", "load_material", "MATERIAL_LIBRARY"]
    assert all(hasattr(metaltwin, n) for n in metaltwin.__all__) and isinstance(MATERIAL_LIBRARY, dict)
@pytest.mark.parametrize("n", SNAP)
def test_a1_signature_snapshot(n): assert str(inspect.signature(getattr(metaltwin, n))).startswith(SNAP[n])
def test_a1_methods():
    for m in ("run", "sweep", "calibrate", "to_dict", "from_dict"): assert callable(getattr(DigitalTwin, m))
def test_import_has_no_training_side_effect():
    r = subprocess.run([sys.executable, "-c", "import metaltwin,sys;print('metaltwin.learning' in sys.modules)"], capture_output=True, text=True); assert r.stdout.strip() == "False", r.stderr
G = dict(h_in=10, h_out=8, width=1200, roll_radius=350, speed=6, friction=.27)
BAD = [("width", 0), ("width", -1), ("roll_radius", 0), ("roll_radius", -5), ("h_in", 0), ("h_out", 0), ("h_out", 10), ("h_out", 11), ("friction", -.01), ("friction", 1.01), ("speed", 0), ("width", math.nan), ("h_in", math.inf), ("back_tension", -1), ("contact_htc", -1), ("speed", "6")]
@pytest.mark.parametrize("f,v", BAD)
def test_a2_pass(f, v):
    with pytest.raises(ValueError, match=f): RollingPass(**{**G, f: v})
@pytest.mark.parametrize("f,v", [("melt_point", 0), ("melt_point", -1), ("K", 0), ("rho", math.nan), ("cp", -3), ("beta", 1.2), ("n", -1), ("route", "warm")])
def test_a2_material(f, v):
    with pytest.raises(ValueError, match=f): Material(**{f: v})
@pytest.mark.parametrize("f,v", [("seconds", -1), ("htc", -1), ("coolant", math.nan)])
def test_a2_cooling(f, v):
    with pytest.raises(ValueError, match=f): CoolingSection(**{**dict(seconds=1, htc=1), f: v})
def test_a2_sequence():
    with pytest.raises(ValueError, match="stages"): ProcessSequence((1,))
    with pytest.raises(ValueError, match="h_in must equal"): ProcessSequence((RollingPass(**G), RollingPass(**{**G, "h_in": 9, "h_out": 7})))
def test_melting_start_rejected():
    with pytest.raises(ValueError, match="melt_point"): DigitalTwin(load_material("hot"), ProcessSequence(), 1480)
def twin():
    p = RollingPass(**G); return DigitalTwin(load_material("hot"), ProcessSequence((p, CoolingSection(seconds=2, htc=500, coolant=25))), initial_temp=1000, grid_intensity=.4)
def test_spec_example():
    t = twin(); assert len(t.run()["history"]) == 2 and DigitalTwin.from_dict(t.to_dict()).to_dict() == t.to_dict(); assert len(t.sweep({"initial_temp": [960, 1000, 1040], "speed_factor": [.9, 1, 1.1]})) == 9
def test_a5_schema():
    d = twin().to_dict(); assert d["schema_version"] == 1
    v0 = dict(material="hot", initial_temp=1000, stages=[G, dict(seconds=2, htc=500, coolant=25)]); q = DigitalTwin.from_dict(v0).to_dict(); assert q == d
    for v in (2, 0, "1", None):
        with pytest.raises(ValueError, match="schema_version"): DigitalTwin.from_dict({**d, "schema_version": v})
def test_a9_determinism():
    a, b = twin(), twin(); assert canonical_json(a.to_dict()) == canonical_json(b.to_dict()) and canonical_json(a.run()) == canonical_json(b.run()) == canonical_json(a.run())
    code = "from metaltwin.recipe import *;from metaltwin.twin import canonical_json;import hashlib;print(hashlib.sha256(canonical_json(build(HOT).run())).hexdigest())"
    assert len({subprocess.run([sys.executable, "-c", code], capture_output=True, text=True).stdout for _ in range(2)}) == 1
