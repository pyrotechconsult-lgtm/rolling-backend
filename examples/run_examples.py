"""Offline tour: python examples/run_examples.py"""
import pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from metaltwin import plant
from metaltwin.control import run_mpc
from metaltwin.recipe import HOT, COLD, build
from metaltwin.route import study
for r in (HOT, COLD):
    s, i, m = build(r).run()["summary"], study(dict(r), profiles=False)["summary"], run_mpc(dict(r))
    print(f"{r['mode']}: reduced {s['peak_force_MN']:.3f} MN, {s['cooled_temp_C']:.2f} C, {s['energy_kWh_per_tonne']:.3f} kWh/t | industrial {i['peak_force_MN']:.2f} MN | MPC {m['status']} first move {m['first_move']}")
rev = dict(COLD, entry=2.5, exits=[1.8, 1.32, 1.0, .78, .62], speed=12, tension=100, dwell=60, inter_htc=60, friction=.06)
print("reversing cold example, 5 passes on one stand:", round(build(rev).run()["summary"]["peak_force_MN"], 2), "MN")
for k in plant.TEMPLATES:
    s = plant.simulate(plant.template(k))["summary"]; print(f"{k}: {s['product_tph']:.0f} t/h, {s['electricity_kWh_t']:.0f} kWh/t, {s['fuel_GJ_t']:.2f} GJ/t, bottleneck {s['bottleneck_label']} {s['bottleneck_utilisation']*100:.0f} %")
