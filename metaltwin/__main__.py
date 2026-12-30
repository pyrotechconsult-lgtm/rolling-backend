import argparse, platform, statistics, sys, time
from . import DigitalTwin, ProcessSequence, RollingPass, CoolingSection, load_material

def ten_pass():
    h, st = 220.0, []
    for i in range(10):
        n = h * 0.74; st += [RollingPass(h, n, 1250, 400, 2 + i, 0.3), CoolingSection(1.0, 300)]; h = n
    return DigitalTwin(load_material("hot"), ProcessSequence(tuple(st)), 1200)

def bench(n=200, limit_ms=200.0):
    t = ten_pass(); t.run(); xs = []
    for _ in range(n):
        a = time.perf_counter(); t.run(); xs.append((time.perf_counter() - a) * 1e3)
    xs.sort(); r = dict(runs=n, p50_ms=statistics.median(xs), p95_ms=xs[int(.95 * n)], max_ms=xs[-1], limit_ms=limit_ms, python=platform.python_version(), platform=platform.platform(), excludes="import, construction and I/O")
    r["pass"] = r["p95_ms"] < limit_ms; return r

if __name__ == "__main__":
    ap = argparse.ArgumentParser(prog="python -m metaltwin"); ap.add_argument("--bench", action="store_true"); a = ap.parse_args()
    if not a.bench: ap.print_help(); sys.exit(0)
    r = bench(); print("\n".join(f"{k}: {v}" for k, v in r.items())); sys.exit(0 if r["pass"] else 1)
