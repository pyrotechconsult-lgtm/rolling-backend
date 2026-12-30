# Traceability, A1 to A10 and required extras

Measured on Linux x86-64, 2 cores, Python 3.12.3, NumPy 2.6.0, 29 December 2026. Command for all rows: `python -m pytest -q`. The original backlog CSV was not supplied, so A1 to A10 follow the master specification. "Pass" means the local software test passed. Named reviewers are blank until you assign them.

| ID | Owner role | Depends on | Code | Tests | Measured | Limits | Status |
|---|---|---|---|---|---|---|---|
| A1 | Backend | | `metaltwin/__init__.py`, `API.md` | `test_contract.py::test_a1_*` | 7 symbols, 6 signature snapshots | | pass |
| A2 | Backend | | `materials.py`, `stages.py`, `validation.py` | `test_a2_*` | 29 invalid cases | | pass |
| A3 | Physics | A1 | `physics.py` | `test_physics.py` first block | 32 unit tests | reduced model | pass |
| A4 | Physics | A2 | `physics.py`, `twin.py` | `test_a4_*` | 1,000 seeded sequences, no NaN | extremes tested separately | pass |
| A5 | Backend | A1 | `twin.py::migrate` | `test_a5_schema` | v0 migrates; 2, 0, "1" and null refused | | pass |
| A6 | Physics | A3 | `physics.py::energy_and_co2` | `test_a6_energy` | within 1 % of the hand calculation at 0.4 kg/kWh | drives only | pass |
| A7 | Backend | A1 | `twin.py::sweep` | `test_a7_sweep` | 100 cases in 0.013 s (limit 5 s) | reduced model | pass |
| A8 | Physics | A3 | `calibration.py` | `test_a8_*` | hot K 178.0 for true 178.2, beta 0.837 for true 0.82 | synthetic data | pass |
| A9 | QA | A5 | `twin.py::canonical_json` | `test_a9_determinism` | byte-identical in and across processes | same platform | pass |
| A10 | Backend | A3 | `__main__.py` | `test_a10_bench`, `python -m metaltwin --bench` | p50 0.13 ms, p95 0.16 ms (limit 200 ms) | excludes import, set-up, I/O | pass |

## Reference fixture (tolerance 0.5 %)
| | Peak MN | Cooled degC | kWh/t |
|---|---|---|---|
| Hot, specified / measured | 11.004 / 11.004 | 672.23 / 672.23 | 19.377 / 19.377 |
| Cold, specified / measured | 9.178 / 9.178 | 42.74 / 42.74 | 41.848 / 41.848 |

## Required extras
| Topic | Test | Status |
|---|---|---|
| Mass closure, speed and tension signs | `test_mass`, `test_dynamics_mass`, `test_tension_sign`, `test_long_coil_stays_stable` | pass |
| Phase bounds, zero cooling time, gauge residual | `test_phase_closure`, `test_cooling_zero_time`, `test_gap_*`, `test_mpc_reference` | pass |
| ML range, leakage, force propagation, rollback | `test_ml_*` | pass |
| Estimator start, gating, recovery | `test_estimator*` | pass |
| Solver deadline, infeasibility, withdrawn advice | `test_deadline_overrun_withdraws`, `test_mpc_blocks`, `test_withdrawn_on_freeze_and_unknown_grade` | pass |
| Rate limit, CORS, CSV rejection, isolation | `test_api.py` | pass |
| Stale advice hidden, disconnected UI, no WebGL, 390 px | `rolling-frontend/tests/browser.test.mjs` | pass, 104 checks |
| Commissioning flags | `test_commissioning_flags` | pass |

## Version 2.0 additions, `tests/test_v2_research.py` (34 tests)
| Change | Check | Status |
|---|---|---|
| Scale constant unit and two-stage law | reproduces 200 um after 7200 s at 1000 degC within 40 %; stages join within 15 % | pass |
| Ar3, Misaka, Sellars, Hitchcock constant | against hand calculation | pass |
| Niobium | 7 to 10 times slower at 0.2 strain; precipitation stops softening | pass |
| Law ranges | four flags raised outside the Shida range, none inside | pass |
| Furnace ledger, skid share, fayalite | closes within 1 % | pass |
| Typical cases | every value inside its published window. Cases and windows were chosen together, so this is not validation | pass |
| Round-off defect of 1.0.0 | 150 random cold passes; 1.0.0 refuses 11, 2.0.0 none | pass |
| Benchmarks, groups, gap transfer, gauge zones, drift, register | contract and range tests | pass |

The six reference values and the control comparisons for seven scenarios are identical to 1.0.0. Total: 263 tests.

## Speed, local HTTP, 15 calls each (median / second slowest, ms)
simulate 3 / 4; study 171 / 188; mpc 759 / 824; mpc/compare 152 / 157; dynamics 240 / 289; optimize 343 / 443; plant/simulate 537 / 571. A small hosted instance will be slower. None of these is a real-time guarantee.

## Not verified here
GitHub and Render steps (they need your accounts), macOS and Windows commands, Safari and Firefox, any plant accuracy.
