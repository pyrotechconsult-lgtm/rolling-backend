# metaltwin public API (2.x)

Exactly these names are public: `Material`, `RollingPass`, `CoolingSection`, `ProcessSequence`, `DigitalTwin`, `load_material`, `MATERIAL_LIBRARY`.
All other modules may change in a minor release. Version 2.0 keeps every 1.x name, signature and JSON shape. Within 2.x, public signatures and the version-one JSON stay compatible. A name to be removed first raises `DeprecationWarning` for one minor release. `tests/test_contract.py` fails when a signature drifts.

| Name | Signature (units) | Raises |
|---|---|---|
| `Material` | `name, route, K [MPa], n, m, a [1/K], T_ref [degC], beta, rho [kg/m3], cp [J/(kg.K)], melt_point [degC], softens, chemistry [wt%], note` | `ValueError` with field and limit |
| `Material.flow_stress` | `(strain, rate [1/s], T [degC]) -> MPa`. Returns 0 at or above `melt_point` | `ValueError` |
| `RollingPass` | `h_in, h_out, width, roll_radius [mm], speed [m/s, strip exit], friction=0.27, back_tension=0, front_tension=0 [MPa], roll_temp=60 [degC], contact_htc=18000 [W/(m2.K)]` | `ValueError` |
| `CoolingSection` | `seconds, htc [W/(m2.K), effective, radiation included], coolant=25 [degC]` | `ValueError` |
| `ProcessSequence` | `(stages: tuple)`, at most 200, thicknesses must chain | `ValueError` |
| `DigitalTwin` | `(material, sequence, initial_temp, grid_intensity=0.4 [kg CO2/kWh], hybrid=False, initial_grain=55 [um])` | `ValueError` |
| `.run()` | `{"history": [...], "summary": {...}, "warnings": [...]}`; no timing fields, deterministic | |
| `.sweep(param_grid)` | list of summaries over the Cartesian product. Keys: `initial_temp, speed_factor, friction_factor, tension_factor, grid_intensity` | `ValueError` |
| `.calibrate(csv_path)` | `(new Material, stats)`. The twin is not changed | `ValueError` with rows |
| `.to_dict()`, `.from_dict(d)` | schema version 1; versionless v0 is migrated; other versions refused | `ValueError` |
| `load_material(name)` | `Material` | `KeyError` |

## JSON
`{"schema_version":1,"material":{...},"initial_temp":1070,"grid_intensity":0.4,"hybrid":false,"initial_grain":55,"stages":[{"kind":"pass",...},{"kind":"cool",...}]}`
Three shapes exist. The compact web recipe goes to `metaltwin.recipe.build(recipe)`; the serialized twin comes from `to_dict()`; an exported study is the web download with inputs, outputs and versions. `metaltwin.twin.canonical_json` gives sorted-key UTF-8 bytes with finite numbers only.

## HTTP
Interactive schema at `/docs`. Required routes: `/healthz`, `/api/v1/presets`, `simulate`, `sweep`, `calibrate`, `mpc`. Extensions: `study` (industrial branch), `predict` (gap in, gauge out), `uncertainty`, `dynamics`, `optimize`, `mpc/compare`, `estimator`, `replay`, `plant/library`, `plant/simulate`, `plant/campaign`, `chemistry`, `materials`, `model-card`, `capabilities`, `science` (equations, sources, conflicts, changes), `samples/{calibration|history}/{hot|cold}`.
New in 2.0: equipment keys `flow_law`, `srx_model`, `nb_prefactor`, `scale_resistance`, `k_scale`, `cold_mu_speed`; outputs `windows` and `groups` in `study`, `benchmarks` in `plant/simulate`, `zones` in `dynamics`, `drift` in `replay`; `cases` in `presets`.

Every body carries `simulated: true` and `plant_write: false`. Invalid input returns 422 with `error`. A valid but infeasible control study returns 200 with `status: NO_PROPOSAL` and `first_move: null`. 413 is oversize, 429 is the rate limit.
