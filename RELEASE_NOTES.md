# 2.0.0
Literature-driven revision. Version 1.0.0 is unchanged and stays usable. Pair with rolling-frontend 2.0.0.

**Fixed.** The industrial model in 1.0.0 could reject a valid cold schedule with "strain must be >= 0" when round-off gave a strain near -3e-16.

**Changed results.** The six reference values of the reduced model are identical. The industrial and plant models move:
| Item | 1.0.0 | 2.0.0 |
|---|---|---|
| Hot example, industrial peak force | 10.42 MN | 10.34 MN |
| Hot example, exit / coiling temperature | 1027 / 718 degC | 1039 / 723 degC |
| Roll contact heat transfer | 30 kW/m2K | 20 kW/m2K with scale resistance in series |
| Furnace skid loss | 6 % of useful heat | 12 % of fuel |
| Reheating energy, hot strip template | 1.17 GJ/t | 1.31 GJ/t |
| Metal lost to furnace scale | 0.41 % | 1.28 %, through an anchor factor |
| Hot strip mill electricity | 67 kWh/t | 99 kWh/t, auxiliaries included |

**Added.** Two-stage scale law, liquid fayalite check, Misaka and Sellars laws, Nb recrystallisation and precipitation, full Ar3 equation, law-range flags, dimensionless groups, gap transfer M/(M+Q), published windows and energy ranges, head/body/tail gauge, adaptation drift, typical low-carbon, niobium and cold cases, `/api/v1/science`.

Saved recipes and plants from 1.0.0 load as they are. Their industrial and plant results will differ.
Rollback: redeploy the 1.0.0 commit of both services in Render.

# 1.0.0
First release. Reduced and industrial physics, dynamics, calibration, guarded hybrid residual, estimator, optimiser, two MPCs, replay, configurable plant flowsheet. Simulation only.
