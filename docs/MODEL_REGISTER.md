# Model register: equations, sources, limits

Status words: **verified** = numerics checked against an independent solution. **Uncalibrated** = coefficients are not from your mill. **Proxy** = trend only.

| Model | Form and source | Range | Status |
|---|---|---|---|
| Reduced pass | Specification section 4.1 | screening | verified against six reference values; surrogate, not Sims, Orowan or Bland-Ford |
| Slab-equilibrium bite | Orowan homogeneous equilibrium, shear stress min(mu p, S/2), neutral point at the crossing of both hills | plane strain, circular flattened arc | verified: within 5 % of Sims (sticking) and of Bland-Ford (slipping); uncalibrated |
| Flattening | Hitchcock R' = R[1 + 16(1-nu2)F/(pi E b dh)], damped | refuses above R'/R = 25 | verified convergence; no non-circular arc |
| Elastic exit zone | Ford-Ellis-Bland form | cold only | re-check coefficient with the primary paper |
| Hot flow stress | Shida or Misaka-Yoshimoto, selectable. Shida: sigma = 0.28 exp(5/T - 0.01/(C+0.05)) kgf/mm2 with strain and rate terms | Shida: C 0.07 to 1.2 %, 700 to 1200 degC, strain below 0.7, rate up to 100 1/s | use outside the range is flagged in the output; Nb and Mn factors are placeholders |
| Heat in strip | 15-cell implicit finite volume, enthalpy form, radiation linearised and iterated | 0 to 1450 degC | verified: refinement, lumped limit, residual below 1e-6; property tables illustrative |
| Recrystallisation, grain, properties | Hodgson and Gibbs, ISIJ Int. 32 (1992) 1329, coefficients as commonly reproduced; or Sellars | C-Mn | uncalibrated; check each coefficient in the paper |
| Nb recrystallisation | t50 = (-5.24+550Nb)e-18 d2 e^(-4+77Nb) exp(330 kJ/RT) | Nb from about 0.012 % | equation confirmed on a secondary page |
| Nb(C,N) precipitation | Dutta-Sellars 5 % start; softening stops there | Nb austenite | uncalibrated. Q = 400 kJ/mol in Z is an assumption: the source does not state it, and 312 kJ/mol lengthens the start time about a hundredfold |
| Ar3 | 910-310C-80Mn-20Cu-15Cr-55Ni-80Mo+0.35(t-8), Ouchi et al. | controlled-rolled plate | extrapolated for strip |
| Transformation | additive JMAK with generic C-curves | | proxy; load CCT data |
| Scale growth | X2 = k t, two temperature stages, Arreola-Villa et al., Metals 12 (2022) 147; averaged law kept for comparison | fitted 800 to 1050 degC, extrapolated elsewhere | unit cm2/s confirmed from the paper's own point, 200 um after 7200 s at 1000 degC |
| Furnace scale | same law times an anchor of 3.8 and an excess-air factor | | anchored to 1 to 2 % published loss. Not a measurement; replace with weighed scale |
| Fayalite | liquid FeO-Fe2SiO4 above about 1173 degC | Si above about 0.5 % | phosphorus effect not modelled |
| Roll contact heat transfer | 1/h = 1/hc + scale thickness/k, hc 20 kW/m2K, k 3 W/mK | | published values span 2 to 200 kW/m2K |
| Oxide and gas equilibria | linear standard free energies | 600 to 1500 degC | textbook fits |
| Solubility | Nb(C,N) Irvine form, AlN, MnS products | | textbook fits |
| Pickling | first-order dissolution, exact HCl and Fe stoichiometry | HCl 40 to 220 g/L | rate constant is a proxy |
| Annealing | JMAK with Arrhenius rate | | proxy |
| Roll stack | two Euler beams, contact spring, bending moments | 2-high or 4-high; 6-high uses the 4-high stack | uncalibrated; shape quality is always "unavailable" |
| Reheating furnace | slab conduction, gas radiation, wall, opening, skid (12 % of fuel) and flue ledger | | energy closes within 1 %; gas temperatures are inputs |
| Tandem dynamics | linearised load, implicit span tension, length-tracked transport | small deviations | mass closes within 0.5 %; virtual plant only |
| Steelmaking and coating units | stoichiometry and enthalpy | | balance level, no bath kinetics |

Momentum enters through force equilibrium in the bite and span tension; strip inertia is neglected. Spread, skin pass, foil, dual phase, sections and non-ferrous products are not modelled.

References with DOIs and check status: `docs/REFERENCES.md`.
