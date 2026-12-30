"""Evidence register shown in the desk: what each model rests on, how far to trust it, and where sources disagree."""
V, W, U = "record checked", "page read", "not verified"
def _r(i, a, t, j, doi, url, st): return dict(id=i, authors=a, title=t, source=j, doi=doi, url=url or f"https://doi.org/{doi}", status=st)
REFERENCES = [
 _r("S1", "Orowan E.", "The Calculation of Roll Pressure in Hot and Cold Flat Rolling", "Proc. IMechE 150 (1943) 140-167", "10.1243/PIME_PROC_1943_150_025_02", None, V),
 _r("S2", "Sims R.B.", "The Calculation of Roll Force and Torque in Hot Rolling Mills", "Proc. IMechE 168 (1954) 191-200", "10.1243/PIME_PROC_1954_168_023_02", None, V),
 _r("S3", "Bland D.R., Ford H.", "The Calculation of Roll Force and Torque in Cold Strip Rolling with Tensions", "Proc. IMechE 159 (1948) 144-163", "10.1243/PIME_PROC_1948_159_015_02", None, V),
 _r("S4", "Zener C., Hollomon J.H.", "Effect of Strain Rate Upon Plastic Flow of Steel", "J. Appl. Phys. 15 (1944) 22-32", "10.1063/1.1707363", None, V),
 _r("S5", "Dutta B., Sellars C.M.", "Effect of composition and process variables on Nb(C, N) precipitation in niobium microalloyed austenite", "Mater. Sci. Technol. 3 (1987) 197-206", "10.1179/mst.1987.3.3.197", None, V),
 _r("S6", "Munther P.A., Lenard J.G.", "The effect of scaling on interfacial friction in hot rolling of steels", "J. Mater. Process. Technol. 88 (1999) 105-113", "10.1016/S0924-0136(98)00392-6", None, V),
 _r("S7", "Ouchi C., Sampei T., Kozasu I.", "The Effect of Hot Rolling Condition and Chemical Composition on the Onset Temperature of gamma-alpha Transformation after Hot Rolling", "Trans. ISIJ 22 (1982) 214-222", "10.2355/isijinternational1966.22.214", None, V),
 _r("S8", "Sellars C.M., Whiteman J.A.", "Recrystallization and grain growth in hot rolling", "Metal Science 13 (1979) 187-194", "10.1179/msc.1979.13.3-4.187", None, V),
 _r("S9", "Hodgson P.D., Gibbs R.K.", "A Mathematical Model to Predict the Mechanical Properties of Hot Rolled C-Mn and Microalloyed Steels", "ISIJ Int. 32 (1992) 1329-1338", "10.2355/isijinternational.32.1329", None, V),
 _r("S10", "Arreola-Villa S.A. et al.", "Kinetic Study of Oxide Growth at High Temperature in Low Carbon Steel", "Metals 12 (2022) 147", "10.3390/met12010147", None, V),
 _r("S11", "Haapakangas et al.", "Oxide Scale Formation on Low-Carbon Steels in Future Reheating Conditions", "Metals 14 (2024) 189", "10.3390/met14020189", None, V),
 _r("S12", "", "Hot-rolling friction ranges with and without lubrication (journal article)", "ScienceDirect S0924013699003398", None, "https://www.sciencedirect.com/science/article/abs/pii/S0924013699003398", U),
 _r("S13", "Yuan et al.", "The Effect of P on the Microstructure and Melting Temperature of Fe2SiO4 in Silicon-Containing Steels Investigated by In Situ Observation", "Metals 7 (2017) 37", "10.3390/met7020037", None, V),
 _r("S14", "", "Pilot-mill measurement of roll-bite heat transfer", "Key Eng. Mater. 504-506, 1043", None, "https://www.scientific.net/KEM.504-506.1043", U),
 _r("S15", "Chen R.Y., Yuen W.Y.D.", "Review of the High-Temperature Oxidation of Iron and Carbon Steels in Air or Oxygen", "Oxidation of Metals 59 (2003) 433-468", "10.1023/A:1023685905159", None, V),
 _r("S16", "European Commission", "Implementing Decision (EU) 2022/2110, BAT conclusions for the ferrous metals processing industry", "Official Journal, 2022", None, "https://eur-lex.europa.eu/legal-content/EN/TXT/HTML/?uri=CELEX:32022D2110", W),
 _r("S17", "Worrell E. et al.", "World Best Practice Energy Intensity Values for Selected Industrial Sectors", "LBNL-62806 Rev. 2 (2008)", None, "https://escholarship.org/uc/item/77n9d4sp", W),
 _r("S18", "Stouffer K. et al.", "Guide to Operational Technology (OT) Security", "NIST SP 800-82 Rev. 3 (2023)", "10.6028/NIST.SP.800-82r3", None, V),
 _r("S19", "Wang D. et al.", "Optimization of Exergy Efficiency in a Walking Beam Reheating Furnace Based on Numerical Simulation and Entropy Generation Analysis", "Processes 12 (2024) 451", "10.3390/pr12030451", None, V),
 _r("S20", "Abuluwefa H.", "Reheating-furnace scale thesis", "McGill University (1992)", None, "https://escholarship.mcgill.ca/concern/theses/tx31qk32j", U),
 _r("S21", "", "Shida and Misaka flow-stress equations as reproduced in later work; originals have no DOI", "ResearchGate 256008545 and 271451176", None, "https://www.researchgate.net/publication/256008545_Prediction_of_Mean_Flow_Stress_during_Hot_Strip_Rolling_Using_Genetic_Algorithms", U),
 _r("S22", "", "Static recrystallization, topic page with the Nb, Sellars and Dutta-Sellars equations", "ScienceDirect Topics", None, "https://www.sciencedirect.com/topics/engineering/static-recrystallization", W),
 _r("S23", "Speicher K. et al.", "Hot-plate temperature model with identified emissivities", "Math. Comput. Model. Dyn. Syst. (2014)", "10.1080/13873954.2013.809364", None, U)]
_e = lambda m, eq, rng, src, conf, note: dict(model=m, equation=eq, range=rng, refs=src, confidence=conf, note=note)
EQUATIONS = [
 _e("Roll bite", "Slab equilibrium, shear stress min(μp, S/2)", "contact length above half the mean thickness", "S1, S2, S3", "high for numerics", "Within 5 % of Sims and Bland-Ford. The 1948 authors claim about 15 % against tests without tension"),
 _e("Roll flattening", "R' = R[1 + 16(1-ν²)F/(π E b Δh)]", "not for foil or very thin hard strip", "S3", "medium", "Refuses when it diverges"),
 _e("Gauge response", "dh/ds = M/(M+Q)", "small moves", "", "high", "Shown per stand; thin hard strip barely responds to the gap"),
 _e("Hot flow stress", "Shida or Misaka, selectable", "Shida: C 0.07-1.2 %, 700-1200 °C, strain < 0.7, rate < 100 s⁻¹", "S21", "medium", "Fit your grades; out-of-range use is flagged"),
 _e("Static recrystallisation, C-Mn", "Hodgson-Gibbs form or Sellars t = 2.5×10⁻¹⁹ d² ε⁻⁴ exp(300 kJ/RT)", "conventional reheated austenite", "S8, S9, S22", "medium", "The two agree within about 2x at 0.2-0.3 strain. The Hodgson-Gibbs table was not readable, so its coefficients stay unconfirmed"),
 _e("Static recrystallisation, Nb", "t = (-5.24 + 550 Nb)×10⁻¹⁸ d² ε^(-4 + 77 Nb) exp(330 kJ/RT)", "Nb from about 0.012 %", "S9, S22", "medium", "7 to 28 times slower than C-Mn at 1000 °C and 0.04 % Nb, depending on strain and C-Mn law"),
 _e("Nb(C,N) precipitation", "Dutta-Sellars 5 % start time", "Nb austenite", "S5, S22", "low to medium", "Prefactor 3e-6 or 6e-6. Activation energy in Z (400 kJ/mol) is an assumption; verify"),
 _e("Ar3", "910-310C-80Mn-20Cu-15Cr-55Ni-80Mo+0.35(t-8)", "controlled-rolled plate", "S7", "medium", "Extrapolated for strip"),
 _e("Scale growth", "X² = kt in two temperature stages, cm²/s", "air, 800-1050 °C", "S10, S15", "low to medium", "Unit confirmed from the paper's own data point"),
 _e("Furnace scale", "Same law with atmosphere factor", "default case anchored to 1-2 % loss", "S11, S20", "low", "Replace the anchor with weighed scale"),
 _e("Fayalite", "Liquid FeO-Fe₂SiO₄ above about 1173 °C", "Si above about 0.5 %", "S13", "high for the temperature", "Phosphorus can lower it strongly"),
 _e("Roll contact heat transfer", "1/h = 1/hc + scale/k, hc = 20 kW/m²K", "published values span 2-200", "S14", "low to medium", "Largest single thermal uncertainty; identify on site"),
 _e("Reheating furnace", "Slab conduction, gas radiation, skid loss 12 % of fuel", "walking beam", "S19", "medium", "Skid loss is a fixed share, not a shadow model"),
 _e("Energy check", "EU and LBNL ranges", "yearly averages, final energy", "S16, S17", "high as published", "LBNL warns against judging single plants with its totals")]
CONFLICTS = [
 dict(topic="Scale constant 0.0421 exp(-140/RT)", finding="No unit is printed. 200 µm after 7200 s at 1000 °C gives 5.6×10⁻⁸ cm²/s, which only fits cm²/s", action="Two-stage law adopted; averaged law kept for comparison"),
 dict(topic="Nb against C-Mn recrystallisation", finding="The research report says a factor of 2 to 3. Direct calculation at 1000 °C and 0.04 % Nb gives 7 to 28", action="Calculated value used"),
 dict(topic="Cold deformation heating", finding="The report's example gives +43 K. With a cold heat capacity of 490 J/kgK it is +56 K", action="Twin already used the cold value; no change"),
 dict(topic="Metadynamic law attributed to Sellars", finding="Not found on the source page consulted", action="Not adopted"),
 dict(topic="Precipitation prefactor", finding="3e-6 (Dutta-Sellars) and 6e-6 (Hodgson)", action="Selectable, default 3e-6"),
 dict(topic="Scale loss on reheating", finding="1-2 % in most sources, 7-10 % in one introduction", action="1-2 % used as the check"),
 dict(topic="Ar3 manganese term", finding="Some reproductions print -8Mn for -80Mn", action="-80Mn confirmed in code and test"),
 dict(topic="Flatness limits", finding="Shohet-Townsend coefficients could not be confirmed", action="Kept as a labelled screening limit")]
CHANGES = [("Roll contact heat transfer, hot", "30 kW/m²K", "20 kW/m²K plus scale resistance"), ("Scale growth", "single averaged law", "two-stage law"), ("Nb steels", "assumed drag multiplier", "published Nb law with precipitation stop"), ("Hot flow stress", "Shida only", "Shida or Misaka, with range flags"), ("Ar3", "no Mo or thickness term", "full equation"), ("Furnace skid loss", "6 % of useful heat", "12 % of fuel"), ("Reheating energy, hot strip template", "1.17 GJ/t", "1.31 GJ/t"), ("Metal lost to furnace scale, hot strip template", "0.41 %", "1.28 %, by an anchor factor"), ("Mill auxiliaries, hot strip electricity", "67 kWh/t", "99 kWh/t with pumps, runout and coilers"), ("Silicon steels", "no fayalite check", "liquid fayalite time and warning")]
def register(): return dict(references=REFERENCES, equations=EQUATIONS, conflicts=CONFLICTS, changes=[dict(item=a, v1=b, v2=c) for a, b, c in CHANGES], note="record checked: title, author and year agree with the DOI registry. page read: official page read directly. not verified: taken from the research report or a link only.")
