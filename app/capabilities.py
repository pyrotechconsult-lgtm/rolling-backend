C = lambda f, s, n: dict(feature=f, status=s, note=n)
CAPABILITIES = [
 C("Reduced rolling, heat and energy model", "tested", "Matches the six reference numbers; screening surrogate"),
 C("Slab-equilibrium roll bite with flattening", "tested", "Benchmarked against Sims and Bland-Ford closed forms; not calibrated to a mill"),
 C("Through-thickness heat, scale, recrystallisation", "tested", "Numerics verified; coefficients need site data"),
 C("Published-range checks", "tested", "Operating windows and energy ranges; several plant defaults are anchored to them, so agreement is not validation"),
 C("Transformation and properties", "proxy", "Trend only. No CCT data loaded; never a certificate"),
 C("Crown and flatness", "proxy", "Beam-stack estimate; quality is reported as unavailable until shape measurements exist"),
 C("Time-domain tandem mill", "tested", "Mass closes at every step; virtual plant only"),
 C("K and beta calibration", "tested", "Candidate is never applied automatically"),
 C("Hybrid force residual", "demonstration", "Synthetic training data; off by default"),
 C("State estimator", "demonstration", "Observability check, gating and degraded mode on simulated measurements"),
 C("Setup optimiser", "tested", "Local solution, replayed on the second physics branch"),
 C("Finite-control-set and linear MPC", "tested", "Simulation adapter only; first move or a null with reasons"),
 C("Historian replay", "tested", "Read-only, causal; synthetic sample supplied"),
 C("Plant flowsheet", "tested", "Element closure checked; steelmaking and coating are balance-level blocks"),
 C("Live read-only shadow connection", "disabled", "Needs a site-approved historian mirror and point mapping"),
 C("Supervisory writes to a mill", "excluded", "Not in this software. Needs a separate site project, risk assessment and signed authorisation"),
 C("Skin pass, foil, dual phase, plate spread, width control, long products, non-ferrous", "disabled", "Require separate qualified models"),
 C("User accounts and long-running job queue", "disabled", "Every request is stateless and bounded; add site authentication before private use")]
GATES = [dict(gate="G0", name="Offline", evidence="Units, contracts, regression, determinism, dimensional checks", status="evidence supplied; review pending"), dict(gate="G1", name="Historical", evidence="Traceable exports, sensor checks, independent holdouts, limits approved before scoring", status="awaiting plant data"), dict(gate="G2", name="Shadow", evidence="Read-only mapping, latency, coverage, watchdog and drift tests", status="not started"), dict(gate="G3", name="Advisory", evidence="Training, approved limits and fallback, management of change", status="not started"), dict(gate="G4", name="Site integration", evidence="Site engineering release, risk assessment, fault tests, rollback rehearsal", status="not started")]
