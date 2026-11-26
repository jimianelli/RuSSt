# Parity roadmap

1. DONE: isolated repository; native Rust core; installed R entry point;
   deterministic catch/index objective; independent R oracle, Baranov and plus
   group checks; synthetic recovery and exact perturbed-data optimum.
2. DONE (narrow): pinned SS3 3.30.26 executable and Simple inputs run with
   estimation stopped; virgin female equilibrium, ages 0:40, checked against
   Rust including the plus group. This is the only actual SS3 comparison.
3. NEXT: add a commensurate SS3 annual dynamics fixture. Copy the pinned Simple
   inputs into a separate local fixture, preserving originals and the license.
   Reduce to one sex and one survey, one annual season/area, fixed biology,
   disable recruitment deviations, bias adjustment, stock-recruit feedback,
   forecasts and estimation. Explicitly set spawning/survey timing and fixed
   weight-at-age; document whether SS3's survey is biomass or numbers. Use
   age selectivity (or supplied age schedules), not length-integrated effective
   selectivity without accounting for growth/age-length variability. Configure
   continuous F (not Pope approximation); either fix F directly using the
   supported SS3 method or extract SS3 annual F at fixed parameters and replay
   that exact F in Rust. Do not fit F to conceal discrepancies.
4. Extract annual N-at-age, total Z, catch-at-age, catch biomass, timed selected
   biomass and spawning biomass from Report.sso at matching units and times.
   Store inputs, checksums, command, output columns and precision-derived
   tolerances. Require componentwise comparison before objective comparison.
   Initialization already passes; next compare one fished year and then ten.
5. Match each likelihood convention explicitly: catch error, lognormal bias,
   constants, q, composition effective sample sizes. Add a difference report
   and intentional mismatch test. Only then call the feature SS3-parity tested.
6. Introduce differentiable Rust scalar abstraction and compare gradients to
   finite differences. Generalize estimation after fixed-parameter parity.
7. Add stock-recruit, recruitment deviations, biology/growth and length/age
   composition modules one at a time using pinned SS3 feature fixtures. Then
   multi-fleet/season/sex, uncertainty, reference points and forecasting.

Build/package follow-up: eliminate or isolate Rust std termination symbols
before CRAN readiness, harden ABI failure handling and resource limits, test
Linux CI and Windows toolchains, and separate a simulation-only R entry point
from the positive complete-observation likelihood. No upstream source port or
SS3 file compatibility has yet been claimed.
