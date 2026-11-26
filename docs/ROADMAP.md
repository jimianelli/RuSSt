# Parity roadmap

1. DONE: isolated repository, native Rust core, installed R entry point,
   deterministic catch/index objective, independent R oracle, Baranov and plus
   group checks, synthetic recovery and exact perturbed-data optimum.
2. DONE (narrow): pinned SS3 3.30.26 executable and original Simple inputs;
   virgin female equilibrium, ages 0:40, checked including the plus group.
3. DONE (one fished year): separate commensurate fixture with one sex, fleet,
   survey, area and annual season; empirical weights/fecundity, age selectivity,
   constant recruitment, fixed method-2 continuous F, no scientific parameter
   estimation, benchmarks or forecasts. Actual SS3 start/mid/next-start N,
   F, Z, catch-at-age, catch biomass/numbers, expected index and spawning
   biomass agree within individual six-significant-digit print bounds.
   See SS3-FISHED.md for exact conventions, matched units, source citations,
   checksums, discrepancies and negative controls. The lognormal index epsilon
   is explicit, not masked by report precision. No likelihood parity claim.
4. NEXT: extend the fixed-parameter fixture to ten years with varying fixed F,
   additional nontrivial age selectivity and boundary timing cases; verify all
   years and true next-start populations. Separate survey/spawning times and
   survey/fishery selectivity when fixture coverage requires them. Obtain a
   higher-precision reference before claiming machine-precision agreement.
5. Match likelihood conventions component by component: catch error and robust
   offsets, lognormal bias, constants, q and compositions. Preserve the existing
   difference report and intentional mismatch tests. Do not use optimization
   to conceal a fixed-parameter discrepancy.
6. Introduce differentiable Rust scalar abstraction, compare gradients to
   finite differences, then generalize estimation and uncertainty.
7. Add stock-recruit, recruitment deviations, biology/growth and length/age
   compositions one at a time using pinned SS3 feature fixtures. Then add
   multi-fleet/season/sex, reference points and forecasting.

Build/package follow-up: eliminate or isolate Rust std termination symbols
before CRAN readiness, harden ABI failure handling/resource limits, test Linux
and Windows, and separate simulation-only R usage from the positive complete-
observation likelihood. No upstream implementation source port or general SS3
file compatibility has been claimed; upstream inputs remain reference fixtures.
