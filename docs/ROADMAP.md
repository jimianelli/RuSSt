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
4. DONE (ten years): changing fixed F, 2000:2009 with genuine 2010 next-start
   population, 2500 comparisons at report precision. Controls detect year, age,
   units and constant-F mistakes. Additional selectivity/boundary timing cases
   and higher-precision output remain future work; shared timings/selectivity
   have not been generalized.
5. DONE (limited components): opt-in positive retained-catch softening and
   lognormal index with SD term, 22 per-year terms plus three totals against
   the executable; narrow positive-bin age likelihood with observed-data offset
   checked separately. Defaults stay ordinary lognormal. See SS3-LIKELIHOOD.md.
   NEXT: nontrivial age error, bin stabilization, adjusted N and nonunit weights
   one fixture at a time, before generalizing composition preprocessing.
6. Introduce differentiable Rust scalar abstraction, compare gradients to
   finite differences, then generalize estimation and uncertainty.
7. Add stock-recruit, recruitment deviations, biology/growth and length/age
   compositions one at a time using pinned SS3 feature fixtures. Then add
   multi-fleet/season/sex, reference points and forecasting.

Build/package follow-up: eliminate or isolate Rust std termination symbols
before CRAN readiness, harden ABI failure handling/resource limits, test Linux
and Windows, and separate simulation-only R usage from the positive complete-
observation likelihood. No general SS3
file compatibility has been claimed; upstream inputs remain reference fixtures.
