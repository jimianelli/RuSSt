# Parity roadmap

## Pacific cod full native fit checkpoint

`read_pacific_cod()`, `cod_gradient()` and `fit_pacific_cod()` now fit the original
178 active historical entries from matched original starts, with all model,
reverse derivatives and optimization in Rust. The main recruitment zero-sum
constraint leaves 177 independent directions. The full historical objective
and fixed-point derivatives are checked against the pinned SS3 executable;
ADMB's tiny algorithmic boundary derivative is identified separately.

Native and SS3 fitted objectives differ by 2.01e-11; the largest parameter
difference is 3.15e-6. All three native fits satisfy the input gradient criterion.
Reusing unchanged biology and recording only active derivatives reduces the
fresh-process native median from 45.746 s to 17.344 s in paired three-run tests;
SS3 takes 16.302 s. Native fitting is now 2.64 times faster than its previous
version and about 6.4% slower than SS3. Median peak memory falls 43%. Report,
startup and optimizer-budget differences remain explicit in this comparison.
See [PACIFIC-COD-PERFORMANCE.md](PACIFIC-COD-PERFORMANCE.md) for the cache,
derivative-equivalence and timing evidence.

Run `Rscript scripts/fit-pacific-cod.R`, or call `fit_pacific_cod(model)` in R.
The full-fit r4ss bridge works but still invokes SS3 to write reports; it is
not a native Report.sso writer or native uncertainty/forecast implementation.
The private rendered vignette is `.local/reports/pacific-cod-vignette.html`.
See [PACIFIC-COD-FIT.md](PACIFIC-COD-FIT.md) for assumptions, equations, gradient
checks, fit/timing evidence, reproducible commands and remaining limits.

### Earlier checkpoints

Current milestone: the supported 2019 halibut configuration has an integrated
native full fit with reverse-mode AD; see HALIBUT-FULL-FIT.md. Earlier numbered
entries record the narrower checkpoints that preceded it.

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
   DONE (bounded age pipeline): supplied age-error matrix, explicit bins,
   addtocomp, adjusted N/floor and positive lambda verified in six isolated
   fixtures, 1080 report values. See SS3-AGE-PIPELINE.md. Zero observed bins,
   automatic tail compression, multiple sexes and general age-error estimation
   still need separate fixtures before generalization.
6. DONE (narrow analytic check): annual_gradient() differentiates only the two
   existing log-R/log-q parameters, with fixed biology and F. Independent R and
   centered differences pass for both objective modes and nonzero epsilon.
   This is not executable SS3 gradient parity or a differentiable scalar/AD
   system; those remain future work before broader estimation/uncertainty.
7. DONE (bounded SR): deterministic Beverton-Holt, timed unfished reference,
   explicit spawning-year versus settlement-year cohorts and SS3 .1 offset;
   2524 fixed-parameter comparisons plus one identifiable shared log-R0/log-q
   synthetic recovery fit pass. Constant default is unchanged and analytic
   gradient rejects unsupported BH. See SS3-BH.md for the stable stopping point.
   DONE: noisy shared two-parameter fit with common-point residual checks and
   a scoped speed baseline; see SS3-NOISY-FIT.md.
8. DONE (bounded larger estimation): 100-year BH replay with explicit deviations,
   bias ramp and recruitment penalty, 9001 report checks. Native reverse
   sensitivities pass independent R/native centered differences. Joint zero-sum
   annual deviation/R0/q fit has 101 independent coordinates and 505 shared
   estimate/common-point checks against SS3. Larger workflow timings are
   recorded; no in-process ADMB kernel comparison. See SS3-RECRUITMENT.md and
   BENCHMARK-RECRUITMENT.md. Fixed sigmaR/biology/F and one annual fleet/index
   remain explicit limits; no integrated random effects or uncertainty.
9. DONE (fixed survey inputs): independent survey timing and age selectivity,
   9001 new executable comparisons plus independent-R and reverse-gradient
   checks; original defaults preserved. See SS3-SURVEY.md.
   NEXT: multiple fleets with combined Z/fleet catches, integrated age likelihood
   in annual fitting. Then
   biology/growth, lengths, seasons/sexes/areas, reference points and forecasting.

Build/package follow-up: eliminate or isolate Rust std termination symbols
before CRAN readiness, harden ABI failure handling/resource limits, test Linux
and Windows, and separate simulation-only R usage from the positive complete-
observation likelihood. No general SS3
file compatibility has been claimed; upstream inputs remain reference fixtures.

10. DONE (bounded real halibut component): local IPHC 2019 coastwide-long
    inputs staged privately and run at fixed input parameters with pinned SS3.
    Native explicit-state two-sex/multi-fleet Pope and Baranov step added;
    56,592 propagated-print-bound comparisons pass over a chained 131-year
    Pope replay. SS3 still supplies M, dead harvest rates and recruitment.
    See PACIFIC-HALIBUT.md; this is not a full native halibut fit.
    NEXT for this case: Pope catch-conditioned rate solving, retained/dead
    distinctions and empirical weights; then January sex-specific spawning/
    recruitment and observation components.

11. DONE (bounded estimation): same-start native two-q conditional halibut fit,
    exact phase/start audit, independent closed form and 584 common-point
    prediction/loss checks with input/output print bounds. Full 559-parameter
    SS3 reference fit completed from original inputs, separate from native
    conditional estimation. Full native halibut fit remains unimplemented.
    See HALIBUT-ESTIMATION.md for the dependency list before expanding fitting.

12. DONE (native optimizer, bounded scope): Rust active-set quadratic fitting,
    114 original-start halibut Q parameters including cumulative blocks and
    108 actual normal priors. Native convergence/independent solves pass;
    692 common-point index/prior checks pass. SS3's reference gradient remains
    above its configured criterion and is explicitly not called converged.
    See RUST-FITTING.md. Full native population/nonlinear fitting remains next.

13. DONE (catch-conditioned Pope component): native rates from original
    catches and empirical fleet/sex weights; separate retained/dead selection,
    fleet and aggregate smooth caps, crash penalty and explicit plus group.
    Independent installed R checks and 56,592 pinned executable comparisons
    pass in 131 conditional one-year tests (not a chained recruitment model).
    See HALIBUT-POPE.md. NEXT: native January initialization and sex-specific
    spawning/recruitment, followed by pattern-20 selection/blocks and full
    age observation processing. Full native 559-parameter fit remains absent.

14. DONE (supported full halibut fit): native January initialization, same-year
    BH/environment recruitment, empirical weights, pattern-20 sex offsets and
    cumulative selection blocks, integrated combined/joint-sex age processing,
    and all active objective/prior terms. Shared ordinary/reverse-mode scalar
    equations supply native AD. Joint native fitting from original starts
    matches the official 559-entry fit (558 independent coordinates), with
    objective difference 2.5e-12 and maximum parameter difference 5.2e-7.
    325,752 printed-output checks at three common points pass, including the
    native optimum independently evaluated by SS3. See HALIBUT-FULL-FIT.md.
    NEXT: harden and profile the AD tape, verify additional configurations and
    bound/timing cases, then uncertainty and the remaining SS3 model families.
    Experimental native original-phase staging is not called converged.

15. DONE (first Pacific cod milestone, explicitly conditional): staged the
    laptop ebspcod inputs and supplied v3.30.26 executable without modifying
    Downloads. Generalized native hybrid-F tuning, projection with sparse
    observed bins, and additive-SD conditional survey fitting. Three parameter
    states have 7,635 verified native/executable values; the original full
    178-entry SS3 reference and a matched two-entry SS3/Rust conditional fit
    are separate. A full native cod fit is NOT implemented. See PACIFIC-COD.md
    and pacific-cod-vignette.qmd. NEXT: native Richards cohort growth, growth
    deviations/frozen CV and plus-group size updates; length selection/time
    blocks, fished initialization and recruitment; complete length-conditioned
    age/all-year length objective and penalties; then integrated AD/full fit.
