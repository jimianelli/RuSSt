# Parity roadmap

## Standalone Pacific cod checkpoint

`read_pacific_cod()`, `cod_predict()` and `cod_objective()` now evaluate the
original 1977–2026 Pacific cod inputs without SS3-generated states or biological
kernels. Native Richards cohort growth, frozen-CV normal keys, selection,
fished equilibrium, early cohorts, same-year spawning/recruitment, hybrid F and
all used length and length-conditioned age observations are connected.

The guarded historical objective includes all applicable likelihood components,
recruitment and standardized parameter-deviation penalties, initial-regime and
selection soft-bound penalties. Its differences from high-precision SS3 totals
are -4.37e-11 at original starts, -4.72e-12 at the full SS3 optimum and -4.09e-12
at the conditional point. Population and observation evidence is in
`docs/benchmarks/pacific-cod/*checks.csv` and
`native-objective-observations.csv`. Three terminal young-age growth-table
snapshot discrepancies are documented in the vignette and checked independently
through printed SD / fixed CV, rather than a widened blanket tolerance.

Run `Rscript scripts/pacific-cod-native.R [input-directory]`; only original DAT,
CTL and starter files are required. A three-file directory without reports or
an executable was tested. `sh scripts/pacific-cod-test.sh` regenerates executable
comparisons; `sh scripts/pacific-cod-vignette.sh` renders the private HTML.

There are 207 historical slots, including 178 active entries. **No native full
cod fit or cod AD gradient is available yet.** Differentiate this integrated
path, verify the zero-sum recruitment mapping and directional derivatives, then
fit from the original starts with matched bounds/phases and convergence checks.
Only then compare full-fit speed. Resident prediction plus objective (two
population evaluations) currently takes a median 0.01965 s; fresh R takes 0.590 s.
The 16.848 s SS3 full fit is a different workload, not a speed ratio.

The r4ss bridge uses standalone native population coefficients for a conditional
q/SD fit, then SS3 writes reports without refitting. It imports 67 time-series
rows, with provenance explicitly marking the conditional scope. No direct
native Report.sso writer, forecasts or uncertainty are implied.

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
