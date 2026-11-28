# Pacific cod development checkpoint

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

The primary worked document is [pacific-cod-vignette.qmd](pacific-cod-vignette.qmd).
Render with `sh scripts/pacific-cod-vignette.sh`; the detailed local HTML is
`.local/reports/pacific-cod-vignette.html`. It contains real fitted SS3 trajectories,
Rust conditional predictions, equations, extracted native source, parameter
comparisons, mismatch controls, recorded timings and source-size tables.

## Source and scope

- Laptop source: `/Users/jim/Downloads/ebspcod`; five files are staged privately
  and checked against [pacific-cod-manifest.csv](pacific-cod-manifest.csv).
  The originals, executable and reports are not redistributed.
- The supplied binary SHA256 is
  `f05f38601166872a8e335cfa676992816b3348f0acda118b37e096204322084c`;
  actual reports identify v3.30.26.00 fast(opt), compiled 29 October 2026,
  ADMB 13.2. It is not the same checksum as the earlier official release binary.
- Equation conventions were checked in the already pinned CC0 v3.30.26 source
  (commit 25bab0242fe1ac044db2bd7eb08f7f3613016ad9): SS_popdyn.tpl
  1151–1267 (hybrid iterations), SS_objfunc.tpl 62–70 and 126–139 (additive
  survey SD and likelihood), SS_ALK.tpl 50–100 and 183–211 (frozen CV/normal
  ALK), and SS_write_report.tpl's report 50 (live ALK reporting). The supplied
  binary's complete build provenance is not established by its version header.
- Original dimensions: 1977–2026, annual, one area/sex/growth pattern,
  ages 0–14+, one fishery/survey, Richards growth, length-selectivity pattern 24,
  hybrid F method 3 with five iterations, fixed mortality, BH recruitment,
  active growth/selection deviations, length and conditional age observations.

## Implemented native additions

`hybrid_step()` is generic over group/age/fleet dimensions and performs all
F tuning and population transition calculations in Rust. It is independently
checked against continuous-catch solutions, zero-mortality/fishing cases,
multi-fleet mortality, fleet permutation, smooth-cap cases and plus-group sums.
`composition_projection()` applies supplied kernels in Rust, supports zero
observed bins, addtocomp, adjusted N/floor and lambda, and includes the observed
data offset. `fit_index_variance()` fits bounded log q and additive log SD in
Rust using an analytic conditional q and numerical one-dimensional profile.
Independent R closed forms/profile optimization and wrong-quadrature controls
verify that path. It is not a general AD optimizer.

## Executed cod comparisons

Three reference states: original control starts, the unmodified original full
SS3 optimum, and a deliberately conditional two-q/SD-parameter SS3 optimum.
All 7,635 defined scalar comparisons pass: chained January/midyear numbers,
catch numbers and biomass, annual apical F, conditional spawning output,
index predictions/objective, and the two end-year length observations' bins/losses.
Replay biology/selection, initial numbers and annual recruitment are explicitly
SS3-supplied; no independence of those components is claimed.

Inputs from reports are printed at six significant digits. Error is measured as
abs(Rust-reference)/max(abs(reference),1). The independently stated thresholds
are 3e-5 for chained replay/observation comparisons and 1e-5 for independent-year
F. Maximum observed scaled discrepancy is 1.436e-5. These are accumulated rounded-
input replay tolerances, not output-only last-digit precision tests.
Unconditioned age predictions (325 per state) are diagnostics, excluded from
verified comparisons because exact length conditioning is not implemented.

The full original SS3 fit estimates 178 entries: objective 266.520460838583,
maximum ADMB gradient 4.62389e-5. The conditional Rust/SS3 fit uses just two
entries from the same q/SD starts/bounds; estimate discrepancy is at most 1.294e-7.
Freezing recruitment deviations disables SS3's recruitment bias adjustment;
the matching conditional native coefficients are prepared from that changed
population, not incorrectly reused from the original all-active model.
Soft bounds are disabled only in the conditional SS3 comparator.

Live terminal ALK/fecundity arrays can be changed by benchmarks/forecasting.
Separate private fixed-point reports turn both off, remove the now-absent
forecast recruitment slots, and supply historical end-year kernels without
altering the original full-fit configuration. Fishery lengths use integrated
catch exposure N*(1-exp(-Z))/Z; survey lengths use midyear N*exp(-Z/2).

## Reproduce and interpret timings

```
sh scripts/check.sh
sh scripts/pacific-cod-test.sh /Users/jim/Downloads/ebspcod
Rscript scripts/benchmark-pacific-cod.R
sh scripts/pacific-cod-vignette.sh
```

The benchmark stores three repeated batches per workflow, with native small
kernels averaged over 20/1000 repetitions. SS3 processes include reports and
forecasts; native resident timings exclude input preparation and kernel generation.
There is no valid full native/SS3 fit speed ratio until the complete native cod
model is implemented. The table retains the full reference timing for context,
not as a speed opponent for a two-parameter kernel.

Remaining work: native Richards/cohort growth including time variation and the
plus-group size distribution; generated length selection and blocks; fished
initial equilibrium and recruitment/bias/regime; all-year length and exact
length-conditioned age observations; complete penalties/soft bounds; integrated
AD and a commensurate full fit. No full native cod objective, gradients,
uncertainty or forecast support is claimed at this checkpoint.

`Rscript scripts/pacific-cod-r4ss.R` exports the native conditional q/SD
estimates into a separate SS3 fixed-point directory, generates reports without
refitting and imports them with project-local r4ss 1.56.0. The fresh process
keeps the older input reader separate. The vignette executes this bridge and
reads back 67 time-series rows; remaining report quantities are SS3 calculations.
