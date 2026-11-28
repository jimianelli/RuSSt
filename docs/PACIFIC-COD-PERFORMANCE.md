# Pacific cod evaluation and AD performance

## Matched fit and Hessian workflows

The paired timing script runs RuSSt and SS3 from fresh processes with the
original starts. Each program runs with and without its Hessian. RuSSt's
Hessian stage includes local parameter covariance and standard errors.
SS3's default workflow includes additional derivatives and standard errors
for eight derived quantities, as well as its usual reports, benchmarks
and forecasts. Its log distinguishes the Hessian from those derived
derivatives. The wall-time comparison covers the full workflows as timed.

| Workflow | Fit only, median wall (s) | With Hessian, median wall (s) | Hessian stage (s) | Derived derivatives (s) |
|---|---:|---:|---:|---:|
| RuSSt | 5.202 | 6.053 | 0.805 | — |
| SS3 | 17.151 | 48.059 | 16 | 15 |

Each cell summarizes three fresh-process repetitions. The Hessian-mode
wall-time ranges were 5.893–6.092 s for RuSSt and 48.002–48.661 s for SS3.
SS3's stage times come from its rounded log output. RuSSt used a median
465 MiB of peak resident memory with the Hessian, versus 436 MiB for SS3.

`cod_hessian(model, fit$parameters)` uses centered differences of the native
reverse gradients, with two gradient evaluations in each of 177 feasible
directions. An orthonormal basis leaves fixed coefficients unchanged and
enforces zero-sum main recruitment deviations. Column step sizes respect
the parameter bounds. Four Rust workers are used by default. The returned
matrix is symmetrized and Cholesky factorization provides local covariance
when the curvature is positive definite.

ADMB stores its 178-coordinate Hessian and scales in `admodel.hes`. The
comparison script transforms its inverse to physical coordinates and verifies
it against the printed parameter covariance information. The unconstrained
physical covariance includes the redundant main recruitment mean, with
variance of the sum equal to 0.125 in this case. We project both axes of that
covariance onto the same feasible basis. This isolates the independent
historical parameter directions. Across the 178 active parameter slots,
the largest relative standard-error difference after projection was about
1.9e-5. The source for the mean penalty and centering is in [ADMB's bounded deviation implementation](https://github.com/admb-project/admb/blob/admb-13.2/src/nh99/model5.cpp#L7-L25).

```sh
sh scripts/check.sh
Rscript scripts/fit-pacific-cod.R --hessian
Rscript scripts/check-pacific-cod-hessian.R
Rscript scripts/benchmark-pacific-cod-hessian.R 3
Rscript scripts/compare-pacific-cod-hessian.R "$(cat .local/external/ebspcod/timed-ss3-hessian-run.txt)"
sh scripts/pacific-cod-vignette.sh
```

The detailed matrices and estimates stay with the private runs. The repository
retains the timing CSVs and aggregate numerical checks.

## Parallel curvature probes and fused composition projections

`fit_pacific_cod(..., curvature_threads = 4L)` distributes phase-start
finite-difference probe pairs across four Rust workers by default, up to
the available CPU count. Use `1L` for serial probes or request up to 16
workers. Every worker evaluates scalar objectives from a private copy of
the current parameter vector. RuSSt joins the blocks in coordinate order
and runs the line search and reverse-mode gradient sequentially.

One fused reverse node accumulates each observed length bin across age
and fine length. The length-conditioned age likelihood uses fused dot
products for both selection by age and age-error projection. Each node
stores the relevant local partial derivatives for the reverse pass. The
scalar evaluator uses integer fine-bin ranges and retains each bin's
original accumulation order. The normal CDF and previously fused
age–length bins remain part of the calculation.

Against the previous native library at seven fixed points, the objective and
prediction arrays agree bit for bit. The largest absolute active-gradient
difference is 2.91e-11. At original starts the full reverse tape drops from
1,896,124 to 1,421,329 nodes. These counts exclude the separate array of
partial derivatives used by the fused nodes. The process memory benchmark
includes that storage.

| Workflow | Median seconds | Range seconds | Median peak MiB |
|---|---:|---:|---:|
| Previous RuSSt (`3a7761c`) | 8.184 | 8.006–8.346 | 332.3 |
| Parallel probes only (four workers) | 6.819 | 6.637–6.876 | 342.3 |
| Fused composition only (serial probes) | 6.200 | 5.998–6.254 | 272.1 |
| Both changes | 4.991 | 4.919–4.996 | 280.0 |
| SS3 executable | 17.010 | 17.007–17.100 | 235.7 |

The combined workflow takes 39% less wall time than the previous RuSSt
build and runs 3.41 times as fast as SS3 for these runs. All four RuSSt
workflows use 500 optimizer iterations and 507 reverse gradients. In the fused
build, the 1,466 curvature probes take a median 1.641 s serially and
0.479 s with four workers. The combined fit's objective differs from the
SS3 optimum by 1.95e-11. The 24 Rust tests and 691 installed R checks pass.

The benchmark builds parallel probes alone by applying the current optimizer
and R wrapper to the `3a7761c` source. It measures fusion alone with one
worker and both changes with four. Each four-worker run matches its serial
counterpart on parameters, objective, phase table and evaluation counts.
Elapsed times include the same fresh R process, input read and output saving
for each native build. SS3 performs its built-in reports and forecasts.
The fit-only ablation below excludes Hessians.

```sh
sh scripts/check.sh
sh scripts/prepare-pacific-cod-performance-baseline.sh composition
sh scripts/prepare-pacific-cod-performance-baseline.sh probes
Rscript scripts/prepare-pacific-cod-performance-points.R composition
Rscript scripts/check-pacific-cod-composition.R
Rscript scripts/benchmark-pacific-cod-cache.R 3 composition 4
Rscript scripts/pacific-cod-objective.R
Rscript scripts/compare-pacific-cod-fit.R
Rscript scripts/check-pacific-cod-gradient.R
Rscript scripts/pacific-cod-r4ss.R
sh scripts/pacific-cod-vignette.sh
sh scripts/package-check.sh
```

The private vignette shows the split timings alongside the independent SS3
gradient and objective evidence. The raw and summary CSVs are
`benchmarks/pacific-cod/composition-fit-*.csv`.

## Annual evaluation and fused derivatives

The previous `be82a85` fit cached biology across repeated passes. The current
evaluator walks forward once. After calculating a year's biology, it advances
fishing and the population, then carries the January age-13 and age-14+
abundances into the update of the next year's plus-group mean. The public
`cod_biology()` function uses the same calendar order with supplied January
numbers. Before 2000 the growth and age–length keys share identical calculations.
Fishery length selectivity is shared within each block, and survey length
selectivity is shared through 1981. Later survey deviations retain their
separate derivative contributions.

RuSSt's overloaded arithmetic operators record scalar nodes on a reverse-mode
tape. Each normal age–length probability now records a single two-parent node
for the bin's mean and standard deviation. Adjacent bins share the cutpoint
value and its local partial derivatives. The primitive retains the existing CDF,
subtraction order and endpoint values. This reduces tape work in addition to the
savings from the annual pass. Public all-slot recording uses about 1.90 million
nodes at original starts, down from 4.04 million. Optimizer phases still record
only their active parameters.

The check against the `be82a85` library compares seven fixed points. Objective
totals agree exactly. Scaled prediction errors are below 1e-14, and scaled
gradients differ by less than 3e-9. The independent normal-bin test checks its
value and both partial derivatives at interior cuts, at zero and in the tails.
The population test checks January plus-group ages with contrasting weights.
The old diagnostics `passes` and `coupling_error` are retained as 1 and 0.

Three fresh-process fits per workflow used matched starts, bounds, estimation
phases and the 1e-4 final convergence criterion.

| Workflow | Median seconds | Range seconds | Median peak MiB |
|---|---:|---:|---:|
| Cached native (`be82a85`) | 18.443 | 18.381–18.530 | 455.4 |
| Annual native | 8.249 | 8.239–8.329 | 333.0 |
| SS3 executable | 17.220 | 17.108–17.245 | 235.7 |

The annual workflow takes 45% of the previous native wall time and 48% of SS3's
wall time. Both native builds use 500 iterations and 507 gradient evaluations in
every run. All nine fits meet the convergence criterion. Native includes R
startup, input preparation and saving results. SS3 includes its normal report,
benchmark and forecast work. The timings exclude Hessian calculations.

The phase 1 gradient at original starts takes 6.9 ms, down from 15.8 ms.
The phase 10 gradient takes 11.6 ms, down from 25.8 ms. Peak resident memory
falls about 27% from the previous native build. The fitted objective differs
from SS3 by 1.93e-11. The highest SS3 gradient at the native fit is 9.83e-5
after ADMB's internal scaling and boundary term.

The paired benchmark saves timing, convergence, memory and evaluation counts
in `benchmarks/pacific-cod/annual-fit-*.csv`. Phase profiles and seven-point
equivalence evidence are stored alongside it. Build the preceding native
library locally and repeat the checks with these commands.

```sh
sh scripts/prepare-pacific-cod-performance-baseline.sh annual
Rscript scripts/prepare-pacific-cod-performance-points.R annual
sh scripts/check.sh
Rscript scripts/check-pacific-cod-annual.R
Rscript scripts/benchmark-pacific-cod-cache.R 3 annual
Rscript scripts/profile-pacific-cod-gradient.R before-annual
Rscript scripts/profile-pacific-cod-gradient.R annual
Rscript scripts/pacific-cod-objective.R
Rscript scripts/compare-pacific-cod-fit.R
Rscript scripts/check-pacific-cod-gradient.R
Rscript scripts/pacific-cod-r4ss.R
sh scripts/pacific-cod-vignette.sh
sh scripts/package-check.sh
```

The next checkpoint above tests parallel curvature probes and fused composition
projections against this annual evaluator.

## Earlier caching checkpoint

This follows the full-fit checkpoint `6f49549`. The scientific model, original
inputs, 178 active entries, bounds, phase criteria, native optimizer and final
1e-4 convergence criterion are unchanged. Private inputs and detailed outputs
remain under `.local`; no push or global tool installation is involved.

## Why the first implementation was slower

The first native implementation recomputed growth, age-length keys, weights,
fecundity and selection for all 50 years during every pass of the checked
biology/population coupling. Only the plus group's biology depends on annual
numbers. Recomputing the other ages created duplicate AD work, with about
13.7 million tape nodes per public gradient at the checked points.

It also recorded derivatives for all 207 historical slots in every fitting
phase, even when just 66 entries were active. That is unnecessary for an
optimizer and differs from the input's phased estimation contract. R startup
was a small portion of the earlier 46-second workflow, not the main cause.
There is no general inference here about Rust being slower than ADMB.

## What changed

Within one parameter evaluation, `cod_population` now reuses number-independent
biology from its initial calculation. `cod_biology::evaluate_cached` reuses the
non-plus age kernels and length selection. It still recalculates number-dependent
plus-group means, keys, weights and fecundity on every coupling pass. The cache
is not shared across different parameter evaluations. No reference numbers or
SS3-generated biological kernels supply native predictions.

Cached reverse scalars retain their graph indices, so parameter sensitivities
are reused, not detached or frozen. The generated reverse specialization uses
the same change as the scalar evaluator. The existing coupling stopping rule
and checked 51-pass limit remain intact.

The native optimizer now records only parameters active in its current phase.
`cod_gradient(..., active_only=TRUE)` exposes that mode from the installed package;
fixed-slot unconstrained derivatives are zero. The default still returns all
unconstrained slot derivatives. Values, feasible active derivatives and parameter
ordering are preserved in both modes.

## Correctness evidence

A separately installed `6f49549` package is the before-change reference. Seven
common points cover original starts, the full SS3 optimum, the earlier conditional
point, the previous native optimum and three reproducibly perturbed starting
vectors. Complete native objective/prediction lists are **bit-for-bit identical**
with caching. Maximum active-gradient difference is below 5e-10. Detailed private
baseline records retain all vectors; committed `cache-equivalence.csv` reports
only aggregate differences and node counts.

The public full gradient tape falls from 13,699,494 to 4,043,050 nodes at the
original point (70.5% fewer). Active-only recording reduces it further according
to the phase; phase-specific timings and counts are in `gradient-profile-*.csv`.
A native unit test changes age-13/14 abundances and verifies that plus biology
changes while cached and uncached scalar outputs remain identical. This detects
the incorrect shortcut of freezing plus-group biology too.

The independent R component/gradient checks remain. The pinned executable
checks still separate physical tangent gradients from ADMB's sine-coordinate
and Bard-boundary contributions. These performance changes do not broaden the
supported SS3 configuration or create forecasts/uncertainty.

## Repeated full fits

Three paired repetitions on the same Apple M4 Max give:

| Workflow | Median seconds | Range seconds | Median peak MiB |
|---|---:|---:|---:|
| Previous native (`6f49549`) | 45.746 | 44.492–46.213 | 802.0 |
| Reused biology + active recording | 17.344 | 17.108–17.578 | 455.8 |
| SS3 executable | 16.302 | 16.121–16.457 | 235.7 |

This is a 2.64-fold native speedup and 43% lower peak resident memory. That
workflow took 1.064 times as long as SS3 (6.4% longer). Every native run uses
exactly 500 iterations and 507 gradient evaluations and meets the same final
criterion. All SS3 runs converge too. At that checkpoint the remaining difference was small relative
to the original gap, but this is a workflow comparison, not a language claim.
Native includes R startup/input preparation/RDS saving; SS3 writes its normal
reports, benchmarks and forecasts. Neither requests a Hessian.

At the original start vector, phase-1 gradient evaluation falls from 0.0595 s to
0.0147 s and 959,782 nodes. At phase 10 it falls from 0.0591 s to 0.0238 s and
3,906,962 nodes. These are representative fixed-point evaluations with activity
masks, not a trace of changing parameters throughout the fit. At that checkpoint public
full-slot gradient evaluation was 0.0248 s; prediction plus objective is 0.00955 s.

The annual evaluation above implements the planned causal pass and the next AD primitive. Native uncertainty,
forecasts, new input configurations and a direct r4ss report writer remain
separate work. The full-fit bridge still depends on SS3's executable/report
writer and imports 67 rows after checking all exported parameters.

## Reproduce

```sh
# Prepare an isolated old package without changing the checkout or global R.
sh scripts/prepare-pacific-cod-performance-baseline.sh
Rscript scripts/prepare-pacific-cod-performance-points.R
sh scripts/check.sh
Rscript scripts/check-pacific-cod-cache.R
Rscript scripts/benchmark-pacific-cod-cache.R 3
Rscript scripts/profile-pacific-cod-gradient.R baseline
Rscript scripts/profile-pacific-cod-gradient.R cached
Rscript scripts/check-pacific-cod-gradient.R
Rscript scripts/compare-pacific-cod-fit.R
Rscript scripts/pacific-cod-r4ss.R
sh scripts/pacific-cod-vignette.sh
sh scripts/package-check.sh
```

The benchmark alternates the previous native library, optimized library and
pinned SS3 executable, with fresh processes and fresh local output directories.
It records elapsed time, optimizer-only native time, peak resident memory,
objectives, gradient criteria and native iteration/evaluation counts. The same
500 native iterations and 507 gradient evaluations in the first pair establish
that the speed change comes from evaluation costs, not relaxed convergence.

The before-change package is built from the local Git checkpoint; it is never
silently substituted by the optimized library. Benchmarks and source builds
are sequential. SS3 still generates its standard reports/benchmarks/forecasts,
whereas native fitting saves an R object; neither requests a Hessian.

Validation: 22 Rust tests and 681 R expectations pass, with the independent R
checks preserved. The installed public active-only path is tested against full
recording. Same-point SS3 population/objective/components, fixed-point gradients,
fitted objectives and the full-fit r4ss bridge pass again. Package checks retain
only the existing Rust-runtime compiled-symbol warning; pkgdown's pre-existing
missing site URL is unchanged. Optional air/rustfmt are absent and no tools were
installed. The rendered vignette and all detailed fit artifacts remain local.
