# Pacific cod evaluation and AD performance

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

This is a 2.64-fold native speedup and 43% lower peak resident memory. The current
workflow takes 1.064 times as long as SS3 (6.4% longer). Every native run uses
exactly 500 iterations and 507 gradient evaluations and meets the same final
criterion. All SS3 runs converge too. The remaining difference is small relative
to the original gap, but this is a workflow comparison, not a language claim.
Native includes R startup/input preparation/RDS saving; SS3 writes its normal
reports, benchmarks and forecasts. Neither requests a Hessian.

At the original start vector, phase-1 gradient evaluation falls from 0.0595 s to
0.0147 s and 959,782 nodes. At phase 10 it falls from 0.0591 s to 0.0238 s and
3,906,962 nodes. These are representative fixed-point evaluations with activity
masks, not a trace of changing parameters throughout the fit. Current public
full-slot gradient evaluation is 0.0248 s; prediction plus objective is 0.00955 s.

Remaining performance work includes a single causal pass for plus-group coupling,
less temporary allocation and additional AD primitives. Native uncertainty,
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
