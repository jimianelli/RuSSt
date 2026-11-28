# Pacific cod native fit and automatic differentiation

Current RuSSt also exposes the historical parameter Hessian and covariance via
`cod_hessian()`. The timing benchmark compares fit-only and default SS3
Hessian workflows. [Pacific cod performance](PACIFIC-COD-PERFORMANCE.md)

The current parallel probes and fused compositions bring the paired full native
median to 4.991 s versus SS3's 17.010 s. The 46-second results below document the
earlier `6f49549` build. [Pacific cod performance](PACIFIC-COD-PERFORMANCE.md)


This supersedes the fixed-parameter `ce6402c` checkpoint for the supported
1977–2026 Pacific cod configuration. Inputs and the supplied SS3 v3.30.26
executable remain pinned by `pacific-cod-manifest.csv`; originals in Downloads
are unchanged. No other repository, global tools or remote was changed.

## What is implemented

`read_pacific_cod()` prepares original observations, controls, starts, bounds and
phases. `cod_gradient()` supplies native reverse derivatives of the complete
historical objective. `fit_pacific_cod()` performs projected inverse-BFGS in Rust;
R does not replace the model, gradient or optimizer. The scalar native evaluator
and independent R kernel/component checks remain available.

There are 207 historical slots, 178 active entries and 29 fixed. The main 50
recruitment entries sum to zero, so there are 177 independent directions. Fifteen
unused fixed forecast slots are omitted. Population and biology are generated
from original inputs, including Richards/cohort growth, plus-size mixing,
fished initialization, early cohorts, same-year spawning/recruitment, selection,
hybrid catch-conditioned fishing and all used integrated composition observations.
No SS3 output supplies native starting parameters or state.

The reverse specialization in `src/rust/src/cod_ad.rs` is generated from the
verified scalar kernels by `scripts/generate-cod-ad.py`. `scripts/check.sh`
checks regeneration consistency. The original RuSSt engine is shared with the
halibut implementation; no ADMB library is linked. The CDF primitive retains
the actual polynomial/robust-exponential derivative and ADMB's nonnegative
branch convention at zero. It cuts the tape from approximately 30.3 million to
13.7 million nodes. The recorded primitive/scalar-expansion gradient differences
at the two original points were at most 7.6e-9, with unchanged objective values.

## Gradient comparison and the ADMB boundary barrier

All 178 feasible active directions are checked at original starts and the SS3
optimum with centered differences at relative steps 1e-6, 3e-7 and 1e-7. Finest
step maximum scaled errors are 7.68e-6 and 2.97e-6, respectively. Large steps
produce curvature bias near the optimum, especially for K and log R0; the raw
step sweep stays local rather than selecting a favorable number silently.

The main recruitment tangent subtracts its mean derivative. ADMB then uses
sine-bound coordinates: multiply a physical derivative by
`pi/2 * sqrt((p-lo)*(hi-p))`. Its printed gradients also include an algorithmic
Bard barrier absent from SS3's reported historical objective:

```
P = -1e-6/(hi-lo) * log(4*(p-lo)*(hi-p)/(hi-lo)^2)
dP/dp = 1e-6/(hi-lo) * (1/(hi-p) - 1/(p-lo))
```

Source: inspected ADMB 13.2 `src/linad99/boundfun.cpp` lines 110–122, independently
implemented equations; upstream BSD notice remains in `inst/ADMB-LICENSE.txt`.
The SS3 REPORT_SECTION copies the optimizer gradients to `parm_gradients`
(`SS_global.tpl` 1239–1243), which explains the distinction. This barrier is
separate from the existing SS3 scientific selection soft-bound component.

At starts all corrected derivatives pass individual report-print bounds. At the
rounded SS3 optimum, the maximum difference drops from 4.6233e-6 without the
barrier to 1.4600e-9 with it. At the native fit it is 9.66e-10. Tiny stationary
printed gradients are not claimed to match every printed bit: checks allow
print precision plus an explicit 2e-8 absolute allowance. Detailed vectors stay
local; aggregate evidence is in `benchmarks/pacific-cod/gradient-*.csv`.
Negative controls detect missing tangent projection, sine scaling and barrier.

The executable fixtures use `-nohess -phase 10 -crit 1e100 -maxfn 1` to obtain
gradients at a fixed point. `-maxfn 0` produced zero gradients and is not used.
The native-point round trip verifies every parameter at SS3 parameter-file print
precision. Its trace has only optimization iteration zero; ADMB's separate
framework iteration count is two, not evidence of two parameter updates.

## Full fitting

Both implementations start from original control values and fit the original
178 active entries with the same bounds, phase activations, observations and
final 1e-4 gradient criterion. SS3 phase criteria are 10 in phases 1–2, 1 before
the final phase and the starter criterion in the final phase
(`SS_readstarter.tpl` 627–635; `SS_readcontrol_330.tpl` 6539–6542).

Rust enforces bounds and the recruitment zero-sum intersection explicitly. Its
optimizer differs from ADMB, including curvature scaling, projection, line search
and budgets: up to 1,000 native iterations per phase, versus SS3's 100 early
phase evaluations and 10,000 final evaluations. Rust minimizes the reported
historical objective; it excludes ADMB's tiny optimizer barrier. Both its own
final gradient and SS3's barrier-inclusive gradient at the native point pass
the input criterion. No Hessian or uncertainty calculation is performed.

Results from the reproducible matched run:

| Quantity | Value |
|---|---:|
| Native objective | 266.520460838563 |
| SS3 fitted objective | 266.520460838583 |
| Native minus SS3 fitted objective | -2.01e-11 |
| Native minus SS3 at exactly native parameters | -4.04e-12 |
| Largest fitted parameter difference | 3.1470e-6 |
| Native sine-coordinate tangent gradient maximum | 9.8480e-5 |
| SS3 gradient maximum at native estimates | 9.8364e-5 |

All eleven applicable component totals pass same-point SS3 print bounds. Native
fits are compared separately from same-point implementation checks. The maximum
scaled fitted-state difference is 1.039e-6 over all 750 numbers; spawning output
is 4.107e-7 and recruitment 8.601e-7. Annual catch biomass differences are below
1.4e-8 in the input units. The detailed parameter and observation outputs remain
under `.local/external/ebspcod`.

## Timings at 6f49549 and limits

Three sequential fresh-process repetitions on an Apple M4 Max, 14 logical CPUs,
36 GiB memory, using R 4.6.1 and Cargo/Rust 1.94.0:

| Workflow | Median (s) | Range (s) |
|---|---:|---:|
| Full native fit through fresh R | 46.580 | 45.944–46.738 |
| SS3 executable full fit | 16.607 | 16.601–16.773 |

Rust currently takes **2.805 times as long**. This is a workflow measurement,
not a general language speed result. The native process includes R startup,
input preparation and RDS saving; SS3 includes its standard reports, benchmarks
and forecasts. Both omit the Hessian. Native in-process optimizer times were
45.404, 46.009 and 46.168 seconds. Repetitions have identical objectives and
convergence diagnostics. Raw timings and environment metadata are committed
as aggregate evidence; no input data or fitted parameter vectors are included.

Resident prediction plus objective is 0.0182 s; value plus reverse gradient is
0.0614 s. These are separate microbenchmarks, not full fits. The fresh evaluation
microbenchmark includes an observed 4.005 s outlier (median 0.511 s); it is
retained, not dropped. The large tape and repeated biology/population passes
are concrete next performance targets. Source-size counts are formatting
dependent and include an explicitly partial inspected SS3 template subset;
they are not a full Rust/SS3 completion percentage or ADMB-library comparison.

## r4ss compatibility

`scripts/pacific-cod-r4ss.R` now defaults to the full native fit. It exports all
207 historical slots to a matching SS3 parameter file, verifies the no-update
fixed-point round trip, then uses project-local r4ss 1.56.0 to import SS3-written
reports. The 67-row result is
`.local/reports/pacific-cod-native-full-r4ss.rds`, with provenance marking native
full fitting and the SS3 report writer. `--conditional` retains the earlier q/SD
bridge. Native fitting needs only the original DAT/CTL/starter; this report bridge
also needs the private executable, matching full parameter layout and forecast
file. The package has no complete native Report.sso writer, native forecast or
uncertainty output. SS3-derived reporting quantities are not relabeled as native.

## Reproduce

From the repository root:

```sh
sh scripts/check.sh
sh scripts/pacific-cod-test.sh
Rscript scripts/check-pacific-cod-gradient.R
Rscript scripts/benchmark-pacific-cod-fit.R 3
Rscript scripts/compare-pacific-cod-fit.R
Rscript scripts/check-pacific-cod-gradient.R # adds the native-point comparison
Rscript scripts/pacific-cod-r4ss.R
Rscript scripts/benchmark-pacific-cod-native.R
sh scripts/pacific-cod-vignette.sh
sh scripts/package-check.sh
```

For one native fit use `Rscript scripts/fit-pacific-cod.R`, or in R:

```r
library(RuSSt)
model <- read_pacific_cod('.local/external/ebspcod/original')
fit <- fit_pacific_cod(model)
stopifnot(fit$converged)
cod_predict(model, fit$parameters)
cod_gradient(model, fit$parameters)
```

The installed-package checks pass 21 Rust tests and 677 R expectations, with no
failures/warnings/skips. Package check has zero errors/notes and the existing
Rust-runtime compiled-symbol warning. pkgdown still lacks a site URL; all public
API topics are indexed. Optional air/rustfmt are absent; no tools were installed.
Package staging now respects `.Rbuildignore` before copying, avoiding unnecessary
reads of cloud-backed documentation/scripts and matching build exclusions.

This checkpoint is local for review. Remaining work includes native derived-quantity uncertainty, a direct native r4ss
report writer, forecasts and additional input configurations. No broad SS3 parity or full SS3 replacement is claimed.
