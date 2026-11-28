# RuSSt

## Pacific cod full native fit checkpoint

`read_pacific_cod()`, `cod_gradient()` and `fit_pacific_cod()` now fit the original
178 active historical entries from matched original starts, with all model,
reverse derivatives and optimization in Rust. The main recruitment zero-sum
constraint leaves 177 independent directions. The full historical objective
and fixed-point derivatives are checked against the pinned SS3 executable;
ADMB's tiny algorithmic boundary derivative is identified separately.

Native and SS3 fitted objectives differ by 1.95e-11. The largest parameter
difference is 3.15e-6. All fits satisfy the input gradient criterion. With four
workers for phase-start curvature probes and fused composition projections,
the median native workflow takes 4.991 s. The previous native build takes
8.184 s and SS3 takes 17.010 s in the same paired benchmark. All native builds
take 500 optimizer iterations and 507 gradient evaluations.
[Pacific cod performance](docs/PACIFIC-COD-PERFORMANCE.md)

Run `Rscript scripts/fit-pacific-cod.R`, or call `fit_pacific_cod(model)` in R.
Call `cod_hessian(model, fit$parameters)` for local historical parameter
covariance in the 177 independent directions. Median workflow time with the
Hessian is 6.053 s for RuSSt and 48.059 s for SS3, including SS3’s derived
quantity calculations. The r4ss bridge invokes SS3
to write compatible fixed-point reports. The separate SS3 Hessian run
also computes uncertainty for eight derived quantities.
The private rendered vignette is `.local/reports/pacific-cod-vignette.html`.
See [PACIFIC-COD-FIT.md](docs/PACIFIC-COD-FIT.md) for assumptions, equations, gradient
checks, fit/timing evidence, reproducible commands and remaining limits.

A native Rust computational core with an R-facing package, working toward a
port of Stock Synthesis 3 from ADMB. Version 0.0.1 contains verified annual
model components, a larger recruitment fit, and a full native fit for the
supported 2019 halibut and Pacific cod configurations. It is not a full SS3 replacement.

From this folder, with R and a Rust toolchain available:

```sh
./scripts/check.sh
R_LIBS="$PWD/.local/library" Rscript inst/examples/simple.R
# Optional networked SS3 reference run (macOS arm64):
./scripts/ss3-reference.sh
./scripts/ss3-fished.sh
./scripts/ss3-tenyear.sh
./scripts/ss3-age.sh
./scripts/ss3-age-pipeline.sh
./scripts/ss3-bh.sh
./scripts/ss3-bh-fit.sh
sh scripts/ss3-recruitment.sh
sh scripts/ss3-recruitment-fit.sh
sh scripts/benchmark-recruitment.sh
R_LIBS="$PWD/.local/library" Rscript scripts/check-gradient.R
```

Or install to your usual R library with `R CMD INSTALL .`, then:

```r
library(RuSSt)
x <- synthetic_example()
fit <- fit_annual(x$data)
fit$estimates
annual_model(log(x$truth), x$data)$objective
```

The core models annual ages with an explicit plus group, Baranov catch, fixed
biology and fishing history, and one biomass index. It fits recruitment scale
and catchability. The deterministic example recovers R = 1000 and q = 0.4.
The model and objective execute in Rust, linked into R; there is no R fallback.
Rust has no external crate dependencies and builds offline. `configure` finds
Cargo on PATH or in a standard installed stable rustup toolchain; explicit
CARGO/RUSTC paths override discovery. Builds are currently tested on macOS
arm64 only. Source releases must include src/rust/Cargo.lock.

See [model contract](docs/MODEL.md), [upstream/license](docs/UPSTREAM.md),
[parity roadmap](docs/ROADMAP.md), and [verification](docs/VERIFICATION.md).
Synthetic reference tests cover dynamics and objective. Actual SS3 comparison
now covers virgin equilibrium and one commensurate fixed-F fishing year:
start/next-start numbers, F, Z, catch, biomass index and spawning biomass agree
within SS3 report precision. See [fished-year evidence](docs/SS3-FISHED.md).
The ten-year changing-F replay also passes all 2,500 output comparisons.
Opt-in `annual_model(..., likelihood="ss3")` matches limited positive-catch and
lognormal-index terms; a separate positive-bin multinomial fixture also passes.
See [ten-year evidence](docs/SS3-TENYEAR.md) and
[likelihood scope and evidence](docs/SS3-LIKELIHOOD.md). Default R likelihoods
remain ordinary lognormal. `age_composition()` now covers a bounded supplied-
matrix/bin/addtocomp/N/lambda path checked against six further SS3 fixtures;
see [age transformation evidence](docs/SS3-AGE-PIPELINE.md).
`annual_gradient()` has independent-R/centered-difference checks for fixed-
biology log-R/log-q only; see [gradient scope](docs/GRADIENT.md).
A bounded deterministic Beverton-Holt option now has a depleted multi-year
SS3 replay and a shared two-parameter synthetic fit; see [SR evidence and stable
stopping point](docs/SS3-BH.md). Constant recruitment stays the default, and the
old analytic gradient explicitly rejects BH. Broader SS3 composition and
executable gradient parity remain future work.

The larger [recruitment milestone](docs/SS3-RECRUITMENT.md) adds annual log
deviations/bias, a native reverse derivative and `fit_recruitment()` for joint
penalized estimation. Its 100-year/41-age replay passes 9,001 SS3 comparisons;
a 101-coordinate fit has 505 shared-fit/common-point checks. Run the installed
example with `source(system.file("examples", "recruitment.R", package="RuSSt"))`.
[Scoped speed evidence](docs/BENCHMARK-RECRUITMENT.md) includes both fresh-process
workflows, installed R calls and an isolated Rust core loop.

The dedicated repository is isolated from neighboring projects. Codex tools
available in this session can list existing projects but provide no supported
new-project registration action. This folder is ready to add through the app's
normal project UI; no app internals were modified.

A rendered [Quarto progress report](docs/RuSSt-progress.html) compares the small
and larger benchmarks with plots, timing tables and fitted-model diagnostics.
Its [source](docs/RuSSt-progress.qmd) refits the installed example and reads the
committed timing baselines; render with `quarto render docs/RuSSt-progress.qmd`.

Survey time and age selection can now be independent of spawning and fishing,
using `index_timing` and `index_selectivity`; see [survey evidence](docs/SS3-SURVEY.md).
The Quarto report includes the effect on predicted indices.

The local [Pacific halibut case](docs/PACIFIC-HALIBUT.md) now runs the actual
2019 coastwide-long inputs with pinned SS3 and tests native two-sex/five-fleet
Pope transitions through `fleet_step()`. Run `sh scripts/halibut-test.sh` with
the authorized private source bundle present. This verifies population/removal
components, not a full native assessment fit.

The earlier [matching-start halibut benchmark](docs/HALIBUT-ESTIMATION.md)
verified a conditional two-q fit against SS3. The full native fit below
extends that benchmark to all 559 active entries.

[Fully native conditional fitting](docs/RUST-FITTING.md) now estimates all
114 halibut catchability/block parameters, with normal priors, using a Rust
active-set optimizer. Run `sh scripts/halibut-rust-fit.sh`. Its native
convergence is verified; the SS3 comparison run has an unresolved gradient
warning, recorded explicitly. This is still a fixed-population conditional fit.

## Full native fit for the supported halibut case

The local 2019 coastwide-long model now has an integrated native full fit with
reverse-mode automatic differentiation. It estimates the same 559 active
parameter entries as SS3 (558 independent coordinates), from the original
starts. The native and SS3 fitted objectives agree to about 2.5e-12 and their
parameters to 5.2e-7. This is configuration-specific; the complete SS3 feature
set and uncertainty/forecast calculations are not ported.

```r
.libPaths(c(".local/library", .libPaths()))
library(RuSSt)
model <- read_halibut(".local/external/iphc-2019-cw-long/original")
fit <- fit_halibut(model)
fit$convergence
fit$value
```

Reproduce both engines and all comparisons with `sh scripts/halibut-full-fit.sh`.
See [full fitting and AD evidence](docs/HALIBUT-FULL-FIT.md) and the
[rendered report](docs/RuSSt-progress.html). Private inputs stay under `.local`.

### See all 559 estimates, timings and source size

Run `sh scripts/show-halibut-fit.sh` to fit the original starts and render
`.local/reports/halibut-fit-details.html`. It contains a searchable table of
all 559 active entries (starts, Rust estimates, SS3 estimates and differences),
the full-fit timing comparison, current source-line counts and Rust code links.
`print(fit)` now reports the estimated/fixed counts and `fit$estimates` is the
559-row estimates table. The CLI also writes private `native-estimates.csv`.

New R sessions started in this checkout use `.local/library` through the
project-local `.Rprofile`. For an existing session, set `.libPaths` as in the
example above before loading RuSSt; restart first if an older namespace is loaded.

## Worked Pacific halibut and Pacific cod examples

The repository includes both Quarto sources, fit scripts, and aggregate benchmark
tables. Each worked example requires its original assessment input bundle. Those
bundles and the detailed rendered reports are kept locally under `.local`.

From the repository root, install and check RuSSt with
`sh scripts/check.sh`. Rendering also uses Quarto, r4ss 1.44.0 for the input
adapters, and the pinned r4ss 1.56.0 report reader installed by
`sh scripts/prepare-vignette-r4ss.sh`.

### Pacific halibut

The vignette runs the supported 2019 coastwide-long fit with 559 active
entries, shows the Rust calculations and predictions, and illustrates
the r4ss report bridge. The staging script expects the nine files listed
in the [input and reproduction guide](docs/PACIFIC-HALIBUT.md). [Quarto source](docs/halibut-vignette.qmd)

```sh
sh scripts/ss3-reference.sh  # stages the pinned macOS arm64 executable
sh scripts/halibut-full-fit.sh --source "/path/to/coastwide long"
sh scripts/halibut-vignette.sh
```

Open `.local/reports/halibut-vignette.html` for the rendered walkthrough.

### Pacific cod

The vignette runs the 178-entry native fit and shows its reverse-mode gradients,
local parameter Hessian, and SS3 comparisons. The staged bundle includes the
executable and the inputs listed in the [Pacific cod manifest](docs/pacific-cod-manifest.csv).
[Quarto source](docs/pacific-cod-vignette.qmd)

```sh
sh scripts/pacific-cod-test.sh "/path/to/ebspcod"
Rscript scripts/fit-pacific-cod.R --hessian
Rscript scripts/compare-pacific-cod-fit.R
sh scripts/pacific-cod-vignette.sh
```

Open `.local/reports/pacific-cod-vignette.html` for the rendered walkthrough.
The vignette uses the committed aggregate timing tables. To rerun them, follow
the [performance benchmark commands](docs/PACIFIC-COD-PERFORMANCE.md).
