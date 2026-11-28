# RuSSt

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

A native Rust computational core with an R-facing package, working toward a
port of Stock Synthesis 3 from ADMB. Version 0.0.1 contains verified annual
model components, a larger recruitment fit, and a full native fit for the
supported 2019 halibut configuration. It is not a full SS3 replacement.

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

[Matching-start halibut estimation](docs/HALIBUT-ESTIMATION.md) now verifies a
native conditional two-q fit against SS3. Run `sh scripts/halibut-estimation.sh`;
add `--full-ss3` to rerun the separate 559-parameter SS3 reference. This does not
yet fit the complete halibut model in Rust.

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

## Halibut worked vignette

[The Quarto vignette](docs/halibut-vignette.qmd) runs the installed native fit,
links equations to extracted Rust code, plots population/age predictions, and
exports the optimum through a fixed-parameter SS3 report into r4ss. Run
`sh scripts/halibut-vignette.sh`, then open
`.local/reports/halibut-vignette.html`. It also produces a standard r4ss HTML
plot gallery. The report reader is pinned in a separate local R library; recreate
it with `sh scripts/prepare-vignette-r4ss.sh`. The existing input adapter uses
r4ss 1.44.0 and the reporting stage explicitly switches to local 1.56.0; see the
vignette for this temporary compatibility boundary. Original inputs and global
R libraries are unchanged.

## Pacific cod example

[Pacific cod Quarto vignette](docs/pacific-cod-vignette.qmd) uses the laptop's
`Downloads/ebspcod` inputs and executable. It exercises generalized native
hybrid fishing, sparse composition projection and conditional additive-SD
survey fitting, with 50-year executable comparisons and scoped timing tables.
Run `sh scripts/pacific-cod-test.sh` then `sh scripts/pacific-cod-vignette.sh`;
open `.local/reports/pacific-cod-vignette.html`. This is **conditional on supplied
SS3 biology/recruitment**, not the original 178-entry cod fit in Rust.
[Coverage and reproduction](docs/PACIFIC-COD.md) identify the remaining work.
