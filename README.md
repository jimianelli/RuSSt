# RuSSt

A native Rust computational core with an R-facing package, working toward a
port of Stock Synthesis 3 from ADMB. Version 0.0.1 is a small verified vertical
slice, not an SS3 replacement.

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

The dedicated repository is isolated from neighboring projects. Codex tools
available in this session can list existing projects but provide no supported
new-project registration action. This folder is ready to add through the app's
normal project UI; no app internals were modified.
