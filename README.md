# RuSSt

<nav aria-label="Project navigation" style="position: sticky; top: .35rem; z-index: 10; width: fit-content; margin: 0 0 1rem auto;">
  <a href="https://jimianelli.github.io/fisheries-rust/" style="display: inline-block; padding: .55rem .9rem; background: #153c50; color: white; border-radius: .4rem; font-weight: 600;">← Fisheries Rust</a>
</nav>

RuSSt is an experimental R package that brings Stock Synthesis (SS3) model
calculations and fitting into a native Rust core. It lets you run supported
historical stock assessments from R and check their predictions, likelihoods,
and fitted parameters against SS3/ADMB. The two full-fit examples cover specific
Pacific halibut and Pacific cod configurations. New SS3 configurations need a
coverage check before they can be adopted.

| If you want to… | Start here |
|---|---|
| Understand what RuSSt calculates | [Model overview](docs/MODEL.md) and [upstream SS3 provenance](docs/UPSTREAM.md) |
| Try RuSSt without assessment files | [Run the synthetic example](#try-russt) |
| See a real assessment fit | [Pacific halibut and Pacific cod worked examples](#worked-assessments) |
| Bring your own SS3 inputs or request support | [Adopt RuSSt for an SS3 case](docs/adopt-russt.qmd) |
| Examine checks, timings, and remaining work | [Verification](docs/VERIFICATION.md) and [roadmap](docs/ROADMAP.md) |

## RuSSt and SS3 timings

These are median wall times from three fresh-process runs per workflow on the
benchmark Mac. Each case starts from the original input parameters.

| Assessment and workload | RuSSt | SS3/ADMB | Details |
|---|---:|---:|---|
| Pacific halibut, fit only (559 active entries) | 7.56 s | 67.93 s | [Halibut timings](docs/BENCHMARK-HALIBUT-FULL.md) |
| Pacific cod, fit only (178 active entries) | 5.20 s | 17.15 s | [Cod timings](docs/PACIFIC-COD-PERFORMANCE.md) |
| Pacific cod, fit + Hessian | 6.05 s | 48.06 s | [Hessian timings](docs/PACIFIC-COD-PERFORMANCE.md#matched-fit-and-hessian-workflows) |

Halibut was timed without a Hessian. For cod, RuSSt computes historical parameter
covariance in 177 independent directions. SS3's default Hessian workflow also
includes about 15 seconds of derivatives for eight derived quantities. See the
linked benchmarks for the matched settings and timing scopes.

## Try RuSSt

From the repository root, run the installed-package checks and examples. This
requires R with `testthat`, Rust and Cargo, a C compiler, and Python 3. The
checked build is macOS arm64. The Rust crate builds offline.

```sh
sh scripts/check.sh
```

Then try the same synthetic model in R. It estimates recruitment scale and
survey catchability, whose generating values are 1,000 and 0.4.

```r
.libPaths(c(".local/library", .libPaths()))
library(RuSSt)

example <- synthetic_example()
fit <- fit_annual(example$data)
fit$estimates
```

The package includes a [larger recruitment example](inst/examples/recruitment.R).
For help in R, start with `?annual_model`, `?fit_halibut`, `?fit_pacific_cod`,
or `?cod_hessian` after loading RuSSt. [Package reference index](_pkgdown.yml)

## Worked assessments

The Quarto sources and aggregate benchmark tables are in this repository.
Each walkthrough uses its original assessment bundle. Keep those inputs and
the detailed rendered reports under `.local`. Run `sh scripts/check.sh` first.

To render the walkthroughs, use Quarto and knitr. The halibut and cod input adapters were
tested with r4ss 1.44.0. The reporting bridge uses SS3 to generate reports and
reads them with a separately installed r4ss 1.56.0 from
`sh scripts/prepare-vignette-r4ss.sh`.

### Pacific halibut

The 2019 coastwide-long example shows the full 559-entry native fit, prediction
comparisons, Rust equations, and the r4ss report bridge. It uses the nine-file
source bundle. [Quarto walkthrough](docs/halibut-vignette.qmd) ·
[Inputs and reproduction](docs/PACIFIC-HALIBUT.md) ·
[Full-fit evidence](docs/HALIBUT-FULL-FIT.md)

```sh
sh scripts/ss3-reference.sh  # stages the pinned macOS arm64 SS3 executable
sh scripts/halibut-full-fit.sh --source "/path/to/coastwide long"
sh scripts/halibut-vignette.sh
```

The rendered walkthrough is `.local/reports/halibut-vignette.html`.

### Pacific cod

The eastern Bering Sea example shows the full 178-entry native fit, objective
and gradient comparisons, historical parameter Hessian, and reporting bridge.
The input and executable hashes are in the manifest. [Quarto walkthrough](docs/pacific-cod-vignette.qmd) ·
[Input manifest](docs/pacific-cod-manifest.csv) ·
[Full-fit evidence](docs/PACIFIC-COD-FIT.md)

```sh
sh scripts/pacific-cod-test.sh "/path/to/ebspcod"
Rscript scripts/fit-pacific-cod.R --hessian
Rscript scripts/compare-pacific-cod-fit.R
sh scripts/pacific-cod-vignette.sh
```

The rendered walkthrough is `.local/reports/pacific-cod-vignette.html`. It uses
the committed timing tables. [Benchmark reproduction](docs/PACIFIC-COD-PERFORMANCE.md)

### Pacific hake

The public 2025 base case exercises chained historical Baranov and
catch-conditioned hybrid-F replays and conditional survey fitting at the
original start and the fitted SS3 parameter point. The runner pins all
five input files and the reference executable. [Quarto walkthrough](docs/pacific-hake-vignette.qmd)

```sh
sh scripts/ss3-reference.sh  # stages the pinned macOS arm64 SS3 executable
sh scripts/pacific-hake-vignette.sh
```

The rendered walkthrough is `.local/reports/pacific-hake-vignette.html`.

## Bring a new case

Start by recording the SS3 build, model options and smallest comparison you
want RuSSt to reproduce. The adoption guide walks through choosing an existing
reader, reusing a model component, or requesting a new configuration. It also
shows what to share for a first comparison and how to keep restricted inputs
local. [Adoption guide](docs/adopt-russt.qmd) ·
[Request support for an SS3 case](https://github.com/jimianelli/RuSSt/issues/new?template=ss3-case.md)
