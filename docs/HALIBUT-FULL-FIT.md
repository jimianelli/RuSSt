# Integrated native halibut fit with automatic differentiation

The supported IPHC 2019 coastwide-long configuration now has a native population,
integrated objective and nonlinear fit. This supersedes the earlier conditional
Q-only milestone. It does not implement every SS3 configuration or an assessment
uncertainty/forecast workflow.

```r
.libPaths(c(".local/library", .libPaths()))
library(RuSSt)
model <- read_halibut(".local/external/iphc-2019-cw-long/original")
fit <- fit_halibut(model)  # original starts, simultaneous estimation, native AD
fit$convergence
fit$value
fit$prediction$components
```

`read_halibut()` uses the optional r4ss dependency to read original inputs and
prepare fixed arrays/parameter maps. Rust calculates every parameter-dependent
population state, prediction, likelihood contribution and gradient. Rust also
owns the bounded BFGS-history solver and line search. Neither SS3 nor an R
optimizer supplies the native fit objective or optimization steps.

The original 606-entry vector contains 441 scientific/control parameters and
165 recruitment deviations. There are 559 positive-phase entries: two M, one
log-R0, one recruitment environmental coefficient, 114 Q/base/block entries,
22 base age-selection entries, 254 selection block increments, and 165
recruitment deviations. The 89 main deviations sum to zero, leaving **558
independent coordinates**, consistent with SS3's deviation-vector constraint.
The 66 early deviations are ordinary bounded parameters, not a second zero-sum
vector. Fixed parameters remain at their original values during estimation.

## Population and observation conventions

- One annual season, January spawning/settlement, two sexes, ages 0–30+ and
  five Pope fisheries plus one survey. Catches keep the input thousands-of-
  pounds units. Empirical fleet/sex/year weights and female fecundity come from
  `wtatage.ss`; negative years supply defaults and explicit years override them.
- Virgin abundance is total R0 split by sex with separate uniform M and an
  accumulated oldest-age plus group. Early cohort deviations and the configured
  bias ramp adjust ages 1–29 at the initial year; the older plus group is not
  assigned a nonexistent earlier deviation. B0 uses virgin female abundance and
  **1888 fecundity**, before early-cohort adjustments, not annual changing
  fecundity or current depleted abundance. Spawning output retains SS3's
  fecundity-weighted spawning-measure units, without a mass conversion.
- January spawning biomass produces **same-year** age-0 recruitment. The BH
  calculation uses SS3's `SSB + 0.1`, fixed h, the original environmental regime
  effect, supplied estimated deviations, and bias adjustment. Incoming age-0
  abundances are calculated in Rust and are now included in verification.
- Pattern-20 double-normal selection includes male/female offsets and apical
  sex scaling. Fleet 5 mirrors fleet 4. Block-function 3 increments accumulate
  in control-file order and apply only in their explicit block intervals.
  This also handles the commercial Q gap in 1983.
- Retained catches determine Pope harvest rates, with the `1e-7` denominator,
  fleet and aggregate `posfun` caps, and crash penalty. Retained/dead coefficients
  coincide in this no-retention/discard-selection configuration. This Pope setup
  has no separate fitted catch likelihood in SS3; catches condition the state.
- The `1000 + month` observation code overrides whole-season fishery timing.
  The actual `1007` and survey month `7` observations both use **half-year
  survival under total Z**, not natural mortality alone.
- The fixed two age-error definitions use the normal-CDF polynomial convention
  used by ADMB, rather than R's higher-accuracy `pnorm`. The polynomial is the
  standard Abramowitz–Stegun 26.2.17 approximation, evaluated independently.
  Age bins are 2–25, with lower/upper accumulation. Combined and joint-sex rows
  retain the original sex proportions. Observed tails determine compression at
  0.001; `addtocomp=1e-4` is added to the retained intervals before normalizing.
  Effective N uses original fleet multipliers and the floor of one. The
  multinomial has the observed-data offset; index losses include log SD.
- Normal priors, main/early recruitment penalties, late/future recruitment
  penalties and transformed crash penalty complete this configuration's
  objective. Later forecast deviations receive their penalty but this interface
  does not calculate forecast population/management outputs.

Pinned primary source: [SS3 v3.30.26](https://github.com/nmfs-ost/ss3-source-code/tree/25bab0242fe1ac044db2bd7eb08f7f3613016ad9),
CC0 checked before implementation. Relevant source locations include
`SS_popdyn.tpl:660–678, 985–1070, 1315–1408`, `SS_recruit.tpl:31–66, 193–230`,
`SS_selex.tpl:1408–1498`, `SS_timevaryparm.tpl:107–152`,
`SS_miscfxn.tpl:54–85`, `SS_readdata_330.tpl:2720–2838`, and
`SS_objfunc.tpl:410–510, 755–837, 1061, 1562–1566`.
The CDF convention was checked in
[ADMB 13.2's cumdist.cpp](https://github.com/admb-project/admb/blob/admb-13.2/src/linad99/cumdist.cpp)
and `vcumdist.cpp`, after checking its BSD license. No ADMB code is linked.

## Automatic differentiation and fitting

`halibut_gradient()` evaluates the **same generic Rust equations** as
`halibut_objective()`, instantiated with a reverse-mode scalar. A fresh tape
follows each point's smooth-cap branches. It returns the raw gradient, its
main-deviation tangent projection and tape size. The independent native tape
implementation uses the chain rule and imports no neighboring repository code.
Exponential primitives also use ADMB's rational continuations outside +/-60,
with their exact local derivatives. These guards are tested separately; the
ADMB BSD notice is retained in `inst/ADMB-LICENSE.txt`.
The nearby EBS pollock AD implementation informed the approach; that project
is GPL-licensed and remains unmodified.

At this case's starts, 2,918,356 tape nodes compute the whole 606-entry gradient
in one forward/reverse pass. The ordinary-number and AD value calculations
share code. The optimization gradient uses AD. Finite differences remain only
in the optional numerical Fisher preconditioner and in verification checks;
the Fisher matrix is not reported as an uncertainty estimate.

The verified default jointly estimates every active entry from its original
start. `maxit=1000`, `tolerance=1e-6`, with curvature-scaled projected gradients.
This is not ADMB's transformed-coordinate stopping rule. `phased=TRUE` is an
experimental alternative: the recorded native phase-staged trial did not
converge within 500 iterations per phase (objective 295.9205 after 130.443 s).
It is not substituted for the successful simultaneous fit or called converged.

## Executed evidence

Native simultaneous fit from the original starts:

| Diagnostic | Result |
|---|---:|
| Native convergence | 0 |
| Native scaled projected gradient | 8.744862e-7 |
| Native objective | -10.3383547682272 |
| SS3 objective | -10.3383547682247 |
| Absolute objective difference | 2.5e-12 |
| Largest difference across 559 active entries | 5.157240e-7 |
| Native iterations | 261 |
| Main-deviation sum | below 1e-10 |

Repeated timing results and scope are recorded
separately in [BENCHMARK-HALIBUT-FULL.md](BENCHMARK-HALIBUT-FULL.md) and
`docs/benchmarks/halibut-full/`; the benchmark separates resident and fresh-process workflows. SS3 uses its original phases, while native fitting is simultaneous.
Both start from the same original scientific values and meet their respective
reported gradient criteria. Matching objectives, parameters and predictions
support a commensurate fitted comparison; no ADMB executable gradient parity
or language-only speedup is claimed.

The official executable independently evaluates the native optimum using a
private 17-digit `.par` file and `-nohess -stopph 0`. It returns
`-10.3383547682290`, about 2e-12 from the native value. This is a fixed-point
check, not an SS3 reoptimization of the native result.

Across original starts, SS3 optimum and native optimum, **325,752 comparisons**
pass within individual six-significant-digit report bounds: all January
numbers (including calculated age 0), all selection values, all fleet dead
catches, spawning biomass, recruitment, indices, processed observed/predicted
age bins, age losses and objective components. Summed bin losses use summed
bin print bounds. No fitted tolerance rescales predictions.

Independent synthetic R arithmetic verifies the whole population/age/index
path. Controls detect wrong January recruitment lag, wrong B0 scaling,
wrong year maps and violation of the main zero-sum constraint. Native fitting
recovers an identifiable population parameter, respects a binding bound and
reports iteration-limit failure explicitly. Ordinary defaults are unchanged.

For the real case, 558 independent coordinate directions at each of two
points are checked with three centered step sizes (3,348 comparisons). All
**1,116 finest-step checks** pass `1e-5 * (1 + abs(directional AD derivative))`.
Eight coarser fitted-point differences exceed that tolerance because of
second-order finite-difference truncation; the smaller steps resolve them.
This is a check against native centered differences, not executable derivatives.

## Reproduce and limits

From the repository root, with installed r4ss and pinned SS3 already present:

```sh
sh scripts/check.sh
sh scripts/halibut-full-fit.sh
R_LIBS="$PWD/.local/library" Rscript scripts/benchmark-halibut-full.R
quarto render docs/RuSSt-progress.qmd
```

The full-fit script stages private inputs, checks the binary, runs SS3 from
original starts, runs native fitting, evaluates the native optimum in SS3 and
executes prediction/gradient/parameter comparisons. Originals remain unchanged.
All assessment inputs, parameter vectors and detailed outputs remain ignored
under `.local/external/iphc-2019-cw-long/`. No system tools or remote repository
are installed or changed.

The adapter is deliberately configuration-specific. Growth/length estimation,
retention/discard selection, alternative age-error estimation, arbitrary
composition models, seasons, areas, other SR functions, random-effect
integration, reference points, uncertainty and forecast management calculations
are unsupported. Existing `annual_model()` analytic gradients are not used for
this new model. Linux/Windows and general SS3 input compatibility remain unverified.
