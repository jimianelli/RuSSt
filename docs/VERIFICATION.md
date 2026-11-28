# Verified milestone — 2026-11-26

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

Validation: installed package checks passed 19 Rust tests and 658 R expectations
with no failures, warnings or skips. Population comparisons cover 7,290 values;
observation comparisons cover 6,357 processed predictions/losses. Negative controls
change plus-size means by 0.000313 and initial equilibrium by 4001.55 numbers.
Independent R checks retain equilibrium, recruitment, kernels and objective
component equations. No executable gradient comparison has been performed.
Source conventions: SS_biofxn.tpl cohort/plus growth and average age; SS_ALK.tpl
first-year CV and normal keys; SS_timevaryparm.tpl bounded logit deviations;
SS_selex.tpl pattern 24; SS_popdyn.tpl initialization and annual timing;
SS_recruit.tpl robust BH; SS_objfunc.tpl catch, composition offsets and
selection soft bounds (1048–1055, 1546–1575), pinned v3.30.26.


Host: macOS arm64, R 4.6.1, Rust/Cargo 1.94.0, Apple Clang 21.0.0.
All work is in `/Users/jim/Documents/ChatGPT/Rust/RuSSt` with its own `.git`.
No neighboring repository was edited; no remote configured or pushed.

- `./scripts/check.sh`: 3 Rust unit tests pass; source package installed into
  `.local/library`; 43 R expectations pass, 0 failures/warnings/skips.
  Tests load `library(RuSSt)` from the installed package, not a mock or R fallback.
- `inst/examples/simple.R`: fitted recruitment 1000, q 0.4, convergence 0;
  objective 1.633786e-23. Three starting points recover truth. Perturbed-data
  fits agree with an independently derived exact log-linear solution.
- Independent R reference: population and catch-at-age, catch biomass, index,
  spawning and objective match at survey fractions 0, 0.5, 1 to tolerance 1e-11.
  Rust tests additionally cover zero-fishing equilibrium and explicit plus
  group balance; R tests exercise two-age plus group and invalid data.
- `./scripts/ss3-reference.sh`: checksum-verified downloads, SS3 fixed-parameter
  run succeeds; all 41 female virgin ages match to 5e-6 relative tolerance,
  observed maximum 3.318185e-6. Annual SS3 dynamics/objective remain unverified.
- `R CMD build .` succeeds. Source archive `RuSSt_0.0.1.tar.gz` contains source
  Rust, Cargo.lock, R docs, tests, and reference CSV, without compiled artifacts.
- `NOT_CRAN=true R CMD check --no-manual RuSSt_0.0.1.tar.gz`: 0 errors,
  1 warning, 0 notes. Examples and tests pass. Warning detects `_exit`, `exit`
  and `abort` symbols in the linked Rust standard library. This has not been
  suppressed; CRAN readiness requires resolving it. Check log is in
  `RuSSt.Rcheck/00check.log` (ignored local output).
- Roxygen documentation generated. Posit Air 0.13.0 downloaded locally with
  SHA256 verification and `air format .` completed. No global tool changes.
- `pkgdown::check_pkgdown()` stops because no site URL exists. Reference topics
  are listed in `_pkgdown.yml`; no documentation site was published or invented.
- Linux and Windows builds, automatic differentiation, uncertainty, SS3 input
  parsing and broader SS3 parity have not been tested/implemented.

Project registration: available Codex tools listed existing projects but did
not expose a new local-project registration action. RuSSt is prepared with
README and AGENTS instructions; adding the folder through the official app UI
remains a manual step. No Codex internal state was edited.

## Fixed-F follow-up milestone — 2026-11-26

- `scripts/check.sh`: 3 Rust tests and 77 R expectations pass, with zero
  failures, warnings or skips. Synthetic recovery remains unchanged.
- Final source-package build succeeds; `R CMD check --no-manual` completes
  with 0 errors, 1 existing Rust-stdlib-symbol warning, 0 notes.
- `scripts/ss3-fished.sh`: official pinned executable and input checksums pass;
  run completes; 250 reference values agree within per-value SS3 print bounds.
  See SS3-FISHED.md and ss3-fished-summary.csv. The fixture builder reproduces
  input checksums using installed r4ss 1.44.0; normal replay needs no r4ss.
- Native API exposes F, Z and pre-ageing end survivors, plus optional explicit
  index_epsilon (default 0; SS3 fixture 1e-6). Independent R checks are retained
  and extended. Wrong F/timing/year labels are detected by negative controls.
- Full fished-year likelihood, gradients, ten-year and higher-precision parity
  remain unverified. This milestone does not remove the existing Rust standard
  library warning or establish readiness for stock assessment use.

Next milestone: ten-year fixed-parameter replay and additional selectivity/
timing cases as specified in ROADMAP.md, before optimizer generalization.

## Ten-year and likelihood follow-up — 2026-11-26

- Ten-year checkpoint `6fdd793`: 2500 executable values pass individual print
  bounds, with independent R and year/age/unit/F mismatch controls.
- Final native checks: 4 Rust tests and 125 installed-R expectations pass;
  no failures, warnings or skips. Original synthetic fit is unchanged.
- Limited likelihood replay: 22 catch/index terms and three totals pass; narrow
  positive-bin age fixture's processed bins and offset likelihood pass.
  See SS3-LIKELIHOOD.md for actual values and explicit unsupported cases.
- Source package builds. `R CMD check --no-manual`: 0 errors, 1 existing
  Rust-standard-library termination-symbol warning, 0 notes. Examples/tests pass.
- All execution/downloads remain local to this folder. No global software,
  remote setup, publishing or app registration changes.

## Age transformations and bounded gradient — 2026-11-26

- Age checkpoint `f114284`: six SHA256-pinned executable fixtures, 1080 values
  pass individual print bounds; independent R and transformation controls pass.
  The original transformed-vector kernel/default annual behavior remain intact.
- Final installed-R suite: 251 expectations pass, 0 failures/warnings/skips;
  4 Rust tests pass. Native gradient matches independent R and centered
  differences; this is not an executable SS3 gradient parity check.
- Source-package build and `R CMD check --no-manual` complete: 0 errors,
  1 existing Rust-standard-library termination-symbol warning, 0 notes;
  examples/tests pass. Log: `.local/age-gradient-package-check.log`.
- No remote or system software changes.

## Deterministic stock–recruitment milestone — 2026-11-26

- Optional native Beverton–Holt, with timed unfished B0 and explicit one-year
  January settlement lag. Constant recruitment/default examples remain intact.
- `scripts/ss3-bh.sh`: 2524 fixed-parameter SS3 values pass individual print
  bounds while spawning depletion materially reduces recruitment. Independent
  alpha/beta R reference and wrong lag/reference-scale controls pass.
- `scripts/ss3-bh-fit.sh`: shared log-R0/log-q synthetic recovery, only those
  two scientific parameters active. Both recover (7,-1); 22 fitted predictions
  agree at report precision, objectives differ by 2.38e-13. No uncertainty or
  executable gradient parity claim. Existing analytic gradient rejects BH.
- Final Rust suite: 5 tests pass. Final installed/source-package R suite: 282
  expectations pass, including the new cohort, scaling, compatibility and fit
  controls. Full evidence and stable stopping point are in SS3-BH.md.
- Final source-package check: 0 errors, 1 existing linked Rust-runtime
  termination-symbol warning, 0 notes. Examples and 282 R expectations pass
  without test warnings. Log: `.local/bh-package-check-final.log`.
- No global tools, remote setup, pushes, publishing or unrelated repo edits.

## Noisy shared fit

See [SS3-NOISY-FIT.md](SS3-NOISY-FIT.md) for the frozen 48-value executable
comparison, independent R checks and first scoped timing baseline. Installed
package suite: 5 Rust tests and 298 R expectations pass, no warnings/skips.

## Larger recruitment estimation

See [SS3-RECRUITMENT.md](SS3-RECRUITMENT.md) for 9001 fixed replay values,
505 shared-fit/common-point comparisons and independent R/native gradient
checks. The installed entry point fits 101 independent coordinates in the new
`inst/examples/recruitment.R`. All prior defaults and checks are retained.
Timing evidence is in [BENCHMARK-RECRUITMENT.md](BENCHMARK-RECRUITMENT.md).
The complete pkgdown configuration check requires a hosted site URL, which this
local-only project deliberately has not configured; no URL or remote was invented.

Latest installed check: 6 Rust tests and 358 R expectations pass with no test
warnings or skips; both simple and 101-coordinate installed examples pass.
Pinned executable replays pass binary/input hashes and completion checks.
`scripts/package-check.sh` builds from a repository-file staging copy to avoid
copying ignored Cargo outputs and prior runs before R applies .Rbuildignore.
Its full source-package check has 0 errors, 1 existing Rust-runtime termination-
symbol warning, and 0 notes. Logs: `.local/recruitment-check-final.log`,
`.local/recruitment-package-check.log` and
`.local/package-check/RuSSt.Rcheck/00check.log`. This warning still prevents a
CRAN-readiness claim. Linux/Windows and isolated ADMB gradients/kernels have not
been verified. No system installs, remotes, pushes or publishing occurred.

## Quarto progress report

`RuSSt-progress.qmd` renders to a standalone HTML with four embedded PNG plots
and three comparison tables. Rendering refits the installed 101-coordinate
example, checks its estimates/objective against the pinned reference and
recomputes larger-workload medians from frozen batch timings. Rendering does
not rerun or silently update performance baselines. Figures were visually
reviewed; embedded image alt text, table counts and internal cross-reference
targets were checked. Source: `RuSSt-progress.qmd`; render log:
`.local/quarto-progress-render.log`. No model code or benchmark timings changed.

## Separate survey inputs

Latest installed suite: 7 Rust tests and 390 R expectations pass with no test
warnings/skips. The additional 100-year survey fixture passes 9001 printed
comparisons and a high-precision objective check. Full source-package check:
0 errors, 1 existing Rust-runtime symbol warning, 0 notes. Logs:
`.local/survey-check-final.log`, `.local/survey-replay-final.log`,
`.local/survey-package-check.log`. Quarto report now includes a fifth plot and
fourth table; its timing baselines are unchanged. See SS3-SURVEY.md.

## Actual local Pacific halibut case

Jim confirmed use of the older laptop model. The IPHC 2019 coastwide-long
inputs are staged privately, hashed and profiled with r4ss; pinned SS3 runs
them at control-file initial values without estimation. New native
`fleet_step()` supports explicit two-sex/multi-fleet Pope and Baranov steps.
A chained 131-year Pope replay passes 56,592 comparisons using propagated
input/output print bounds and five mismatch controls. Recruitment, M and
dead harvest rates are imposed; no full native assessment fit is claimed.
See PACIFIC-HALIBUT.md and `sh scripts/halibut-test.sh`.

Latest installed suite: 9 Rust tests and 413 R expectations pass, no test
warnings/skips. Source package check has 0 errors, 1 existing Rust runtime
termination-symbol warning, 0 notes. The added module has explicit portable
Makefile dependencies; no GNU wildcard warning remains. Logs:
`.local/halibut-check-final.log`, `.local/halibut-test-final.log`,
`.local/halibut-package-check-final.log`. An inactive stale install lock was
archived inside `.local/` before the successful final install.

Quarto now has six embedded plots and five tables, including the actual local
halibut trajectory. Rendering reruns the native comparison if the private
reference output exists; otherwise it explicitly identifies the missing case.
The report and source-data permissions are local; no inputs were redistributed
or placed in the package. All original model files remain unchanged.

## Matching-start conditional halibut estimation

`sh scripts/halibut-estimation.sh` stages the authorized private input, audits
441 control parameter rows, preserves initial values and recruitment-bias
activation, and fits two base q parameters in both engines from -7.5/-7.5.
The initial SS3 total objective matches the original fixed run within 1e-8.
584 common-point predictions/losses pass with propagated coefficient/output
print bounds. Native estimates agree with an independent closed form; wrong
SD, wrong starts and swapped q-group controls fail as intended. The native
versus SS3 objective-change discrepancy .00615470 is nonzero and inside the
printed-input interval; no high-precision equality is claimed. See
HALIBUT-ESTIMATION.md.

A separate full original-input SS3 fit estimates 559 parameters and reaches
objective -10.3383547682247, reported max gradient 7.40e-5. Input bytes and
completion are verified; no Hessian run is included. This is not a full native
fit or a speed comparison. Native full-model estimation remains unimplemented.

Latest installed suite: 9 Rust tests and 441 R expectations pass with no test
warnings/skips. Source-package check: 0 errors, 1 existing linked Rust runtime
termination-symbol warning, 0 notes. Logs:
`.local/halibut-estimation-check-final.log`,
`.local/halibut-estimation-package-check-final.log`,
`.local/halibut-estimation-compare-final.log`. Generated Makevars conflict copies
are archived privately and excluded from source staging/package builds.
Quarto renders seven embedded figures and six tables, with image alt text,
internal links and no remote asset dependencies checked. Private conditional
outputs drive the new plot; unchanged historical speed baselines stay separate.

## Native Rust optimizer and 114-parameter halibut Q fit

`fit_log_indices()` now constructs/solves the bounded conditional quadratic in
Rust, including normal penalties, derivatives and Cholesky linear solves.
`fit_index_scale()` routes through it; no R optimizer/solver is used in those
fitting paths. Existing population optimizers remain unchanged. Independent
R tests verify normal equations, bounded optima, active constraints, multiple
starts, gradients, Hessians, iteration limits and identification rejection.

The private halibut case fits all 114 Q/block parameters from the original
starts, preserving 108 actual normal priors and the special unpenalized
commercial 1984 offset. Native projected gradient is 2.81204e-10, convergence
code zero, and estimates match an independent R solve within 1e-8. 692 common-
point prediction/loss/prior checks pass. The SS3 reference reports gradient
.00757305 above its .0001 criterion; this is explicitly NOT called converged.
Parameter proximity and objective-change print-bound checks are separate
numerical evidence, not optimizer or full-model parity. See RUST-FITTING.md.

Latest suite: 11 Rust tests and 496 R expectations pass without test warnings
or skips. Final source-package check: 0 errors, 1 existing linked Rust runtime
termination-symbol warning, 0 notes. Logs: `.local/rust-fit-check-final.log`,
`.local/rust-fit-package-check-final.log`, `.local/halibut-rust-fit-final.log`.
The earlier documentation percent-macro warnings were corrected before this
final check. The Quarto report renders eight embedded figures and seven tables;
new fit plots were visually reviewed and image alt text, internal targets and
absence of remote assets were checked. Private case data stay outside Git.
No complete nonlinear/native 559-parameter halibut fit is represented.

## Catch-conditioned Pope milestone — 2026-11-27

- Installed-package `scripts/check.sh`: 12 Rust unit tests, 515 R expectations;
  zero failures, warnings or skips. Existing annual/recruitment examples pass.
- `pope_step()` executes the catch-conditioned transition in Rust; independent
  R arithmetic covers unclipped and capped fleets, aggregate caps, retained
  versus dead coefficients, plus group and crash penalties.
- Private original halibut catches/weights with pinned SS3: 56,592 comparisons
  pass within propagated printing bounds over 131 independent annual steps.
  Largest bound fraction 0.9776071; wrong-unit and swapped-sex controls fail.
  January states, recruitment and selection still come from SS3. No full
  native population fit is claimed. See HALIBUT-POPE.md.
- Actual halibut benchmarks separate the 114-coordinate conditional Rust fit
  from the full 559-coordinate SS3 fit. SS3's conditional run misses its
  gradient criterion; the full reference meets it. No full native speedup
  exists to report. Methods and recorded timings: BENCHMARK-HALIBUT.md and
  docs/benchmarks/halibut. No original private assessment inputs are committed.
- Final source-package check: 0 errors, 1 existing linked Rust std termination-
  symbol warning, 0 notes. Rendered HTML updated and final timing figure visually
  reviewed; nine embedded figures have descriptive alternative text.

## Integrated full halibut fit and reverse-mode AD — 2026-11-27

- Installed `scripts/check.sh`: **15 Rust tests and 571 R expectations** pass,
  with zero test failures/warnings/skips. New independent R arithmetic covers
  full population/selection/age/index predictions, plus-group/cohort timing,
  bounds, wrong lag/reference scaling, parameter/year maps and population fitting.
- Native reverse-mode AD and ordinary values instantiate the same equations.
  A separate unit check covers ADMB's robust-exponential value and derivative
  beyond +/-60. All 1,116 finest-step real-case directional comparisons pass,
  across 558 independent directions at original starts and the SS3 optimum.
  Coarser finite-difference truncation is retained and quantified, not hidden.
  No executable ADMB gradient comparison is claimed.
- Full native simultaneous fit from original starts: convergence 0, 261
  iterations, scaled projected gradient 8.744862e-7. Native objective
  -10.3383547682272 versus pinned SS3 -10.3383547682247, difference 2.5e-12.
  All 559 active entries agree within 1e-5, observed maximum 5.157240e-7.
  One main-deviation constraint leaves 558 independent physical coordinates.
- `scripts/halibut-full-fit.sh` passes through the installed API, with original
  input-byte/binary checks, a fresh full SS3 reference, native fitting,
  SS3 evaluation of the native optimum without reoptimization, then prediction,
  component, gradient and fitted-parameter checks. **325,752** common-point
  comparisons pass at six-significant-digit report precision across three
  points, including calculated January age 0 and processed observed/predicted
  two-sex age bins. Original assessment files remain unchanged.
- The native original-phase trial is explicitly nonconverged within its
  development budget; the successful native default is simultaneous. The
  default uses the same original starts but a different optimizer/stopping
  coordinate system from SS3. Experimental phasing is not substituted for a
  converged result.
- Full workflow timings are repeated separately with no intentional competing
  fitting/compilation/rendering; all nine benchmark fits converge under their
  stated criteria. See BENCHMARK-HALIBUT-FULL.md and frozen raw CSVs.
- Final source-package check: 0 errors, 1 existing Rust-standard-library
  termination-symbol warning, 0 notes. ADMB's BSD notice is retained with the
  numerical-convention provenance; no neighboring GPL source is copied or
  linked. Linux/Windows, other SS3 configurations, uncertainty and forecast
  management calculations remain unverified/unsupported.

## Visible full-fit review — 2026-11-27

- `fit_halibut()` now returns an explicit 559-row `estimates` table for this
  case, a 606-row table including the 47 fixed slots, and active/independent/
  fixed/movement counts. The native optimizer/model/AD code is unchanged.
- The installed native runner prints 559 estimated entries, 558 independent
  coordinates, 47 fixed slots and 555 entries changed by more than 1e-10.
  Four active future recruitment deviations remain at their zero penalty
  optimum. Native objective/convergence and 261 iterations remain unchanged.
- `scripts/show-halibut-fit.sh` executes the installed Rust fit and renders the
  private detailed HTML/CSV. Static validation counts 559 table data rows and
  559 CSV records. The rendered search script also passes four filter controls
  (one named parameter, four future recruitment entries, no match, and all
  559 rows) in the bundled Quarto JavaScript runtime. The report includes all starts/native/SS3 estimates, a
  searchable table, repeated timing baseline, source-size counts and actual
  Rust active-set/update excerpts. Parameter vectors remain ignored in `.local`.
- Project-local `.Rprofile` exposes `.local/library` to R started in this
  checkout, without changing global library installations. The profile is
  excluded from the built R package.
- Installed checks: 15 Rust tests and **579 R expectations**, zero failures,
  warnings or skips. Package check: 0 errors, 1 existing Rust-runtime-symbol
  warning, 0 notes. Benchmark timings are the recorded repeated baseline;
  visibility changes do not replace the native numerical implementation.

## Executed halibut Quarto vignette — 2026-11-27

- `sh scripts/halibut-vignette.sh` runs an installed native full fit from the
  original starts; convergence 0, 559 active entries, 558 independent coordinates
  and projected gradient below 1e-6. Visible Rust excerpts are extracted from
  source and paired with initialization, Beverton–Holt, selectivity, Pope catch,
  ageing, index, age-composition and reverse-chain-rule equations.
- All 606 parameter slots round-trip before SS3 to within 1e-13. Pinned binary
  checksum is checked. `-nohess -stopph 0` generates reports without refitting;
  SS3's rewritten parameters differ by at most 4.561e-11 due to print precision,
  and its objective agrees within 1e-7. The one active dummy reported by this
  fixed-point run is not a new 559-parameter SS3 fit.
- The global r4ss 1.44.0 cannot parse this release's reports. Official r4ss 1.56.0
  commit c5d7e20b484b91f3080eeb9d9cddc0127948b460 was installed into ignored
  `.local/r4ss-vignette-library`, with no global updates. Input preparation
  retains old-reader conventions; the vignette explicitly unloads that reader
  and switches to the local version for reports. A unified modern reader is
  still needed; current modern input reading is not claimed supported.
- r4ss import and `SS_plots(plot=c(3,11,17))` execute successfully. All 264
  annual spawning-output/recruitment comparisons pass six-significant-digit
  print bounds (maximum bound fractions 0.99736 and 0.99684). A one-year
  recruitment misalignment is rejected. The native and imported curves are
  plotted together; the report contains three embedded figures and equations.
- Generated HTML, RDS, SS3 reports and r4ss plot gallery remain in ignored
  `.local/reports`; the QMD and reproduction scripts are versioned. No native
  model, optimizer or package API changed in this documentation milestone.
- Post-documentation installed checks: 15 Rust tests and 579 R expectations,
  zero failures, warnings or skips. Final HTML validation confirms three embedded
  figures, seven labeled equations, Rust excerpts and the local plot-gallery link.

## Pacific cod conditional milestone — 2026-11-27

- The supplied Downloads/ebspcod inputs and executable are SHA256-pinned in
  pacific-cod-manifest.csv, staged privately and never run in Downloads.
  Reports identify v3.30.26.00 fast(opt), ADMB 13.2; its checksum differs from
  the earlier official binary. Full build provenance is not claimed.
- New installed public paths: hybrid_step(), composition_projection(), and
  fit_index_variance(). Hybrid solves annual multi-fleet shared Z with the
  original finite iteration count and smooth caps. Projection supports supplied
  state-to-bin kernels, zero observed bins, addtocomp and effective N/floor/lambda.
  Conditional survey fitting profiles bounded log q and additive log SD in Rust.
- Installed checks: 17 Rust tests and 612 R expectations, 0 failures/warnings/
  skips. New checks include continuous-catch root solutions, zero fishing/M,
  multiple fleet ordering/shared mortality, plus group, infeasible catch cap,
  sparse-bin analytic losses, sample-size floor/lambda, closed-form and independent
  R survey profiles, wrong-quadrature control, bounds and input rejection.
- `sh scripts/pacific-cod-test.sh` passes end to end. Three common-point states
  have 7,635 verified scalar comparisons: January/midyear numbers, F, catches,
  conditional spawning output, indices/component and end-year length bins/losses.
  Maximum scaled error is 1.436e-5 under stated rounded-input replay thresholds
  of 3e-5 (independent-year F: 1e-5). This is not output-only print-bound parity.
- The original 178-entry SS3 full fit converges, objective 266.520460838583,
  maximum ADMB gradient 4.62389e-5. The matched native/SS3 conditional two-entry
  fit differs by at most 1.294e-7. Fixed recdev phases disable SS3 bias correction;
  the comparator uses its own matching population. Soft bounds are disabled
  only in that conditional comparator. No native 178-entry objective/fit exists.
- The native replay still uses SS3 initial numbers, annual recruitment and
  year-specific biology/selection. The length test uses a supplied historical
  end-year ALK. Forecast/benchmark-free fixed-point reports avoid live terminal
  ALK/fecundity mutations. Unconditioned age diagnostics (325 bins per state)
  remain excluded: exact length conditioning is pending. Five mismatch controls
  detect wrong F tuning, year alignment, omitted plus survivors, constant F
  and reuse of the wrong recruitment-bias population in the conditional fit.
- Three repeated benchmark batches cover the full original SS3 fit, fixed-point
  reporting, matched conditional fitting and resident Rust kernels. Native
  kernels exclude preparation; these distinct workloads do not establish a
  full-fit language-speed ratio. Raw timings/environment are committed.
- The QMD executes the installed native paths and has four embedded figures,
  five labeled equations, source-extracted Rust chunks and comparison tables.
  `pacific-cod-r4ss.R` exports the native conditional optimum for fixed-point SS3
  reporting and imports 67 time-series rows with local r4ss 1.56.0. Reports are
  SS3-generated; this does not establish native growth or forecasts.
- Package check: 0 errors, 1 pre-existing linked-Rust-runtime termination-symbol
  warning, 0 notes. All three new help topics are in _pkgdown.yml. The broader
  pkgdown metadata check still stops at the pre-existing missing site `url`;
  no published documentation site is configured. `air` is not installed, so
  its formatting command was unavailable; no system tool was installed.
- Original inputs, full reports, generated HTML and RDS remain ignored in
  `.local`. See PACIFIC-COD.md/ROADMAP.md for native Richards/cohort growth,
  time-varying selection, initialization, complete likelihood and AD/full-fit
  milestones still required for a standalone cod assessment.
- The installed-entry-point regression caught a missing Makevars dependency for
  the new module. Configure now enumerates every flat Rust source module into portable explicit
  Makevars prerequisites (without a GNU wildcard extension); the final check log confirms a release rebuild
  and the native beginning-of-year spawning-output check passes.

Final checkpoint validation: `sh scripts/pacific-cod-test.sh` completed with the
new standalone objective checks enabled. The updated r4ss bridge imported 67 rows;
the embedded-resource Quarto HTML rendered and both plots were visually inspected.
`sh scripts/package-check.sh` completed with zero errors, zero notes and the
existing single compiled-code warning for Rust runtime `_exit`/`abort` symbols.
`git diff --check` passed. The optional air/rustfmt formatting tools are absent;
no system tooling was installed. All six new public topics are indexed in
`_pkgdown.yml`; the pre-existing missing pkgdown site URL remains unchanged.
