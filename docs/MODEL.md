# Annual model contract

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

Units: numbers of fish, individual weight in any consistent mass unit, annual
instantaneous mortality. Ages 0,...,A-1, last age a plus group (A >= 2).
One stock, one fleet, one index; a single sex/aggregate population. Biology,
selectivity s[a], M > 0 and nonnegative annual apical F[y] are fixed.
Recruitment R > 0 is constant by default and q > 0 is index catchability.
Optional deterministic Beverton-Holt uses unfished R0, fixed steepness, timed
B0 and one-year January settlement lag; see SS3-BH.md for its bounded contract.

Initialization: N[0,a] = R exp(-M a), with oldest divided by 1-exp(-M).
Annual Z[y,a] = M + F[y] s[a]. Baranov catch numbers are
N[y,a] F[y] s[a] / Z[y,a] * (1-exp(-Z[y,a])). Biomass catch sums catch
numbers times weight. Survivors exp(-Z) age forward; both incoming survivors
and oldest survivors enter the plus group. Recruitment enters age 0 each year.
The returned numbers matrix includes the population after the final year,
after ageing and new recruitment. `end_numbers` instead contains each year's
same-age survivors before ageing/recruitment; `fishing_mortality` and
`total_mortality` expose the F-at-age and Z-at-age computed in Rust.

Survey defaults to the spawning fraction t and fishing selectivity s. Optional
index_timing and index_selectivity now separate these fixed inputs; the survey
uses its own fraction and age selection, while Z uses fishing selectivity.
Index = q * (sum(N exp(-index_timing Z) weight index_selectivity) + index_epsilon); the optional
nonnegative index_epsilon defaults to zero. SS3 lognormal survey fixtures
explicitly use 1e-6 to match its stabilizer. Spawning biomass =
sum(N exp(-t Z) weight maturity). See SS3-SURVEY.md for the independent timing/selectivity fixture. Small mortality differences use expm1
for numerical stability.

The native Rust objective sums 0.5 * (log(observed/predicted)/log_sd)^2
separately for positive catch biomass and index observations. Lognormal median
convention, no bias adjustment; SD fixed; parameter-independent likelihood
constants omitted. No missing/zero observations yet. Zero fishing is tested
at Rust dynamics level; the current complete-data R likelihood requires
positive catch predictions. R validates lengths/bounds, uses a registered .C
routine and performs no population or objective calculations. Rust owns those
calculations; R stats::optim supplies finite-difference optimization.

Identifiability: every predicted catch is R times a fixed coefficient, while
with default zero epsilon every index is R*q times a fixed coefficient.
With nonzero epsilon it is q*(R*coefficient+epsilon); catch still anchors R
and the index identifies q. The exact log-linear verification fixture uses
zero epsilon. Catch data anchor R; the index
then identifies q. Estimating R, q and an unknown catch scaling simultaneously
would break this property. The perturbed-data test uses the independent
closed-form log-linear optimum and positive Hessian as checks.

Optional `likelihood="ss3"` selects softened positive retained-catch loss and
lognormal index terms including log SD, with multipliers/lambdas fixed at one.
The default above is unchanged. Per-year `catch_nll` and `index_nll` accompany
totals. Standalone `observation_nll` and `multinomial_nll` call native Rust
kernels; the latter accepts only preprocessed, positive normalized bins and
adjusted N. See SS3-LIKELIHOOD.md for source conventions and exact evidence.
The separate `age_composition()` entry point now applies a supplied error
matrix, explicit bin accumulation, proportion constants, adjusted N/floor and
positive lambda in Rust. Its scope is documented in SS3-AGE-PIPELINE.md;
zero observed bins and automatic tail compression remain unsupported. This
bounded pipeline does not constitute a general age observation model; the default annual objective still contains only catch and index.

Not implemented in `annual_model()`: general SS3 parsers, lengths/growth, multiple sexes/areas/seasons,
other SR feedback/timing, integrated random recruitment effects, catch-conditioned F,
general composition observation pipelines, priors, automatic differentiation, random effects, uncertainty,
reference points or forecasts. This prototype is not ready for assessments.

`annual_gradient()` provides analytic log-R/log-q derivatives of the annual
catch/index objective for fixed biology/F. It rejects Beverton-Holt. It does not include age likelihoods,
scientific parameter derivatives or executable SS3 gradient validation. It
leaves the existing optimizer unchanged; see GRADIENT.md.

Optional supplied `recruitment_deviations`, `recruitment_bias` and fixed positive
`sigma_R` now extend the BH slice. Production is multiplied by
exp(dev[y]-bias[y]*sigma_R^2/2) before January y+1 settlement. The recruitment
penalty is sum(dev^2)/(2*sigma_R^2)+sum(bias)*log(sigma_R), lambda one and
no autocorrelation. Initial equilibrium is unchanged. The simulation applies
supplied deviations without centering; `fit_recruitment()` uses a zero-sum
basis and native reverse derivatives for joint penalized fitting. See
SS3-RECRUITMENT.md for exact supported inputs, source conventions, executable
checks and estimation limits. This does not implement random-effect integration.

A separate `fleet_step()` entry point accepts an explicit group-by-age state,
M by group/age and rates by group/age/fleet. It supports continuous Baranov
fishing and Pope midyear dead harvest fractions, imposed next-January recruits
and the plus group. It does not alter the single-fleet annual-model contract
or solve rates/recruitment/likelihoods. See PACIFIC-HALIBUT.md for the real-input
case and its explicit remaining requirements.

`index_scale()`/`fit_index_scale()` provide a separate conditional grouped-q
estimation kernel with fixed pre-q predictions, positive lognormal index
observations and explicit group weights/bounds. They do not estimate the
population that generated those coefficients. The real halibut two-q test
uses original SS3 starts and a separately frozen population; see
HALIBUT-ESTIMATION.md. The separate integrated halibut full fit is described below.

`fit_log_indices()` now provides a fully Rust bounded quadratic optimizer for
fixed-prediction log-linear indices and normal priors. `fit_index_scale()`
routes through it; existing population-fitting routines still use their R
optimizers. The 114-parameter halibut conditional Q example includes cumulative
blocks/priors but does not estimate its population. See RUST-FITTING.md.

## Integrated 2019 halibut path

`read_halibut()` prepares the supported original input configuration.
`halibut_objective()` evaluates native two-sex January initialization and
spawning/recruitment, annual selection/blocks, Pope fishing, index/age
observations and priors. `halibut_gradient()` instantiates those same equations
with a reverse-mode scalar. `fit_halibut()` jointly fits all 559 active entries
from original starts with native AD and a native bounded optimizer; one
main-recruitment zero-sum constraint leaves 558 independent coordinates.
The default single-fleet APIs remain unchanged. See HALIBUT-FULL-FIT.md for
source conventions, common-point/fit evidence and unsupported options.

## Generalized conditional kernels for Pacific cod

`hybrid_step()` adds dimension-independent annual multi-group/multi-fleet
continuous fishing mortality tuned from retained catches. It implements method-3
initialization, a fixed iteration count, shared Z, retained/dead distinctions,
smooth F caps, Baranov removals and the plus group. It accepts supplied biology,
selection and recruitment. Fixed/tuned mixed fleets, catch multipliers and
seasonal integration are unsupported. `composition_projection()` projects
supplied abundance through a state-by-bin kernel and supports raw zero observed
bins, explicit add-to constants and adjusted N/floors/lambda; it does not generate
growth kernels or compress tails. `fit_index_variance()` profiles two conditional
survey parameters in Rust with additive log SD (SS3 convention), not a general
population optimizer. Existing annual/halibut defaults are unchanged.

The Pacific cod worked example is a conditional 50-year replay and matched
conditional two-parameter fit, not the complete 178-entry original model.
See [PACIFIC-COD.md](PACIFIC-COD.md) and the executed QMD for the precise
SS3-supplied inputs and the remaining native growth/initialization/likelihood work.
