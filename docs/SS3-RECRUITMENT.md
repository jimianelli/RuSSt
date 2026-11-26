# Recruitment deviations, reverse sensitivities and larger shared fit

This increment implements a larger annual assessment slice in native Rust:
100 years, 41 ages including the plus group, Beverton-Holt recruitment,
spawning-year log deviations, bias weights and a recruitment penalty. A joint
fit estimates R0, q and 100 deviations constrained to sum zero, giving 101
independent coordinates. This is still one fleet/index/sex/area/annual season,
fixed biology/F, complete positive catch/index observations and no forecasts.
It is not a complete SS3 conversion or an assessment-ready package.

## Source conventions and explicit limits

Reference remains official SS3 v3.30.26 at commit
25bab0242fe1ac044db2bd7eb08f7f3613016ad9, ADMB 13.2; source and binary license/hash
provenance is in UPSTREAM.md and SS3-BH.md. No implementation source is copied.
The fixed inputs derive from the committed `ss3-bh` inputs, with years extended
to 2000:2099, F equal to half the repeating ten-year pattern, and fixed sigmaR=.6.
All units, age selectivity/weights/maturity, midyear spawning/index timing,
January settlement, unfished initialization, timed B0 and .1 spawning offset
retain the bounded BH conventions. New source checks at that pinned tag:

* `SS_recruit.tpl:179–211`, `apply_recdev`: expected arithmetic recruitment is
  adjusted by exp(-biasadj[y]*sigmaR^2/2), then exp(recdev[y]) for mode 1.
* `SS_popdyn.tpl:8–62`, `setup_recdevs`: read deviations can activate prescribed
  bias weights even with their estimation phase fixed; the SD offset is the sum
  of actual bias weights when sd_offset=1.
* `SS_objfunc.tpl:757–778`: with do_recdev=1, no autocorrelation and lambda=1,
  recruitment loss is sum(dev^2)/(2*sigmaR^2) + sum(bias)*log(sigmaR).
  The SD term is not automatically number-of-years times log(sigmaR).
* `SS_readcontrol_330.tpl:2573–2617` defines the prescribed bias ramp. Here it
  rises from zero in 2000 to .8 in 2010, stays .8 through 2089 and declines to
  zero in 2099. RuSSt accepts the explicit per-year weights, not SS3 control
  files or automatic ramp options.
* `SS_prelim.tpl:908–914` centers the mode-1 devvector. The Rust simulation
  applies supplied deviations unchanged. `fit_recruitment()` imposes sum zero
  using a normalized Helmert basis, independently of ADMB's parameter mapping.

Deviations/bias are indexed by spawning year y and affect January y+1, not
January y. Initial January 2000 recruitment remains R0; no early deviations
alter the initial age distribution. `recruitment_expected` is the pre-adjustment
mean; `recruitment_produced` includes bias and deviations; `recruitment` is
actual January entry, including the extra next-year population.

Default constant/deterministic BH behavior and two catch/index components stay
compatible when deviations are absent. With deviations enabled a recruitment
component is added. Its possibly negative value for sigmaR<1 is legitimate:
parameter-independent constants are omitted as in the pinned source. This
recruitment convention is unchanged by the observation likelihood selector.
SigmaR, steepness, bias weights, biology and F remain fixed. AR1, early/forecast
or cycle deviations, regime effects, alternative SR functions, automatic bias
estimation, general lambda configuration, random-effect integration, standard
errors and SS3 parsing remain unsupported. Missing/zero observations are still
unsupported. No special handling of these options is silently substituted.

## Executed fixed replay

`inst/extdata/ss3-recruitment` includes five inputs, deviation/bias table,
9,001 frozen report values and a high-precision objective header. Input hashes
are in `ss3-recruitment-sha256.txt`. Each of 100 years compares all 41 true
start-of-year numbers and catch-at-age removals, catch/index/spawning biomass,
January recruitment, pre-adjustment and realized production, and both
observation losses. Also checks the recruitment penalty. All values agree
within individual six-significant-digit report bounds (half a last printed unit
plus small floating-point slack). Total objective 2173.36066731668 differs by
-1.82e-12. Spawning varies from about 11447 to 1400 biomass units.
The final January 2100 entry is checked against the independent R oracle,
not labeled as executable 2100 evidence. SS3's forecast-disabled warning and
reduced-output note are expected.

Independent vectorized R implements the BH alpha/beta formulation, survival,
Baranov catch and separate multiplicative bias/deviation factors. Wrong-year
shift, omitted bias adjustment and number-of-years SD offset controls detect
mismatches. Zero deviations/zero bias reproduce disabled dynamics/objective
exactly; disabled output components retain their two-element structure.

## Reverse sensitivities and estimation

`recruitment_gradient()` calls a registered native Rust reverse recursion.
Catch/index likelihood scores enter each year's numbers; adjoints propagate
through survival/plus-group ageing and subsequent recruitment. R0 derivatives
include both initial equilibrium numbers and R0's contribution to timed B0.
The q derivative includes the biomass epsilon, and deviation derivatives
include their quadratic penalty. Complexity is proportional to years times
ages, rather than one simulation per fitted coordinate.

All 102 unconstrained partials are checked at two parameter pairs, in both
observation modes, against centered differences of the native objective and
an independent R objective. A sigma/penalty hand check, terminal deviation
check, steepness=1 and nonzero index epsilon exercise limiting behavior.
These are analytic/numerical checks, not SS3 gradient parity. The existing
`annual_gradient()` retains its explicit constant-recruitment-only guard.

`fit_recruitment()` uses native gradients, R BFGS and 99 orthonormal sum-zero
coordinates for the 100 deviations, plus log-R0/log-q. Fixed effects are jointly
optimized with a quadratic penalty; no random effects are integrated out.
Initial deviations are centered. Deviations/log-parameters have no box bounds;
unrepresentable trial states return infinite objective for backtracking.
Default fnscale is the number of years, to keep initial BFGS steps practical;
returned objective remains unscaled. SS3's bounds remain inactive at the
compared optimum. `gradient="finite_difference"` is a diagnostic using the
same model/basis/BFGS. `fit_annual()` still fits only its original two parameters,
with any supplied annual deviations fixed.

The second committed fixture, `ss3-recruitment-fit`, uses deterministic
sin/cos log-scale catch/index perturbations of the independent R reference.
They supply nonzero residuals without RNG version dependence. No claim is made
that these are independent random draws or that penalized estimates recover
the generating deviations exactly. Both engines start at log-R0=6.5, log-q=-.5
and zero deviations. SS3 declares 102 parameters in its constrained devvector
mapping; RuSSt has 101 independent basis coordinates. All biology, F, sigmaR,
steepness and bias weights stay fixed; no Hessian/uncertainty run is requested.

SS3's objective is -150.970549175279, max reported gradient 8.33e-5 at its
configured 1e-4 criterion. RuSSt's objective differs by 1.55e-10; log-R0/q
differ by less than 8e-9 and deviations by at most 4.31e-6. Shared estimate
tolerance is 1e-5, objective 1e-8. Native projected gradient is below 1e-4;
two native starting parameter pairs reach the same solution. This supports a
local solution, not global uniqueness or general model parity. Late young-cohort
deviations are weakly informed by observations and depend on the fixed penalty
and sum constraint; this is not observation-only identification. Fitted R0 is
1198.20565 and q .3677828. The 505-row frozen comparison includes all estimates,
fitted objective and 400 predictions/observation losses plus recruitment loss
and total objective evaluated at a common unrounded SS3 parameter point.
Common-point report values meet their own print bounds. No tolerances are
relaxed to hide optimizer/report differences.

SS3 warns that prescribed bias adjustment exceeds twice its empirical
RMSE/sigmaR ratio; this is expected for this low-noise synthetic example with
fixed .6 sigmaR and .8 bias plateau. We deliberately retain the shared fixed
weights rather than estimating them separately. The other warning disables
forecasts; an informational note concerns reduced output.

## Reproduce through installed R

```sh
sh scripts/check.sh
sh scripts/ss3-recruitment.sh
sh scripts/ss3-recruitment-fit.sh
R_LIBS="$PWD/.local/library" Rscript inst/examples/recruitment.R
```

The example is also installed: after loading RuSSt in R,
`source(system.file("examples", "recruitment.R", package="RuSSt"))` builds the
explicit data list and performs the 101-coordinate fit. Builders reconstruct
inputs; replay never silently records new expectations. `--record` explicitly
updates reference CSVs only after comparisons pass. Raw outputs stay isolated
under `.local/ss3`. Runners verify binary and input hashes and completion markers.

See [BENCHMARK-RECRUITMENT.md](BENCHMARK-RECRUITMENT.md) for timing evidence.
Next model priorities are separate fleet/survey selectivity and timing, then
multiple fishing fleets with combined Z and fleet-specific Baranov removals,
followed by integrating age observations into the annual estimation objective.
Each needs its own fixed-parameter fixture before broader estimation. Full SS3
biology/growth, lengths, seasons/sexes/areas, reference points and forecasts
remain subsequent work.
