# Pacific halibut: configured local component regression

The older model on Jim's laptop is now an executable RuSSt external test.
It is **IPHC's 2019 coastwide-long assessment**, with original data covering
1888–2019, two sexes, five catch fleets and one survey, one area/annual season,
ages 0:30 with a plus group, January spawning and empirical time-varying weights.
Original archived output identifies SS3 **3.30.14.05 / ADMB 12.0**.

Jim confirmed permission and instructed RuSSt to handle this local set. The
inputs stay private under ignored `.local/`; this checkpoint does not assert
redistribution rights or put the input data into the R package. Originals on
OneDrive are never edited. The earlier 2025 public-PDF search is superseded for
this regression; the URL catalogue remains as provenance for that search.

## Location and reproducible configuration

Source folder:

`/Users/jim/Library/CloudStorage/OneDrive-Personal/ABM/IPHC Stock Assessments Dec 2019/coastwide long`

Nine original files are copied with byte-for-byte verification to
`.local/external/iphc-2019-cw-long/original/`:
`starter.ss`, `halibut.dat`, `halibut.ctl`, `forecast.ss`, `wtatage.ss`, `ss.par`,
`Report.sso`, `control.ss_new`, and `data.ss_new`. A private `manifest.json`
records source paths, sizes and SHA256 hashes. Re-staging rejects a changed
source rather than silently overwriting the pinned original copy. No old
executables are run or copied.

`profile-halibut.R` reads the actual data and control files with installed
r4ss 1.44.0 and verifies the expected dimensions and method. It writes private
`configuration.csv` and `fleets.csv`. The five catch fleets are Commercial,
Discards, Non_directed_discards, Recreational and Subsistence; the sixth fleet
is Survey. Catch biomass units in the input are thousands of pounds, not
metric tonnes. The numerical replay below compares abundance/removal numbers,
not biomass; it does not assume an undocumented weight-unit conversion.

From the repository root, after installation:

```sh
sh scripts/check.sh
sh scripts/halibut-test.sh
# Optional source-folder override for another copy of this same model:
sh scripts/halibut-test.sh --source '/path/to/coastwide long'
```

The external test requires the private source folder, the installed RuSSt and
r4ss packages, Python3, and the existing pinned SS3 executable. It installs or
downloads nothing. It is not a default package-test skip masquerading as halibut
coverage: the explicit runner must successfully stage, profile, execute and
compare the model. Synthetic two-group/multi-fleet tests run in the normal
package suite, including an agreement check with the prior one-fleet model.

## Successful official executable run

The five actual input files are copied to a separate `run-v3.30.26/` directory.
The original starter selects control-file initial values, not `ss.par`. The
pinned official SS3 v3.30.26 executable is run with `-nohess -stopph 0`, without
changing a scientific input. Old Report.sso is removed and completion/version
markers are mandatory. The binary hash is checked against the existing
ss3-binary-sha256.txt manifest.

This succeeded, objective **61152.164802** at the supplied initial values.
It is **not** an optimized 2019 assessment reproduction or a claim that version
3.30.26 matches the archived 3.30.14 fitted result. The scientific reference for
this component regression is the new, pinned-executable fixed-input run.
Forecasts/benchmarks in the copied source remain enabled; no claim is made
that Rust reproduces them.

Seven warnings are preserved in the private run: deprecated ALK tolerance
adjustment, legacy HCR-anchor default adjustment, depletion/HCR-anchor basis
mismatch, blocks ending in endyr, legacy treatment of time-varying biology in
benchmarks, and main/early recruitment-bias diagnostics. The note concerns
forecast-year specifications. These are not suppressed or represented as
proof of full cross-version assessment equivalence.

## Native configuration added for this model

The control file uses **F_Method=1 (Pope's approximation)**. Treating its fleet
rates as instantaneous Baranov F would be wrong. New installed R entry point
`fleet_step(numbers, natural_mortality, fishing_rates, recruitment, method)`
calls a native Rust implementation supporting:

* Arbitrary group-by-age initial state (the case uses two sexes), separate
  mortality per sex/age, multiple fleets and an explicit plus group.
* `method="pope"`: rates are dead midyear harvest fractions H. Catch is
  N*exp(-M/2)*H by fleet; survivors are N*exp(-M)*(1-sum(H)); effective annual
  Z is M-log(1-sum(H)). Recruitment per sex is supplied for next January.
* `method="baranov"`: rates are dead instantaneous F, total Z=M+sum(F),
  fleet-specific Baranov catch, continuous survival and the same ageing.

No movement/sex change, catch-conditioned rate solution, recruitment prediction,
retention fitting, growth fitting, harvest cap/crash penalty, spawning or
likelihood is hidden in this entry point. Pope total harvest must be <1.
Existing `annual_model()`/fitting defaults and analytic scope are unchanged.
The shared-library registration and Cargo source dependencies include the new
Rust module, so edits trigger rebuilding.

Pinned source conventions at commit
25bab0242fe1ac044db2bd7eb08f7f3613016ad9:
`SS_popdyn.tpl:1315–1408` calculates Pope catches from natural-mortality midyear
numbers, subtracts dead removals and converts survival to effective Z.
`SS_write_report.tpl:3312–3353` shows that F_AT_AGE is encounter selection, not
necessarily dead mortality. We therefore take the explicitly labeled **Fdead**
rows from AGE_SELEX. Neither rates nor catches are inferred from the expected
catch values. All summed harvest-fraction upper bounds stay below .8-1e-6,
so the source's .8 harvest cap/posfun is inactive in this comparison.

## Actual numerical regression

The native state is initialized once from the new SS3 run's actual 1888
start numbers, not virgin equilibrium. It then advances **131 chained annual
transitions, 1888–2018**, ending with January 2019 numbers. Each year imports
sex/age-specific M, five fleet Fdead vectors, and next-January recruits from
that run. The native state is not reset to SS3 numbers every year.

**56,592 comparisons pass**, comprising each year's 310 sex/age/fleet dead
removals, 62 effective Z values, and 60 next-start values for ages 1:30.
Supplied age-0 recruits are deliberately excluded from parity counts. The
2019 fishing year and forecast trajectories are not included. Separate
vectorized R calculations also agree with each Rust transition.

All reference inputs/outputs are printed to six significant digits. Bounds
therefore propagate the individual half-last-digit uncertainty of initial N,
annual M/H and supplied recruits through the full chain, using monotonic
lower/upper formulas, then add the expected output's print bound. Comparing
against output rounding alone would ignore rounded inputs; no arbitrary
relative tolerance replaces this propagation. The largest fraction of the
propagated bound used is **0.891214**. The comparison CSV preserves per-year,
per-component counts, maximum errors, bound fractions and failures.

Five negative controls fail the same catch bounds as intended: using Baranov
instead of Pope, omitting a fleet, swapping sexes, multiplying abundance units
by 1000, and shifting age labels. These use the 2018 transition and the actual
five-fleet input, not a fabricated halibut-like population.

Outputs are private: `component-comparison.csv`, `negative-controls.csv`,
configuration/fleet tables, source manifest and complete SS3 outputs beneath
`.local/external/iphc-2019-cw-long/`.

## What remains before a full native halibut assessment

This is a real-input population/removal regression, **not a native full model
fit or objective comparison**. SS3 still provides time-varying biology,
selectivity, solved fleet rates and recruitment. Rust does not yet reproduce
January spawning/BH initialization, early deviations, sex-specific biological
parameterizations, catch-conditioned rate solving and caps, survey likelihoods,
age compositions, priors, optimization or uncertainty for this case. Retention
and discard mortality are represented only by supplied dead-rate vectors;
retained biomass/encounters/live releases are not independently predicted.

Next implementation priorities are Pope rate solving from retained catch and
vulnerable biomass, retained/dead fleet distinctions and empirical weight
handling, followed by sex-specific January spawning/recruitment and the actual
observation components. Each should add fixed-parameter checks before a full
fit is claimed. The input profile deliberately records `full_native_fit=0`.

## Estimation extension

A matching-start **conditional native catchability fit** is now implemented,
with the complete 559-parameter SS3 fit kept as a separate reference. See
HALIBUT-ESTIMATION.md for exact starts, phase controls, print-precision limits
and the missing full-native-estimation components. Run
`sh scripts/halibut-estimation.sh`. The full-native-fit capability stays zero.
