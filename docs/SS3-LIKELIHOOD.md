# Fixed-parameter likelihood checks

These are limited component checks against the official SS3 v3.30.26 executable,
source commit `25bab0242fe1ac044db2bd7eb08f7f3613016ad9`. They do not establish a
general SS3 likelihood, estimation or composition-preprocessing implementation.

## Run and API

```sh
./scripts/check.sh
./scripts/ss3-tenyear.sh  # dynamics plus catch/index likelihood comparisons
./scripts/ss3-age.sh      # separate narrow age fixture
```

All model predictions and likelihood totals execute in native Rust through the
installed R package. The original `annual_model(parameters, data)` default is
unchanged ordinary lognormal. Explicit `likelihood="ss3"` selects the limited
catch/index conventions below. Both modes expose `catch_nll` and `index_nll`
vectors as well as component totals. `fit_annual()` continues to use defaults.
`index_epsilon` remains explicit and defaults to zero: the executable fixtures
set 1e-6 to match the SS3 lognormal predicted-index stabilizer.

`observation_nll()` exposes the same Rust scalar/vector kernels for inspection.
`multinomial_nll()` is a native offset-multinomial kernel for already normalized,
strictly positive bins with an externally supplied adjusted sample size.
It deliberately does not implement the general SS3 bin/age-error pipeline.

## Positive retained catch

For positive observation O, positive predicted retained catch P, log SE s,
catch multiplier 1 and lambda 1, SS3 uses

`0.5 * ((log(1.1*O) - log(P + 0.1*O)) / s)^2`.

This is not ordinary lognormal error. The opt-in kernel matches this equation;
zero/missing/negative catches, Pope F, discard distinctions, nonunit catch
multipliers and nonunit lambda are outside its supported scope.

Confirmed in [SS_objfunc.tpl, Fit to catch](https://github.com/nmfs-ost/ss3-source-code/blob/25bab0242fe1ac044db2bd7eb08f7f3613016ad9/SS_objfunc.tpl#L712).
This source snapshot places the softened formula at line 727; the equation,
rather than an unverified line-number assumption, is the comparison contract.

## Lognormal index

The supported case is error type 0, fixed q, no floating/power/offset q, no
extra error, no bias correction, no super-periods, lambda 1 and `sd_offset=1`:

`0.5 * ((log(O) - log(P)) / s)^2 + log(s)`.

P already includes q times (selected biomass + 1e-6). Negative terms are valid
because log(s) can be negative. We compare the `Like+log(s)` column, not the
`Like` column that omits this term. Confirmed in
[SS_objfunc.tpl, survey likelihood](https://github.com/nmfs-ost/ss3-source-code/blob/25bab0242fe1ac044db2bd7eb08f7f3613016ad9/SS_objfunc.tpl#L119).

## Executable catch/index evidence

The ten-year fixture actually runs eleven years, 2000:2010, so that 2010 can
supply the next-start population for the ten-year dynamics replay. All eleven
actual years contribute likelihood. Its catch and index SDs are both .2;
observations are positive 1000. Only catch/index likelihoods are enabled; other
objective components and scientific parameter estimation are off.

The comparator extracts eleven catch terms, eleven index terms, their two
component totals and the total objective: **25 comparisons**, all within the
existing per-value six-significant-digit print bounds. Maximum bound fraction
is .973550. The inputs are pinned in ss3-tenyear-sha256.txt. Raw per-year
likelihoods are already in that fixture's reference-report.txt; summary output
and extracted values are preserved alongside it. Full discrepancy values are
in ss3-likelihood-difference.csv; normal replay does not update references.

| Component | Native value | SS3 printed value | Absolute difference |
|---|---:|---:|---:|
| Catch | 56.3225350272 | 56.3225 | 3.50272e-5 |
| Index | 70.8922013097 | 70.8922 | 1.30970e-6 |
| Objective, these two components only | 127.214736337 | 127.215 | 2.63663e-4 |

Using the ordinary lognormal convention instead fails more than 20 of the 22
per-observation checks. No optimization is used to make likelihoods agree.

## Age multinomial: offset and preprocessing

SS3 first adjusts sample sizes and constructs an observed-data offset. It then
combines sexes, applies bin/tail transforms and configured added constants,
renormalizes predictions, and evaluates the chosen composition error model.
For positive transformed bins with multinomial error and unit likelihood weight,
that reduces to `N * sum(o * log(o/p))`, not `-N * sum(o * log(p))`.

Source conventions verified directly:

- [SS_prelim.tpl](https://github.com/nmfs-ost/ss3-source-code/blob/25bab0242fe1ac044db2bd7eb08f7f3613016ad9/SS_prelim.tpl#L513) multiplies N by the variance-adjustment factor, enforces minimum N and calculates the observed-data offset.
- [SS_objfunc.tpl](https://github.com/nmfs-ost/ss3-source-code/blob/25bab0242fe1ac044db2bd7eb08f7f3613016ad9/SS_objfunc.tpl#L406) starts age likelihood at minus that offset, performs expected-bin transformations/normalizations, and adds the composition contribution.
- [SS_miscfxn.tpl](https://github.com/nmfs-ost/ss3-source-code/blob/25bab0242fe1ac044db2bd7eb08f7f3613016ad9/SS_miscfxn.tpl#L108) supplies the multinomial cross-entropy part; the offset is external to that function.

The separate committed `ss3-age` fixture adds one year-2000 fishery marginal
composition to the ten-year fixture. Data bins 2 and 3 accumulate the lower and
upper tails, respectively; model ages remain 0:40. Age-error means are age+.5,
SD .001, effectively identity at integer-bin boundaries. Observed proportions
are (.6,.4). Tail threshold, forced compression, added bin constants and sample-
size multipliers are zero/disabled; adjusted N is 100 and lambda is 1. The
reported `effN=.337859` is a fit diagnostic, **not** the N used in the likelihood;
`Nsamp_adj=100` is the relevant adjusted sample size.

Native catch-at-age is aggregated explicitly into ages <=2 versus >=3, then
normalized. This is a fixture adapter in R, not a general Rust age-observation
pipeline. SS3's CompReport.sso reports predicted bins (.0951626,.904837), and
the native offset kernel gives **77.8289409617**, versus printed SS3 **77.8289**
(difference 4.09617e-5, within a 5e-5 last-place half-unit bound). Observed bins,
expected bins, per-bin offset contributions and total all agree at output
precision. The per-bin contribution diagnostic is independently calculated in
R; the total under test is computed by the native Rust kernel. Negative
controls detect omitted data offset, reversed predictions and wrong sample size.

Replay preserves five inputs, checksums, raw FIT_AGE_COMPS/Composition_Database
excerpts and extracted references. `scripts/build-ss3-age.R` deterministically
recreates inputs from the committed ten-year baseline. Three SS3 warnings are
expected: two zero-addtocomp warnings (both fleets configured, only one has age
data) and the disabled-forecast warning. Strictly positive transformed bins
make zero addtocomp safe for this specific fixture; it is not a recommendation
for general assessments.

## Analytic checks are separate evidence

The supplied hand cases are tested through native R entry points and in Rust:

- O=100, P=80, log SE=.2: softened catch 0.5033591002157931; ordinary lognormal
  0.622413056163967.
- o=(.6,.4), p=(.5,.5), N=100: offset multinomial 2.0135513550688864.

Neither hand result is described as output from an SS3 executable run. The
actual executable age example has different predicted proportions, as above.

## Limits and next fixtures

No claims for zero bins, nontrivial age error, Dirichlet errors, sex combination,
super-periods, added bin constants, arbitrary tail compression, nonunit lambdas,
catch multipliers, alternative index errors, estimated SDs/q, or gradient parity.
Next add fixtures one transformation at a time, including nonunit adjusted N
and weights, before a general age-data API. Retain hand checks, independent R
checks, negative controls and the distinction between report-precision agreement
and machine-precision equivalence.
