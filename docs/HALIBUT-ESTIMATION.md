# Same-start estimation: conditional native fit and full SS3 reference

Historical component milestone: the integrated native full fit now supersedes
the remaining-work statements below. See [HALIBUT-FULL-FIT.md](HALIBUT-FULL-FIT.md).

This increment adds **real estimation in Rust for a bounded conditional index
model**, using the same selected starting parameters as the halibut SS3 input.
It does **not** implement the full 559-parameter native halibut assessment.
That distinction is recorded in the report and results rather than hidden by
calling the SS3 optimizer from the Rust fit.

## Original starts and full reference

Source is the private, authorized IPHC 2019 coastwide-long model described in
PACIFIC-HALIBUT.md. Original starter option 0 takes starts from `halibut.ctl`,
not the archived `ss.par` or an SS3 optimized output. The supplied log-R0 start
is 10.96, female/male M starts are .16/.11, and commercial/survey log-q starts
are **-7.5/-7.5**. No scientific start is replaced by an SS3 fitted value.

A separate full official SS3 v3.30.26 run uses byte-identical copies of all
five original inputs and `-nohess`. It estimates **559 parameters**, finishing
at objective **-10.3383547682247** with reported maximum gradient **7.40e-5**,
within the configured 1e-4 criterion. The input-control initial objective is
61152.1648017388. No Hessian/uncertainty run is included. The five existing
version/HCR/block/time-varying-biology warnings and forecast note are retained.
The corresponding integrated native full fit and speed comparison are now
verified separately in HALIBUT-FULL-FIT.md and BENCHMARK-HALIBUT-FULL.md.

## Conditional scientific parameterization

Only the two base log-q parameters are estimated in the native comparison.
All time-varying Q deltas, selectivity, mortality, recruitment, biology, priors
and other settings remain at their original starting values. All Q deltas
start at zero. There are 146 positive annual commercial/survey observations,
with the original log SDs, lognormal error type 0 and no configured lambda
changes (weights one). All report Use flags are one and no superperiod rows
are active. Q-base prior types are zero. The fixed population/selection means
are imported from the initial SS3 report; they do not change when only q
changes. The native fit therefore need not rerun population dynamics for q.
This is not estimation of recruitment, M, selection or time-varying Q in Rust.

The selected coefficient is `Vuln_bio + 1e-6` from INDEX_2; the source label is
generic, with commercial index units biomass and survey index units numbers.
It is not valid to treat both fleets as the same biomass measurement. Observed
values and SEs come from the machine-readable original data file, matched by
year/fleet; reported SEs must agree. No zero/missing observations are silently
removed. Original log-q bounds **[-12,0]** and starts **[-7.5,-7.5]** apply to
both engines.

The token-preserving preparation script checks **441 numeric parameter rows**
against r4ss-parsed tables. Every initial value and non-phase parameter token
is preserved. It moves other positive parameter phases to 50, moves the two Q
phases to 1, and moves main/early/forecast recdev phases to 50. It does not make
recruitment phases negative, which would change SS3 bias-adjustment activation.
SS3 `-stopph 1` then estimates only the two q parameters. The same modified
input run with `-stopph 0` has initial total objective **exactly unchanged**
within 1e-8 from the original fixed-input run. The final conditional header
must declare two estimated parameters. This verifies the starting model as
well as the selected starting vector.

## Native implementation and evidence

New `index_scale()` computes grouped q-scaled predictions, lognormal losses,
optional log-SD constants, observation weights and log-q gradients in Rust.
`fit_index_scale()` uses those values/gradients with R L-BFGS-B and saves its
initial parameter vector and initial native evaluation. The independent
weighted log-mean solution is used only as a verification oracle, not as a
replacement implementation. No SS3 executable is called inside the native
objective or optimizer.

| Parameter | Start in both engines | Native fitted | SS3 conditional fitted |
|---|---:|---:|---:|
| Commercial log q | -7.5 | -8.37339976619 | -8.37339982896 |
| Survey log q | -7.5 | -8.87293782048 | -8.87293790261 |

Native versus SS3 differences are 6.28e-8 and 8.21e-8. These are numerical
agreement figures, **not parameter accuracy claims beyond the imported report
precision**. The SS3 conditional maximum gradient is 1.65e-6. Native estimates
agree with the independent closed form within 1e-8.

Because selected coefficients are printed to six significant digits, exact
high-precision objective parity is not justified. Their individual half-last-
digit bounds propagate through predicted values, squared log residuals and the
conditional optimum. The resulting conditional log-q ranges are approximately
[-8.37340144,-8.37339809] and [-8.87293891,-8.87293673], with an additional 1e-7
optimizer allowance. The two SS3 optima lie in these ranges.

**584 common-point predictions/losses pass**: 146 predictions and 146 per-row
losses at the common start and common fitted SS3 q values. Both import and
output print bounds are included. Comparing only output print precision would
incorrectly disregard rounded selected coefficients. Population coefficients
must remain unchanged between conditional initial/final SS3 reports.

Other objective components are constants in this conditional fit. The SS3
full-total change is **-45964.9522099947**, while the native index change is
**-45964.9460552989**. Their difference, **0.00615470**, is explicitly nonzero
and within the propagated selected-input interval
[-45965.15929625,-45964.73281402] for the objective change. We do not assert
1e-8 equality or silently adjust coefficients to force a match.

The SS3 conditional total ends at **15187.2125917441**. The native conditional
index component alone ends at **10032.4271243854**; these are different scopes
and must not be compared as equal total objectives. Delta comparison cancels
the fixed components. The native starting index component is 55997.3731796845.
The much lower full SS3 objective uses 559 fitted parameters, not this two-
parameter conditional model.

Independent R unit checks cover losses, analytic gradients versus centered
differences, weighted closed-form optima, bounds, start preservation and
invalid/unidentified groups. Real-case controls detect wrong log SD, different
starting q values and swapped commercial/survey q groups. Existing population
and 56,592-component halibut replay tests remain separate and unchanged.

## Run locally

```sh
sh scripts/check.sh
sh scripts/halibut-estimation.sh
# Also rerun the complete official SS3 reference from original starts:
sh scripts/halibut-estimation.sh --full-ss3
```

`--source '/path/to/coastwide long'` can follow the optional `--full-ss3` flag.
The runner verifies the existing pinned binary and uses the isolated private
source copy. `fit-q-ss3/` contains the conditional inputs, initial/final reports,
parameters and logs; `fit-full-ss3/` contains the full reference. Preparation
writes private parameter/start inventories; comparison writes estimates,
objective changes, per-point checks, controls and `conditional-fit.rds` for the
report. Cached full-reference results are accepted only if completion, gradient
and byte-identical original inputs are verified. No private data are packaged,
redistributed, pushed or published. No installation/download is performed.

## Integrated full-estimation extension

The population, January recruitment/initialization, empirical weights,
selection/blocks, environmental effect, age observations and native nonlinear
optimization required after this conditional milestone are now implemented for
the supported configuration. The current profile records `full_native_fit=1`.
The integrated fit estimates all 559 active entries from the original starts;
see HALIBUT-FULL-FIT.md for common-point checks, AD validation and remaining
unsupported model options.

## Subsequent Rust optimizer extension

`fit_index_scale()` now uses the Rust optimizer rather than R L-BFGS-B. A new
114-parameter conditional Q/block fit is described in RUST-FITTING.md. The
2-q results above remain the earlier comparison; the new SS3 114-parameter
reference does not meet its reported gradient criterion and is not labeled
converged. It remains separate from the successful integrated native full fit.
