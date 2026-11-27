# Native Rust fitting and the 114-parameter halibut Q model

The optimizer, objective, normal penalties, derivatives, Hessian construction
and numerical linear solves now run **inside Rust**, with no R optimizer or
linear solver in the fitting path. R supplies validated data/design arrays and
formats results. New public function `fit_log_indices()` solves a bounded,
identified log-linear index model. Existing `fit_index_scale()` now uses this
native optimizer while retaining its grouped-q interface and initial/final
prediction objects. `fit_annual()` and `fit_recruitment()` retain their existing
R optimizers; this step does not change their supported scientific models.

## Mathematical and numerical scope

For fixed positive pre-q predictions B, expected index is
B[i] * exp(sum(X[i,j] * p[j])). The objective is the weighted lognormal loss,
optionally including log SD as in SS3, plus independent normal penalties
0.5 * precision[j] * (p[j]-mean[j])^2. Precision zero disables a prior. This is
an exactly quadratic objective in p, with Hessian X'WX + diagonal(precision).
It is not a general nonlinear or automatic-differentiation optimizer.

Rust constructs the Hessian and uses an active-set box-constrained Newton
algorithm with Cholesky solves on the free coordinates. It follows a feasible
step to a bound, adds blocking constraints, and releases active constraints
with violated gradient signs once the free subproblem is stationary. It
stops only when the projected-gradient infinity norm meets the requested
criterion. Supplied starts are preserved in the result; bounds are enforced
throughout. Iteration exhaustion returns a nonzero convergence code and the
achieved gradient, not a fabricated success. A full positive-definite Hessian
is required; rank-deficient/ill-conditioned models are rejected (relative
Cholesky pivot threshold 1e-14). No inverse-Hessian uncertainty claim is made.

Independent tests cover interior normal-equation solutions, weighted likelihoods
and priors, coupled active bounds from different starts, a separate R bounded
optimizer oracle, nonzero gradients against centered differences, iteration
exhaustion, rank deficiency and invalid inputs. Native Rust tests cover the
coupled two-parameter box optimum and a singular Hessian. R tests are verification
oracles only; they are not called by the native solver.

## Actual halibut extension

The private IPHC 2019 coastwide-long case now fits **all 114 catchability
parameters**: two base log-q values and 112 block increments (109 commercial,
three survey). All start at the untouched original values: bases -7.5/-7.5,
all deltas zero. Base bounds are [-12,0]. Delta bounds follow the actual control
file; most are [-2,2], but the unpenalized commercial 1984 increment has upper
bound 5. There are **108 normal priors** with SD .007. The commercial 1984
increment, three survey increments and two base parameters have no prior.
None are silently assigned a generic penalty.

Blocks use SS3's cumulative-offset function 3. Each block value is base plus
all preceding/current block deltas, but it applies only to years explicitly
inside that block; unassigned years retain the base value. This matters for
the survey's isolated 1982, 1984 and 1993 blocks. It is not a step function
carried into all future years, nor independent year offsets.

At pinned source commit 25bab0242fe1ac044db2bd7eb08f7f3613016ad9,
`SS_timevaryparm.tpl:107–152` establishes that mapping; `SS_objfunc.tpl:1562–1566`
defines prior type 6 as 0.5*((value-prior)/SD)^2 with no log-SD constant. Source
is CC0 per UPSTREAM.md; implementation equations are independent. The explicit
design is built from the actual machine-readable Block_Design and Q tables,
not fitted to SS3 output. The 146 selected-population coefficients are still
imported from the initial SS3 report, with all other scientific parameters
fixed. This remains conditional catchability estimation, not full native
halibut population/assessment fitting.

## Verification against SS3 and independent R

`prepare-halibut-blocks.R` extends the prior audited 441-row phase preparation,
activating the Q blocks in phase 1 and retaining every original initial value.
All other positive phases remain 50, including recdev phases so recruitment
bias activation stays unchanged. Initial SS3 total is still
61152.1648017388. The native start vector is exactly checked against the initial
SS3 `.par` values. Bounds and prior settings come from the same control rows.

The native result has:

* Convergence code 0, two iterations (one unconstrained Newton step then the
  stopping check), projected gradient **2.81204e-10** against tolerance 1e-7.
* All 114 estimates interior to their original bounds for this case. Agreement
  within 1e-8 with an independent R normal-equation solve; Hessians agree too.
* Maximum parameter difference from SS3 **7.27074e-7**. Parameter comparisons
  include propagated six-significant-digit coefficient uncertainty and a
  separately declared 1e-5 optimizer allowance, not a hidden tolerance change.
* **692 common-point checks**: 584 index predictions/losses across initial and
  fitted SS3 points plus 108 individual normal-prior contributions at the
  fitted point. Incorrect noncumulative blocks and omitted-prior controls
  change the common-point objective by more than 100 and fail the checks.

The native fitted objective is **853.73190055354** (index loss plus Q priors).
The SS3 conditional full total is **6008.52460081105**, including unchanged
age/recruitment and other terms. Their absolute totals have different scopes.
The objective-change discrepancy at a common SS3 parameter point is
**-0.00107820**, inside the propagated coefficient-print interval
[-55143.80889285,-55143.47366500] for the change. This is not high-precision
full-objective parity. Rounding is propagated through the Hessian influence
matrix to parameter bounds and through residual extrema to objective bounds.
The public report preserves this distinction.

### SS3 reference convergence limitation

The default same-start SS3 run completes but reports gradient **0.00757305**,
above its configured **0.0001** criterion, with an explicit warning. It is
**not labeled converged**. Its small parameter differences and common-point
checks remain useful numerical evidence, but do not establish equivalence of
optimizer stopping. Tighter command-line criteria/iteration limits did not
improve that run. A diagnostic continuation using only ADMB's own previous
values also did not meet the criterion. Neither was substituted into the
reported default same-start reference, and no native optimum was injected into
SS3. The reproducible runner uses the original starts for the reported run.
The summary records `ss3_reported_converged=FALSE`.

The native optimizer independently meets its own projected-gradient test and
matches the independent exact quadratic solution. We do not relax the SS3
criterion to manufacture a convergence claim. No speed benchmark compares
this 114-parameter fit with the full 559-parameter SS3 assessment.

## Reproduce

```sh
sh scripts/check.sh
sh scripts/halibut-rust-fit.sh
quarto render docs/RuSSt-progress.qmd
```

The optional `--source '/path/to/coastwide long'` argument selects another copy
of the same authorized private model. Existing pinned SS3/r4ss and installed
RuSSt are required; the script installs/downloads nothing. Original inputs are
not changed. New results are private under `.local/external/iphc-2019-cw-long/`:
`fit-qblocks-ss3/`, `rust-fit-parameters.csv`, `rust-fit-priors.csv`,
`rust-fit-point-checks.csv`, `rust-fit-controls.csv`, `rust-fit-summary.csv`
and `rust-fit.rds`. The 559-parameter full SS3 reference remains separate.
The report renders the private case when available and explicitly marks it
unavailable otherwise. No model input data are added to the R package or Git.

## Remaining native work

`full_native_fit` remains zero for this halibut model. Mortality, selectivity,
recruitment, growth and other population parameters are held fixed here.
Full native estimation still needs catch-conditioned Pope rate solving and
retained/dead biomass, empirical weights, sex-specific January initialization/
recruitment, selection parameterizations, environmental effects and the actual
composition and other objective terms, followed by a nonlinear optimizer path.
See PACIFIC-HALIBUT.md and HALIBUT-ESTIMATION.md. The implemented Rust optimizer
is a tested conditional fitting component, not a substitute full assessment.
