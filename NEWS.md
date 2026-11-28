# RuSSt 0.0.1

* `cod_hessian()` uses centered differences of native Rust gradients in the independent Pacific cod parameter directions. For positive definite curvature it returns local covariance and parameter standard errors. The benchmark separates fit-only timing, Hessian timing and SS3 derived-quantity work.

* `fit_pacific_cod()` adds configurable Rust workers for phase-start curvature probes. Fused length and age composition projections reduce reverse-mode tape work and preserve the scalar bin predictions.

* Pacific cod fitting advances growth and population in one annual pass. Fused age–length bin derivatives reduce reverse-tape work while retaining the normal CDF and checked historical objective.

* `cod_gradient()` adds optional active-only recording while preserving the default full-slot derivatives. Pacific cod fitting reuses number-independent biology within each evaluation and records only each phase's active derivatives, with unchanged objective values and verified gradients.

* `cod_gradient()` and `fit_pacific_cod()` add integrated reverse-mode derivatives and native phased fitting of the supported Pacific cod historical model, including all 178 original active entries. Matched-start SS3 comparisons, repeated full-fit timings and a full-fit SS3-assisted r4ss bridge are reproducible; native forecasts and uncertainty remain unsupported.

* Added standalone guarded Pacific cod biology, population, original-input reader and complete fixed-parameter historical objective. All used compositions and three full objective points are checked against the supplied pinned SS3 executable. Native full cod estimation and AD remain pending.

* `fit_log_indices()` implements native Rust bounded quadratic fitting with normal priors and projected-gradient convergence; `fit_index_scale()` now uses the Rust optimizer. The actual halibut conditional case fits 114 Q/block parameters from original starts, with the SS3 reference convergence limitation recorded explicitly.

* `index_scale()` and `fit_index_scale()` provide native grouped conditional catchability objectives/gradients and bounded fitting. The local halibut conditional comparison uses the original SS3 q starts and preserves all other initial values; full native halibut estimation is not yet implemented.

* `fleet_step()` advances explicit multi-group, multi-fleet populations using Pope or Baranov fishing, supplied recruitment and a plus group. A private local IPHC 2019 halibut case supplies an actual chained population/removal regression.

* `annual_model()` accepts independent `index_timing` and `index_selectivity`; native recruitment gradients use the separate survey inputs, preserving original defaults. A 100-year pinned SS3 fixture verifies the extension.

* `annual_model()` supports explicit Beverton-Holt log recruitment deviations, bias weights and fixed-sigma recruitment penalties, checked against a 100-year SS3 replay.
* `fit_recruitment()` jointly fits R0, q and zero-sum annual deviations with native reverse sensitivities; `recruitment_gradient()` exposes the bounded derivative path. A 101-coordinate shared SS3 fit and larger-workload timings are reproducible.

* A reproducible noisy Beverton-Holt fixture checks shared SS3 parameter estimates, predictions and residual components; an installed-package benchmark records evaluation and process timing scopes.

* `annual_model()` adds opt-in deterministic Beverton-Holt recruitment with timed unfished reference, explicit cohort lag and optional SS3 spawning offset; constant recruitment remains the default.
* `annual_gradient()` rejects Beverton-Holt; `fit_annual()` can select the existing SS3 likelihood convention using finite differences.

* `annual_gradient()` supplies an analytic native log-R/log-q derivative for the fixed-biology catch/index objective; the optimizer defaults are unchanged.

* `age_composition()` adds a bounded native matrix/bin/stabilization/N/lambda pipeline verified against six pinned SS3 fixtures.

* `annual_model()` offers opt-in limited SS3 positive-catch/index conventions and per-observation likelihood terms; its default remains ordinary lognormal.
* `multinomial_nll()` and `observation_nll()` expose explicit native Rust likelihood kernels with narrow executable reference checks.
* Ten changing-F years match pinned SS3 dynamics at report precision, with year, age and unit mismatch controls.

* `annual_model()` now supports an explicit index biomass epsilon and exposes end-of-year survivors before ageing, fishing mortality and total mortality at age, with fixed-F SS3 reference checks.
* `annual_model()` calls the native Rust core for annual population dynamics and a catch/index objective.
* `fit_annual()` fits recruitment scale and catchability using the Rust objective.
* `synthetic_example()` supplies a deterministic verification fixture.

* Added `pope_step()`: native catch-conditioned annual fleet harvest solving,
  retained/dead coefficients, smooth caps, crash penalty and plus-group aging.
  Verified against independent R arithmetic and the private halibut SS3 case.

* Added `read_halibut()`, `halibut_objective()`, `halibut_gradient()` and `fit_halibut()` for the supported 2019 coastwide-long configuration: integrated population/age/index fitting with native reverse-mode AD and a bounded native optimizer, verified against the pinned full SS3 fit.

* `fit_halibut()` now prints active/independent/fixed parameter counts, convergence and elapsed time, and returns complete `estimates` and `parameter_table` data frames for reviewing all fitted entries. A project-local R startup path and detailed Quarto report make the native build, timings and source size visible.

- `composition_projection()` projects supplied state-to-bin kernels with sparse observed bins and explicit multinomial normalization/offset conventions.
- `fit_index_variance()` fits conditional survey catchability and additive log standard error entirely in Rust.
- `hybrid_step()` solves annual shared-mortality fleet fishing rates with fixed SS3-style hybrid tuning; a Pacific cod Quarto example documents executable checks and current conditional limits.
- Incremental package builds now track every Rust source module so newly added kernels are rebuilt before linking.
