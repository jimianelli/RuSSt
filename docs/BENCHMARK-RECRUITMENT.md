# Larger annual workload: scoped performance baseline

Apple M4 Max, macOS arm64, R 4.6.1, Rust 1.94.0 release build; pinned official
SS3 v3.30.26 safe executable (ADMB 13.2). Model/estimate correspondence and
limitations are in [SS3-RECRUITMENT.md](SS3-RECRUITMENT.md). Both engines solve
the 100-year, 41-age BH catch/index problem with fixed sigmaR/bias and zero-sum
annual recruitment deviations. There are 101 independent fitted coordinates.
The tiny earlier example fitted only two.

Five wall-time batches, one untimed warmup per task. Inputs are prepared/copied
outside timing; compilation and installation are excluded. Per-operation
medians and interquartile ranges in milliseconds:

| Task | Median | Q25 | Q75 |
|---|---:|---:|---:|
| Rust core simulation + objective | .03766 | .03737 | .03856 |
| Rust core simulation + objective + reverse gradient | .06450 | .06406 | .06473 |
| Installed R API evaluation | .107 | .107 | .108 |
| Installed R API gradient | .188 | .188 | .188 |
| Resident R BFGS fit, native reverse gradients | 23 | 23 | 23 |
| Resident R BFGS fit, finite differences | 1562 | 1553 | 1581 |
| Fresh Rscript, load package and native-gradient fit | 107 | 106 | 108 |
| Fresh SS3 process, fixed evaluation and reports | 105 | 104 | 105 |
| Fresh SS3 process, full fit and reports | 1938 | 1937 | 1941 |

The clearest controlled comparison is native reverse derivatives versus finite
differences through the same Rust model, R wrapper, sum-zero basis, BFGS and
stopping configuration: about 68 times less elapsed fit time here. Analytic
fitting used 73 objective and 65 gradient calls; the finite-difference workload
requires repeated simulations for each of 101 coordinates. Both reach the
shared objective within 1e-7 in the benchmark (1e-8 for the recorded primary
analytic/executable comparison). Derivative scaling and optimizer choices
matter; this is not a language-only comparison.

With both launched as fresh processes, the native-gradient R workflow is about
18 times faster than this SS3 fit. Resident R versus fresh SS3 is about 84
fold, but includes process/report overhead only for SS3. The fixed SS3 process
is about 105 ms even without fitting. SS3 uses its own parameter mapping,
bounds and optimizer, with a 1e-4 configured criterion and achieved maximum
gradient 8.33e-5. RuSSt uses an orthonormal sum-zero basis and BFGS reltol=1e-12;
the achieved native projected gradient is below 1e-4. These stopping rules are
not identical; agreement of estimates/objective is checked separately. SS3
bounds are inactive at this shared solution. No Hessian/standard-error run is
included in either fit.

Core timings use a std-only Rust executable linked against the same release
crate. Both simulate all diagnostics and allocate their outputs each iteration.
The objective and one gradient coordinate must agree with the installed R API
at the same fixed input before timings are accepted. The timed core gradient
case includes simulation/objective and gradient validation; R gradient timing
includes wrapper validation/model evaluation plus a second native simulation
inside the derivative routine. R API evaluation includes validation, .C copies,
allocation and conversion to returned R matrices. These are actual current
entry-point costs, not a minimal possible interface. SS3 has not been
instrumented for a corresponding repeated in-process objective/gradient loop;
there is no isolated Rust-versus-ADMB kernel speed claim.

`benchmarks/recruitment/` preserves raw batch times, summary, R/OS environment
and Rust/CPU metadata. Timings have ordinary machine-load and clock-resolution
variation. Performance is not a pass/fail unit-test threshold. Model size here
is larger in years and estimated parameters, but remains one annual fleet and
one biomass survey with fixed biology. It says nothing about complete SS3
assessments with growth, lengths, multiple seasons/sexes/fleets or uncertainty.

Reproduce from the root after installed-package and executable checks:

```sh
sh scripts/check.sh
sh scripts/ss3-recruitment-fit.sh
sh scripts/benchmark-recruitment.sh
```

The benchmark verifies binary/input checksums, builds its local Rust harness
offline using the existing toolchain, and performs no installation or downloads.
Generated inputs/results go under `.local/benchmark-recruitment`. Fresh-process
checks verify successful completion and objective; those checks are included
in measured times. Individual API/core calls are batched to reduce timer
resolution effects. Every timed fit must converge to the checked objective.
Warmup does not make a fresh process resident; it only warms filesystem caches.
