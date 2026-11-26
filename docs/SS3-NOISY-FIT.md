# Noisy shared fit and first speed baseline

This bounded case gives both engines exactly the same imperfect observations,
then fits the same log-R0 and log-q parameters. It checks residual losses and
parameter trade-offs that a perfect-data recovery example does not exercise.
It is synthetic evidence, not validation of a general SS3 replacement.

## Fixture and conventions

The SS3 v3.30.26 executable, source/license provenance, eleven annual fishing
mortality values, age-0:40 plus group, biology, Beverton-Holt lag, timed virgin
reference and spawning offset are unchanged from [SS3-BH.md](SS3-BH.md).
Only the 22 observations change relative to `ss3-bh-fit`. R0=exp(7), q=exp(-1),
h=.65 generate the base series. Independent standard-normal draws with R seed
20261126 (Mersenne-Twister/Inversion/Rejection) multiply each series by
exp(.2*z). `noise.csv` preserves base values, draws and final observations;
`build-ss3-noisy-fit.R` reconstructs the fixture. No mean correction is applied:
the generating series is the observation median. This is lognormal noise,
not an exact sampler from SS3's softened retained-catch loss.

Both engines fit log-R0 and log-q from (6.5,-.5), with other parameters fixed,
using existing SS3 positive-catch and index likelihood conventions and log SD .2.
There are no recruitment deviations, fitted steepness, age likelihood or
uncertainty calculations. RuSSt uses finite-difference L-BFGS-B; SS3 uses ADMB.
The unsupported BH analytic-gradient guard remains in effect.

## Evidence

SS3 estimates (6.988513763500, -0.868283193039), objective
-5.47158940955820, maximum gradient component 7.84e-8. RuSSt differs by
(-4.63e-8, +4.64e-8) and 2.30e-13 in the objective. Tolerances are 1e-6
in log parameters and 1e-8 in objective. Three RuSSt starts reach this optimum;
only the primary SS3 start is tested. Local Hessian eigenvalues are
685.2607 and 90.66635: evidence of local identifiability, not global uniqueness.

At the unrounded SS3 parameters, 22 predicted catch/index values and 22
per-observation losses match SS3's six-significant-digit printed values within
half the last printed unit plus numerical slack. This common-point comparison
separates optimizer stopping from model/likelihood differences. The frozen
48-row reference includes the two estimates, fitted objective and common-point
objective. Replay compares to frozen tolerances rather than rewriting it.
Independent vectorized R dynamics and explicit R loss formulas also agree;
a plain-lognormal catch-loss control fails as expected. Existing lag, reference
scaling and BH gradient guards remain tested. SS3's one warning is the expected
disabled forecast file warning; its note concerns reduced output.

## Timing baseline

Recorded on this Mac, R 4.6.1/aarch64, seven batches; warmup and input copying
excluded. Raw times, quartiles and environment are in `benchmarks/noisy-fit/`.
Medians per operation:

| Operation | ms |
|---|---:|
| Installed R API → native Rust evaluation | 0.0456 |
| Independent vectorized R reference evaluation | 0.0610 |
| Complete fit in resident R session | 2.20 |
| Fresh Rscript process, package load and native fit | 101.2 |
| Fresh SS3 process, fixed evaluation and reports | 36.8 |
| Fresh SS3 process, complete fit and reports | 55.6 |

The installed API includes input validation, copies, allocations, dynamics,
likelihood and returned diagnostics. This is not a pure Rust kernel benchmark.
The R reference returns a different diagnostic set and is a correctness oracle,
not an optimized competing implementation. SS3 timings include executable
startup, input parsing and report I/O; R process timings include package load
and fixture deserialization. Tiny workload, millisecond timer resolution and
machine load limit precision. Each timed batch checks its objective/completion;
these checks are included. R API evaluations are only about 1.34 times faster
than this reference, while process overhead dominates both full workflows.
Fresh R is slower than fresh SS3 here. No broad Rust-versus-ADMB speed claim
follows from these measurements. Build/install time is excluded.

## Reproduce

From the repository root:

```sh
sh scripts/check.sh
sh scripts/ss3-noisy-fit.sh
R_LIBS="$PWD/.local/library" Rscript scripts/benchmark-noisy-fit.R
```

The SS3 runner verifies the pinned binary and all five input checksums; outputs
are isolated under `.local`. Benchmark requires that binary and the installed
package, performs no downloads/installations, and writes `.local/benchmark-noisy`.
Use `Rscript scripts/build-ss3-noisy-fit.R` only to intentionally rebuild inputs;
`--record` on the comparator explicitly updates frozen references after checks.

Next priorities: larger-workload/isolated-core profiling before optimization,
BH sensitivities with centered-difference checks, then recruitment deviations
and bias adjustment as separate executable fixtures. This milestone changes no
public model defaults or model kernels.
