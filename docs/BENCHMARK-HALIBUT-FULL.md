# Full halibut workflow benchmark

Recorded 27 November 2026 on Apple M4 Max / macOS arm64, R 4.6.1, release Rust
1.94, official pinned SS3 v3.30.26 / ADMB 13.2. Three batches per workflow:

| Workflow | Median seconds | Range |
|---|---:|---:|
| Native full fit, resident R | 6.724 | 6.686–6.746 |
| Native full fit, fresh R | 7.561 | 7.512–7.568 |
| SS3 full fit, fresh process | 67.926 | 67.183–68.200 |

The fresh-process workflows differ by **8.98-fold elapsed time**. All nine fits
pass their recorded convergence checks. This replaces the earlier lack of a
full native halibut timing; it does not reuse the 114-coordinate Q benchmark.

Both engines fit the actual 2019 coastwide-long data from identical original
scientific starts and bounds, with the same final objective and 559 active
entries (558 independent coordinates). Native-versus-SS3 parameter discrepancies
are below 1e-5 in every run, observed maximum 5.2e-7. The native objective differs
from SS3's by less than 1e-7, observed about 2.5e-12. No Hessian/uncertainty work
is compared.

The methods are **different workflows**. Native fitting is simultaneous bounded
BFGS-history optimization with reverse-mode AD and a 1e-6 curvature-scaled
projected-gradient criterion. SS3 uses its original phases and configured
1e-4 transformed-coordinate criterion. These gradient measures are not directly
interchangeable. Matching fitted objective, parameters and predictions provide
a commensurate endpoint comparison, not an isolated language or gradient-kernel
speed test. The failed experimental native phased trial is described separately
in HALIBUT-FULL-FIT.md and is not called converged.

Native AD itself runs on one thread. Eight workers prepare the numerical
Fisher preconditioner. Resident R timing includes API validation, population,
objective, optimization and result construction; it excludes reading inputs.
Fresh R timing includes R startup, loading RuSSt/r4ss, reading the actual original
inputs and serializing the fitted result. It does not read prepared population
coefficients from SS3 or load a fitted starting vector.

SS3 timing includes startup, its original optimization phases, and its normal
report/forecast suite, which native fitting does not produce. Input copying
and completion/parameter/gradient checks are outside the clock. Files are
byte-checked, the pinned executable checksum is verified, stale reports removed,
and the starter remains on original control-file starts. OS caches may be warm.
No other fitting, compilation or rendering was intentionally run during timings.

Reproduce after `sh scripts/halibut-full-fit.sh`:

```sh
R_LIBS="$PWD/.local/library" Rscript scripts/benchmark-halibut-full.R
```

Results go to `.local/benchmark-halibut-full/`; they do not overwrite the frozen
`docs/benchmarks/halibut-full/` baseline. That directory contains all nine raw
wall times, summaries, session/method information and aggregate fit/parameter
agreement. Private assessment inputs and fitted parameter vectors remain ignored.
