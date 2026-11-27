# Private halibut workflow timings

This is the historical conditional benchmark. The full native fitting workflow
now has a separate [full-case benchmark](BENCHMARK-HALIBUT-FULL.md).

Run from the repository root after staging the private case and producing its
conditional fixture with `sh scripts/halibut-rust-fit.sh`:

```sh
R_LIBS="$PWD/.local/library" Rscript scripts/benchmark-halibut.R
```

This writes `.local/benchmark-halibut/{raw.csv,summary.csv,environment.txt}`.
Committed baseline CSVs contain only timings, parameter counts and convergence
diagnostics, not the private assessment inputs or fitted parameter vectors.

The benchmark checks the executable SHA256 against the pinned manifest, copies
five input files outside the clock, verifies byte identity, deletes stale
reports, then checks completion, parameter count and fitted objective. Every
run starts from the original control-file initial values; generated `ss3.par`
files are not selected by the starter. SS3 uses `-nohess`, and the conditional
114-variable case additionally uses `-stopph 1`. No Hessian/uncertainty work is
compared. Three fresh SS3 processes are timed for each scope. System elapsed
wall time includes initialization, optimization and normal report writing.
OS file caches may be warm; this is not a cold-disk benchmark.

Rust's conditional case fits the same 114 Q/base/block coordinates, bounds,
146 index rows and 108 normal priors. Its fixed pre-Q population coefficients
are imported from the initial SS3 report, with documented print uncertainty;
Rust does not recalculate that population at each Q evaluation. SS3 does.
Other SS3 objective components are constant in this conditional problem and
are omitted from the native value. Common-point agreement and the independent
R normal-equation solution are verified in RUST-FITTING.md.

Five resident R batches each average 100 native fit calls, including R API
validation/coercion and native objective, gradient and Hessian construction.
The prepared problem and installed library are loaded outside this clock.
Five separate fresh-R process measurements include R startup, loading RuSSt,
reading a prepared private RDS and fitting. They exclude prior r4ss parsing,
SS3 coefficient generation and problem design construction. No concurrent
model fitting or compilation was intentionally run during measurement.

## Limits on interpretation

Native Rust solves this quadratic to a projected gradient near `2.8e-10`.
SS3's 114-variable run reports maximum gradient `0.007573`, above its configured
`0.0001` criterion. Its time is a **completion time**, not a time to equivalent
convergence. Parameter mappings and stopping diagnostics also differ. Thus
these timings describe the current workflows; no convergence-time speedup is
claimed. The quadratic active-set solver is not a general nonlinear optimizer.

The full 559-variable SS3 run includes population parameters and recruitment,
selection and their observation/prior components. Its gradient meets the
configured criterion. This historical conditional benchmark does not time the full native fit;
that result is now recorded in BENCHMARK-HALIBUT-FULL.md. Do not divide the full SS3 time by the 114-variable Rust time
and report that as a full-model speedup. The native catch-conditioned Pope
transition is the latest verified prerequisite; January initialization,
spawning/recruitment, selection and integrated age observations remain.
