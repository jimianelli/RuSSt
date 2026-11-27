# Separate survey timing and age selectivity

`annual_model()` now accepts optional `index_timing` in [0,1] and a length-A
`index_selectivity` vector in [0,1]. Defaults remain the original `timing` and
fishing `selectivity`; supplying them explicitly reproduces the old result
exactly. `timing` continues to specify spawning time. The new options alter
only survey expectation, not mortality, catches, spawning or recruitment:

I[y] = q * (sum(N[y,a] * exp(-index_timing * Z[y,a]) * w[a] * index_selectivity[a]) + epsilon).

F-at-age and Z still use fishing selectivity. The timed virgin spawning
reference and BH feedback still use spawning time. The native reverse gradient
now propagates index scores with survey timing/selectivity and spawning scores
with spawning timing/maturity separately. The constant-recruitment analytic
gradient remains valid for fixed survey settings. These are fixed inputs;
neither timing nor selectivity is estimated or differentiated.

## Pinned executable evidence

The new `inst/extdata/ss3-survey` fixture derives from the existing 100-year
recruitment fixture. Fishing selects ages 2+, the survey selects ages 5+ using
SS3 age-selectivity pattern 11, the survey occurs in month 4 (fraction .25),
and spawning remains month 7 (fraction .5). All other inputs, fixed deviations,
bias weights, sigmaR=.6, R0=exp(7) and q=exp(-1) stay the same.

Reference is official v3.30.26, commit
25bab0242fe1ac044db2bd7eb08f7f3613016ad9 (ADMB 13.2), with binary hash and CC0
source/input lineage unchanged; see UPSTREAM.md and SS3-RECRUITMENT.md.
At this tag, SS_expval.tpl lines 26–58 constructs an explicit fleet-timed
age sample from natage * exp(-Z*timing) * sel_a. This establishes that survey
selection does not replace fishing selection in Z. The report confirms
INDEX_2 Time=year+.25 and Month=4. No upstream implementation code is copied.

All 9,001 fixed-replay values agree within the individual six-significant-digit
report bounds. This includes start numbers, catch at age, total catch, index,
spawning, realized/expected/produced recruitment and likelihood components.
High-precision objective is 2409.95248543465; Rust differs by -1.82e-12.
The input hashes are in ss3-survey-sha256.txt; the binary remains pinned.

Independent vectorized R checks separate index and spawning calculations.
Negative controls omit timing or survey selection independently; both detect
index mismatches. Population/catch/spawning/BH reference invariance is checked
exactly. Boundary survey times 0 and 1 are independent-R/native checks only,
not executable boundary fixtures. All 102 BH/deviation partials are checked
against independent-R centered differences in both observation modes; constant
recruitment derivatives are checked too. Invalid dimensions, nonfinite survey
selection and out-of-range time are rejected at the installed R entry point.
The full suite retains all previous default/likelihood/fit comparisons.

Reproduce after local installation:

```sh
sh scripts/check.sh
sh scripts/ss3-survey.sh
quarto render docs/RuSSt-progress.qmd
```

The builder reconstructs inputs from the previous fixture; the runner verifies
binary/input hashes and completion, and never silently updates references.
`--record` is the explicit reference-recording option. Full outputs are isolated
under `.local/ss3/Survey`. The forecast-disabled warning and reduced-output note
are expected. No survey re-fit or new speed benchmark is claimed by this step;
the report's speed tables remain the dated prior baseline.

Scope remains one fishing fleet and one biomass index, annual fixed biology,
positive complete observations and fixed selectivity/timing. No seasonal mean
survey, negative timing, age/length selectivity parameterization, multiple
surveys/fleets, extra survey weights, growth, uncertainty or executable gradient
parity is implemented. Next: multiple fishing fleets with total Z from all
fleets and fleet-specific Baranov removals, then their observations/objective.
