# Catch-conditioned Pope transition

Historical component milestone: the integrated native full fit now supersedes
the remaining-work statements below. See [HALIBUT-FULL-FIT.md](HALIBUT-FULL-FIT.md).

`pope_step()` calculates fleet harvest fractions in native Rust from retained
catches, abundance, natural mortality, dead selection and retained selected
weight coefficients. This replaces imposed fishing rates in one component of
the future full halibut objective. It does not yet implement that objective.

For each fleet, vulnerable retained biomass is the sum of
`N * exp(-M/2) * retained_biomass`. Harvest is observed retained catch divided
by this biomass plus `1e-7`. SS3's smooth `posfun` cap at 0.8 uses epsilon
`1e-6`. Fleet dead catches are harvest times midyear abundance times dead
selection. Their sum receives a second age/sex cap before survival and aging,
including the explicit oldest-age plus group. Reported fleet catches are not
rescaled when this aggregate cap binds. Raw and transformed crash penalties
are returned separately, without an external objective lambda.

Conventions are from pinned v3.30.26 `SS_popdyn.tpl:1315–1408`, the denominator
constant from `SS_readstarter.tpl:861–862`, and crash transformation from
`SS_objfunc.tpl:1061`. Source and binary provenance are in UPSTREAM.md.
Selection/weights must be supplied in compatible units; the interface does
not infer retention, discard mortality, catch multipliers or time-varying
selection. It implements annual Pope fishing, not multiple-season timing.

## Installed-package evidence

`tests/testthat/test-pope-step.R` independently reconstructs the uncapped
arithmetic in R, checks distinct retained and dead coefficients, recruitment,
plus-group survival, zero catches/abundance, and the two separate smooth caps
and penalty. Invalid input shapes and catches are rejected.

Run after the private fixed halibut reference has been generated:

```sh
sh scripts/check.sh
sh scripts/halibut-test.sh
R_LIBS="$PWD/.local/library" Rscript scripts/compare-halibut-pope.R
```

The private executable test uses original 1888–2018 catches and empirical
fleet/sex/year weights, not SS3-solved fishing rates. Negative weight-file
years supply fill-forward defaults; explicit positive-year rows override
them. Catch units remain the original thousands of pounds. M is the original
female 0.16 / male 0.11. SS3's six-significant-digit `Asel2` and January numbers
are inputs; age-0 recruitment is supplied from next January's SS3 report.
Each year resets to reported SS3 abundance: these are **131 conditional
one-year comparisons**, separate from the earlier imposed-rate chained replay.

| Compared quantity | Values | Largest absolute discrepancy | Largest fraction of print bound |
|---|---:|---:|---:|
| Fleet dead catches at age | 40,610 | 0.0006634002 | 0.7254272 |
| Effective annual Z | 8,122 | 0.0000005380706 | 0.3219015 |
| Next January ages 1–30 | 7,860 | 0.09306945 | 0.9776071 |

All 56,592 comparisons pass. Bounds propagate independent lower/upper printed
abundance and selection through biomass, harvest, dead removals, capped
survival and aging; output print bounds are added separately. Incoming age-0
values are excluded from comparison counts. Unit-times-1000 and swapped-sex
weight controls produce large mismatches (12,194 and 97.76 catch-number units).
Private per-year results are `pope-checks.csv` beside the staged inputs.

This verifies the catch-conditioned transition at fixed population inputs.
Those subsequent population/selection/observation dependencies and the full
559-entry native fit are now verified in HALIBUT-FULL-FIT.md. This component
comparison retains its explicit imposed-state scope.
