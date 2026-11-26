# Bounded age-composition transformations

Replay: `scripts/check.sh`, then `scripts/ss3-age-pipeline.sh` (macOS arm64).
The same official SS3 v3.30.26 executable and source commit
25bab0242fe1ac044db2bd7eb08f7f3613016ad9 are used. Thirty committed input files
have SHA256 pins. No scientific parameters are estimated. Each reference run
checks completion and version, rejecting stale reports, before extraction.

`age_composition()` is a new installed-R entry point into native Rust. It takes
selected true-age numbers, a supplied column-stochastic age-error matrix
(reported ages in rows, true ages in columns), observed bin counts/proportions,
and integer bin lower bounds. Rust applies the matrix, accumulates reported
ages into bins, normalizes, adds `add_to_comp` to both observed and predicted
proportions, renormalizes, computes adjusted N and the offset multinomial, then
applies lambda. It returns all processed vectors, the binned error matrix,
per-bin unweighted terms and weighted/unweighted totals. The preprocessed
`multinomial_nll()` kernel and simple annual-model defaults are unchanged.

## Isolated fixture chain

The baseline uses four data bins (lower bounds 1,3,6,10), observed proportions
(.1,.2,.4,.3), selected native year-2000 catch-at-age from the ten-year fixture,
one sex and model ages 0:40. The first bin accumulates all reported ages below
3, including those below 1; last bin accumulates ages 10+. The four-bin baseline
is distinct from the previous two-bin fixture, which remains unchanged.
Subsequent fixtures change one transform/control at a time:

| Fixture | Change from preceding case | Adjusted N | Raw age NLL | Weighted age NLL |
|---|---|---:|---:|---:|
| bins | Four-bin identity-error baseline | 100 | 8.926091547 | 8.926091547 |
| error | Error SD 1.2 and mean age+.75, replacing near-identity age+.5/SD .001 | 100 | 8.835519790 | 8.835519790 |
| add | Added proportion constant .02 | 100 | 7.673976418 | 7.673976418 |
| n_scale | Sample-size multiplier .6 | 60 | 4.604385851 | 4.604385851 |
| n_floor | Minimum N raised from 1 to 75 | 75 | 5.755482314 | 5.755482314 |
| lambda | Positive lambda raised from 1 to 2.5 | 75 | 5.755482314 | 14.388705785 |

SD and bias together define the fixed nontrivial error distribution; no error
parameters are fitted. N is `max(input_n * n_multiplier, min_n)`, not SS3's
reported fit-diagnostic `effN`. Raw fitted age Like and CompReport bin terms are
unweighted. `ss_summary.sso` Age_comp is lambda-weighted. Both are checked;
lambda is not hidden inside adjusted N. Total objective also matches after
adding the unchanged native catch/index components for all eleven actual years.

Each fixture compares 164 age-key probabilities (4 bins x 41 true ages), four
processed observed bins, four processed expected bins, four unweighted bin
terms, adjusted N, raw/weighted age NLL and total objective: 180 values, 1,080
across six runs. All meet individual half-last-printed-digit bounds from the
six-significant-digit reports. Maximum bound utilization is .983941. Full
summary is ss3-age-pipeline-summary.csv; per-cell differences are written under
`.local/ss3/AgePipeline/<fixture>/difference.csv`. No rounding tolerance was
increased to accommodate a failed transformation.

## Matrix construction and source conventions

The public function accepts an explicit matrix; it does not claim to implement
SS3's normal age-key constructor. The fixture helper independently evaluates
the normal-CDF numerical approximation used by ADMB 13.2, then differences CDF
values at integer reported-age boundaries. This matters: R's exact `pnorm`
differs slightly from that approximation, so substituting it does not exactly
reproduce all printed SS3 key cells, especially relative errors in tiny tails.
The helper's matrix, after bin aggregation in Rust, is directly checked against
the actual `AGE_AGE_KEY` report. No ADMB runtime is linked or installed.

Sources inspected before implementation:

- [SS_miscfxn.tpl, get_age_age](https://github.com/nmfs-ost/ss3-source-code/blob/25bab0242fe1ac044db2bd7eb08f7f3613016ad9/SS_miscfxn.tpl#L21): lower/upper tail accumulation and CDF differences at data-bin boundaries.
- [ADMB 13.2 cumd_norm](https://github.com/admb-project/admb/blob/admb-13.2/src/linad99/cumdist.cpp#L90): numerical CDF convention. The upstream BSD license was inspected; fixture code independently evaluates the numerical formula/coefficients and is not linked against ADMB.
- [SS_expval.tpl](https://github.com/nmfs-ost/ss3-source-code/blob/25bab0242fe1ac044db2bd7eb08f7f3613016ad9/SS_expval.tpl#L625): age-key multiplication of selected age numbers.
- [SS_readdata_330.tpl](https://github.com/nmfs-ost/ss3-source-code/blob/25bab0242fe1ac044db2bd7eb08f7f3613016ad9/SS_readdata_330.tpl#L2737): observed normalization, tail handling and adding constants to proportions.
- [SS_objfunc.tpl](https://github.com/nmfs-ost/ss3-source-code/blob/25bab0242fe1ac044db2bd7eb08f7f3613016ad9/SS_objfunc.tpl#L451): predicted normalization before/after added constants; age offset likelihood.
- [SS_prelim.tpl](https://github.com/nmfs-ost/ss3-source-code/blob/25bab0242fe1ac044db2bd7eb08f7f3613016ad9/SS_prelim.tpl#L513): N multiplier, floor and observed-data offset. SS_objfunc applies lambda after raw age likelihood.

Independent R tests use matrix multiplication/rowsum and explicit normalization
and likelihood formulas. Controls detect ignored error, transpose/orientation,
wrong bin boundaries, omitted constants, addition to raw counts, wrong adjusted
N and conflating lambda with N. Rescaling observed counts preserves results.

Inputs and raw/extracted references are committed under
inst/extdata/ss3-age-pipeline. Builder `scripts/build-ss3-age-pipeline.R` recreates
all inputs from the existing committed ten-year baseline without r4ss/network.
Normal replay does not alter references; --record explicitly records them only
after comparison succeeds. Derived inputs/output retain the upstream CC0 lineage.
Zero-addtocomp and disabled-forecast warnings in baseline/error are expected;
the second inactive fleet still has zero addtocomp in later cases.

## Unsupported cases

Zero observed bins (which trigger data-dependent SS3 tail compression), positive
mintail, forced compression, multiple sexes, sex combination, length-conditioned
ages, multiple/time-varying keys, fitted error parameters, alternate composition
errors, super-periods, lambda zero and general SS3 input parsing remain outside
this API. These fixtures establish bounded report-precision agreement, not
machine-precision or general SS3 composition parity.
