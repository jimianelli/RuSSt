# Bounded analytic gradient check

`annual_gradient(log_parameters, data, likelihood=...)` calls the installed
annual model and a registered native Rust derivative routine. It returns the
gradient in log recruitment/log catchability order. It changes no objective,
likelihood default or optimizer behavior. This is a closed-form derivative of
the existing two-parameter fixed-biology model, not automatic differentiation.

Because biology, F, timing and selectivity are fixed, every catch prediction C
is proportional to R. If I is predicted index and e is index_epsilon, then
I=q*(R*coefficient+e), dI/d(log R)=I-qe, and dI/d(log q)=I.

With residual r=log(O/P), ordinary lognormal contributes -r/s^2 times the
prediction's log elasticity. For softened positive retained catch, residual
r=log(1.1O)-log(C+.1O), and log-R elasticity is C/(C+.1O). For index terms,
log-R elasticity is 1-qe/I and log-q elasticity is one. The SS3 index log-SD
constant has zero derivative with fixed SD. Native code sums these terms.

`tests/testthat/test-gradient.R` checks independent R formulas using the
independent population oracle and centered differences of the native objective.
Coverage: two likelihood modes, epsilons 0,25,100000, three parameter pairs
(including the synthetic truth), and steps 1e-4,3e-5,1e-5,1e-6. There are 18
analytic cases and 72 centered-difference cases. Nonzero epsilon is important:
treating the entire index as proportional to R gives the wrong derivative.

Reproduce diagnostic evidence:

```sh
R_LIBS="$PWD/.local/library" Rscript scripts/check-gradient.R
```

The script records `.local/gradient-difference.csv`; a checked copy is preserved
as gradient-difference.csv in this docs directory. Errors are scaled by
1+abs(native gradient) to handle near-zero gradients. Worst errors by step:

| Centered step | Maximum scaled difference |
|---|---:|
| 1e-3, coarse diagnostic | 3.7565741e-5 |
| 1e-4 | 3.7566394e-7 |
| 3e-5 | 3.3809992e-8 |
| 1e-5 | 3.7303494e-9 |
| 1e-6 | 4.2672483e-9 |

The coarse 1e-3 step is retained to show expected truncation behavior, not
accepted by widening the checked 2e-6 error bound. At finer steps truncation
falls, then floating-point cancellation begins to dominate. These are analytic
Rust versus independent R and centered differences only. No SS3 executable
parameter gradient, Hessian, uncertainty or optimization comparison was run.

Age-composition objectives, R-dependent biology or F, stock-recruit feedback,
random effects, lambda derivatives and additional fitted parameters are outside
this derivative contract. Do not reuse its proportionality assumptions when
adding those features; add a new derivative path and verification first.

The new Beverton-Holt option is explicitly rejected by annual_gradient(); its
shared fit uses finite differences, not this constant-recruitment derivative.
