# Annual model contract

Units: numbers of fish, individual weight in any consistent mass unit, annual
instantaneous mortality. Ages 0,...,A-1, last age a plus group (A >= 2).
One stock, one fleet, one index; a single sex/aggregate population. Biology,
selectivity s[a], M > 0 and nonnegative annual apical F[y] are fixed.
Recruitment R > 0 is constant and q > 0 is index catchability.

Initialization: N[0,a] = R exp(-M a), with oldest divided by 1-exp(-M).
Annual Z[y,a] = M + F[y] s[a]. Baranov catch numbers are
N[y,a] F[y] s[a] / Z[y,a] * (1-exp(-Z[y,a])). Biomass catch sums catch
numbers times weight. Survivors exp(-Z) age forward; both incoming survivors
and oldest survivors enter the plus group. Recruitment enters age 0 each year.
The returned numbers matrix includes the population after the final year.

Survey and spawning use the same explicit fraction t of the year in this
slice. Index = q sum(N exp(-t Z) weight s); spawning biomass =
sum(N exp(-t Z) weight maturity). Future versions must separate survey and
spawning timing and survey selectivity. Small mortality differences use expm1
for numerical stability.

The native Rust objective sums 0.5 * (log(observed/predicted)/log_sd)^2
separately for positive catch biomass and index observations. Lognormal median
convention, no bias adjustment; SD fixed; parameter-independent likelihood
constants omitted. No missing/zero observations yet. Zero fishing is tested
at Rust dynamics level; the current complete-data R likelihood requires
positive catch predictions. R validates lengths/bounds, uses a registered .C
routine and performs no population or objective calculations. Rust owns those
calculations; R stats::optim supplies finite-difference optimization.

Identifiability: every predicted catch is R times a fixed coefficient, while
every index is R*q times a fixed coefficient. Catch data anchor R; the index
then identifies q. Estimating R, q and an unknown catch scaling simultaneously
would break this property. The perturbed-data test uses the independent
closed-form log-linear optimum and positive Hessian as checks.

Not implemented: SS3 parsers, lengths/growth, multiple sexes/areas/seasons,
stock-recruit feedback, time-varying recruitment, catch-conditioned F,
compositions, priors, automatic differentiation, random effects, uncertainty,
reference points or forecasts. This prototype is not ready for assessments.
