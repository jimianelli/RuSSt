# Fixed-parameter fished-year comparison

Milestone completed 2026-11-26 in the dedicated RuSSt repository. This is a
commensurate annual dynamics fixture at SS3's report precision, not a test of
SS3's likelihood, derivatives, optimizer, general inputs, or other features.

## Reproduce

```sh
./scripts/check.sh
./scripts/ss3-fished.sh
```

The second command verifies the official macOS arm64 SS3 v3.30.26 executable
SHA256 and committed input checksums, copies inputs into `.local/ss3/Fished`,
removes any stale generated Report.sso, and runs `../ss3 -nohess -stopph 0`.
It requires the completion message as well as the versioned report: SS3 may
return exit status zero on fatal input errors. It compares the freshly parsed
output with the committed reference, then with the installed R/Rust entry
point. It writes per-cell `difference.csv` and `summary.csv` in the run folder.
No r4ss dependency or input generation is needed for normal replay.

`inst/extdata/ss3-fished/` preserves the five actual inputs, raw report excerpts,
and extracted `reference.csv`. `docs/ss3-fished-sha256.txt` pins the input bytes;
`docs/ss3-binary-sha256.txt` pins the executable. The reference CSV is 250
reported values, not output recomputed from an R model. The original Simple
fixture is preserved separately. Source and model licenses were verified
previously; the derived inputs/reference output are CC0.

Development builder: `Rscript scripts/build-ss3-fished.R` with r4ss 1.44.0 and
the original pinned Simple inputs already in `.local/ss3/Simple`. It verifies
the three baseline files it reads. Rebuilding reproduces the committed input
checksums. `--record` on ss3-fished.sh deliberately records reference CSV values
after comparison passes; normal replay never updates them.

## Matched assumptions

| Quantity | Fixed convention in both models |
|---|---|
| Population | One sex (`Nsexes=1`, no half-female multiplier), one area, annual season, one growth pattern/platoon, ages 0:40 with 40+ accumulator |
| Calendar | SS3 years 2000 and 2001; primary comparison is fishing year 2000 and its next-year beginning population |
| Recruitment | SR function 4 (constant), log R0 = 7, R = exp(7); regime = 0; no recruitment deviations or bias adjustment |
| Initialization | Unfished equilibrium under M = 0.1, explicit plus group, no initial fishing catch |
| Fishing | SS3 F method 2, setup `0.3 -1 0`: fixed instantaneous F = 0.3; no hybrid tuning or catch conditioning |
| Selectivity | Size pattern 0 and age pattern 11, min age 2 and max age 40; both fishery and survey have s=0 for ages 0:1, s=1 for 2:40 |
| Removals | No discards or retention losses; selected, dead and retained catch coincide |
| Weights | Empirical w[a] = 0.2 + 0.1*a for population, fishery and survey, constant over years; no growth-weight translation |
| Spawning | Month 7 = t=0.5; maturity/fecundity input at fleet -2 is w[a] * I(a>=3); output SpawnBio therefore matches RuSSt's spawning biomass definition |
| Survey | Biomass units, month 7, same age selectivity/weights as fishery; fixed log q = -1, q=exp(-1), no float/power/extra error or bias adjustment |
| Index stabilizer | SS3 lognormal branch computes log(selected biomass + 1e-6), then adds log q; RuSSt fixture explicitly supplies `index_epsilon=1e-6` |
| Estimation | All scientific parameters fixed; only dummy parameter is active with `-stopph 0`; benchmarks, forecasts and bootstraps disabled |

SS3 catch observations are arbitrary positive 1000 values, which trigger fixed
F parameter creation. The expected catch is about 3101.69, demonstrating it is
not being tuned to the observed 1000. Likelihoods are not compared; the current
RuSSt observation SDs/objective are not a claim to reproduce SS3's likelihood.
The second year exists to obtain a genuine next-year population, not a forecast.

Units follow [SS3 manual section 7.2](https://nmfs-ost.github.io/ss3-doc/SS330_User_Manual_release.html):
N, recruitment and number removals are in thousands of fish; weights are kg;
biomass/catch/spawning output is tonnes, and this fixed-q biomass index is in
scaled tonnes. Thus (thousands of fish)*(kg/fish) is numerically tonnes. No
additional factor of 1000 is applied in the comparison. RuSSt is unit agnostic
and uses these same numerical units for this fixture. M/F/Z are per year.

## Source conventions checked

Pinned implementation commit: `25bab0242fe1ac044db2bd7eb08f7f3613016ad9`.

- [SS_readcontrol_330.tpl](https://github.com/nmfs-ost/ss3-source-code/blob/25bab0242fe1ac044db2bd7eb08f7f3613016ad9/SS_readcontrol_330.tpl#L2709): method 2 reads initial F, phase and detail count; negative phase fixes F. Maturity option 5 reads empirical fecundity (the old r4ss label saying "disabled" was corrected in generated comments).
- [SS_recruit.tpl](https://github.com/nmfs-ost/ss3-source-code/blob/25bab0242fe1ac044db2bd7eb08f7f3613016ad9/SS_recruit.tpl#L73): SR function 4 returns virgin recruitment; apply_recdev excludes its bias correction.
- [SS_popdyn.tpl](https://github.com/nmfs-ost/ss3-source-code/blob/25bab0242fe1ac044db2bd7eb08f7f3613016ad9/SS_popdyn.tpl#L1276): Z=M+sum(F*dead selectivity); integrated exposure is (1-exp(-Z))/Z, used in Baranov catch. Lines 1460 onward apply spawning mortality at its fractional time; lines 1575 onward age survivors and accumulate both sources into the plus group.
- [SS_expval.tpl](https://github.com/nmfs-ost/ss3-source-code/blob/25bab0242fe1ac044db2bd7eb08f7f3613016ad9/SS_expval.tpl#L260): empirical survey weights produce selected biomass; lines 400–459 establish fixed log q and the explicit lognormal 1e-6 stabilizer.
- [SS_write_report.tpl](https://github.com/nmfs-ost/ss3-source-code/blob/25bab0242fe1ac044db2bd7eb08f7f3613016ad9/SS_write_report.tpl#L3088): numbers report distinguishes `B` and `M`, VIRG/INIT/TIME; F_AT_AGE is Hrate * selected numbers; CATCH_AT_AGE is dead catch (equal to retained catch in this fixture).

## Time labels and extraction

- `NUMBERS_AT_AGE`, `2000 B TIME`: true fishing-year beginning numbers.
- `2000 M TIME`: midyear numbers. The R comparison computes this diagnostic
  from Rust's starting numbers and returned Z at t=0.5.
- `2001 B TIME`: **next-year beginning numbers**, after survivors age, incoming
  and retained-oldest survivors accumulate in the plus group, and new age-0
  recruitment enters. This is not a same-age year-end survivor vector.
- Rust `end_numbers[1, ]` is N(2000,a)*exp(-Z(2000,a)), before those operations.
  Its identity with the next-start vector after ageing/recruitment is tested.
  No direct SS3 same-age end-year survivor row is claimed.
- F uses `F_AT_AGE`; Z uses `Report_Z_by_area_morph_platoon_2 With_fishery`.
  SS3's `Z_AT_AGE_Annual_2` summary has `_` at the plus age, so it cannot check
  all ages. The area/morph table reports the actual full Z vector.
- Catch numbers at age use `CATCH_AT_AGE`, Type=dead, year 2000; total catch uses
  `CATCH report:15` columns dead_bio/dead_num. Survey uses INDEX_2 Exp; spawning
  uses TIME_SERIES SpawnBio. No VIRG or INIT row is used for fished dynamics.

## Discrepancies and precision

The default SS3 text report prints six significant digits. Each nonzero
reference value v gets an absolute bound
`0.5 * 10^(floor(log10(abs(v))) - 5) + 1e-10*abs(v)`; the small final term is
floating-point allowance. Zeros use 1e-12. This is half one printed last-place
unit, not a loose model-fit tolerance. No parameters are fit during comparison.

| Compared values | Maximum absolute difference | Maximum relative difference |
|---|---:|---:|
| 2000 start N, 2001 next-start N | 0.00315843 | 3.43609e-6 |
| 2000 midyear N | 0.000467865 | 3.43609e-6 |
| F-at-age and Z-at-age | 0 | 0 |
| Dead catch numbers at age | 0.000436281 | 3.91808e-6 |
| Total dead catch biomass | 0.00266952 | 8.60666e-7 |
| Total dead catch numbers | 0.00254567 | 1.09122e-6 |
| Expected biomass index | 0.00225620 | 5.97154e-7 |
| Spawning biomass | 0.00129151 | 1.29457e-7 |

All 250 values pass their individual print bounds. Maximum bound utilization
is 0.999228. Example: Rust catch = 3101.69266952 versus printed SS3 3101.69;
Rust spawning biomass = 9976.33129151 versus SS3 9976.33. Full numeric summary
is in ss3-fished-summary.csv. Agreement at this precision does not establish
machine-precision equivalence. Before the extension, the index definition
also differed by q*1e-6 = 3.6787944e-7, which text precision could not diagnose;
source review identified and explicitly matched it rather than hiding it.

SS3 run completed with objective 120.548025, one warning about disabled
forecast output and one note about suppressed ss_new/mceval output. These are
recorded run diagnostics, not a validated RuSSt objective comparison.

Independent R tests remain in place and cover the new F/Z/end-number matrices
and the index epsilon, including a large epsilon that cannot be masked by
print rounding. Negative comparison controls detect wrong F, wrong survey
time and mislabelled end survivors as next-year numbers.

Next: a ten-year fixed-parameter replay and additional selectivity/timing cases,
then explicit componentwise likelihood conventions and gradients.
