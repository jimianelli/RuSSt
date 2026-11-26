# Ten-year fixed-parameter replay

Run `scripts/check.sh`, then `scripts/ss3-tenyear.sh` on macOS arm64.
The official v3.30.26 executable and committed input hashes are verified before
running. `scripts/build-ss3-tenyear.R` deterministically derives inputs from the
committed one-year fixture without r4ss or downloads.

Primary replay: actual fishing years 2000:2009. An eleventh actual year (2010)
provides the genuine next-start population after the tenth fishing year;
benchmarks and forecasts remain off. F by year 2000:2010 is
0.05, 0.15, 0.30, 0.12, 0.45, 0.08, 0.25, 0.35, 0.18, 0.40, 0.11.
Method 2 detailed entries fix each F at phase -1; no catch tuning/optimization.
Catch observations are positive 1000 with log SE .2; survey observations 1000
with log SE .2. Other assumptions, timing, units and source conventions are
exactly those documented in SS3-FISHED.md. This does not add selectivity or
boundary-timing coverage: the shared step selectivity and t=.5 remain fixed.

All 2,500 values agree within the existing individual half-last-printed-digit
bounds: true start/midyear/next-start N, F, Z, catch numbers at age, total catch
biomass/numbers, expected biomass index and spawning biomass. Six-significant-
digit SS3 output limits the conclusion; maximum relative discrepancy is
4.790712e-6 (catch-at-age); maximum print-bound utilization is .999228.
The numeric component summary is ss3-tenyear-summary.csv. The comparator writes
per-cell differences into `.local/ss3/TenYear/difference.csv` on every run.

Offline installed-package tests also match the independent vectorized R oracle
for all eleven simulated years and check plus-group survivor accumulation.
Negative controls detect cyclic year shifts, reversed ages, catch biomass
scaled by 1000 and replacing the F history by constant .3. No wrong case is
accepted by widening the tolerance. Pre-ageing end survivors retain their own
label; they are never treated as next-start numbers.

The committed input and reference files are in inst/extdata/ss3-tenyear, CC0,
derived from the pinned upstream Simple lineage documented in UPSTREAM.md.
The input checksum manifest is ss3-tenyear-sha256.txt. Normal replay does not
update reference.csv; explicit --record is a development action after checks.
