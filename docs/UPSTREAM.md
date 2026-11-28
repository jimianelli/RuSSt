# Upstream provenance

Verified 2026-11-26 before copying any upstream code. No SS3 implementation
source is copied into this prototype; equations were implemented independently.

- Official source: https://github.com/nmfs-ost/ss3-source-code
- Reference release: v3.30.26, published 2026-10-29.
- Tag commit: `25bab0242fe1ac044db2bd7eb08f7f3613016ad9`.
- Release: https://github.com/nmfs-ost/ss3-source-code/releases/tag/v3.30.26
- License at that tag: CC0 1.0 Universal, archived in SS3-LICENSE.txt.
  https://github.com/nmfs-ost/ss3-source-code/blob/v3.30.26/LICENSE
- Manual: https://nmfs-ost.github.io/ss3-doc/SS330_User_Manual_release.html
- ADMB executable is a separate reference tool, not linked or redistributed in
  the R package; its version output identifies ADMB 13.2 and its own copyright.

## Executed reference

Upstream test models: https://github.com/nmfs-ost/ss3-test-models
at commit `236171c9bc084a4e380731ca446fc9220f5c8a46`, CC0 verified via its
LICENSE and GitHub license metadata before downloading inputs. `models/Simple`
contains two sexes, one fishing fleet and two surveys; it is not commensurate
with the whole RuSSt annual fixture.

Downloaded official `ss3_osx_arm64` release binary. SHA256 and input hashes are
in ss3-sha256.txt. Reproduce with `scripts/ss3-reference.sh` after installing
RuSSt into `.local/library`. Inputs and full outputs stay in `.local/ss3`.
Command: `../ss3 -nohess -stopph 0`. It uses control-file initial parameters;
only the dummy parameter is active, not a fitted assessment. Exit 0;
objective 7742.936779; 3 warnings (low terminal depletion, large catch
likelihood, recruitment bias adjustment) and 2 informational notes. These are
properties of the unoptimized upstream fixture, not RuSSt fitting diagnostics.

## Initial equilibrium comparison

`inst/extdata/ss3-virgin.csv` is the first female beginning-of-year VIRG row
of NUMBERS_AT_AGE from this run, ages 0:40. Fixed M = 0.1; log total R0 =
8.81206; female fraction = 0.5. Compare RuSSt's initial equilibrium using
recruitment = exp(8.81206)/2. The maximum relative difference is
3.3181848e-6, within 5e-6 tolerance for SS3's printed precision. This checks
all ages and the plus group against an actual SS3 run. It does not compare
fished dynamics, weights, spawning, catch, index, or likelihood. The CSV is
CC0 reference output with provenance here. The committed test runs offline.

## Fixed-F fished-year milestone

The next milestone now has a separate committed fixture. See [SS3-FISHED.md](SS3-FISHED.md)
for pinned inputs, exact source conventions, 250 comparisons at print precision,
and next-year population labels. No general or objective parity is claimed.

## ADMB numerical conventions used by the integrated halibut model

ADMB 13.2 source and BSD license were inspected for the normal-CDF polynomial
and robust-exponential definitions. The equations and derivatives are
implemented independently in RuSSt; no ADMB library is linked. The BSD notice
is retained in `inst/ADMB-LICENSE.txt`. Relevant pinned source:
https://github.com/admb-project/admb/blob/admb-13.2/src/linad99/mfexpcon.cpp
and `cumdist.cpp` / `vcumdist.cpp` in that directory. The original RuSSt code
remains CC0; neighboring GPL model/AD implementations were read as references
and are neither copied nor dependencies of RuSSt.


## Pacific cod gradient-coordinate convention

ADMB 13.2 `src/linad99/boundfun.cpp` (inspected locally, upstream tag above)
uses a sine-bound transform and a Bard boundary penalty with coefficient
`1e-6/(upper-lower)`. Its derivative contributes to SS3's printed optimizer
gradients although it is absent from SS3's reported historical objective.
Equations and verification, including the recruitment zero-sum tangent, are in
[PACIFIC-COD-FIT.md](PACIFIC-COD-FIT.md). The independent RuSSt reverse engine
is used, not ADMB linkage. Existing BSD notice is retained in the package.
