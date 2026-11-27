# Pacific halibut external assessment test candidate

Status: sources found; **not yet an executable RuSSt regression test**. No
halibut fit, SS3 run, parity result or performance comparison is claimed.
The source catalogue is `external-cases/pacific-halibut.csv` beside this file.
It contains URLs/identifiers only, not copied assessment inputs or observations.

## Official inputs found

The [IPHC stock-assessment page](https://www.iphc.int/research/stock-assessment/)
provides four 2025 SS3 data listings, released 19 December 2025:

| Document | Model | Official listing |
|---|---|---|
| IPHC-2026-SA-03 | Areas-as-fleets, long series | [PDF](https://www.iphc.int/uploads/2025/12/IPHC-2026-SA-03.pdf) |
| IPHC-2026-SA-04 | Areas-as-fleets, short series | [PDF](https://www.iphc.int/uploads/2025/12/IPHC-2026-SA-04.pdf) |
| IPHC-2026-SA-05 | Coastwide, long series | [PDF](https://www.iphc.int/uploads/2025/12/IPHC-2026-SA-05.pdf) |
| IPHC-2026-SA-06 | Coastwide, short series | [PDF](https://www.iphc.int/uploads/2025/12/IPHC-2026-SA-06.pdf) |

Selected first candidate: **coastwide short-series (SA-06)**, to avoid the
additional areas-as-fleets structure and longer historical span initially.
The published global setup lists 1992–2025, one annual season, January spawning,
two sexes, accumulator age 30 (ages 0:30), one area and seven fleet records.
Six are catch fleets; one is a survey. Catch biomass units are thousands of
pounds, not metric tonnes. These are catalogue/compatibility facts from the
PDF, not results from running an assessment.

## Explicit blockers

1. The IPHC source page asks users to obtain permission for analysis. Its exact
   relevant phrase is: "for permission to use them for any analysis."
   Confirmation of existing permission has been requested from Jim; it has not
   been assumed. No Secretariat message has been sent. Local use permission
   does not automatically establish permission to redistribute inputs or
   derived regression data, so keep those outside package/commits until scope
   is known. IPHC inputs are not covered by this project's CC0 declaration or
   by the SS3 source-code license.
2. The verified SA-06 link is a 35-page PDF data listing, not a runnable bundle.
   No control section was found in that listing. A complete machine-readable
   model still needs its actual data, control, starter, forecast, empirical
   weight-at-age and any other referenced files, plus the intended SS3 version
   and parameter-start convention. Do not invent a control file or reconstruct
   missing scientific settings from RuSSt's synthetic examples. No complete
   runnable bundle was located in the searched official page/repositories.
3. RuSSt currently supports one sex/aggregate population and one fishing fleet.
   BH spawning must be interior to the year; this model lists January spawning.
   Real input compatibility also requires checking retention/discard treatment,
   time-varying sex-specific biology, compositions, fishing-mortality method,
   catch conditioning, initialization and survey units against the actual
   control file. Those choices cannot be established from the data header.

The public PDF text extraction also joins page-boundary records and numeric
composition entries. It must not be treated as a validated `data.ss` conversion.
There is no PDF-to-SS3 extraction or assessment-data analysis in this checkpoint.
The upstream SS3 test-models tree at commit
236171c9bc084a4e380731ca446fc9220f5c8a46 contains no halibut-named case; it does
not supply a verified CC0 substitute for the IPHC assessment inputs.

## Concrete test sequence once the model and permission are available

1. Keep an untouched private upstream copy under ignored
   `.local/external/iphc-2025-cw-short/original/`. Record SHA256 for every input,
   source/version, permission scope and official run instructions. Stage any
   executable runs in a separate directory; never overwrite upstream inputs.
2. Read the machine-readable files with the already available r4ss package,
   list all referenced files/features, and check dimensions, age/sex/fleet IDs,
   units, zero/missing data and timing. Preserve the thousands-of-pounds catch
   units explicitly. A metadata/import check is not a numerical parity test.
3. Run the intended official SS3 version at supplied parameter values first,
   with no estimation/Hessian. Use the pinned v3.30.26 executable only if format
   and source conventions are confirmed compatible. Reject stale reports and
   require completion/version markers, not just exit status. Document every
   necessary version adaptation in a separate working copy.
4. For a bounded native comparison, extract a single year's **actual** starting
   numbers, sex/fleet-specific F, M, selectivity and weights from that run. Add
   multi-fleet and sex support before comparing combined Z, survival and
   fleet/age removals. Initialize from the same supplied state rather than
   substituting unfished equilibrium. Keep an independent R oracle and controls
   for pounds/tonnes, fleet aggregation, sex fractions, age labels and timing.
   Any report-derived vectors remain subject to the permitted reuse scope.
5. Add spawning/recruitment, observation components and finally estimation in
   separate milestones. January timing, growth, sex structure, retention and
   composition handling need explicit support or a documented limited test.
   Do not collapse six fleets/two sexes or discard observations and call it
   the halibut assessment. Do not label a fabricated halibut-like model as the
   requested real-data test. Do not claim full model or speed parity from a
   component replay.

Acceptance for the first numerical regression: actual source/version/hash
manifest, a reproducible successful reference run, matching native/R/executable
state and units, row-specific print-precision tolerances, mismatch controls and
an explicit supported-component list. Until these exist, retain this candidate
as pending rather than adding a skipped or fabricated passing assessment test.
