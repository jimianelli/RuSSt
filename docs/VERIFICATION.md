# Verified milestone — 2026-11-26

Host: macOS arm64, R 4.6.1, Rust/Cargo 1.94.0, Apple Clang 21.0.0.
All work is in `/Users/jim/Documents/ChatGPT/Rust/RuSSt` with its own `.git`.
No neighboring repository was edited; no remote configured or pushed.

- `./scripts/check.sh`: 3 Rust unit tests pass; source package installed into
  `.local/library`; 43 R expectations pass, 0 failures/warnings/skips.
  Tests load `library(RuSSt)` from the installed package, not a mock or R fallback.
- `inst/examples/simple.R`: fitted recruitment 1000, q 0.4, convergence 0;
  objective 1.633786e-23. Three starting points recover truth. Perturbed-data
  fits agree with an independently derived exact log-linear solution.
- Independent R reference: population and catch-at-age, catch biomass, index,
  spawning and objective match at survey fractions 0, 0.5, 1 to tolerance 1e-11.
  Rust tests additionally cover zero-fishing equilibrium and explicit plus
  group balance; R tests exercise two-age plus group and invalid data.
- `./scripts/ss3-reference.sh`: checksum-verified downloads, SS3 fixed-parameter
  run succeeds; all 41 female virgin ages match to 5e-6 relative tolerance,
  observed maximum 3.318185e-6. Annual SS3 dynamics/objective remain unverified.
- `R CMD build .` succeeds. Source archive `RuSSt_0.0.1.tar.gz` contains source
  Rust, Cargo.lock, R docs, tests, and reference CSV, without compiled artifacts.
- `NOT_CRAN=true R CMD check --no-manual RuSSt_0.0.1.tar.gz`: 0 errors,
  1 warning, 0 notes. Examples and tests pass. Warning detects `_exit`, `exit`
  and `abort` symbols in the linked Rust standard library. This has not been
  suppressed; CRAN readiness requires resolving it. Check log is in
  `RuSSt.Rcheck/00check.log` (ignored local output).
- Roxygen documentation generated. Posit Air 0.13.0 downloaded locally with
  SHA256 verification and `air format .` completed. No global tool changes.
- `pkgdown::check_pkgdown()` stops because no site URL exists. Reference topics
  are listed in `_pkgdown.yml`; no documentation site was published or invented.
- Linux and Windows builds, automatic differentiation, uncertainty, SS3 input
  parsing and broader SS3 parity have not been tested/implemented.

Project registration: available Codex tools listed existing projects but did
not expose a new local-project registration action. RuSSt is prepared with
README and AGENTS instructions; adding the folder through the official app UI
remains a manual step. No Codex internal state was edited.

Next milestone: the commensurate one-year fished SS3 fixture specified in
ROADMAP.md, before generalizing the optimizer or adding length structure.
