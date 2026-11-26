# RuSSt 0.0.1

* `annual_model()` now supports an explicit index biomass epsilon and exposes end-of-year survivors before ageing, fishing mortality and total mortality at age, with fixed-F SS3 reference checks.
* `annual_model()` calls the native Rust core for annual population dynamics and a catch/index objective.
* `fit_annual()` fits recruitment scale and catchability using the Rust objective.
* `synthetic_example()` supplies a deterministic verification fixture.
