# invalid dimensions and numerical values fail before crossing ABI

    Code
      annual_model(log(x$truth), bad)
    Condition
      Error in `annual_model()`:
      ! Invalid dimensions, bounds, or nonfinite model data.

---

    Code
      annual_model(log(x$truth), bad)
    Condition
      Error in `annual_model()`:
      ! Invalid dimensions, bounds, or nonfinite model data.

---

    Code
      annual_model(c(1000, 0), x$data)
    Condition
      Error in `annual_model()`:
      ! Parameter transform overflow.

---

    Code
      annual_model(log(x$truth), bad)
    Condition
      Error in `annual_model()`:
      ! Rust model rejected inputs or numerical result.

---

    Code
      fit_annual(x$data, c(-1, 1))
    Condition
      Error in `fit_annual()`:
      ! Invalid starting values.

