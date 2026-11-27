# survey inputs reject invalid timing and selectivity

    Code
      annual_model(c(7, -1), within(d, index_timing <- 1.1))
    Condition
      Error in `annual_model()`:
      ! Invalid dimensions, bounds, or nonfinite model data.

---

    Code
      annual_model(c(7, -1), within(d, index_selectivity <- c(0, 1)))
    Condition
      Error in `annual_model()`:
      ! Invalid dimensions, bounds, or nonfinite model data.

---

    Code
      annual_model(c(7, -1), within(d, index_selectivity <- rep(NA_real_, 41)))
    Condition
      Error in `annual_model()`:
      ! Invalid dimensions, bounds, or nonfinite model data.
