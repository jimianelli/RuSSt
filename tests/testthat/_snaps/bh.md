# BH steepness hand check and unsupported gradient are explicit

    Code
      annual_gradient(c(7, -1), ss3_bh_data())
    Condition
      Error in `annual_gradient()`:
      ! annual_gradient() supports constant recruitment only; Beverton-Holt derivatives are not implemented.

---

    Code
      annual_model(c(7, -1), d)
    Condition
      Error in `annual_model()`:
      ! Beverton-Holt requires interior spawning time and positive maturity.
