# recruitment inputs reject unsupported dimensions and configurations

    Code
      annual_model(c(7, -1), within(d, sigma_R <- 0))
    Condition
      Error in `annual_model()`:
      ! Recruitment deviations require Beverton-Holt, one finite deviation and bias in [0,1] per spawning year, and positive sigma_R.

---

    Code
      annual_model(c(7, -1), within(d, recruitment_deviations <- 0))
    Condition
      Error in `annual_model()`:
      ! Recruitment deviations require Beverton-Holt, one finite deviation and bias in [0,1] per spawning year, and positive sigma_R.

---

    Code
      annual_model(c(7, -1), within(d, recruitment_bias <- rep(1.1, 100)))
    Condition
      Error in `annual_model()`:
      ! Recruitment deviations require Beverton-Holt, one finite deviation and bias in [0,1] per spawning year, and positive sigma_R.

---

    Code
      annual_model(c(7, -1), within(d, recruitment_deviations <- NULL))
    Condition
      Error in `annual_model()`:
      ! Recruitment deviations require Beverton-Holt, one finite deviation and bias in [0,1] per spawning year, and positive sigma_R.

---

    Code
      annual_model(c(7, -1), within(d, recruitment_model <- "constant"))
    Condition
      Error in `annual_model()`:
      ! Recruitment deviations require Beverton-Holt, one finite deviation and bias in [0,1] per spawning year, and positive sigma_R.

---

    Code
      recruitment_gradient(c(7, -1), synthetic_example()$data)
    Condition
      Error in `recruitment_gradient()`:
      ! recruitment_gradient() requires Beverton-Holt recruitment.

---

    Code
      fit_recruitment(ss3_bh_data())
    Condition
      Error in `fit_recruitment()`:
      ! fit_recruitment() requires Beverton-Holt with deviations and at least two years.
