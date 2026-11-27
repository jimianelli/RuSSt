# gradient, limit status and identification are explicit

    Code
      fit_log_indices(c(0, 0), matrix(1, 2, 2), c(1, 1), c(1, 2), 1)
    Condition
      Error in `fit_log_indices()`:
      ! Rust log-index fit rejected inputs, identification or numerical result.

---

    Code
      fit_log_indices(0, matrix(1, 2, 1), c(1, 1), c(1, 2), 0)
    Condition
      Error in `fit_log_indices()`:
      ! Supply a finite matching log-index design, positive data, valid priors, starts and bounds.

---

    Code
      fit_log_indices(-5, matrix(1, 2, 1), c(1, 1), c(1, 2), 1, lower = -1, upper = 1)
    Condition
      Error in `fit_log_indices()`:
      ! Supply a finite matching log-index design, positive data, valid priors, starts and bounds.
