# new native paths reject unsupported dimensions and controls

    Code
      hybrid_step(matrix(1, 1, 2), matrix(0.1, 1, 2), array(1, c(1, 2, 1)), array(1,
        c(1, 2, 1)), 1, 1, iterations = 0)
    Condition
      Error in `hybrid_step()`:
      ! Supply matching nonnegative states, fleet coefficients, catches, recruitment and valid hybrid controls.

---

    Code
      composition_projection(c(1, 1), matrix(0, 2, 2), c(1, 0))
    Condition
      Error in `composition_projection()`:
      ! Rust composition projection rejected an empty or invalid prediction.

---

    Code
      fit_index_variance(c(1, 0), c(1, 2), c(0.1, 0.1))
    Condition
      Error in `fit_index_variance()`:
      ! Supply matching positive index vectors, two starting values and finite ordered bounds.
