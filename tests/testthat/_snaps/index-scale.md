# index estimation rejects incomplete or unidentified inputs

    Code
      index_scale(c(-1, -2), c(10, 20), c(1, 2), 0.2)
    Condition
      Error in `index_scale()`:
      ! Supply finite log q, positive complete index data, valid group IDs and nonnegative weights.

---

    Code
      index_scale(-1, c(10, 20), c(0, 2), 0.2)
    Condition
      Error in `index_scale()`:
      ! Supply finite log q, positive complete index data, valid group IDs and nonnegative weights.

---

    Code
      index_scale(-1, c(10, 20), c(1, 2), 0.2, weight = 0)
    Condition
      Error in `index_scale()`:
      ! Every catchability group needs positive total weight.

---

    Code
      index_scale(-1, c(10, 20), c(1, 2), 0.2, group = c(1, 1.5))
    Condition
      Error in `index_scale()`:
      ! Supply finite log q, positive complete index data, valid group IDs and nonnegative weights.

---

    Code
      fit_index_scale(-3, c(10, 20), c(1, 2), 0.2, lower = -2, upper = 0)
    Condition
      Error in `fit_index_scale()`:
      ! Log-q starts must lie inside finite matching bounds.
