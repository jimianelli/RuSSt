# invalid states and Pope rate semantics are rejected

    Code
      fleet_step(n, m, h, 1, method = "invalid")
    Condition
      Error in `match.arg()`:
      ! 'arg' should be one of "baranov", "pope"

---

    Code
      fleet_step(n, m, array(0.6, c(1, 2, 2)), 1, method = "pope")
    Condition
      Error in `fleet_step()`:
      ! Pope dead harvest fractions must sum to less than one in every group and age.

---

    Code
      fleet_step(n, m, array(0.1, c(2, 2, 1)), 1)
    Condition
      Error in `fleet_step()`:
      ! Supply finite nonnegative group-by-age states, matching fleet rates and one recruitment per group.

---

    Code
      fleet_step(n, m, h, c(1, 2))
    Condition
      Error in `fleet_step()`:
      ! Supply finite nonnegative group-by-age states, matching fleet rates and one recruitment per group.

---

    Code
      fleet_step(n, m, array(NA_real_, c(1, 2, 2)), 1)
    Condition
      Error in `fleet_step()`:
      ! Supply finite nonnegative group-by-age states, matching fleet rates and one recruitment per group.

---

    Code
      fleet_step(n, matrix(-0.1, 1, 2), h, 1)
    Condition
      Error in `fleet_step()`:
      ! Supply finite nonnegative group-by-age states, matching fleet rates and one recruitment per group.
