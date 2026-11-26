# unsupported composition and observation inputs fail explicitly

    Code
      multinomial_nll(c(0, 1), c(0.5, 0.5), 100)
    Condition
      Error in `multinomial_nll()`:
      ! Supply normalized positive bins and positive effective N.

---

    Code
      multinomial_nll(c(0.6, 0.4), c(0.5, 0.6), 100)
    Condition
      Error in `multinomial_nll()`:
      ! Supply normalized positive bins and positive effective N.

---

    Code
      observation_nll(0, 80, 0.2, "ss3_catch")
    Condition
      Error in `observation_nll()`:
      ! Invalid positive observations, predictions or log SD.
