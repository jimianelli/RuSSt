# integrated native halibut dynamics and observations match independent R

    Code
      halibut_objective(x$model, replace(x$p, 508, 0.1))
    Condition
      Error in `halibut_objective()`:
      ! Main recruitment deviations must sum to zero.

# native bounded nonlinear fitting recovers an identifiable population parameter

    Code
      fit_halibut(m, initial, threads = 0)
    Condition
      Error in `fit_halibut()`:
      ! Invalid native fitting controls.
