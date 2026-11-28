#' Fit the supported Pacific cod historical model with native reverse derivatives
#' @inheritParams cod_objective
#' @param max_iterations Maximum native BFGS iterations per estimation phase.
#' @param tolerance Maximum sine-coordinate tangent gradient for convergence.
#' @param phased Whether to activate parameters in their original input phases.
#' @param curvature_threads Requested Rust workers for the independent
#'   phase-start curvature probes, from 1 to 16. The available CPU count can
#'   lower this limit. Use 1 for serial probes.
#' @return Parameters, objective, convergence flag, gradient diagnostic, counts
#'   and a phase table, plus curvature probe counts, elapsed time and worker
#'   limit. A false convergence flag must not be treated as a fit.
#' @details All optimization and derivatives run in Rust. Bounds and the main
#'   recruitment zero-sum intersection are projected explicitly. Biology is reused
#'   within each evaluation and only the current phase's active derivatives are
#'   recorded; fixed parameters keep their supplied values. The optimizer
#'   uses SS3's phase criteria (10 in phases 1--2, 1 before the final
#'   phase, and the requested final tolerance). Its per-phase iteration budget
#'   differs from ADMB's evaluation budgets. The optimizer
#'   is projected inverse-BFGS with an Armijo line search and diagonal curvature
#'   scaling. It differs from ADMB's optimizer; its gradient diagnostic uses the
#'   interior sine-bound scale for comparison, excluding ADMB's tiny algorithmic
#'   boundary barrier. The fit minimizes the reported historical objective.
#'   Call [cod_hessian()] with the fitted parameters for local curvature and
#'   parameter uncertainty.
#' @export
fit_pacific_cod <- function(model, parameters = model$start,
                            max_iterations = 1000L, tolerance = 1e-4,
                            phased = TRUE, curvature_threads = 4L) {
  .checked_cod_parameters(model, parameters)
  stopifnot(length(max_iterations)==1, is.finite(max_iterations),
    max_iterations >= 1, max_iterations == as.integer(max_iterations),
    length(tolerance)==1, is.finite(tolerance), tolerance>0,
    is.logical(phased), length(phased)==1, !is.na(phased),
    is.numeric(curvature_threads), length(curvature_threads)==1,
    is.finite(curvature_threads), curvature_threads %in% 1:16)
  o <- .C(C_russt_cod_fit, as.integer(length(model$packet)), model$packet,
    parameters = as.double(parameters), as.double(model$lower),
    as.double(model$upper), as.integer(model$phase), model$controls,
    c(as.double(max_iterations), tolerance, as.double(phased), as.double(curvature_threads)),
    diagnostics = double(69), status = integer(1))
  if (o$status != 0L) stop('Native Pacific cod fit rejected a numerical result.')
  d <- o$diagnostics
  phases <- as.data.frame(matrix(d[7:66], ncol=6, byrow=TRUE))
  names(phases) <- c('phase','active_entries','objective','iterations',
                     'gradient_before_last_step','stopping_code')
  phases <- phases[phases$phase>0,,drop=FALSE]
  list(parameters = stats::setNames(o$parameters, names(model$start)), value=d[1],
    initial_value=d[2], iterations=d[3], value_evaluations=d[4],
    gradient_evaluations=d[5], max_internal_gradient=d[6],
    converged=d[6]<=tolerance, phases=phases,
    curvature_evaluations=d[67], curvature_seconds=d[68],
    curvature_threads=as.integer(d[69]))
}
