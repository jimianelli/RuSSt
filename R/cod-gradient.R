#' Reverse-mode derivatives of the supported Pacific cod objective
#' @inheritParams cod_objective
#' @param active_only Record derivatives only for entries with positive input
#'   phase. Fixed-slot derivatives are zero in this mode. The default preserves
#'   all unconstrained slot derivatives; native fitting uses active recording.
#' @return Value, unconstrained derivatives in canonical historical slot order,
#'   zero-sum tangent derivatives (fixed slots zero), and tape node count.
#' @details The main recruitment tangent subtracts the mean derivative over its
#'   fifty entries. This is a gradient on the zero-sum subspace, not the
#'   internal sine-bound parameter gradient printed by ADMB, which also includes
#'   an algorithmic boundary-barrier derivative absent from this objective. Derivatives are
#'   computed in Rust through growth, initialization, recruitment, hybrid fishing
#'   and all historical likelihood components. No Hessian is returned.
#' @export
cod_gradient <- function(model, parameters = model$start, active_only = FALSE) {
  .checked_cod_parameters(model, parameters)
  stopifnot(is.logical(active_only), length(active_only) == 1L, !is.na(active_only))
  o <- if (active_only) {
    .C(C_russt_cod_gradient_active, as.integer(length(model$packet)), model$packet,
       as.double(parameters), as.double(model$controls), as.integer(model$phase > 0),
       result = double(209), status = integer(1))
  } else {
    .C(C_russt_cod_gradient, as.integer(length(model$packet)), model$packet,
       as.double(parameters), as.double(model$controls), result = double(209),
       status = integer(1))
  }
  if (o$status != 0L) stop('Native cod reverse derivative rejected numerical result.')
  raw <- stats::setNames(o$result[2:208], names(model$start))
  tangent <- raw
  tangent[59:108] <- tangent[59:108] - mean(tangent[59:108])
  tangent[model$phase <= 0] <- 0
  list(value = o$result[1], gradient = tangent, unconstrained_gradient = raw,
       nodes = o$result[209])
}
