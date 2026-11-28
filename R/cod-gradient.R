#' Reverse-mode derivatives of the supported Pacific cod objective
#' @inheritParams cod_objective
#' @return Value, unconstrained derivatives in canonical historical slot order,
#'   zero-sum tangent derivatives (fixed slots zero), and tape node count.
#' @details The main recruitment tangent subtracts the mean derivative over its
#'   fifty entries. This is a gradient on the zero-sum subspace, not the
#'   internal sine-bound parameter gradient printed by ADMB, which also includes
#'   an algorithmic boundary-barrier derivative absent from this objective. Derivatives are
#'   computed in Rust through growth, initialization, recruitment, hybrid fishing
#'   and all historical likelihood components. No Hessian is returned.
#' @export
cod_gradient <- function(model, parameters = model$start) {
  .checked_cod_parameters(model, parameters)
  o <- .C(C_russt_cod_gradient, as.integer(length(model$packet)), model$packet,
    as.double(parameters), as.double(model$controls), result = double(209),
    status = integer(1))
  if (o$status != 0L) stop('Native cod reverse derivative rejected numerical result.')
  raw <- stats::setNames(o$result[2:208], names(model$start))
  tangent <- raw
  tangent[59:108] <- tangent[59:108] - mean(tangent[59:108])
  tangent[model$phase <= 0] <- 0
  list(value = o$result[1], gradient = tangent, unconstrained_gradient = raw,
       nodes = o$result[209])
}
