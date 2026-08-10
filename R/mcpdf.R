#' Multivariate conditional PDF
#'
#' Calculates the multivariate conditional density \eqn{c_{V_1, \dots, V_d | \mathbf{U}}}
#' of the responses \eqn{(V_1, \dots, V_d)} given covariates \eqn{\mathbf{U}}.
#'
#' @param object an object of class \code{mvinereg}.
#' @param newdata data.frame containing the response values and the source
#'   predictors selected by the model. Unselected predictors may be omitted.
#' @param cores integer; the number of cores to use for computations.
#'
#' @examples
#' # load sample data
#' data(data)
#'
#' # fit vine regression model
#' (fit <- mvinereg(cbind(U1, U2, U3) ~ U4 + U5 + U6,
#'                   data = data,
#'                   family_set = "parametric",
#'                   selcrit = "bic",
#'                   uscale = TRUE))
#'
#' # calculate multivariate conditional PDF
#' mcpdf(fit, data[1:5,])
#'
#' @export
mcpdf <- function(object, newdata, cores = 1) {
  d <- ncol(model.extract(object$model_frame, "response"))
  newdata <- prepare_newdata(newdata, object, use_response = TRUE)
  dens_marg <- if (inherits(object$margins[[1]], "kde1d")) {
    mpdf <- 1
    for (i in 1:d) {
      mpdf = mpdf * kde1d::dkde1d(newdata[, i], object$margins[[i]])
    }
    mpdf
  } else {
    1
  }
  newdata <- to_uscale(newdata, object$margins)
  m_cond_dens_cpp(as.matrix(newdata), object$vine, d, cores) * dens_marg
}
