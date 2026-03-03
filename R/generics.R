#' @export
print.mvinereg <- function(x, ...) {
  cat("multivariate vine regression model: ")
  n_predictors <- length(x$order)
  if (n_predictors <= 10) {
    predictors <- paste(x$order, collapse = ", ")
  } else {
    predictors <- paste(x$order[1:10], collapse = ", ")
    predictors <- paste0(predictors, ", ... (", n_predictors - 10, " more)")
  }
  names <- colnames(model.extract(x$model_frame, "response"))
  cat(paste(names, collapse = ", "), "|", predictors, "\n")
  stats <- unlist(x$stats[1:5])
  stats <- paste(names(stats), round(stats, 2), sep = " = ")
  cat(paste(stats, collapse = ", "), "\n")
  invisible(x)
}

#' @export
summary.mvinereg <- function(object, ...) {
  names <- colnames(model.extract(object$model_frame, "response"))
  data.frame(
    var = c(paste(names, collapse = ", "), object$order),
    edf = round(object$stats$var_edf, ...),
    cll = round(object$stats$var_cll, ...),
    caic = round(object$stats$var_caic, ...),
    cbic = round(object$stats$var_cbic, ...),
    p_value = formatC(object$stats$var_p_value, format = "e", ...)
  )
}