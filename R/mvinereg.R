#' Multivariate vine regression models
#'
#' Sequential estimation of a single multivariate vine regression model.
#'
#' @param formula an object of class "formula" with at least two numeric
#'   responses and at least one predictor.
#' @param data data frame (or object coercible by [as.data.frame()]) containing
#'   the variables in the model.
#' @param family_set see `family_set` argument of [rvinecopulib::bicop()].
#' @param selcrit selection criterion based on conditional log-likelihood.
#'   \code{"bic"} is the default; other choices are \code{"aic"} and
#'   \code{"loglik"}, which imposes no correction.
#' @param par_1d list of options passed to [kde1d::kde1d()], must be one value
#'   for each margin.
#' @param weights optional vector of weights for each observation.
#' @param cores integer; the number of cores to use for computations.
#' @param ... further arguments passed to [rvinecopulib::bicop()].
#' @param uscale if TRUE, mvinereg assumes that marginal distributions have been
#'   taken care of in a preliminary step.
#' @param selection_method method used to score covariate candidates. The
#'   default, \code{"response_edges"}, scores the newly fitted response edges;
#'   \code{"full_vine"} additionally refits and scores the response vine for
#'   every candidate.
#' @param trace non-negative numeric value. If positive, print candidate scores
#'   and the selected candidate at each selection step.
#'
#' @return An object of class mvinereg. It is a list containing the elements
#'   \describe{ \item{formula}{the formula used for the fit.}
#'   \item{selcrit}{criterion used for variable selection.}
#'   \item{model_frame}{the data used to fit the regression model.}
#'   \item{margins}{list of marginal models.}
#'   \item{vine}{an [rvinecopulib::vinecop_dist()] object containing the fitted
#'   vine.} \item{stats}{fit statistics such as conditional
#'   log-likelihood/AIC/BIC and p-values for each covariate's contribution.}
#'   \item{order}{order of the covariates chosen by the variable selection
#'   algorithm.} \item{selected_vars}{indices of selected variables.}
#'   \item{selection_method}{candidate-scoring method used for the fit.}
#'   \item{selection_score}{final value of the higher-is-better selection
#'   score.} \item{selection_trace}{candidate scores and choices at each step.}
#'   \item{predictor_schema}{metadata used to reproduce factor expansion for
#'   new data.} }
#'   `summary.mvinereg()` shows the response margins, each selected variable,
#'   and the response-vine contribution. Predictor p-values use a likelihood
#'   ratio approximation; margin and response-vine p-values are not reported.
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
#' # inspect model
#' summary(fit)
#'
#' # compare candidate-scoring approaches
#' fit_full <- mvinereg(cbind(U1, U2, U3) ~ U4 + U5 + U6,
#'                      data = data, family_set = "parametric",
#'                      selcrit = "bic", uscale = TRUE,
#'                      selection_method = "full_vine", trace = 1)
#' fit$order
#' fit_full$order
#' 
#' @export
#'
#' @importFrom kde1d kde1d pkde1d
#' @importFrom stats model.frame logLik model.response
#' @importFrom utils modifyList
#' @importFrom rvinecopulib bicop vinecop
#' @importFrom Rcpp sourceCpp
#' @useDynLib mvinereg, .registration = TRUE
mvinereg <- function(formula, data, family_set = "parametric", selcrit = "bic",
                     par_1d = list(), weights = numeric(),
                     cores = 1, ..., uscale = FALSE,
                     selection_method = c("response_edges", "full_vine"),
                     trace = 0) {
  selection_method <- match.arg(selection_method)
  if (!is.numeric(trace) || length(trace) != 1L || is.na(trace) ||
      !is.finite(trace) || trace < 0)
    stop("'trace' must be a finite, non-negative numeric scalar")
  # remove unused variables
  if (!missing(data)) {
    mf <- model.frame(formula, data)
  } else {
    mf <- model.frame(formula, parent.frame())
  }
  response <- model.response(mf)
  if (!is.numeric(response))
    stop("responses must be numeric")
  if (!is.matrix(response) || ncol(response) < 2L)
    stop("'formula' must specify at least two responses using a matrix response")
  response_names <- colnames(response)
  if (is.null(response_names) || anyNA(response_names) ||
      any(response_names == "") || anyDuplicated(response_names))
    stop("responses must have non-empty, unique column names")

  predictors <- mf[-1L]
  if (ncol(predictors) < 1L)
    stop("'formula' must specify at least one predictor")
  if (any(vapply(predictors, is.factor, logical(1))) && uscale)
    stop("factors are not allowed with uscale = TRUE")

  expanded <- expand_predictors(predictors, reserved_names = response_names)
  mfx <- cbind(
    as.data.frame(response, check.names = FALSE),
    expanded$data
  )
  d <- ncol(response)
  p <- ncol(mfx) - d
  var_types <- rep("c", d + p)
  var_types[sapply(mfx, is.ordered)] <- "d"

  # Use bicop() to leverage its comprehensive parameter validation
  # rather than duplicating validation logic here
  arg <- list(
    data = t(c(0.5, 0.5)),
    family_set = family_set,
    selcrit = selcrit,
    cores = cores,
    par_method = "mle",
    nonpar_method = "quadratic",
    mult = 1,
    psi0 = 0.9,
    presel = TRUE,
    keep_data = FALSE
  )
  ctrl <- do.call(
    bicop,
    modifyList(arg, list(...))
  )$controls
  ctrl$weights <- numeric()
  
  # We assume no order given
  if (!uscale) {
    par_1d <- process_par_1d(mfx, par_1d)
    margins <- fit_margins_cpp(prep_for_kde1d(mfx),
                               sapply(mfx, nlevels),
                               mult = par_1d$mult,
                               xmin = par_1d$xmin,
                               xmax = par_1d$xmax,
                               bw = par_1d$bw,
                               deg = par_1d$deg,
                               weights = weights,
                               cores)
    margins <- finalize_margins(margins, mfx)
    u <- to_uscale(mfx, margins)
  } else {
    margins <- lapply(1:(d + p), function(x) list(edf = NA, loglik = NA))
    u <- as.matrix(mfx)
  }
  
  args <- modifyList(
    ctrl,
    list(data = u, var_types = var_types, cores = cores, weights = weights,
         d = d, selection_method = selection_method)
  )

  fit <- tryCatch(
    do.call(select_cdvine_cpp, args),
    error = function(e) {
      msg <- conditionMessage(e)
      match <- regexec("candidate ([0-9]+)", msg)
      hit <- regmatches(msg, match)[[1L]]
      if (length(hit) == 2L) {
        index <- as.integer(hit[2L])
        if (!is.na(index) && index >= 1L && index <= ncol(mfx))
          msg <- sub(hit[1L], paste0(hit[1L], " [", colnames(mfx)[index], "]"),
                     msg, fixed = TRUE)
      }
      stop(msg, call. = FALSE)
    }
  )

  selection_trace <- fit$selection_trace
  selection_trace$candidate <- colnames(mfx)[selection_trace$candidate_index]
  selection_trace$improvement <- selection_trace$candidate_score -
    selection_trace$baseline_score
  selection_trace$selection_method <- selection_method
  selection_trace <- selection_trace[c(
    "step", "candidate_index", "candidate", "baseline_score",
    "candidate_score", "improvement", "chosen", "selection_method"
  )]
  if (trace > 0)
    print_selection_trace(selection_trace, selcrit)

  if (!uscale)
    margins <- margins[c(1:d, sort(fit$selected_vars))] # other margins useless

  finalize_mvinereg_object(
    formula = formula,
    selcrit = selcrit,
    model_frame = mf,
    margins = margins,
    vine = fit$vine,
    selected_vars = fit$selected_vars,
    var_nms = colnames(mfx),
    d = d,
    predictor_schema = expanded$schema,
    selection_method = selection_method,
    selection_score = fit$selection_score,
    selection_trace = selection_trace
  )
}

#' @noRd
print_selection_trace <- function(x, selcrit) {
  score_label <- switch(selcrit, loglik = "logLik", aic = "-AIC", bic = "-BIC")
  for (step in unique(x$step)) {
    rows <- x[x$step == step, , drop = FALSE]
    cat("\nStep ", step, ": baseline ", score_label, " = ",
        format(rows$baseline_score[1L], digits = 7L), "\n", sep = "")
    tab <- data.frame(
      Candidate = rows$candidate,
      Score = rows$candidate_score,
      Improvement = rows$improvement,
      check.names = FALSE
    )
    print(tab, row.names = FALSE)
    if (any(rows$chosen)) {
      winner <- rows[which(rows$chosen)[1L], ]
      cat("Selected: ", winner$candidate, " (", score_label, " = ",
          format(winner$candidate_score, digits = 7L), ")\n", sep = "")
    } else {
      cat("No candidate improves the current score; stopping.\n")
    }
  }
}

#' @noRd
#' @importFrom stats pchisq
#' @importFrom rvinecopulib as_rvine_structure
finalize_mvinereg_object <- function(formula, selcrit, model_frame, margins, vine,
                                     selected_vars, var_nms, d,
                                     predictor_schema, selection_method,
                                     selection_score, selection_trace) {
  vine$names <- c(var_nms[1:d], var_nms[sort(selected_vars)])
  nobs <- nrow(model_frame)
  vine$nobs <- nobs
  
  n_selected <- length(selected_vars)
  predictor_trees <- vine$pair_copulas[seq_len(n_selected)]
  response_trees <- if (length(vine$pair_copulas) > n_selected) {
    vine$pair_copulas[seq.int(n_selected + 1L, length(vine$pair_copulas))]
  } else {
    list()
  }
  sum_pair_field <- function(trees, field, max_edges = Inf) {
    sum(vapply(trees, function(pcs) {
      edges <- pcs[seq_len(min(length(pcs), max_edges))]
      sum(vapply(edges, `[[`, numeric(1), field))
    }, numeric(1)))
  }

  edf_margins <- sum(vapply(margins[seq_len(d)], `[[`, numeric(1), "edf"))
  edf_cop <- vapply(predictor_trees, function(tree) {
    sum_pair_field(list(tree), "npars", d)
  }, numeric(1))
  edf_response_vine <- sum_pair_field(response_trees, "npars")
  var_edf <- c(edf_margins, edf_cop, edf_response_vine)

  ll_margins <- sum(vapply(margins[seq_len(d)], `[[`, numeric(1), "loglik"))
  cll_cop <- vapply(predictor_trees, function(tree) {
    sum_pair_field(list(tree), "loglik", d)
  }, numeric(1))
  cll_response_vine <- sum_pair_field(response_trees, "loglik")
  var_cll <- c(ll_margins, cll_cop, cll_response_vine)
  
  var_caic <- -2 * var_cll + 2 * var_edf
  var_cbic <- -2 * var_cll + log(nobs) * var_edf
  var_p_value <- suppressWarnings(
    pchisq(2 * var_cll, var_edf, lower.tail = FALSE)
  )
  var_p_value[c(1L, length(var_p_value))] <- NA
  cll <- sum(var_cll, na.rm = TRUE)
  edf <- sum(var_edf, na.rm = TRUE)
  caic <- sum(var_caic, na.rm = TRUE)
  cbic <- sum(var_cbic, na.rm = TRUE)
  
  stats <- list(
    nobs = nobs,
    edf = edf,
    acll = cll,
    acaic = caic,
    acbic = cbic,
    var_edf = var_edf,
    var_cll = var_cll,
    var_caic = var_caic,
    var_cbic = var_cbic,
    var_p_value = var_p_value,
    var_labels = c(
      paste(var_nms[seq_len(d)], collapse = ", "),
      var_nms[selected_vars],
      "response vine"
    )
  )
  
  out <- list(
    formula = formula,
    selcrit = selcrit,
    model_frame = model_frame,
    margins = margins,
    vine = vine,
    stats = stats,
    order = var_nms[selected_vars],
    selected_vars = selected_vars,
    predictor_schema = predictor_schema,
    selection_method = selection_method,
    selection_score = selection_score,
    selection_trace = selection_trace
  )
  class(out) <- "mvinereg"
  out
}
