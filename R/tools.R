#' @noRd
expand_predictors <- function(data, reserved_names = character()) {
  data <- as.data.frame(data, check.names = FALSE)
  schema <- vector("list", ncol(data))
  raw_names <- character()
  values <- list()

  for (i in seq_along(data)) {
    x <- data[[i]]
    source_name <- names(data)[i]
    if (is.numeric(x) || is.ordered(x)) {
      expanded <- list(x)
      candidate_names <- source_name
    } else if (is.factor(x)) {
      levels_x <- levels(x)
      if (length(levels_x) < 2L)
        stop("factor predictor '", source_name,
             "' must have at least two levels")
      expanded <- lapply(seq.int(2L, length(levels_x)), function(k) {
        ordered(as.integer(x) == k, levels = c(FALSE, TRUE),
                labels = c("0", "1"))
      })
      candidate_names <- if (length(levels_x) == 2L) {
        source_name
      } else {
        paste(source_name, levels_x[-1L], sep = "::")
      }
    } else {
      stop("predictor '", source_name,
           "' must be numeric, ordered, or a factor")
    }

    first <- length(values) + 1L
    values <- c(values, expanded)
    raw_names <- c(raw_names, candidate_names)
    schema[[i]] <- list(
      source_name = source_name,
      class = class(x)[1L],
      levels = if (is.factor(x)) levels(x) else NULL,
      columns = seq.int(first, length(values))
    )
  }

  expanded_names <- make.unique(c(reserved_names, raw_names), sep = "..")
  expanded_names <- tail(expanded_names, length(raw_names))
  names(values) <- expanded_names
  for (i in seq_along(schema)) {
    schema[[i]]$expanded_names <- expanded_names[schema[[i]]$columns]
  }
  names(schema) <- names(data)

  list(
    data = as.data.frame(values, check.names = FALSE),
    schema = schema
  )
}

apply_predictor_schema <- function(data, schema, required_sources) {
  data <- as.data.frame(data, check.names = FALSE)
  missing <- setdiff(required_sources, names(data))
  if (length(missing))
    stop("'newdata' is missing variables ", paste(missing, collapse = ", "))

  values <- list()
  for (source_name in required_sources) {
    spec <- schema[[source_name]]
    x <- data[[source_name]]
    if (!identical(class(x)[1L], spec$class))
      stop("variable '", source_name, "' has class ", class(x)[1L],
           "; expected ", spec$class, call. = FALSE)
    if (!is.null(spec$levels) && !identical(levels(x), spec$levels))
      stop("factor predictor '", source_name,
           "' has levels incompatible with the fitted model", call. = FALSE)

    if (is.factor(x) && !is.ordered(x)) {
      expanded <- lapply(seq.int(2L, length(spec$levels)), function(k) {
        ordered(as.integer(x) == k, levels = c(FALSE, TRUE),
                labels = c("0", "1"))
      })
    } else {
      expanded <- list(x)
    }
    names(expanded) <- spec$expanded_names
    values <- c(values, expanded)
  }
  if (!length(values))
    return(data.frame(row.names = seq_len(nrow(data))))
  as.data.frame(values, check.names = FALSE)
}

process_par_1d <- function(data, pars) {
  d <- ncol(data)
  if (!is.null(pars$xmin)) {
    if (length(pars$xmin) != d)
      stop("'xmin'  must be a vector with one value for each variable")
  } else {
    pars$xmin = rep(NaN, d)
  }
  if (!is.null(pars$xmax)) {
    if (length(pars$xmax) != d)
      stop("'xmax'  must be a vector with one value for each variable")
  } else {
    pars$xmax = rep(NaN, d)
  }
  
  if (is.null(pars$bw))
    pars$bw <- NA
  if (length(pars$bw) == 1)
    pars$bw <- rep(pars$bw, d)
  if (is.null(pars$mult))
    pars$mult <- 1
  if (length(pars$mult) == 1)
    pars$mult <- rep(pars$mult, d)
  
  if (is.null(pars$deg))
    pars$deg <- 2
  if (length(pars$deg) == 1)
    pars$deg <- rep(pars$deg, d)
  
  check_par_1d(data, pars)
  pars
}

#' @importFrom assertthat assert_that
check_par_1d <- function(data, ctrl) {
  nms <- colnames(data)
  if (is.null(nms)) {
    nms <- as.character(seq_len(ncol(data)))
  }
  lapply(seq_len(NCOL(data)), function(k) {
    msg_var <- paste0("Problem with par_1d for variable ", nms[k], ": ")
    tryCatch(
      assert_that(
        is.numeric(ctrl$mult[k]), ctrl$mult[k] > 0,
        is.numeric(ctrl$xmin[k]), is.numeric(ctrl$xmax[k]),
        is.na(ctrl$bw[k]) | (is.numeric(ctrl$bw[k]) & (ctrl$bw[k] > 0)),
        is.numeric(ctrl$deg[k])
      ),
      error = function(e) stop(msg_var, e$message)
    )
    
    if (is.ordered(data[, k]) & (!is.nan(ctrl$xmin[k]) | !is.nan(ctrl$xmax[k]))) {
      stop(msg_var, "xmin and xmax are not meaningful for x of type ordered.")
    }
    
    if (!is.nan(ctrl$xmax[k]) & !is.nan(ctrl$xmin[k])) {
      if (ctrl$xmin[k] > ctrl$xmax[k]) {
        stop(msg_var, "xmin is larger than xmax.")
      }
    }
    if (!is.nan(ctrl$xmin[k])) {
      if (any(data[, k] < ctrl$xmin[k])) {
        stop(msg_var, "not all data are larger than xmin.")
      }
    }
    if (!is.nan(ctrl$xmax[k])) {
      if (any(data[, k] > ctrl$xmax[k])) {
        stop(msg_var, "not all data are samller than xmax.")
      }
    }
    if (!(ctrl$deg[k] %in% 0:2)) {
      stop(msg_var, "deg must be either 0, 1, or 2.")
    }
  })
}

prep_for_kde1d <- function(data) {
  data <- lapply(data, function(x) if (is.ordered(x)) as.numeric(x) - 1 else x)
  do.call(cbind, data)
}

finalize_margins <- function(margins, data) {
  for (k in seq_along(margins)) {
    margins[[k]]$x <- data[[k]]
    margins[[k]]$nobs <- nrow(data)
    margins[[k]]$var_name <- names(margins)[k] <- colnames(data)[k]
  }
  #margins[[1]]$loglik <- sum(log(kde1d::dkde1d(data[[1]], margins[[1]])))
  margins
}

#' transforms data to uniform scale with probability integral transform.
#' For discrete variables, the output has dimension 2*d
#' @noRd
to_uscale <- function(data, margins, add_response = FALSE) {
  if (any(sapply(margins, length) == 2)) {
    # uscale = TRUE during fitting
    if (add_response == TRUE)
      data <- cbind(0.5, 0.5, data)
    return(as.matrix(data))
  }
  u_sub <- list()
  u <- lapply(seq_along(margins), function(k) pkde1d(data[[k]], margins[[k]]))
  
  if (any(sapply(margins, function(m) nlevels(m$x) > 0))) {
    compute_u_sub <- function(k) {
      if (nlevels(margins[[k]]$x) > 0) {
        data[, k] <- ordered(data[, k], levels = levels(margins[[k]]$x))
        lv <- as.numeric(data[, k]) - 1
        lv0 <- which(lv == 0)
        lv[lv0] <- 1
        xlv <- ordered(levels(margins[[k]]$x)[lv],
                       levels = levels(margins[[k]]$x))
        u_sub <- pkde1d(xlv, margins[[k]])
        u_sub[lv0] <- 0
        return(u_sub)
      } else {
        return(u[[k]])
      }
    }
    u_sub <- lapply(seq_along(margins), compute_u_sub)
  }
  
  if (add_response) {
    u <- c(list(0.5), list(0.5), u)
    if (length(u_sub) > 0)
      u_sub <- c(list(0.5), list(0.5), u_sub)
  }
  u <- truncate_u(cbind(do.call(cbind, u), do.call(cbind, u_sub)))
  if ((length(u) == 1) & (NROW(data) > 1))
    u <- matrix(u, NROW(data))
  u
}

#' ensures that u-scale data does not contain zeros or ones.
#' @noRd
truncate_u <- function(u) {
  pmin(pmax(u, 1e-10), 1 - 1e-10)
}

#' brings newdata in a format appropriate for applying rvinecopulib functions.
#' @noRd
prepare_newdata <- function(newdata, object, use_response = FALSE) {
  newdata <- as.data.frame(newdata, check.names = FALSE)
  response <- model.extract(object$model_frame, "response")
  response_names <- colnames(response)
  selected_names <- object$order[order(object$selected_vars)]
  required_sources <- names(Filter(
    function(spec) any(spec$expanded_names %in% selected_names),
    object$predictor_schema
  ))
  required <- c(if (use_response) response_names, required_sources)
  check_var_availability(newdata, required)

  if (use_response) {
    for (i in seq_along(response_names)) {
      actual <- class(newdata[[response_names[i]]])[1L]
      expected <- class(response[, i])[1L]
      if (!identical(actual, expected))
        stop("response '", response_names[i], "' has class ", actual,
             "; expected ", expected, call. = FALSE)
    }
  }

  predictors <- apply_predictor_schema(
    newdata,
    object$predictor_schema,
    required_sources
  )
  predictors <- predictors[, selected_names, drop = FALSE]
  if (use_response) {
    cbind(newdata[, response_names, drop = FALSE], predictors)
  } else {
    predictors
  }
}

#' checks if all *selected* covariates are in newdata.
#' @noRd
check_var_availability <- function(newdata, vars) {
  vars_avail <- match(vars, colnames(newdata))
  if (any(is.na(vars_avail))) {
    vars_missing <- paste(vars[is.na(vars_avail)], collapse = ", ")
    stop("'newdata' is missing variables ", vars_missing)
  }
}
