test_that("one predictor can be rejected without invalid native indexing", {
  set.seed(1)
  dat <- data.frame(y1 = runif(60), y2 = runif(60), x = runif(60))
  fit <- mvinereg(
    cbind(y1, y2) ~ x,
    dat,
    family_set = "indep",
    selcrit = "bic",
    uscale = TRUE
  )

  expect_length(fit$selected_vars, 0L)
  expect_identical(fit$order, character())
  expect_equal(summary(fit)$var, c("y1, y2", "response vine"))
  expect_true(is.na(tail(fit$stats$var_p_value, 1L)))
  expect_length(mcpdf(fit, dat[c("y1", "y2")]), nrow(dat))
})

test_that("one informative predictor can be selected", {
  set.seed(2)
  n <- 120
  x0 <- rnorm(n)
  dat <- data.frame(
    y1 = rank(x0 + rnorm(n, sd = 0.15)) / (n + 1),
    y2 = rank(-x0 + rnorm(n, sd = 0.15)) / (n + 1),
    x = rank(x0) / (n + 1)
  )
  fit <- mvinereg(
    cbind(y1, y2) ~ x,
    dat,
    family_set = c("indep", "gaussian"),
    selcrit = "bic",
    uscale = TRUE
  )

  expect_identical(fit$order, "x")
  expect_true(all(is.finite(mcpdf(fit, dat))))
})

test_that("response vine has a separate contribution included in totals", {
  set.seed(3)
  dat <- data.frame(y1 = runif(70), y2 = runif(70), x = runif(70))
  fit <- mvinereg(
    cbind(y1, y2) ~ x,
    dat,
    family_set = "indep",
    uscale = TRUE
  )

  expect_identical(tail(fit$stats$var_labels, 1L), "response vine")
  expect_equal(fit$stats$acll, sum(fit$stats$var_cll, na.rm = TRUE))
  expect_equal(fit$stats$acaic, sum(fit$stats$var_caic, na.rm = TRUE))
  expect_equal(fit$stats$acbic, sum(fit$stats$var_cbic, na.rm = TRUE))
  expect_true(is.na(tail(fit$stats$var_p_value, 1L)))
})

test_that("parallel selection resolves exact ties by predictor order", {
  available_cores <- parallel::detectCores()
  skip_if(is.na(available_cores) || available_cores < 2L)
  set.seed(4)
  n <- 100
  x <- rank(rnorm(n)) / (n + 1)
  dat <- data.frame(
    y1 = rank(x + rnorm(n, sd = 0.03)) / (n + 1),
    y2 = rank(x + rnorm(n, sd = 0.03)) / (n + 1),
    first = x,
    second = x
  )
  args <- list(
    formula = cbind(y1, y2) ~ first + second,
    data = dat,
    family_set = c("indep", "gaussian"),
    selcrit = "bic",
    uscale = TRUE
  )
  fit_serial <- do.call(mvinereg, c(args, cores = 1L))
  fit_parallel <- do.call(mvinereg, c(args, cores = 2L))
  fit_full_serial <- do.call(
    mvinereg,
    c(args, cores = 1L, selection_method = "full_vine")
  )
  fit_full_parallel <- do.call(
    mvinereg,
    c(args, cores = 2L, selection_method = "full_vine")
  )

  expect_identical(fit_serial$order, fit_parallel$order)
  expect_identical(fit_serial$order[1L], "first")
  expect_identical(fit_full_serial$order, fit_full_parallel$order)
  expect_identical(fit_full_serial$order[1L], "first")
  expect_equal(fit_full_serial$selection_trace,
               fit_full_parallel$selection_trace)
})

test_that("response-edge selection remains the default", {
  set.seed(5)
  n <- 80
  x <- rank(rnorm(n)) / (n + 1)
  dat <- data.frame(
    y1 = rank(x + rnorm(n, sd = 0.1)) / (n + 1),
    y2 = rank(-x + rnorm(n, sd = 0.1)) / (n + 1),
    x = x,
    noise = runif(n)
  )
  args <- list(
    formula = cbind(y1, y2) ~ x + noise,
    data = dat,
    family_set = c("indep", "gaussian"),
    uscale = TRUE
  )
  implicit <- do.call(mvinereg, args)
  explicit <- do.call(mvinereg, c(args, selection_method = "response_edges"))

  expect_identical(implicit$order, explicit$order)
  expect_equal(implicit$vine$structure, explicit$vine$structure)
  expect_equal(implicit$vine$pair_copulas, explicit$vine$pair_copulas)
  expect_equal(mcpdf(implicit, dat), mcpdf(explicit, dat))
  expect_identical(implicit$selection_method, "response_edges")
})

test_that("full-vine selection records complete scores and trace", {
  set.seed(6)
  n <- 90
  x <- rank(rnorm(n)) / (n + 1)
  dat <- data.frame(
    y1 = rank(x + rnorm(n, sd = 0.1)) / (n + 1),
    y2 = rank(-x + rnorm(n, sd = 0.1)) / (n + 1),
    x = x,
    noise = runif(n)
  )
  fit <- mvinereg(
    cbind(y1, y2) ~ x + noise,
    dat,
    family_set = c("indep", "gaussian"),
    selcrit = "bic",
    uscale = TRUE,
    selection_method = "full_vine"
  )

  expect_identical(fit$selection_method, "full_vine")
  expect_named(fit$selection_trace, c(
    "step", "candidate_index", "candidate", "baseline_score",
    "candidate_score", "improvement", "chosen", "selection_method"
  ))
  expect_true(all(fit$selection_trace$selection_method == "full_vine"))
  expect_equal(
    fit$selection_trace$improvement,
    fit$selection_trace$candidate_score - fit$selection_trace$baseline_score
  )
  expect_true(all(fit$selection_trace$improvement[fit$selection_trace$chosen] > 0))
  expect_equal(fit$selection_score, -sum(fit$stats$var_cbic[-1L]))
  expect_true(all(is.finite(mcpdf(fit, dat))))
})

test_that("full-vine selection can retain the zero-covariate baseline", {
  set.seed(7)
  dat <- data.frame(y1 = runif(60), y2 = runif(60), x = runif(60))
  fit <- mvinereg(
    cbind(y1, y2) ~ x,
    dat,
    family_set = "indep",
    uscale = TRUE,
    selection_method = "full_vine"
  )

  expect_length(fit$selected_vars, 0L)
  expect_false(any(fit$selection_trace$chosen))
  expect_equal(fit$selection_score, 0)
})

test_that("trace output reports candidates and selection", {
  set.seed(8)
  n <- 70
  x <- rank(rnorm(n)) / (n + 1)
  dat <- data.frame(
    y1 = rank(x + rnorm(n, sd = 0.1)) / (n + 1),
    y2 = rank(x + rnorm(n, sd = 0.1)) / (n + 1),
    x = x,
    noise = runif(n)
  )
  args <- list(
    formula = cbind(y1, y2) ~ x + noise,
    data = dat,
    family_set = c("indep", "gaussian"),
    uscale = TRUE
  )

  expect_silent(do.call(mvinereg, args))
  output <- capture.output(do.call(mvinereg, c(args, trace = 1)))
  expect_match(paste(output, collapse = "\n"),
               "Step 1: baseline[\\s\\S]*Candidate[\\s\\S]*Score[\\s\\S]*Improvement[\\s\\S]*Selected:",
               perl = TRUE)
  expect_error(do.call(mvinereg, c(args, trace = -1)), "non-negative")
})
