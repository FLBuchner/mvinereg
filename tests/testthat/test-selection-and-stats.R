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

  expect_identical(fit_serial$order, fit_parallel$order)
  expect_identical(fit_serial$order[1L], "first")
})
