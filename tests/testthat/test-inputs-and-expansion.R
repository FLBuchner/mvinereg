test_that("response and predictor boundary checks are informative", {
  dat <- data.frame(y1 = runif(20), y2 = runif(20), x = runif(20))

  expect_error(
    mvinereg(y1 ~ x, dat, uscale = TRUE),
    "at least two responses"
  )
  expect_error(
    mvinereg(cbind(y1, y2) ~ 1, dat, uscale = TRUE),
    "at least one predictor"
  )
})

test_that("factor expansion has stable names and a replayable schema", {
  dat <- data.frame(
    binary = factor(c("a", "b", "a")),
    multi = factor(c("a", "b", "c")),
    ordered = ordered(c("low", "high", "low"), levels = c("low", "high")),
    numeric = 1:3
  )
  expanded <- mvinereg:::expand_predictors(dat, reserved_names = "binary")

  expect_named(
    expanded$data,
    c("binary..1", "multi::b", "multi::c", "ordered", "numeric")
  )
  replay <- mvinereg:::apply_predictor_schema(
    dat,
    expanded$schema,
    c("binary", "multi", "ordered", "numeric")
  )
  expect_equal(replay, expanded$data)
})

test_that("newdata requires only sources of selected expanded predictors", {
  dat <- data.frame(
    y1 = c(0.1, 0.2, 0.3),
    y2 = c(0.3, 0.2, 0.1),
    group = factor(c("a", "b", "c")),
    unused = 1:3
  )
  mf <- model.frame(cbind(y1, y2) ~ group + unused, dat)
  expanded <- mvinereg:::expand_predictors(mf[-1L], c("y1", "y2"))
  selected_name <- "group::b"
  object <- list(
    model_frame = mf,
    order = selected_name,
    selected_vars = match(selected_name, c("y1", "y2", names(expanded$data))),
    predictor_schema = expanded$schema
  )

  prepared <- mvinereg:::prepare_newdata(
    dat[c("y1", "y2", "group")], object, use_response = TRUE
  )
  expect_named(prepared, c("y1", "y2", selected_name))
  expect_error(
    mvinereg:::prepare_newdata(dat[c("y1", "y2")], object, TRUE),
    "missing variables group"
  )

  bad_levels <- dat[c("y1", "y2", "group")]
  bad_levels$group <- factor(bad_levels$group, levels = c("a", "b", "c", "d"))
  expect_error(
    mvinereg:::prepare_newdata(bad_levels, object, TRUE),
    "levels incompatible"
  )
})

test_that("multi-level factors pass through the full fitting pipeline", {
  set.seed(5)
  n <- 60
  dat <- data.frame(
    y1 = runif(n),
    y2 = runif(n),
    group = factor(rep(c("a", "b", "c"), length.out = n))
  )
  fit <- mvinereg(
    cbind(y1, y2) ~ group,
    dat,
    family_set = "indep",
    selcrit = "bic"
  )

  expect_named(fit$predictor_schema, "group")
  expect_identical(
    fit$predictor_schema$group$expanded_names,
    c("group::b", "group::c")
  )
})
