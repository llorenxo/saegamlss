test_that("print methods describe the objects", {

  est <- fit_est()
  idx <- sa_p_index(sample = s_data, y = "y", sa = "sa", fdis = "LOGNO")

  expect_output(print(est), "SAE-GAMLSS estimates")
  expect_output(print(idx), "inequality indices")
  expect_output(print(p_index(sigma = 0.6, fdis = "LOGNO")), "LOGNO")
  expect_output(print(direct_HT(y = "y", sa = "sa", pi = "pi", sample = s_data)), "Horvitz-Thompson")
  expect_output(res <- withVisible(print(est)))
  expect_false(res$visible)
})

test_that("as.data.frame and xtable keep the areas", {

  est <- fit_est()

  df <- as.data.frame(est)
  expect_true("sa" %in% names(df))
  expect_equal(nrow(df), nrow(est$estimates))
  expect_s3_class(xtable(est), "xtable")
})

test_that("export_saegamlss writes the results", {

  est <- fit_est()

  f <- tempfile(fileext = ".csv")
  export_saegamlss(est, f)
  res <- utils::read.csv(f)
  expect_equal(res$Mean, est$estimates$Mean)

  expect_error(export_saegamlss(est, f), "already exists")
  expect_silent(export_saegamlss(est, f, overwrite = TRUE))
  expect_error(export_saegamlss(est, tempfile(fileext = ".xlsx")), "'format'")
  expect_error(export_saegamlss(est, tempfile()), "no extension")

  skip_if_not_installed("haven")

  f2 <- tempfile(fileext = ".dta")
  export_saegamlss(est, f2)
  expect_equal(as.numeric(haven::read_dta(f2)$Mean), est$estimates$Mean)
})

test_that("comparison plots return ggplot objects", {

  est <- fit_est()
  mse <- mse_saegamlss(est, loop = 2, verbose = FALSE)
  dir <- direct_HT(y = "y", sa = "sa", pi = "pi", sample = s_data)

  expect_s3_class(plot(mse, type = "ci", direct = dir), "ggplot")
  expect_s3_class(plot(mse, type = "cv", direct = dir), "ggplot")
  expect_s3_class(plot(mse, type = "est", direct = dir), "ggplot")
  expect_s3_class(plot(est, type = "est"), "ggplot")
  expect_error(plot(est, type = "ci"), "requires the MSE")
  expect_error(plot(mse, type = "ci", parameter = "Gini"), "'parameter'")
})
