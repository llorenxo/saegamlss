test_that("mse_saegamlss returns non-negative MSE for each area", {

  est <- fit_est()
  mse <- mse_saegamlss(est, loop = 2, verbose = FALSE)

  expect_s3_class(mse, c("saegamlss_mse", "saegamlss"))
  expect_true(all(c("Mean.Est", "Mean.MSE", "HCR.Est", "HCR.MSE") %in% names(mse$est_mse)))
  expect_true(all(mse$est_mse$Mean.MSE >= 0))
  expect_true(all(mse$est_mse$HCR.MSE >= 0))
  expect_equal(mse$est_mse$Mean.Est, est$estimates$Mean)
})

test_that("automatic and user-defined covariate matrices give the same MSE", {

  est <- fit_est()
  ns <- nonsample_data()
  data <- rbind(est$input_var$origindata[, colnames(ns)], ns)
  x <- data.frame(1, x1 = data$x1, x2 = data$x2)

  m_auto <- mse_saegamlss(est, loop = 2, seed = 1, verbose = FALSE)
  m_man <- mse_saegamlss(est, loop = 2, seed = 1, l = c(identity, exp), Iden = TRUE,
                         cov1 = x[, 1:2], cov2 = x[, c(1, 3)], verbose = FALSE)

  expect_equal(m_auto$est_mse, m_man$est_mse)
})

test_that("mse_saegamlss checks its arguments", {

  est <- fit_est()

  expect_error(mse_saegamlss(list(), loop = 2), "'est'")
  expect_error(mse_saegamlss(est, loop = 0), "'loop'")
  expect_error(mse_saegamlss(est, loop = 2, l = "exp"), "'l'")
  expect_error(mse_saegamlss(est, loop = 2, cov1 = matrix(1, 3, 2)), "one row for each population unit")
})
