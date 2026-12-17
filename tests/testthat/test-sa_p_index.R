test_that("sa_p_index uses the closed forms with the area parameters", {

  idx <- sa_p_index(sample = s_data, y = "y", sa = "sa", fdis = "LOGNO", index = "all")

  expect_s3_class(idx, c("saegamlss_index", "saegamlss"))
  expect_equal(unname(idx$Gini), 2 * pnorm(idx$estimates_par$sigma_est / sqrt(2)) - 1)
  expect_equal(unname(idx$Theil), idx$estimates_par$sigma_est^2 / 2)
  expect_true(all(idx$Gini > 0 & idx$Gini < 1))
})

test_that("np_mse returns non-negative MSE", {

  idx <- sa_p_index(sample = s_data, y = "y", sa = "sa", w = "s_weights", fdis = "LOGNO", index = "all")
  m <- np_mse(idx, ncomp = "ncomp", R = 3, verbose = FALSE)

  expect_s3_class(m, c("saegamlss_index_mse", "saegamlss"))
  expect_equal(rownames(m$est_mse), levels(as.factor(s_data$sa)))
  expect_true(all(m$est_mse$Gini.MSE >= 0))
  expect_true(all(m$est_mse$Theil.MSE >= 0))
})

test_that("sa_p_index and np_mse check their arguments", {

  expect_error(sa_p_index(sample = s_data, y = "y", sa = "sa", fdis = "GAMMA"), "'fdis'")
  expect_error(sa_p_index(sample = s_data, y = "y", sa = "sa", w = "pesi", fdis = "LOGNO"), "'w'")
  expect_error(sa_p_index(sample = transform(s_data, y = -y), y = "y", sa = "sa", fdis = "LOGNO"), "strictly positive")

  idx <- sa_p_index(sample = s_data, y = "y", sa = "sa", fdis = "LOGNO")
  expect_error(np_mse(idx, ncomp = "ncomp", R = 1), "'R'")
  expect_error(np_mse(idx, ncomp = "comp", R = 3), "'ncomp'")
})
