test_that("closed forms match known values", {

  expect_equal(p_index(sigma = 1, fdis = "GA", index = "Gini")$index$P_Gini, 0.5)
  expect_equal(p_index(fdis = "EXP", index = "Gini")$index$P_Gini, 0.5)
  expect_equal(p_index(fdis = "EXP", index = "Theil")$index$P_Theil, 1 + digamma(1))

  s <- 0.6
  expect_equal(p_index(sigma = s, fdis = "LOGNO", index = "Gini")$index$P_Gini, 2 * pnorm(s / sqrt(2)) - 1)
  expect_equal(p_index(sigma = s, fdis = "LOGNO", index = "Theil")$index$P_Theil, s^2 / 2)
  expect_equal(p_index(sigma = s, fdis = "LOGNO", index = "Atkinson", epsilon = 2)$index$P_Atkinson, 1 - exp(-s^2))

  expect_equal(p_index(sigma = 2, fdis = "WEI", index = "Gini")$index$P_Gini, 1 - 2^(-1/2))
  expect_equal(p_index(sigma = 4, fdis = "PARETO1o", index = "Gini")$index$P_Gini, 1 / 7)
  expect_equal(p_index(sigma = 4, fdis = "PARETO1o", index = "Atkinson", epsilon = 1)$index$P_Atkinson,
               1 - 0.75 * exp(0.25))
  expect_equal(p_index(sigma = 4, fdis = "PARETO1o", index = "Atkinson", epsilon = 0.5)$index$P_Atkinson,
               1 - 0.75 * (4 / 3.5)^2)
})

test_that("GB2 Atkinson index is continuous in epsilon = 1", {

  a1 <- p_index(mu = 10, sigma = 1.9, nu = 1.7, tau = 1.8, fdis = "GB2", index = "Atkinson", epsilon = 1)$index$P_Atkinson
  a2 <- p_index(mu = 10, sigma = 1.9, nu = 1.7, tau = 1.8, fdis = "GB2", index = "Atkinson", epsilon = 1 + 1e-6)$index$P_Atkinson

  expect_equal(a1, a2, tolerance = 1e-5)
  expect_equal(p_index(mu = 10, sigma = 1.9, nu = 1.7, tau = 1.8, fdis = "GB2", index = "Atkinson",
                       epsilon = 0.5)$index$P_Atkinson, 0.1033966, tolerance = 1e-6)
  expect_equal(p_index(mu = 10, sigma = 1.9, nu = 1.7, tau = 1.8, fdis = "GB2", index = "Gini")$index$P_Gini,
               0.3548687, tolerance = 1e-6)
})

test_that("closed forms agree with sample indices", {

  skip_if_not_installed("ineq")
  skip_on_cran()

  set.seed(1)
  n <- 2e5

  check_dist <- function(x, fdis, ..., atk = TRUE) {
    ind <- p_index(fdis = fdis, ..., index = "all", epsilon = 0.5)$index
    expect_equal(ind$P_Gini, ineq::Gini(x), tolerance = 0.02)
    expect_equal(ind$P_Theil, ineq::Theil(x), tolerance = 0.05)
    if (atk) expect_equal(ind$P_Atkinson, ineq::Atkinson(x, parameter = 0.5), tolerance = 0.05)
  }

  check_dist(rLOGNO(n, mu = 7, sigma = 0.6), "LOGNO", sigma = 0.6)
  check_dist(rGA(n, mu = 1000, sigma = 0.8), "GA", mu = 1000, sigma = 0.8, atk = FALSE)
  check_dist(rEXP(n, mu = 1000), "EXP", mu = 1000, atk = FALSE)
  check_dist(rWEI(n, mu = 1000, sigma = 2), "WEI", mu = 1000, sigma = 2, atk = FALSE)
  check_dist(rPARETO1o(n, mu = 1, sigma = 4), "PARETO1o", mu = 1, sigma = 4)
  check_dist(rGB2(n, mu = 10, sigma = 1.9, nu = 1.7, tau = 1.8), "GB2",
             mu = 10, sigma = 1.9, nu = 1.7, tau = 1.8)
})

test_that("p_index returns NA for Atkinson when not implemented with index = 'all'", {

  expect_true(is.na(p_index(sigma = 1, fdis = "GA")$index$P_Atkinson))
})

test_that("p_index checks its arguments", {

  expect_error(p_index(sigma = 1, fdis = "XX"), "'fdis'")
  expect_error(p_index(sigma = 1, fdis = "LOGNO", index = "Hoover"), "'index'")
  expect_error(p_index(fdis = "LOGNO"), "'sigma' is required")
  expect_error(p_index(sigma = 1, fdis = "GB2"), "'nu' and 'tau'")
  expect_error(p_index(sigma = -1, fdis = "LOGNO"), "'sigma' must be positive")
  expect_error(p_index(sigma = 1, fdis = "PARETO1o"), "greater than 1")
  expect_error(p_index(mu = 1, sigma = 1, nu = 1, tau = 0.5, fdis = "GB2"), "'tau' greater than")
  expect_error(p_index(fdis = "EXP", index = "Atkinson"), "not implemented")
  expect_error(p_index(sigma = 1, fdis = "LOGNO", epsilon = -1), "'epsilon'")
})
