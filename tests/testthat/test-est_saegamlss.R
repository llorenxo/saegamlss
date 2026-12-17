test_that("est_saegamlss returns estimates for each area", {

  est <- fit_est()

  expect_s3_class(est, c("saegamlss_est", "saegamlss"))
  expect_equal(nrow(est$estimates), length(unique(s_data$sa)))
  expect_named(est$estimates, c("Mean", "HCR"))
  expect_true(all(est$estimates$HCR >= 0 & est$estimates$HCR <= 1))
  expect_true(all(is.finite(est$estimates$Mean)))
})

test_that("est_saegamlss is reproducible and preserves the user's random number generator", {

  e1 <- fit_est(seed = 42)
  e2 <- fit_est(seed = 42)
  expect_identical(e1$estimates, e2$estimates)

  set.seed(1)
  a <- runif(1)
  set.seed(1)
  fit_est()
  b <- runif(1)
  expect_identical(a, b)
})

test_that("param accepts mean, HCR and a function", {

  expect_named(fit_est(param = "mean")$estimates, "Mean")
  expect_named(fit_est(param = "HCR")$estimates, "HCR")
  expect_named(fit_est(param = function(x) mean(x^2))$estimates, "Parameter")
})

test_that("areas without sampled units are estimated", {

  s2 <- subset(s_data, as.character(sa) != "5")

  est <- est_saegamlss(sample = s2, nonsample = nonsample_data(), y_dip = "y", sa = "sa",
                       f1 = y ~ x1 + random(sa), f2 = y ~ x2 + random(sa),
                       fdis = NO, Dis = rNO, R = 5, param = "mean", verbose = FALSE)

  expect_true("5" %in% rownames(est$estimates))
  expect_equal(est$input_var$ni[rownames(est$estimates) == "5"], 0)
  expect_true(is.finite(est$estimates["5", "Mean"]))
})

test_that("est_saegamlss checks its arguments", {

  ns <- nonsample_data()
  args <- list(sample = s_data, nonsample = ns, y_dip = "y", sa = "sa",
               f1 = y ~ x1 + random(sa), fdis = NO, Dis = rNO, R = 2, verbose = FALSE)

  expect_error(do.call(est_saegamlss, utils::modifyList(args, list(nonsample = rbind(ns, s_data[1, names(ns)])))), "only non-sampled units")
  expect_error(do.call(est_saegamlss, utils::modifyList(args, list(param = "Mean"))), "'param'")
  expect_error(do.call(est_saegamlss, utils::modifyList(args, list(y_dip = "z"))), "not found")
  expect_error(do.call(est_saegamlss, utils::modifyList(args, list(sa = "area"))), "not found")
  expect_error(do.call(est_saegamlss, utils::modifyList(args, list(tau.fix = 1))), "four-parameter")
  expect_error(do.call(est_saegamlss, utils::modifyList(args, list(R = 0))), "'R'")
  expect_error(do.call(est_saegamlss, utils::modifyList(args, list(verbose = NA))), "'verbose'")
})
