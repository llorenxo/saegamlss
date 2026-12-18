test_that("direct_HT gives the Horvitz-Thompson mean of each area", {

  dir <- direct_HT(y = "y", sa = "sa", pi = "pi", sample = s_data, var_method = "LinHH")
  areas <- sort(unique(s_data$sa))

  ht <- sapply(areas, function(a) {
    d <- s_data[s_data$sa == a, ]
    sum(d$y / d$pi) / sum(1 / d$pi)
  })

  expect_s3_class(dir, c("saegamlss_direct", "saegamlss"))
  expect_equal(unname(dir$results_HT[, "Est_mean"]), unname(ht))
  expect_equal(rownames(dir$results_HT), as.character(areas))
})

test_that("direct_HT does not depend on the order of the data", {

  set.seed(1)
  shuffled <- s_data[sample(nrow(s_data)), ]

  for (m in c("LinHB", "LinHH", "LinHTSRS")) {
    d1 <- direct_HT(y = "y", sa = "sa", pi = "pi", sample = s_data, var_method = m)
    d2 <- direct_HT(y = "y", sa = "sa", pi = "pi", sample = shuffled, var_method = m)
    expect_equal(d1$results_HT, d2$results_HT)
  }
})

test_that("direct_HT agrees with mase", {

  skip_if_not_installed("mase")

  areas <- sort(unique(s_data$sa))

  for (m in c("LinHB", "LinHH", "LinHTSRS", "bootstrapSRS")) {

    set.seed(10)
    dir <- direct_HT(y = "y", sa = "sa", pi = "pi", sample = s_data, var_method = m, B = 50)

    set.seed(10)
    ref <- t(sapply(areas, function(a) {
      d <- s_data[s_data$sa == a, ]
      r <- mase::horvitzThompson(y = d$y, pi = d$pi, N = sum(1 / d$pi), var_est = TRUE,
                                 var_method = m, B = 50)
      c(r$pop_mean, r$pop_mean_var)
    }))

    expect_equal(unname(dir$results_HT[, "Est_mean"]), ref[, 1])
    expect_equal(unname(dir$results_HT[, "Est_var"]), ref[, 2])
  }
})

test_that("direct_HT checks its arguments", {

  expect_error(direct_HT(y = "z", sa = "sa", pi = "pi", sample = s_data), "'y'")
  expect_error(direct_HT(y = "y", sa = "sa", pi = "pi", sample = s_data, var_method = "XX"), "'var_method'")
  expect_error(direct_HT(y = "y", sa = "sa", pi = "pi", sample = s_data, var_method = "LinHT"), "'pi2'")
  expect_error(direct_HT(y = "y", sa = "sa", pi = "pi", sample = transform(s_data, pi = 2)), "inclusion probabilities")
})
