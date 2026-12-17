test_that("m_selection selects distributions and formulas", {

  skip_on_cran()

  sel <- m_selection(sample = s_data, y = "y", f_cov = ~ x1 + x2 + random(sa),
                     ndis = 1, fix_dis = "NO", type = "B", R = 1, k = 2, verbose = FALSE)

  expect_s3_class(sel, c("saegamlss_selection", "saegamlss"))
  expect_true("NO" %in% sel$step1)
  expect_equal(nrow(sel$step3), length(sel$step1))
  expect_s3_class(sel$step2$NO$mu_f, "formula")
})

test_that("m_selection checks its arguments", {

  expect_error(m_selection(sample = s_data, y = "y", f_cov = ~ x1, type = "C"), "'type'")
  expect_error(m_selection(sample = s_data, y = "z", f_cov = ~ x1), "not found")
  expect_error(m_selection(sample = s_data, y = "y", f_cov = "x1"), "'f_cov'")
  expect_error(m_selection(sample = s_data, y = "y", f_cov = ~ x1, k = 1), "'k'")
})
