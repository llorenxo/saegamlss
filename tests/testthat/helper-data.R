nonsample_data <- function() subset(pop_data, !(id %in% s_data$id))

fit_est <- function(R = 5, param = "both", seed = 123) {
  est_saegamlss(sample = s_data, nonsample = nonsample_data(), y_dip = "y", sa = "sa",
                f1 = y ~ x1 + random(sa), f2 = y ~ x2 + random(sa),
                fdis = NO, Dis = rNO, R = R, param = param, seed = seed, verbose = FALSE)
}
