# Horvitz-Thompson estimator of the mean of an area and of its variance
# @param y the values of the variable of interest
# @param pi the first order inclusion probabilities
# @param N the population size
# @param pi2 the matrix of the joint inclusion probabilities
# @param var_est TRUE or FALSE
# @param var_method "LinHB", "LinHH", "LinHTSRS", "LinHT" or "bootstrapSRS"
# @param B the number of bootstrap samples
# @param fpc TRUE or FALSE
#
# @return a list with the estimated mean and its variance

ht_mean <- function(y, pi, N, pi2 = NULL, var_est = TRUE, var_method = "bootstrapSRS", B = 100, fpc = TRUE) {

  n <- length(y)
  total <- sum(y / pi)
  mu <- total / N

  if (!isTRUE(var_est)) return(list(pop_mean = mu, pop_mean_var = NA_real_))

  if (var_method == "LinHB") {

    a <- n / (n - 1) * (1 - pi)
    e <- y / pi - sum((a / pi) * y) / sum(a)
    var_tot <- sum(a * e^2)

  } else if (var_method == "LinHH") {

    var_tot <- sum((n * y / pi - total)^2) / (n * (n - 1))

  } else if (var_method == "LinHTSRS") {

    var_tot <- if (isTRUE(fpc)) (N - n) * (N / n) * stats::var(y) else (N^2 / n) * stats::var(y)

  } else if (var_method == "LinHT") {

    var_tot <- sum((pi2 - pi %*% t(pi)) / pi2 / (pi %*% t(pi)) * (y %*% t(y)))

  } else {

    idx <- sample.int(n, n * B, replace = TRUE)
    dim(idx) <- c(B, n)
    t_boot <- apply(idx, 1, function(i) sum(y[i] / pi[i]))
    var_tot <- stats::var(t_boot) * n / (n - 1)
    if (isTRUE(fpc)) var_tot <- var_tot * (N - n) / (N - 1)
  }

  list(pop_mean = mu, pop_mean_var = var_tot / N^2)
}
