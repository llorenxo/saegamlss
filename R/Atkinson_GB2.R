#Not exp

atkinson.gb2 <- function(mu, sigma, nu, tau, epsilon = NULL){
  if (is.null(epsilon)) epsilon <- 1
  mean_gb2 <- mu * beta(nu + 1/sigma, tau - 1/sigma) / beta(nu, tau)
  if (epsilon == 1) {
    ede <- mu * exp((digamma(nu) - digamma(tau)) / sigma)
  } else {
    r <- 1 - epsilon
    ede <- (mu^r * beta(nu + r/sigma, tau - r/sigma) / beta(nu, tau))^(1/r)
  }
  atkinson <- 1 - ede / mean_gb2
  return(atkinson)
}
