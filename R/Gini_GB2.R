#Not exp

gini.gb2 <- function(mu, sigma, nu, tau){
  g <- function(mu, sigma, nu, tau) {
    mean_gb2 <- mu * beta(nu + 1/sigma, tau - 1/sigma) / beta(nu, tau)
    surv2 <- function(t) (1 - stats::pbeta(t^sigma / (1 + t^sigma), nu, tau))^2
    1 - mu * stats::integrate(surv2, 0, Inf, rel.tol = 1e-10, subdivisions = 500L)$value / mean_gb2
  }
  gini <- mapply(g, mu, sigma, nu, tau)
  return(gini)
}
