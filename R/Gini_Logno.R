#Not exp


gini.logno <- function(sigma){
  gini <- 2 * stats::pnorm(sigma / sqrt(2)) - 1
  return(gini)
}


