#' Distribution based Gini, Theil and Atkinson index estimation
#'
#' @description Provide the estimated values for Gini, Theil, and Atkinson indices using the closed-form expression for an assumed distribution.
#' @param mu The estimated value of mu
#' @param sigma The estimated value of sigma
#' @param nu The estimated value of nu
#' @param tau The estimated value of tau
#' @param fdis The assumed distribution. Options are: GB2 (Generalized Beta of 2-type), GAMMA (Gamma), EXP (Exponential), LOGNO (Log-Normal), PARETO (Pareto), WEI (Weibull)
#' @param index The index to be estimated ("Gini", "Theil" or "Atkinson"). Default is all
#' @param epsilon The value for the poverty aversion parameter. Default is  1
#'
#' @return The estimated index (indicators)
#' @export
#' @examples
#'
#'
#' #Using GB2 distribution
#'
#' p_index(mu=5, sigma=2, nu=1, tau=1, fdis="GB2", index="Gini", epsilon=2)
#' p_index(mu=5, sigma=2, nu=1, tau=1, fdis="GB2", index="Theil", epsilon=2)
#' p_index(mu=5, sigma=2, nu=1, tau=1, fdis="GB2", index="Atkinson", epsilon=2)
#' p_index(mu=5, sigma=2, nu=1, tau=1, fdis="GB2", index="all", epsilon=2)
#'
#' #Using Exponential distribution
#'
#' p_index(mu = 10, sigma=0.8, fdis="EXP", index="Gini", epsilon=2)
#' p_index(mu = 10, sigma=0.8, fdis="EXP", index="Theil", epsilon=2)
#' p_index(mu = 10, sigma=0.8, fdis="EXP", index="all", epsilon=2)
#'
#' @author Lorenzo Mori and Maria Rosaria Ferrante

p_index  <- function (mu = NULL, sigma = NULL, nu = NULL,
                      tau = NULL, fdis, index="all", epsilon=1) {

  if (length(fdis) != 1 || !fdis %in% c("LOGNO", "GB2", "EXP", "WEI", "GA", "GAMMA", "PARETO1o", "Pareto")) stop("'fdis' must be one of \"LOGNO\", \"GB2\", \"EXP\", \"WEI\", \"GA\", \"PARETO1o\"")
  if (length(index) != 1 || !index %in% c("all", "Gini", "Theil", "Atkinson")) stop("'index' must be \"all\", \"Gini\", \"Theil\" or \"Atkinson\"")
  if (!is.numeric(epsilon) || length(epsilon) != 1 || epsilon < 0) stop("'epsilon' must be a non-negative number")
  if (fdis != "EXP" && is.null(sigma)) stop("'sigma' is required for the ", fdis, " distribution")
  if (fdis == "GB2" && (is.null(nu) || is.null(tau))) stop("'nu' and 'tau' are required for the GB2 distribution")
  if (fdis == "GB2" && index %in% c("all", "Atkinson") && is.null(mu)) stop("'mu' is required for the Atkinson index of the GB2 distribution")
  if (!is.null(sigma) && any(sigma <= 0)) stop("'sigma' must be positive")
  if (fdis == "GB2" && any(tau <= 1/sigma)) stop("the inequality indices of the GB2 distribution require 'tau' greater than 1/'sigma'")
  if (fdis == "GB2" && index %in% c("all", "Atkinson") && (any(nu + (1 - epsilon)/sigma <= 0) || any(tau - (1 - epsilon)/sigma <= 0))) stop("the Atkinson index of the GB2 distribution is not defined for this value of 'epsilon'")
  if (fdis %in% c("PARETO1o", "Pareto") && any(sigma <= 1)) stop("the inequality indices of the Pareto distribution require 'sigma' greater than 1")
  if (index == "Atkinson" && fdis %in% c("EXP", "WEI", "GA", "GAMMA")) stop("the Atkinson index is not implemented for the ", fdis, " distribution")


  if (index=="all"){

    if (fdis=="LOGNO"){

      gini <- gini.logno(sigma=sigma)
      theil <- theil.logno(sigma=sigma)
      atkinson <- atkinson.logno(sigma=sigma, epsilon=epsilon)

    } else if (fdis=="GB2"){

      gini <- GB2::gini.gb2(shape1=sigma, shape2=nu, shape3=tau)
      theil <- theil.gb2(mu=mu, sigma=sigma, nu=nu, tau=tau)
      atkinson  <- atkinson.gb2(mu=mu, sigma=sigma, nu=nu, tau=tau, epsilon=epsilon)

    }  else if (fdis=="EXP"){

      gini <- 0.5
      theil <- theil.exp(mu=mu)
      atkinson <- NA_real_

    } else if (fdis=="WEI"){

      gini <- gini.weibull(sigma=sigma)
      theil <- theil.weibull(sigma=sigma)
      atkinson <- NA_real_

    } else if (fdis %in% c("GA", "GAMMA")){

      gini <- gini.gamma(sigma=sigma)
      theil <- theil.gamma(sigma=sigma)
      atkinson <- NA_real_

    } else if (fdis %in% c("PARETO1o", "Pareto")){

      gini <- gini.pareto(sigma=sigma)
      theil <- theil.pareto(sigma=sigma)
      atkinson <- atkinson.pareto(sigma=sigma, epsilon=epsilon)

    }

    index <- list(P_Gini=gini, P_Theil=theil, P_Atkinson=atkinson)

  } else if (index=="Gini"){

    if (fdis=="LOGNO"){

      gini <- gini.logno(sigma=sigma)

    } else if (fdis=="GB2"){

      gini <- GB2::gini.gb2(shape1=sigma, shape2=nu, shape3=tau)

    }else if (fdis=="EXP"){

      gini <- 0.5

    } else if (fdis=="WEI"){

      gini <- gini.weibull(sigma=sigma)

    } else if (fdis %in% c("GA", "GAMMA")){

      gini <- gini.gamma(sigma=sigma)

    } else if (fdis %in% c("PARETO1o", "Pareto")){

      gini <- gini.pareto(sigma=sigma)

    }
    index=list(P_Gini=gini)

  } else if (index=="Theil"){

    if (fdis=="LOGNO"){

      theil <- theil.logno(sigma=sigma)

    } else if (fdis=="GB2"){

      theil <- theil.gb2(mu=mu, sigma=sigma, nu=nu, tau=tau)

    } else if (fdis=="EXP"){

      theil <- theil.exp(mu=mu)

    } else if (fdis=="WEI"){

      theil <- theil.weibull(sigma=sigma)

    } else if (fdis %in% c("GA", "GAMMA")){

      theil <- theil.gamma(sigma=sigma)

    } else if (fdis %in% c("PARETO1o", "Pareto")){

      theil <- theil.pareto(sigma=sigma)

    }

    index <- list(P_Theil=theil)

  } else {
    if (fdis=="LOGNO"){

      atkinson <- atkinson.logno(sigma=sigma, epsilon=epsilon)

    } else if (fdis=="GB2"){

      atkinson <- atkinson.gb2(mu=mu, sigma=sigma, nu=nu, tau=tau, epsilon=epsilon)

    } else if (fdis=="EXP"){

      atkinson <- NA_real_

    } else if (fdis=="WEI"){

      atkinson <- NA_real_

    } else if (fdis %in% c("GA", "GAMMA")){

      atkinson <- NA_real_

    } else if (fdis %in% c("PARETO1o", "Pareto")){

      atkinson <- atkinson.pareto(sigma=sigma, epsilon=epsilon)
    }

    index <- list(P_Atkinson=atkinson)
  }

  if ("P_Atkinson" %in% names(index)) {

  index = list(index = index, dist = list(fdis = fdis,
                                          mu = mu,
                                          sigma = sigma,
                                          nu = nu,
                                          tau = tau), Atkinson_parameter = epsilon)

  } else {

    index = list(index = index, dist = list(fdis = fdis,
                                            mu = mu,
                                            sigma = sigma,
                                            nu = nu,
                                            tau = tau))

  }

  attr(index, "class") <- c("saegamlss_pindex", "saegamlss")

  return(index)

}
