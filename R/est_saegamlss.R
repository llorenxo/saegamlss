#' Estimation of mean and HCR based on SAE-GAMLSS
#'
#' @description A function to estimate the mean and/or the HCR or a self-defined parameter derived from unit-level small area estimation using generalized additive models for location, scale, and shape.
#'
#' @param sample A dataset of sampled units
#' @param nonsample  A dataset of non-sampled units. With covariates and small areas
#' @param y_dip The dependent variable
#' @param sa The name of the variable containing the areas
#' @param f1 A formula object for fitting a model for the mu parameter, e.g.f1=y~x+random(sa)
#' @param f2 A formula object for fitting a model for the sigma parameter, e.g.f2=y~x+random(sa)
#' @param f3 A formula object for fitting a model for the nu parameter, e.g.f3=y~x+random(sa)
#' @param f4 A formula object for fitting a model for the tau parameter, e.g.f4=y~x+random(sa)
#' @param fdis The distribution family of the GAMLSS object
#' @param R 	Number of Monte-Carlo repetition. Default is 50
#' @param Dis Type of distribution in form of rDis where Dis is one of the distribution allowed by GAMLSS
#' @param param The parameter to estimate: "mean", "HCR" or "both". Default is both. A new parameter to be estimated can be passed as a function
#' @param tau.fix A value to be fixed to 1 to obtain the Singh-Maddala distribution. Dist must be GB2
#' @param nu.fix 	A value to be fixed to 1 to obtain the Dagum distribution. Dist must be GB2
#' @param z 	The Poverty line. Default is equal to 0.6 of the dependent variable
#' @param seed The seed. Default is 123
#' @param verbose If TRUE (default) a progress bar is shown in interactive sessions
#'
#'
#' @return an object of class "saegamlss" which contains two list. The first list, named est has:
#'  ME 1xD vector with the estimate of the mean and
#'  HCR 1xD vector with the estimate of the HCR.
#'  The second, named input_var has:
#'  y the dependent variable
#'  sa the name of the variable cotaining the areas
#'  fit a GAMLSS object with all the components of the regression
#'  f1 a formula object used for fitting a model to the mu parameter
#'  f2 a formula object used for fitting a model to the sigma parameter
#'  f3 a  formula object used for fitting a model to the nu parameter
#'  f4 a formula object used for fitting a model to the tau parameter
#'  R the number of loop used to obtain the monte-carlo estimation
#'  D the number of area
#'  Ni 1xD vector containing the number of non-sampled units for each area
#'  originaldata The dataset of sampled-units
#'  fids The distribution used for the estimation
#'  z The poverty line
#'
#' @export
#'
#' @examples
#'
#' ##################
#' ###Using s_data###
#' ##################
#'
#' est <- est_saegamlss(
#'   sample = s_data, nonsample = subset(pop_data, !(id %in% s_data$id)), y_dip="y",
#'   sa="sa", f1 = y ~ x1 + random(sa), f2 = y ~ x2 + random(sa),
#'   f3 = NULL, f4 = NULL, fdis = NO, R = 2,
#'   Dis = rNO, param = "both",
#'   tau.fix = NULL, nu.fix = NULL, seed = 141
#' )
#'
#' est$estimates
#'
#' # Defining a new parameter to be estimated
#'
#' est <- est_saegamlss(
#'   sample = s_data, nonsample = subset(pop_data, !(id %in% s_data$id)), y_dip="y",
#'   sa="sa", f1 = y ~ x1 + random(sa), f2 = y ~ x2 + random(sa),
#'   f3 = NULL, f4 = NULL, fdis = NO, R = 2,
#'   Dis = rNO, param = function(x) (mean(x^2)),
#'   tau.fix = NULL, nu.fix = NULL
#'  )
#' est$estimates
#'
#' @references Mori, L., & Ferrante, M. R. (2024). Small area estimation under unit-level generalized additive models for location, scale and shape. Journal of Survey Statistics and Methodology, 1–37
#'  Graf, M., Marin, J. M., & Molina, I. (2019). A generalized mixed model for skewed distributions applied to small area estimation. Test, 28(2), 565–597.
#' @author Lorenzo Mori and Maria Rosaria Ferrante
#' @note With "object"$input_var$fit is possible to use all the classical function used by gamlss

est_saegamlss <- function(sample, nonsample, y_dip, sa, f1, f2 = NULL,
                          f3 = NULL, f4 = NULL, fdis, R = 50, Dis,
                          param = "both",
                          tau.fix = NULL, nu.fix = NULL, z = NULL, seed = 123, verbose = TRUE) {

  if (!is.data.frame(sample)) stop("'sample' must be a data.frame")
  if (!is.data.frame(nonsample)) stop("'nonsample' must be a data.frame")
  if (!is.character(sa) || length(sa) != 1) stop("'sa' must be the name of the variable containing the areas")
  if (!sa %in% names(sample)) stop("variable '", sa, "' not found in 'sample'")
  if (!sa %in% names(nonsample)) stop("variable '", sa, "' not found in 'nonsample'")
  if (!is.character(y_dip) || length(y_dip) != 1) stop("'y_dip' must be the name of the dependent variable")
  if (!y_dip %in% names(sample)) stop("variable '", y_dip, "' not found in 'sample'")
  if (any(is.na(sample[[y_dip]]))) stop("the dependent variable contains missing values")
  if (!inherits(f1, "formula")) stop("'f1' must be a formula")
  if (!as.character(f1[[2]]) %in% names(sample)) stop("the response of 'f1' is not a variable of 'sample'")
  if (!is.null(f2) && !inherits(f2, "formula")) stop("'f2' must be a formula or NULL")
  if (!is.null(f3) && !inherits(f3, "formula")) stop("'f3' must be a formula or NULL")
  if (!is.null(f4) && !inherits(f4, "formula")) stop("'f4' must be a formula or NULL")
  if (!is.function(Dis)) stop("'Dis' must be a random generation function of gamlss, e.g. rNO")
  if (!is.numeric(R) || length(R) != 1 || R < 1) stop("'R' must be a positive integer")
  if (!is.function(param) && (length(param) != 1 || !param %in% c("mean", "HCR", "both"))) stop("'param' must be \"mean\", \"HCR\", \"both\" or a function")
  if (!is.null(z) && (!is.numeric(z) || length(z) != 1)) stop("'z' must be a single numeric value")
  if (!is.null(tau.fix) && !is.null(nu.fix)) stop("only one of 'tau.fix' and 'nu.fix' can be used")
  if ((!is.null(tau.fix) || !is.null(nu.fix)) && count_arguments(Dis) - 1 != 4) stop("'tau.fix' and 'nu.fix' can be used only with a four-parameter distribution, e.g. GB2")
  if (!is.logical(verbose) || length(verbose) != 1 || is.na(verbose)) stop("'verbose' must be TRUE or FALSE")
  if ("id" %in% names(sample) && "id" %in% names(nonsample) && any(sample$id %in% nonsample$id)) stop("'nonsample' must contain only non-sampled units")

  preserve_seed()
  set.seed(seed)

  if (is.factor(sample[[sa]])) {

    sample[[sa]] = factor(sample[[sa]], levels = union(levels(sample[[sa]]), unique(as.vector(nonsample[[sa]]))))

  } else {

    sample[[sa]] = factor(sample[[sa]], levels = sort(unique(c(sample[[sa]], as.vector(nonsample[[sa]])))))
  }
  sa_name = sa
  n_sa <-  levels (sample[[sa]])
  Ni <- table(factor(nonsample[[sa]], levels = n_sa)) %>% as.vector()
  np <- count_arguments(Dis)-1
  ni <- table(sample[[sa]]) %>% as.vector()
  y <- sample[[y_dip]]
  sa_n <- nonsample[[sa]]
  y_name <- as.character(f1[[2]])
  mixed <- NULL
  D <- length(n_sa)
  areas <- n_sa

  #if (is.null(nRS)) nRS <- 150

  #if (is.null(nCG)) nCG <- 150

  if (is.null(f2)) f2 <- y ~ 1

  if (is.null(f3)) f3 <- y ~ 1

  if (is.null(f4)) f4 <- y ~ 1

  if (is.null(z)) z <- 0.6 * median(y, na.rm = TRUE)

  ME <- rep(0, D)
  HCR <- rep(0, D)
  P <- rep (0,D)

  if (np == 1) {

    gam1 <- gamlss::gamlss(f1,
                           trace = F, family = substitute(fdis), data = sample, method = mixed(100, 100)
    )

    pr <- quiet(gamlss::predictAll(gam1, data = sample, newdata = nonsample))
    pr <- fill_out_of_sample(pr, gam1, fdis, list(f1, f2, f3, f4), nonsample)

    yns <- data.frame(
      "ys" = as.vector(pr$mu),
      "sa" = sa_n
    )




    pb <- pb_start(R, verbose)

    for (x in 1:R) {

      for (i in 1:D) {

        yns1 <- yns[yns$sa == areas[i], ]
        samp <- as.vector(Dis(Ni[i], mu = yns1$ys))
        sp <- sample[[y_name]][sample[[sa_name]] == areas[i]]
        samp1 <- c(samp, sp)

        if ( !is.function(param) ) if (param == "both" | param == "mean")   ME[i] <- ME[i] + mean(samp1)

        if ( !is.function(param) ) if (param == "both" | param == "HCR") HCR[i] <- HCR[i] + povinc(samp1, z = z)

        if ( is.function(param) ) P[i] <- P[i] + param(samp1)

      }

      pb_step(pb, x)
    }

    pb_end(pb)


    ME <- ME / x
    HCR <- HCR / x
    P <- P / x

    } else if (np == 2) {

    gam1 <- gamlss::gamlss(f1,
                           sigma.fo = f2, nu.fo = f3, tau.fo = f4,
                           trace = F, family = substitute(fdis), data = sample,
                           method = mixed(100, 100)
    )

    pr <- quiet(gamlss::predictAll(gam1, data = sample, newdata = nonsample))
    pr <- fill_out_of_sample(pr, gam1, fdis, list(f1, f2, f3, f4), nonsample)

    yns <- data.frame(
      "ys" = as.vector(pr$mu),
      "yss" = as.vector(pr$sigma),
      "sa" = sa_n
    )


    pb <- pb_start(R, verbose)

    for (x in 1:R) {

      for (i in 1:D) {

        yns1 <- yns[yns$sa == areas[i], ]
        samp <- as.vector ( Dis( n = Ni[i], mu = yns1$ys, sigma = yns1$yss))
        sp <- sample[[y_name]][sample[[sa_name]] == areas[i]]
        samp1 <- c(samp, sp)

        if ( !is.function(param) ) if ( param == "both" | param == "mean")   ME[i] <- ME[i] + mean(samp1)

        if ( !is.function(param) ) if ( param == "both" | param == "HCR") HCR[i] <- HCR[i] + povinc(samp1, z = z)

        if ( is.function(param) ) P[i] <- P[i] + param(samp1)

      }

      pb_step(pb, x)
    }


    pb_end(pb)



    ME <- ME / x
    HCR <- HCR / x
    P <- P /x

  } else if (np == 3) {

    gam1 <- gamlss::gamlss(f1,
                           sigma.fo = f2, nu.fo = f3, tau.fo = f4,
                           trace = F, family = substitute(fdis), data = sample,
                           method = mixed(100, 100)
    )

    pr <- quiet(gamlss::predictAll(gam1, data = sample, newdata = nonsample))
    pr <- fill_out_of_sample(pr, gam1, fdis, list(f1, f2, f3, f4), nonsample)

    yns <- data.frame(

      "ys" = as.vector(pr$mu),
      "yss" = as.vector(pr$sigma),
      "ysn" = as.vector(pr$nu),
      "sa" = sa_n

    )


    pb <- pb_start(R, verbose)

    for (x in 1:R) {
      for (i in 1:D) {

        yns1 <- yns[yns$sa == areas[i], ]
        samp <- as.vector(Dis(Ni[i], mu = yns1$ys, sigma = yns1$yss, nu = yns1$ysn))
        sp <- sample[[y_name]][sample[[sa_name]] == areas[i]]
        samp1 <- c(samp, sp)

        if ( !is.function(param) ) if (param == "both" | param == "mean")  ME[i] <- ME[i] + mean(samp1)

        if ( !is.function(param) ) if (param == "both" | param == "HCR") HCR[i] <- HCR[i] + povinc(samp1, z = z)

        if ( is.function(param) ) P[i] <- P[i] + param(samp1)
      }

      pb_step(pb, x)

    }

    pb_end(pb)


    ME <- ME / x
    HCR <- HCR / x
    P <- P/x

    } else {

    gam1 <- gamlss::gamlss(f1,
                           sigma.fo = f2, nu.fo = f3, tau.fo = f4, tau.fix = !is.null(tau.fix), nu.fix = !is.null(nu.fix),
                           tau.start = tau.fix, nu.start = nu.fix,
                           trace = F, family = substitute(fdis), data = sample,
                           method = mixed(100, 100)
    )

    pr <- quiet(gamlss::predictAll(gam1, data = sample, newdata = nonsample))
    pr <- fill_out_of_sample(pr, gam1, fdis, list(f1, f2, f3, f4), nonsample)

    yns <- data.frame(
      "ys" = as.vector(pr$mu),
      "yss" = as.vector(pr$sigma),
      "ysn" = as.vector(pr$nu),
      "yst" = as.vector(pr$tau),
      "sa" = sa_n
    )


    pb <- pb_start(R, verbose)

    for (x in 1:R) {

      for (i in 1:D) {

        yns1 <- yns[yns$sa == areas[i], ]
        samp <- as.vector(Dis(Ni[i], mu = yns1$ys, sigma = yns1$yss, nu = yns1$ysn, tau = yns1$yst))
        sp <- sample[[y_name]][sample[[sa_name]] == areas[i]]
        samp1 <- c(samp, sp)

        if ( !is.function(param) ) if (param == "both" | param == "mean")  ME[i] <- ME[i] + mean(samp1)

        if (!is.function(param) ) if (param == "both" | param == "HCR") HCR[i] <- HCR[i] + povinc(samp1, z = z)

        if ( is.function(param) ) P[i] <- P[i] + param(samp1)
      }

      pb_step(pb, x)

      }

     pb_end(pb)


     ME <- ME / x
     HCR <- HCR / x
     P <- P/x
  }


  if (!is.function(param)) {

    if (param == "both") {

      estim <- data.frame("Mean" = ME, "HCR" = HCR)

      rownames(estim) <- n_sa

    } else if (param == "mean") {

      estim <- data.frame("Mean" = ME)

      rownames(estim) <- n_sa


    } else {

      estim <- data.frame("HCR" = HCR)

      rownames(estim) <- n_sa


    }

    } else {

      estim <- data.frame("Parameter" = P)

      rownames(estim) <- n_sa

    }


  input_var <- list("y" = y_dip, "sa" = sa_name,
                    "fit" = gam1, "f1" = f1, "f2" = f2, "f3" = f3, "f4" = f4, "fdis" = fdis, "Dis" = Dis, "fdis_expr" = substitute(fdis),
                    "nRS" = 100, "nCG" = 100, "R" = R, "D" = D, "Ni" = Ni, "ni" = ni,
                    "nu.fix" = nu.fix, "tau.fix" = tau.fix, "param" = param, "origindata" = sample, "z" = z,
                    "nonsample" = nonsample
                    )

  result <- list("estimates" = estim, "input_var" = input_var)

  attr(result, "class") <- c("saegamlss_est", "saegamlss")

  return(result)
}
