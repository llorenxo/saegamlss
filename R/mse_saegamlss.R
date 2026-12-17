#' Bootstrap Mean Square Error for SAE GAMLSS
#'
#' @description Compute the parametric bootstrap MSE for the estimation of the mean and the HCR or a self-defined parameter.
#'
#' @param est An object obtained with est_saegamlss()
#' @param loop Number of loop of bootstrap. Default is 200
#' @param l NULL (default) or a list, of maximum length equal to 4, with the inverse link functions of mu, sigma, nu and tau, e.g. c(identity, exp). If NULL the inverse link functions are taken from the distribution used in est_saegamlss()
#' @param Iden NULL (default), TRUE or FALSE. If TRUE sigma is multiplied by the residual standard deviation of the random effect model, as a correction when the identity link is used for mu. If NULL it is TRUE when the link function of mu is the identity
#' @param cov1 NULL (default) or a matrix with the covariates of mu for the whole population (sample units first, then non-sampled units), with one column for each fixed coefficient, in the same order. If NULL it is built from the formula of mu
#' @param cov2 NULL (default) or a matrix with the covariates of sigma, as for cov1
#' @param cov3 NULL (default) or a matrix with the covariates of nu, as for cov1
#' @param cov4 NULL (default) or a matrix with the covariates of tau, as for cov1
#' @param seed The seed. Default is 123
#' @param verbose If TRUE (default) a progress bar is shown in interactive sessions
#'
#' @return an object of class "saegamlss" containing the MSE of the estimated parameter for each area
#'         and all the values returned by est_saegamlss()
#' @export
#'
#' @examples
#'
#' ##################
#' ###Using s_data###
#' ##################
#'
#'
#' est <- est_saegamlss(
#'   sample = s_data, nonsample = subset(pop_data, !(id %in% s_data$id)), y_dip="y",
#'   sa="sa", f1 = y ~ x1 + random(sa), f2 = y ~ x2 + random(sa),
#'   f3 = NULL, f4 = NULL, fdis = NO, R = 2,
#'   Dis = rNO,  param = "mean",
#'   tau.fix = NULL, nu.fix = NULL
#' )
#'
#' MSE <- mse_saegamlss(est = est, loop = 2, seed = 124)
#'
#' MSE$est_mse
#'
#'
#' #MSE for a self-defined parameter
#'
#' est <- est_saegamlss(
#'   sample = s_data, nonsample = subset(pop_data, !(id %in% s_data$id)), y_dip = "y",
#'   sa = "sa", f1 = y ~ x1 + random(sa), f2 = y ~ x2 + random(sa),
#'   f3 = NULL, f4 = NULL, fdis = NO, R = 2,
#'   Dis = rNO, param = function(x) (mean(x^2)),
#'   tau.fix = NULL, nu.fix = NULL
#'  )
#'
#'
#' MSE <- mse_saegamlss(est = est, loop = 2)
#'
#'
#' MSE$est_mse
#'
#' @references Mori, L., & Ferrante, M. R. (2024). Small area estimation under unit-level generalized additive models for location, scale and shape. Journal of Survey Statistics and Methodology, 1–37
#'  Graf, M., Marin, J. M., & Molina, I. (2019). A generalized mixed model for skewed distributions applied to small area estimation. Test, 28(2), 565–597
#' @author Lorenzo Mori and Maria Rosaria Ferrante

mse_saegamlss <- function(est, loop = 200, l = NULL, Iden = NULL,
                          cov1 = NULL, cov2 = NULL, cov3 = NULL, cov4 = NULL, seed = 123, verbose = TRUE) {

  if (!inherits(est, "saegamlss") || is.null(est$input_var$fit) || is.null(est$input_var$Dis)) stop("'est' must be an object returned by est_saegamlss()")
  if (!is.numeric(loop) || length(loop) != 1 || loop < 1) stop("'loop' must be a positive integer")
  if (!is.null(l) && (!is.list(l) || !all(sapply(l, is.function)))) stop("'l' must be NULL or contain the inverse link functions, e.g. c(identity, exp)")
  if (!is.logical(verbose) || length(verbose) != 1 || is.na(verbose)) stop("'verbose' must be TRUE or FALSE")
  if (!is.null(Iden) && (!is.logical(Iden) || length(Iden) != 1 || is.na(Iden))) stop("'Iden' must be NULL, TRUE or FALSE")

  n_pop <- nrow(est$input_var$origindata) + nrow(est$input_var$nonsample)
  covs <- list(cov1, cov2, cov3, cov4)
  fs <- list(est$input_var$f1, est$input_var$f2, est$input_var$f3, est$input_var$f4)
  coefs <- list(est$input_var$fit$mu.coefficients, est$input_var$fit$sigma.coefficients,
                est$input_var$fit$nu.coefficients, est$input_var$fit$tau.coefficients)

  for (k in seq_len(count_arguments(est$input_var$Dis) - 1)) {

    if (k > 1 && setequal(as.character(fs[[k]]), c("~", "y", "1"))) next

    if (!is.null(l) && length(l) < k) stop("'l' must contain the inverse link function of parameter ", k, " since it depends on covariates")

    if (is.null(covs[[k]])) next

    if (nrow(as.matrix(covs[[k]])) != n_pop) stop("'cov", k, "' must have one row for each population unit (sample and nonsample)")

    if (ncol(as.matrix(covs[[k]])) != sum(!grepl("random\\(", names(coefs[[k]])))) stop("the number of columns of 'cov", k, "' must be equal to the number of fixed coefficients of the corresponding parameter")
  }

  preserve_seed()
  set.seed(seed)


  data <- rbind( est$input_var$origindata  %>%
                 dplyr::select( dplyr::all_of(colnames(est$input_var$nonsample))),
                 est$input_var$nonsample
                 )

  data <- data %>% dplyr::mutate(id = row_number())

  fam <- est$input_var$fdis
  if (is.function(fam)) fam <- fam()

  if (is.null(l)) l <- list(fam$mu.linkinv, fam$sigma.linkinv, fam$nu.linkinv, fam$tau.linkinv)

  if (is.null(Iden)) Iden <- identical(fam$mu.link, "identity")

  for (k in seq_len(count_arguments(est$input_var$Dis) - 1)) {

    if (k > 1 && setequal(as.character(fs[[k]]), c("~", "y", "1"))) next

    if (is.null(covs[[k]])) covs[[k]] <- fixed_design(fs[[k]], data, coefs[[k]])
  }

  cov1 <- covs[[1]]
  cov2 <- covs[[2]]
  cov3 <- covs[[3]]
  cov4 <- covs[[4]]

  sa <- est$input_var$sa
  n_sa <-  levels (est$input_var$origindata[[sa]])
  D <- est$input_var$D
  Dis <- est$input_var$Dis
  Ni <- est$input_var$Ni
  Ni2 <- est$input_var$Ni + est$input_var$ni
  np <- count_arguments(Dis)-1

  param <- est$input_var$param

  mse_p <- mse <- MSE <- rep(0, D)
  u <- 0


  gam <- est$input_var$fit


  pb <- pb_start(loop, verbose)

  for (i in 1:loop) {

    sigm <- gamlss::getSmo(gam, what = "mu")$sigb

    if (np > 1) {

      sigs <- gamlss::getSmo(gam, what = "sigma")$sigb

    } else {

      sigs <- 0
    }

    if (np > 2) {

      sign <- gamlss::getSmo(gam, what = "nu")$sigb
    } else {

      sign <- 0
    }

    if (np > 3) {

      sigt <- gamlss::getSmo(gam, what = "tau")$sigb

    } else {

      sigt <- 0
    }

    if (is.null(sigs)) sigs <- 0

    if (is.null(sign)) sign <- 0

    if (is.null(sigt)) sigt <- 0






    u1 <- stats::rnorm(D, 0, sigm) # re x
    u2 <- stats::rnorm(D, 0, sigs) # re x
    u3 <- stats::rnorm(D, 0, sign) # re x
    u4 <- stats::rnorm(D, 0, sigt) # re x

    ################### Error

    area_id <- as.integer(factor(data[[sa]], levels = n_sa))

    sm <- u1[area_id]
    ss <- u2[area_id]
    sn <- u3[area_id]
    st <- u4[area_id]



    mm <- cov1
    ms <- cov2
    mn <- cov3
    mt <- cov4

    llm <- length(gam$mu.coefficients)
    lls <- length(gam$sigma.coefficients)
    lln <- length(gam$nu.coefficients)
    llt <- length(gam$tau.coefficients)

    cm <- gam$mu.coefficients[!grepl("random\\(", names(gam$mu.coefficients))]
    cs <- gam$sigma.coefficients[!grepl("random\\(", names(gam$sigma.coefficients))]
    cn <- gam$nu.coefficients[!grepl("random\\(", names(gam$nu.coefficients))]
    ct <- gam$tau.coefficients[!grepl("random\\(", names(gam$tau.coefficients))]

    if (length(l) == 1) {
      l1 <- l[[1]]
    } else if (length(l) == 2) {
      l1 <- l[[1]]
      l2 <- l[[2]]
    } else if (length(l) == 3) {
      l1 <- l[[1]]
      l2 <- l[[2]]
      l3 <- l[[3]]
    } else {
      l1 <- l[[1]]
      l2 <- l[[2]]
      l3 <- l[[3]]
      l4 <- l[[4]]
    }

    mu_star <- l1(as.matrix(mm) %*% as.vector(cm) + sm)

    if (np > 1) {

      def <- c("~", "y", "1")

      if (setequal(c(as.character(est$input_var$f2)), def) == TRUE) {

        if (Iden == TRUE) {

          sigma_star <- stats::fitted(gam, "sigma")[1] * gamlss::getSmo(gam)$sige

        } else {

          sigma_star <- stats::fitted(gam, "sigma")[1]

        }

      } else {
        if (Iden == TRUE) {

          if (is.na(as.character(gam$sigma.coefficients)[lls]) == TRUE) {
            sigma_star <- l2(as.matrix(ms) %*% as.vector(cs) + ss) * gamlss::getSmo(gam)$sige
          } else {
            sigma_star <- l2(as.matrix(ms) %*% as.vector(cs) + ss) * gamlss::getSmo(gam)$sige
          }
        } else {
          if (is.na(as.character(gam$sigma.coefficients)[lls]) == TRUE) {
            sigma_star <- l2(as.matrix(ms) %*% as.vector(cs) + ss)
          } else {
            sigma_star <- l2(as.matrix(ms) %*% as.vector(cs) + ss)
          }
        }
      }
    }

    if (np > 2) {

      def <- c("~", "y", "1")

      if (setequal(c(as.character(est$input_var$f3)), def) == TRUE) {

        nu_star <- stats::fitted(gam, "nu")[1]

      } else {

        if (is.na(as.character(gam$nu.coefficients)[lln]) == TRUE) {
          nu_star <- l3(as.matrix(mn) %*% as.vector(cn) + sn)
        } else {
          nu_star <- l3(as.matrix(mn) %*% as.vector(cn) + sn)
        }

      }
    }

    if (np > 3) {
      def <- c("~", "y", "1")
      if (setequal(c(as.character(est$input_var$f4)), def) == TRUE) {
        tau_star <- stats::fitted(gam, "tau")[1]
      } else {
        if (is.na(as.character(gam$tau.coefficients)[llt]) == TRUE) {
          tau_star <- l4(as.matrix(mt) %*% as.vector(ct) + st)
        } else {
          tau_star <- l4(as.matrix(mt) %*% as.vector(ct) + st)
        }
      }
    }

    ys1 <- array()
    if (np == 1) {

      ys1 <- Dis(sum(Ni2), mu = mu_star)

    } else if (np == 2) {

      ys1 <- Dis(sum(Ni2), mu = mu_star, sigma = sigma_star)

    } else if (np == 3) {

      ys1 <- Dis(sum(Ni2), mu = mu_star, sigma = sigma_star, nu = nu_star)

    } else if (np == 4) {

      if (is.null(est$input_var$tau.fix) == TRUE && is.null(est$input_var$nu.fix) == TRUE) {

        ys1 <- Dis(sum(Ni2), mu = mu_star, sigma = sigma_star, nu = nu_star, tau = tau_star)

      } else if (is.null(est$input_var$tau.fix) == TRUE) {

        ys1 <- Dis(sum(Ni2), mu = mu_star, sigma = sigma_star, nu = 1, tau = tau_star)

      } else {

        ys1 <- Dis(sum(Ni2), mu = mu_star, sigma = sigma_star, nu = nu_star, tau = 1)

      }
    }

    data$ys <- as.vector(ys1) # add dataset
    sa_f <- factor(data[[sa]], levels = n_sa)
    media_boot1 <- data.frame("sa" = c(1:D), "ysm" = as.vector(by(data$ys, sa_f, mean)))
    media_boot2 <- data.frame("sa" = c(1:D), "ysm" = as.vector(by(data$ys, sa_f, povinc, z = est$input_var$z)))
    if (is.function(est$input_var$param)) media_boot3 <- data.frame("sa" = c(1:D), "ysm" = as.vector(by(data$ys, sa_f, est$input_var$param)))


    data <- subset(data, select = which(!duplicated(names(data))))
    id_boot <- seq_len(nrow(est$input_var$origindata))

    s <- as.data.frame(data[id_boot, ])
    ns <- subset(data, !(data$id %in% s$id))
    fam_expr <- if (!is.null(est$input_var$fdis_expr)) est$input_var$fdis_expr else est$input_var$fdis

    estMSE <- eval(bquote(est_saegamlss(
      sample = s, nonsample = ns, y_dip = "ys",
      sa = est$input_var$sa,
      f1 = replace_term(est$input_var$f1, quote(y), quote(ys)),
      f2 = replace_term(est$input_var$f2, quote(y), quote(ys)),
      f3 = replace_term(est$input_var$f3, quote(y), quote(ys)),
      f4 = replace_term(est$input_var$f4, quote(y), quote(ys)),
      fdis = .(fam_expr),
      R = est$input_var$R,
      Dis = est$input_var$Dis,
      param = est$input_var$param,
      tau.fix = est$input_var$tau.fix,
      nu.fix = est$input_var$nu.fix,
      z = as.numeric(est$input_var$z),
      seed = sample.int(.Machine$integer.max, 1),
      verbose = FALSE
    )))

    dif1 <- rep(0, D)
    dif2 <- rep(0, D)
    dif3 <- rep(0, D)

    for (t in 1:D) {


      if ( !is.function(param) ) if (param == "both" | param == "mean") dif1[t] <- (media_boot1$ysm[t] - estMSE$estimates$Mean[t])^2


      if ( !is.function(param) ) if (param == "both" | param == "HCR")  dif2[t] <- (media_boot2$ysm[t] - estMSE$estimates$HCR[t])^2

      if ( is.function(param) ) dif3[t] <- (media_boot3$ysm[t] - estMSE$est$Parameter[t])^2


    }

    if (estMSE$input_var$fit$iter < max(est$input_var$nRS,est$input_var$nCG)) {
      for (h in 1:D) {
        MSE[h] <- dif1[h] + MSE[h]
        mse[h] <- dif2[h] + mse[h]
        mse_p[h] <- dif3[h] + mse_p[h]

      }
      u <- u + 1
    } else {
      u <- u
    }
    pb_step(pb, i)
  }

  pb_end(pb)

  MSE <- MSE / u
  mse <- mse / u
  mse_p <- mse_p / u

  if (!is.function(param)){
  if (est$input_var$param == "both") {

    est_mse <- data.frame("Mean.Est" = est$estimates$Mean,
                          "HCR.Est" = est$estimates$HCR,
                          "Mean.MSE" = MSE, "HCR.MSE" = mse,
                          "Mean.SD" =  sqrt(MSE),
                          "HCR.SD" =  sqrt(mse),
                          "Mean.CV" =  sqrt(MSE) / abs(est$estimates$Mean),
                          "HCR.CV" = sqrt(mse)/  abs(est$estimates$HCR)
                          )
    rownames(est_mse) <- n_sa



  } else if (est$input_var$param == "mean") {

    est_mse <-  data.frame("Mean.Est" = est$estimates$Mean,
                           "Mean.MSE" = MSE,
                           "Mean.SD" =  sqrt(MSE),
                           "Mean.CV" =  sqrt(MSE) / abs(est$estimates$Mean)
                           )
    rownames(est_mse) <- n_sa


  } else {

    est_mse <-  data.frame("HCR.Est" = est$estimates$HCR,
                           "HCR.MSE" = mse,
                           "HCR.SD" =  sqrt(mse),
                           "HCR.CV" = sqrt(mse)/  abs(est$estimates$HCR)
                           )
    rownames(est_mse) <- n_sa

  }
    } else{

    est_mse <-  data.frame("Param.Est" = est$estimates$Parameter,
                           "Param.MSE" = mse_p,
                           "Param.SD" =  sqrt(mse_p),
                           "Param.CV" =  sqrt(mse_p) / abs(est$estimates$Parameter)
                            )
    rownames(est_mse) <- n_sa
  }



  #rm(fdis, envir = .GlobalEnv)
  result <- list("est_mse" = est_mse, "estimates" = est$estimates, "replicates"=loop,
                 "input_var" = est$input_var)
  attr(result, "class") <- c("saegamlss_mse", "saegamlss")

  return(result)
}
