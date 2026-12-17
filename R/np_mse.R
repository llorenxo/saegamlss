#' Non-parametric MSE for simplified SAE-GAMLSS
#' @description Compute the Non-parametric MSE for simplified SAE-GAMLSS for three possible different
#' indicators (Gini, Theil, Atkinson).
#'
#' @param est An object of class "saegamlss" obtained with \code{sa_p_index}
#' @param ncomp The number of components of each household
#' @param R The number of loops to be performed. Default is 200
#' @param verbose If TRUE (default) a progress bar is shown in interactive sessions
#'
#'
#'
#' @return An object of class "saegamlss" containing the values of the MSE for each area and for each index
#'
#' @export
#'
#' @examples
#'
#' ##################
#' ###Using s_data###
#' ##################
#'
#' index_est <- sa_p_index(sample = s_data, y = "y",
#'                         sa = "sa", fdis = "LOGNO",
#'                         sigma.f = TRUE, index = "all")
#'
#'
#' np <- np_mse(est = index_est, ncomp = "ncomp", R = 2)
#'
#' np$est_mse
#'
#' @author Lorenzo Mori and Maria Rosaria Ferrante

np_mse <- function(est, ncomp,  R = 200, verbose = TRUE){

  if (!inherits(est, "saegamlss") || is.null(est$input_var$index) || is.null(est$input_var$sample)) stop("'est' must be an object returned by sa_p_index()")
  if (!is.character(ncomp) || length(ncomp) != 1 || !ncomp %in% names(est$input_var$sample)) stop("'ncomp' must be the name of a variable of the sample used in sa_p_index()")
  if (any(est$input_var$sample[[ncomp]] < 1)) stop("the number of components must be at least 1 for each household")
  if (!is.numeric(R) || length(R) != 1 || R < 2) stop("'R' must be an integer greater than 1")
  if (!is.logical(verbose) || length(verbose) != 1 || is.na(verbose)) stop("'verbose' must be TRUE or FALSE")


  preserve_seed()
  set.seed(est$input_var$seed)

  data <- est$input_var$sample
  y <- est$input_var$y
  sa <- est$input_var$sa
  ncomp <- data[[ncomp]]
  fdis <- est$input_var$fdis
  index <- est$input_var$index
  epsilon <- est$input_var$epsilon
  sa_names <- est$input_var$sa_names
  f1 <- y ~1 + random(as.factor(sa))
  f2 <- f3 <- f4 <- y ~1

  if(isTRUE(est$input_var$sigma.f))f2 <- f1
  if(isTRUE(est$input_var$nu.f))f3 <- f1
  if(isTRUE(est$input_var$tau.f))f4 <- f1

  if (is.null(est$input_var$w)) {

    w <- rep(1, nrow(data))

  } else {

    w <- data[[est$input_var$w]]
  }



  s2 <- data.frame("y" = data[[y]], "sa" = as.factor(data[[sa]]), "ncomp" = ncomp, "w" = w)

  s2$id <- c(1:nrow(s2))

  l_sa <- length(sa_names)


  dif3 <- rep(0, l_sa)
  dif4 <- rep(0, l_sa)
  dif5 <- rep(0, l_sa)


pb <- pb_start(R, verbose)

for (t2 in 1:R){

  pb_step(pb, t2)

  s_b <- s2[1,]
  ss <- s2

  for (i in sa_names){

    s_b_sa1 <- subset(ss, sa==i)
    s_b_sa1$id <- c(1: nrow(s_b_sa1))

    if(nrow(s_b_sa1)>1 ){

      s_b_sa <- s_b_sa1[sample(1:nrow(s_b_sa1), nrow(s_b_sa1)-1, replace=TRUE),]

      } else {

      s_b_sa <- s_b_sa1[sample(1:nrow(s_b_sa1), nrow(s_b_sa1), replace=TRUE),]

      }

    s_b_sa$w <- s_b_sa$w * sum(s_b_sa1$w) / sum(s_b_sa$w)

    s_b<-rbind(s_b, s_b_sa)

  }

  s_b <- s_b[-1,]
  s1 <- s_b
  s1 <- as.data.frame(lapply(s1, rep, s1$ncomp))

  cont<-gamlss.control(c.crit = 0.01, n.cyc = 15, mu.step = 1, sigma.step = 1, nu.step = 1,
                      tau.step = 1, gd.tol = Inf, iter = 0, trace = F, autostep = TRUE)


  ga<-gamlss::gamlss(f1, sigma.fo=f2, nu.fo=f3, tau.fo=f4, weights = w,
                      trace = FALSE, family = substitute(fdis), data = as.data.frame(s1),
                      method = RS(100))




  predi <- quiet(predictAll(ga, data=s1, newdata=s1))

  if (!is.null(predi$mu)) s1$mu_d <- predi$mu
  if (!is.null(predi$sigma)) s1$sigma_d <- predi$sigma
  if (!is.null(predi$nu)) s1$nu_d <- predi$nu
  if (!is.null(predi$tau)) s1$tau_d <- predi$tau


  if (length(s1$mu_d)<1)   s1$mu_d=s1$mu_d[1:nrow(s1)]

  if (length(s1$nu_d)<1)   s1$nu_d=s1$nu_d[1:nrow(s1)]

  if (length(s1$tau_d)<1)  s1$tau_d=s1$tau_d[1:nrow(s1)]

  if (length(s1$sigma_d)<1) s1$sigma_d=s1$sigma_d[1:nrow(s1)]



  atkinson_gamlss_boot <- 0
  gini_gamlss_boot <- 0
  theil_gamlss_boot <- 0


  for (i in 1:l_sa) {

    a <- s1[s1$sa == sa_names[i], ]


    if (index == "all" | index == "Gini") {

      gini_gamlss_boot <- rbind(gini_gamlss_boot, p_index(mu=a$mu_d[1], sigma=a$sigma_d[1],
                                           nu=a$nu_d[1], tau=a$tau_d[1], fdis= fdis, index="Gini", epsilon = epsilon )$index$P_Gini)

     }

    if (index == "all" | index == "Theil"){

       theil_gamlss_boot <- rbind(theil_gamlss_boot, p_index(mu=a$mu_d[1], sigma=a$sigma_d[1],
                                             nu=a$nu_d[1], tau=a$tau_d[1], fdis=fdis, index="Theil", epsilon = epsilon )$index$P_Theil)

    }

    if (index == "all" | index == "Atkinson"){

    atkinson_gamlss_boot <- rbind(atkinson_gamlss_boot, p_index(mu=a$mu_d[1], sigma=a$sigma_d[1],
                                                   nu=a$nu_d[1], tau=a$tau_d[1], fdis=fdis, index="Atkinson", epsilon = epsilon )$index$P_Atkinson)
     }

  }

  dif3 <- rbind(dif3, atkinson_gamlss_boot[-1])
  dif4 <- rbind(dif4, gini_gamlss_boot[-1])
  dif5 <- rbind(dif5, theil_gamlss_boot[-1])

  }

  pb_end(pb)

  dif3 <- as.data.frame(lapply(as.data.frame(dif3), as.numeric))
  dif4 <- as.data.frame(lapply(as.data.frame(dif4), as.numeric))
  dif5 <- as.data.frame(lapply(as.data.frame(dif5), as.numeric))


  if (index == "all"){

  result <- data.frame("Gini.Est" = est$Gini,
                       "Gini.MSE" = apply(dif4[-1,], 2, stats::var),
                       "Gini.SD" = sqrt(apply(dif4[-1,], 2, stats::var)),
                       "Gini.CV" = sqrt(apply(dif4[-1,], 2, stats::var))/abs(est$Gini),
                       "Theil.Est" = est$Theil,
                       "Theil.MSE" = apply(dif5[-1,], 2, stats::var),
                       "Theil.SD" = sqrt(apply(dif5[-1,], 2, stats::var)),
                       "Theil.CV" = sqrt(apply(dif5[-1,], 2, stats::var))/abs(est$Theil),
                       "Atkinson.Est" = est$Atkinson,
                       "Atkinson.MSE" = apply(dif3[-1,], 2, stats::var),
                       "Atkinson.SD" = sqrt(apply(dif3[-1,], 2, stats::var)),
                       "Atkinson.CV" = sqrt(apply(dif3[-1,], 2, stats::var))/abs(est$Atkinson)
                       )


  } else if (index=="Gini"){

  result <- data.frame("Gini.Est" = est$Gini,
                       "Gini.MSE" = apply(dif4[-1,], 2, stats::var),
                       "Gini.SD" = sqrt(apply(dif4[-1,], 2, stats::var)),
                       "Gini.CV" = sqrt(apply(dif4[-1,], 2, stats::var))/abs(est$Gini)
                      )


  } else if (index=="Theil"){

  result <- data.frame("Theil.Est" = est$Theil,
                        "Theil.MSE" = apply(dif5[-1,], 2, stats::var),
                        "Theil.SD" = sqrt(apply(dif5[-1,], 2, stats::var)),
                        "Theil.CV" = sqrt(apply(dif5[-1,], 2, stats::var))/abs(est$Theil)
                        )


  } else {

  result <- data.frame("Atkinson.Est" = est$Atkinson,
                       "Atkinson.MSE" = apply(dif3[-1,], 2, stats::var),
                       "Atkinson.SD" = sqrt(apply(dif3[-1,], 2, stats::var)),
                       "Atkinson.CV" = sqrt(apply(dif3[-1,], 2, stats::var))/abs(est$Atkinson)
                        )


  }


  rownames(result) <- sa_names



  result = list("est_mse" = result, "input_var" = est$input_var,
                "model" = est$model, "estimates_par" = est$estimates_par,
                "R" = R)



  attr(result, "class") <- c("saegamlss_index_mse", "saegamlss")
  return(result)

}
