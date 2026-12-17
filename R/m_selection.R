#' Small area model selection within GAMLSS
#'
#' @description The function selects the final SAE-GAMLSS model following three steps as described by Mori and Ferrante (2024).
#'
#' @param sample The dataset with sampled units
#' @param y The name of dependent variable
#' @param kp the penalty for the GAIC (Step 1) with default values kp = 2 the standard AIC
#' @param ndis Number of distribution to be consider at the first step. Default is 3
#' @param R Number of loop to be done within the k-fold cross validation
#' @param k Number of fold in k-fold cross validation. Default is 7
#' @param f_cov A formula containing all the possible covariates and/or additive terms (i.e. x1+x2+x3+random(x4))
#' @param type Type of step 2 to be done. A or B. Default is B (see references)
#' @param fix_dis A distribution to be tested even if is not selected within the ndis at step 1
#' @param supp Suppress the warning in the three step. Default is TRUE
#' @param seed The seed. Default is 123
#' @param verbose If TRUE (default) a progress bar of the cross-validation is shown in interactive sessions and failed fits are reported
#'
#' @return An object of class "saegamlss", named results, with the results of each steps and the GAIC of all the tested distributions at step 1.
#' @export
#'
#'
#' @examples
#'
#'
#' ##################
#' ###Using s_data###
#' ##################
#'
#'
#' sol <- m_selection(sample = s_data, y = "y",
#'                    f_cov = ~x1+x2+x3+random(sa), ndis = 1,
#'                    R = 2, k = 2, type = "B", fix_dis = "NO",
#'                    seed = 123, kp = 2)
#'
#' #Step 1
#'
#' sol$step1
#'
#' #Step 2
#'
#' sol$step2
#'
#' #Step 3
#'
#' sol$step3
#'
#' @references Mori, L., & Ferrante, M. R. (2024). Small area estimation under unit-level generalized additive models for location, scale and shape. Journal of Survey Statistics and Methodology, 1–37
#'  Rigby, R. A., & Stasinopoulos, D. M. (2005). Generalized additive models for location, scale and shape. Journal of the Royal Statistical Society: Series C (Applied Statistics), 54(3), 507–554.
#' @author Lorenzo Mori and Maria Rosaria Ferrante

m_selection <- function(sample, y, f_cov, kp = 2,
                        ndis = 3, R = 200, k = 7, type = "B", fix_dis = NULL,
                        supp = TRUE, seed = 123, verbose = TRUE) {

  if (!is.data.frame(sample)) stop("'sample' must be a data.frame")
  if (!is.character(y) || length(y) != 1) stop("'y' must be the name of the dependent variable")
  if (!y %in% names(sample)) stop("variable '", y, "' not found in 'sample'")
  if (any(is.na(sample[[y]]))) stop("the dependent variable contains missing values")
  if (!inherits(f_cov, "formula")) stop("'f_cov' must be a formula, e.g. ~ x1 + x2 + random(sa)")
  if (length(type) != 1 || !type %in% c("A", "B")) stop("'type' must be \"A\" or \"B\"")
  if (!is.numeric(ndis) || length(ndis) != 1 || ndis < 1) stop("'ndis' must be a positive integer")
  if (!is.numeric(R) || length(R) != 1 || R < 1) stop("'R' must be a positive integer")
  if (!is.numeric(k) || length(k) != 1 || k < 2) stop("'k' must be an integer greater than 1")
  if (!is.numeric(kp) || length(kp) != 1 || kp <= 0) stop("'kp' must be a positive number")
  if (!is.logical(verbose) || length(verbose) != 1 || is.na(verbose)) stop("'verbose' must be TRUE or FALSE")

  preserve_seed()
  set.seed(seed)

  if(isTRUE(supp)) {

    old_opt <- options(warn=-1)
    on.exit(options(old_opt))
  }

  y = sample[[y]]

  s_data <- modify_data(data = sample, y = y)

#step 1

  res_step1 <- quiet(gamlss::fitDist(y, k=kp))
  sel <- rownames(as.data.frame(res_step1$fits[1:ndis]))
  if (!is.null(fix_dis)) sel <- c(sel, fix_dis)
  sel <- unique(sel)

#step 2

  select_v <- list()
  step2 <- list()
  dist_step2 <- list()
  for (j in 1:length(sel)) {

    if ( identical(type, "B") ){

    mod0 <- eval(bquote(gamlss::gamlss(y~1, data=s_data, family=.(sel[[j]]), trace=FALSE)))

    a <- gamlss::stepGAICAll.B(mod0, trace = FALSE,
                               scope=list(lower=y~1,upper=f_cov))


    if(length(a$mu.coefficients) > 1){

      "mu_f"= stats::as.formula(paste("y~",
                               paste(names(a$mu.coefficients)
                                     [2:length(a$mu.coefficients)],
                                     collapse = " + ")))
    } else {
      "mu_f"=if (is.null(a$mu.coefficients)) NULL else y ~ 1
    }
    if (length(a$sigma.coefficients) > 1){
      "sigma_f"= stats::as.formula(paste("y~",
                                  paste(names(a$sigma.coefficients)
                                        [2:length(a$sigma.coefficients)],
                                        collapse = " + ")))
    } else {
      "sigma_f"=if (is.null(a$sigma.coefficients)) NULL else y ~ 1
    }
    if (length(a$nu.coefficients) > 1){
      "nu_f"=stats::as.formula(paste("y~",
                              paste(names(a$nu.coefficients)
                                    [2:length(a$nu.coefficients)],
                                    collapse = " + ")))
    } else {
      "nu_f"=if (is.null(a$nu.coefficients)) NULL else y ~ 1
    }
    if (length(a$tau.coefficients) > 1){
      "tau_f"=stats::as.formula(paste("y~",
                               paste(names(a$tau.coefficients)
                                     [2:length(a$tau.coefficients)],
                                     collapse = " + ")))
    } else {
      "tau_f"=if (is.null(a$tau.coefficients)) NULL else y ~ 1
    }



    select_v[[j]] <-  list(mu_f, sigma_f, nu_f, tau_f)
    dist_step2[[j]] <- a

    } else {

      mod0 <- eval(bquote(gamlss::gamlss(y ~1 , data=s_data , family=.(sel[[j]]), trace=FALSE)))

      a <- gamlss::stepGAICAll.A(mod0, trace = FALSE,
                                 scope=list(lower=y~1,upper=f_cov))



      if(length(a$mu.coefficients) > 1){

        "mu_f"= stats::as.formula(paste("y~",
                               paste(names(a$mu.coefficients)
                                     [2:length(a$mu.coefficients)],
                                     collapse = " + ")))
      } else {
        "mu_f"=if (is.null(a$mu.coefficients)) NULL else y ~ 1
      }
      if (length(a$sigma.coefficients) > 1){
        "sigma_f"= stats::as.formula(paste("y~",
                                  paste(names(a$sigma.coefficients)
                                        [2:length(a$sigma.coefficients)],
                                        collapse = " + ")))
      } else {
        "sigma_f"=if (is.null(a$sigma.coefficients)) NULL else y ~ 1
      }
      if (length(a$nu.coefficients) > 1){
        "nu_f"=stats::as.formula(paste("y~",
                              paste(names(a$nu.coefficients)
                                    [2:length(a$nu.coefficients)],
                                    collapse = " + ")))
      } else {
        "nu_f"=if (is.null(a$nu.coefficients)) NULL else y ~ 1
      }
      if (length(a$tau.coefficients) > 1){
        "tau_f"=stats::as.formula(paste("y~",
                               paste(names(a$tau.coefficients)
                                     [2:length(a$tau.coefficients)],
                                     collapse = " + ")))
      } else {
        "tau_f"=if (is.null(a$tau.coefficients)) NULL else y ~ 1
      }


      select_v[[j]] <-  list(mu_f, sigma_f, nu_f, tau_f)
      dist_step2[[j]] <- a
    }
  }


  names(dist_step2) <- sel
#step 3

  a=matrix(ncol=length(sel), nrow=R)

  pb <- pb_start(R, verbose)

  for (i in 1:R){

    pb_step(pb, i)

        rand_i <- sample (k , nrow(s_data), replace=TRUE)


    for (j  in 1:length(sel)) {

        f1=stats::as.formula(select_v[[j]][[1]])
        f2=stats::as.formula(select_v[[j]][[2]])
        f3=stats::as.formula(select_v[[j]][[3]])
        f4=stats::as.formula(select_v[[j]][[4]])

      g3 <-tryCatch({

        quiet(gamlss::gamlssCV(formula=f1, sigma.fo=f2,
                         nu.fo=f3, tau.fo=f4,
                         data=as.data.frame(s_data),
                         method = mixed(100, 100),
                         family=substitute(sel[j]),  rand=rand_i))

      }, error = function(e) {

        if (isTRUE(verbose)) message("Cross-validation failed for distribution ", sel[j], " in loop ", i)

        })

      if (inherits(g3, "gamlssCV", which = FALSE)){

        a[[i, j]] <- c(CV(g3))

      }
    }
  }

  pb_end(pb)

  a <- a %>% as.data.frame()
  #a[is.nan.data.frame(a)] <- NA

  step3=as.data.frame(colMeans(a, na.rm=TRUE))

  step3[is.na(step3)] <- "No conversion(s) in k-fold cross validation"


  colnames(step3) = "Values"
  rownames(step3) <- NULL

  step3$Dist <- as.vector(sel)

  names(select_v)=sel

  for (i in 1:length(names(select_v))) {
    names(select_v[[i]])=c("mu_f", "sigma_f", "nu_f", "tau_f")

  }

  select_v <- rmNullObs(select_v)



  results=list("step1"=sel, "step2"=select_v,
              "step3"=step3, "GAIC values"=res_step1,
               "sample"=s_data, "y"=y, "add_res"= list("res_step1" = res_step1 ,"dist_step2" = dist_step2))

  attr(results, "class") <- c("saegamlss_selection", "saegamlss")

  return(results)
}

