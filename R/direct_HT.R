#' Direct Horvitz-Thompson estimator of the mean
#'
#' @description
#' Compute the Horvitz-Thompson estimator for a finite population mean or proportion based on sample data collected from a complex sampling design for small areas.
#'
#' @param sample The data-set of sampled units containing y, sa, and pi
#' @param y The name of the  variable of interest
#' @param sa The name of the Small Areas
#' @param pi The name of the first order inclusion probability
#' @param pi2 A square matrix of the joint inclusion probabilities. Needed for the "LinHT" variance estimator
#' @param N A numeric vector with the population size of each area, in the order of the sorted areas. If NULL, it is estimated with the sum of the inverse of the pis
#' @param var_est A logical indicating whether or not to compute a variance estimator. Default is TRUE
#' @param var_method The method to use when computing the variance estimator. Options are a Taylor linearized technique: "LinHB"= Hajek-Berger estimator, "LinHH" = Hansen-Hurwitz estimator, "LinHTSRS" = Horvitz-Thompson estimator under simple random sampling without replacement, and "LinHT" = Horvitz-Thompson estimator or a resampling technique: "bootstrapSRS" = bootstrap variance estimator under simple random sampling without replacement. The default is "bootstrapSRS"
#' @param B The number of bootstrap samples if computing the bootstrap variance estimator. Default is 100
#' @param fpc Default to TRUE, logical for whether or not the variance calculation should include a finite population correction when calculating the "LinHTSRS" or the "SRSbootstrap" variance estimator
#'
#'
#' @return An object of class "saegamlss" with the Horvitz-Thompson estimate of the mean, the variance, the Standard Deviation and the Coefficient of Variation for each Area
#' @export
#'
#' @examples
#'
#' ##################
#' ###Using s_data###
#' ##################
#'
#' #Using the default bootstrap
#'
#' dir = direct_HT(y = "y", sa = "sa", pi = "pi", sample = s_data)
#'
#' dir$results_HT
#'
#' #Using HH linearization
#' dir = direct_HT(y = "y", sa = "sa", pi = "pi", sample = s_data,
#'                 var_method = "LinHH")
#'
#' dir$results_HT
#'
#' @references Wolter, Kirk M., and Kirk M. Wolter. Introduction to variance estimation. Vol. 53. New York: Springer, 2007.
#'
#' @author Lorenzo Mori and Maria Rosaria Ferrante




direct_HT <- function(sample, y, sa, pi, pi2 = NULL, N = NULL, var_est = TRUE, var_method = "bootstrapSRS",
                      B = 100, fpc=TRUE){

  if (!is.data.frame(sample)) stop("'sample' must be a data.frame")
  if (!is.character(y) || length(y) != 1 || !y %in% names(sample)) stop("'y' must be the name of a variable of 'sample'")
  if (!is.character(sa) || length(sa) != 1 || !sa %in% names(sample)) stop("'sa' must be the name of a variable of 'sample'")
  if (!is.character(pi) || length(pi) != 1 || !pi %in% names(sample)) stop("'pi' must be the name of a variable of 'sample'")
  if (any(is.na(sample[[y]]))) stop("the variable of interest contains missing values")
  if (any(is.na(sample[[pi]]) | sample[[pi]] <= 0 | sample[[pi]] > 1)) stop("the inclusion probabilities must be in (0, 1]")
  if (length(var_method) != 1 || !var_method %in% c("LinHB", "LinHH", "LinHTSRS", "LinHT", "bootstrapSRS")) stop("'var_method' must be \"LinHB\", \"LinHH\", \"LinHTSRS\", \"LinHT\" or \"bootstrapSRS\"")
  if (var_method == "LinHT" && (is.null(pi2) || !is.matrix(pi2) || any(dim(pi2) != nrow(sample)))) stop("the \"LinHT\" variance requires 'pi2', a square matrix with one row and one column for each sampled unit")
  if (var_method == "bootstrapSRS" && (!is.numeric(B) || length(B) != 1 || B < 2)) stop("'B' must be an integer greater than 1")
  if (!is.null(N) && (!is.numeric(N) || !length(N) %in% c(1, length(unique(sample[[sa]]))))) stop("'N' must be NULL or a numeric vector with the population size of each area")

  if (var_method == "LinHT") message("With LinHT option the estimated variance is not guaranteed to be greater than 0.")


  sa_name <- sa
  areas <- sort(unique(sample[[sa_name]]))
  D <- length(areas)

  if (is.null(N)) N <- tapply(1/sample[[pi]], sample[[sa_name]], sum)[as.character(areas)]
  if (length(N) == 1) N <- rep(N, D)

  results <- matrix(NA_real_, nrow = D, ncol = 4)

  for (i in 1:D) {

    rows <- which(sample[[sa_name]] == areas[i])

    d <- ht_mean(y = as.vector(sample[[y]][rows]),
                 pi = as.vector(sample[[pi]][rows]),
                 N = as.numeric(N[i]),
                 pi2 = if (is.null(pi2)) NULL else pi2[rows, rows, drop = FALSE],
                 var_est = var_est,
                 var_method = var_method,
                 B = B,
                 fpc = fpc)

    results[i, ] <- c(d$pop_mean, d$pop_mean_var, sqrt(d$pop_mean_var), sqrt(d$pop_mean_var)/abs(d$pop_mean))
  }

  rownames(results) <- as.character(areas)

  colnames(results) <- c("Est_mean", "Est_var", "Est_SD", "CV")

  results = list("results_HT" = results, "type" = var_method, "B" = B)

  attr(results, "class") <- c("saegamlss_direct", "saegamlss")

  return(results)

}
