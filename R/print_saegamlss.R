#' Print a saegamlss object
#'
#' @description Prints a short description of an object of class "saegamlss" and the first rows of its results.
#'
#' @param x An object of class "saegamlss"
#' @param n Maximum number of rows (areas) to be printed. Default is 10
#' @param digits Number of significant digits. Default is 4
#' @param ... Other parameters passed to print
#'
#' @return The object x, invisibly
#' @export
#'
#' @examples
#'
#' index_est <- sa_p_index(sample = s_data, y = "y",
#'                         sa = "sa", fdis = "LOGNO",
#'                         sigma.f = TRUE, index = "all")
#'
#' index_est
#'
#' print(index_est, n = 3)
#'
#' @author Lorenzo Mori and Maria Rosaria Ferrante

print.saegamlss <- function(x, n = 10, digits = 4, ...){

  if (!is.numeric(n) || length(n) != 1 || n < 1) stop("'n' must be a positive integer")

  show_rows <- function(data) {

    if (nrow(data) > n) {

      print(utils::head(data, n), digits = digits, row.names = FALSE, ...)
      cat("... and", nrow(data) - n, "more rows\n")

    } else {

      print(data, digits = digits, row.names = FALSE, ...)
    }
  }

  show_formulas <- function(iv) {

    fs <- list("mu" = iv$f1, "sigma" = iv$f2, "nu" = iv$f3, "tau" = iv$f4)
    np <- length(iv$fit$parameters)

    for (k in seq_len(min(np, 4))) {

      cat(sprintf("  %-6s %s\n", paste0(names(fs)[k], ":"), paste(deparse(fs[[k]]), collapse = " ")))
    }
  }

  if (inherits(x, "saegamlss_est") || inherits(x, "saegamlss_mse")) {

    iv <- x$input_var

    if (inherits(x, "saegamlss_mse")) {

      cat("SAE-GAMLSS estimates with parametric bootstrap MSE\n\n")

    } else {

      cat("SAE-GAMLSS estimates\n\n")
    }

    cat("Distribution:  ", iv$fit$family[1], " (", iv$fit$family[2], ")\n", sep = "")
    cat("Formulas:\n")
    show_formulas(iv)
    cat("Areas:         ", iv$D, " (", sum(iv$ni == 0), " without sampled units)\n", sep = "")
    cat("Sample size:   ", sum(iv$ni), "\n", sep = "")
    cat("Population:    ", sum(iv$ni) + sum(iv$Ni), "\n", sep = "")
    cat("Parameter:     ", if (is.function(iv$param)) "user-defined function" else iv$param, "\n", sep = "")
    if (!is.function(iv$param) && iv$param %in% c("HCR", "both")) cat("Poverty line:  ", format(iv$z, digits = digits), "\n", sep = "")
    cat("MC replicates: ", iv$R, "\n", sep = "")
    if (inherits(x, "saegamlss_mse")) cat("Bootstrap:     ", x$replicates, " replicates\n", sep = "")
    cat("\n")

    show_rows(as.data.frame(x))

  } else if (inherits(x, "saegamlss_index") || inherits(x, "saegamlss_index_mse")) {

    iv <- x$input_var

    if (inherits(x, "saegamlss_index_mse")) {

      cat("Simplified SAE-GAMLSS inequality indices with non-parametric bootstrap MSE\n\n")

    } else {

      cat("Simplified SAE-GAMLSS inequality indices\n\n")
    }

    cat("Distribution:  ", iv$fdis, "\n", sep = "")
    cat("Indices:       ", if (iv$index == "all") "Gini, Theil, Atkinson" else iv$index, "\n", sep = "")
    if (iv$index %in% c("all", "Atkinson")) cat("Epsilon:       ", iv$epsilon, "\n", sep = "")
    cat("Areas:         ", length(iv$sa_names), "\n", sep = "")
    cat("Sample size:   ", nrow(iv$sample), "\n", sep = "")
    cat("Weights:       ", if (is.null(iv$w)) "none" else iv$w, "\n", sep = "")
    if (inherits(x, "saegamlss_index_mse")) cat("Bootstrap:     ", x$R, " replicates\n", sep = "")
    cat("\n")

    show_rows(as.data.frame(x))

  } else if (inherits(x, "saegamlss_selection")) {

    cat("SAE-GAMLSS model selection\n\n")
    cat("Step 1, distributions selected by GAIC: ", paste(x$step1, collapse = ", "), "\n\n", sep = "")
    cat("Step 2, selected formulas:\n")

    for (d in names(x$step2)) {

      cat(" ", d, "\n")

      for (k in names(x$step2[[d]])) {

        cat(sprintf("    %-8s %s\n", paste0(sub("_f$", "", k), ":"), paste(deparse(x$step2[[d]][[k]]), collapse = " ")))
      }
    }

    cat("\nStep 3, k-fold cross-validation (global deviance):\n")
    show_rows(x$step3)

    cv <- suppressWarnings(as.numeric(x$step3$Values))

    if (any(!is.na(cv))) cat("\nSelected distribution: ", x$step3$Dist[which.min(cv)], "\n", sep = "")

  } else if (inherits(x, "saegamlss_pop")) {

    cat("Simulated populations\n\n")
    cat("Populations:   ", length(x), "\n", sep = "")
    cat("Units:         ", nrow(x[[1]]), "\n", sep = "")
    cat("Areas:         ", length(unique(x[[1]]$sa)), "\n", sep = "")
    cat("\nFirst population:\n")

    show_rows(x[[1]])

  } else if (inherits(x, "saegamlss_pindex")) {

    cat("Inequality indices under the ", x$dist$fdis, " distribution\n\n", sep = "")

    for (k in names(x$index)) {

      cat(sprintf("  %-9s %s\n", paste0(sub("^P_", "", k), ":"),
                  if (is.numeric(x$index[[k]])) format(x$index[[k]], digits = digits) else "not available"))
    }

  } else if (inherits(x, "saegamlss_direct")) {

    cat("Direct Horvitz-Thompson estimates of the mean\n\n")
    cat("Areas:         ", nrow(x$results_HT), "\n", sep = "")
    cat("Variance:      ", x$type, if (x$type == "bootstrapSRS") paste0(" (", x$B, " replicates)"), "\n\n", sep = "")

    show_rows(as.data.frame(x))

  } else {

    print(unclass(x), ...)
  }

  invisible(x)
}
