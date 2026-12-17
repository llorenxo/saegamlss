#Not exp

# Comparison plots between SAE-GAMLSS and direct estimates
#
# @param x an object of class "saegamlss_est", "saegamlss_mse" or "saegamlss_index_mse"
# @param type "ci", "cv" or "est"
# @param direct NULL, an object returned by direct_HT() or a data.frame with columns sa, est and mse
# @param parameter the estimated parameter to be plotted
# @param level the confidence level
# @param cv_threshold the CV (%) threshold line
#
# @return a ggplot object

plot_compare <- function(x, type, direct = NULL, parameter = NULL, level = 0.95, cv_threshold = 16) {

  if (!inherits(x, c("saegamlss_est", "saegamlss_mse", "saegamlss_index_mse"))) stop("type = \"", type, "\" is available only for objects returned by est_saegamlss(), mse_saegamlss() or np_mse()")
  if (!is.numeric(level) || length(level) != 1 || level <= 0 || level >= 1) stop("'level' must be a number between 0 and 1")
  if (!is.numeric(cv_threshold) || length(cv_threshold) != 1 || cv_threshold <= 0) stop("'cv_threshold' must be a positive number")
  if (type %in% c("ci", "cv") && inherits(x, "saegamlss_est")) stop("type = \"", type, "\" requires the MSE: use an object returned by mse_saegamlss()")

  if (inherits(x, "saegamlss_est")) {

    res <- x$estimates
    available <- names(res)
    sa_names <- rownames(res)
    n_area <- x$input_var$ni

  } else {

    res <- x$est_mse
    available <- sub("\\.Est$", "", grep("\\.Est$", names(res), value = TRUE))
    sa_names <- rownames(res)

    if (inherits(x, "saegamlss_mse")) {

      n_area <- x$input_var$ni

    } else {

      n_area <- as.vector(table(factor(x$input_var$sample[[x$input_var$sa]], levels = sa_names)))
    }
  }

  if (is.null(parameter)) parameter <- available[1]
  if (length(parameter) != 1 || !parameter %in% available) stop("'parameter' must be one of: ", paste(available, collapse = ", "))

  if (inherits(x, "saegamlss_est")) {

    model <- data.frame("sa" = sa_names, "est" = res[[parameter]], "mse" = NA_real_, "n" = n_area)

  } else {

    model <- data.frame("sa" = sa_names, "est" = res[[paste0(parameter, ".Est")]],
                        "mse" = res[[paste0(parameter, ".MSE")]], "n" = n_area)
  }

  model$Estimator <- "SAE-GAMLSS"

  if (!is.null(direct)) {

    if (inherits(direct, "saegamlss_direct")) {

      direct <- data.frame("sa" = rownames(direct$results_HT), "est" = direct$results_HT[, "Est_mean"],
                           "mse" = direct$results_HT[, "Est_var"])

    } else if (!is.data.frame(direct) || !all(c("sa", "est", "mse") %in% names(direct))) {

      stop("'direct' must be an object returned by direct_HT() or a data.frame with columns sa, est and mse")
    }

    direct <- data.frame("sa" = as.character(direct$sa), "est" = direct$est, "mse" = direct$mse)

    if (!any(direct$sa %in% model$sa)) stop("the areas of 'direct' do not match the areas of 'x'")

    direct <- direct[direct$sa %in% model$sa, ]
    direct$n <- model$n[match(direct$sa, model$sa)]
    direct$Estimator <- "Direct"

    data <- rbind(direct, model)

  } else {

    data <- model
  }

  ord <- model$sa[order(model$n, model$sa)]
  data$sa <- factor(data$sa, levels = ord)
  data$Estimator <- factor(data$Estimator, levels = c("Direct", "SAE-GAMLSS"))

  z <- stats::qnorm(1 - (1 - level) / 2)
  data$lower <- data$est - z * sqrt(data$mse)
  data$upper <- data$est + z * sqrt(data$mse)
  data$cv <- 100 * sqrt(data$mse) / abs(data$est)

  xlab <- "Areas, sorted by sample size"
  theme_x <- ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1))

  if (type == "ci") {

    p <- ggplot2::ggplot(data, ggplot2::aes(x = sa, y = est, ymin = lower, ymax = upper, color = Estimator)) +
      ggplot2::geom_pointrange(position = ggplot2::position_dodge(width = 0.6), size = 0.3) +
      ggplot2::labs(x = xlab, y = parameter, color = "Estimator",
                    title = paste0(parameter, ": ", round(100 * level), "% confidence intervals")) +
      theme_x

  } else if (type == "cv") {

    sub <- NULL

    if (!is.null(direct)) {

      cvd <- data$cv[data$Estimator == "Direct"][match(model$sa, as.character(data$sa[data$Estimator == "Direct"]))]
      cvm <- 100 * sqrt(model$mse) / abs(model$est)
      ok <- !is.na(cvd) & !is.na(cvm) & cvd > 0

      if (any(ok)) sub <- paste0("ACVR = ", format(round(mean(1 - cvm[ok] / cvd[ok]) * 100, 2), nsmall = 2), "%")
    }

    p <- ggplot2::ggplot(data, ggplot2::aes(x = sa, y = cv, group = Estimator, color = Estimator)) +
      ggplot2::geom_line() +
      ggplot2::geom_point(size = 1) +
      ggplot2::geom_hline(yintercept = cv_threshold, linetype = "dashed", color = "red") +
      ggplot2::labs(x = xlab, y = "CV (%)", color = "Estimator",
                    title = paste0(parameter, ": coefficient of variation"), subtitle = sub) +
      theme_x

  } else {

    p <- ggplot2::ggplot(data, ggplot2::aes(x = sa, y = est, group = Estimator, color = Estimator)) +
      ggplot2::geom_line() +
      ggplot2::geom_point(size = 1) +
      ggplot2::labs(x = xlab, y = parameter, color = "Estimator",
                    title = paste0(parameter, ": estimates")) +
      theme_x
  }

  p
}
