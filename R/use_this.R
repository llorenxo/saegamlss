##################################
###Minor not exported functions###
##################################

# All those functions are used in the package. It is not necessary to export them.
# The description is commented due to not exported files

# Replace term in functions
#
# @param f1 a function
# @param old an old term to be replaced
# @param new the new term
#
# @return a function

replace_term <- function(f1, old, new) {

  n <- length(f1)
  if (n > 1) {
    for (i in 1:n) f1[[i]] <- Recall(f1[[i]], old, new)

    return(f1)
  }

  if (f1 == old) new else f1
}

# is.NullOb
#
# @param x a list
#
# @return a list

is.NullOb <- function(x) {
  is.null(x) | all(sapply(x, is.null))
}

# Recursively step down into list, removing all such objects
#
# @param x a list
#
# @return a list

rmNullObs <- function(x) {
  x <- Filter(Negate(is.NullOb), x)
  lapply(x, function(x) if (is.list(x)) rmNullObs(x) else x)
}

# Count argoment for np in est_saegamlss
# @param func a function

count_arguments <- function(func) {
  if (!is.function(func)) {
    stop("Input must be a function")
  }
  length(formals(func))
}


# Function to avoid <<- in m_selection
# data = dataset
# y = selected y


modify_data <- function(data, y) {


  s_data = data %>% dplyr::mutate ( y =  data %>% dplyr::select( y ) %>% dplyr::pull())

  return(s_data)
}





# Save the state of the random number generator and restore it on exit
# @param envir the environment of the calling function
#
# @return NULL

preserve_seed <- function(envir = parent.frame()) {

  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {

    old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)

    do.call(on.exit, list(substitute(assign(".Random.seed", old_seed, envir = globalenv()), list(old_seed = old_seed)), add = TRUE), envir = envir)

  } else {

    do.call(on.exit, list(quote(if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())), add = TRUE), envir = envir)
  }

  invisible(NULL)
}


# Design matrix of the fixed part of a GAMLSS formula for the population units
# @param f a formula
# @param data the population data
# @param coefs the estimated coefficients of the corresponding parameter
#
# @return a matrix with the columns ordered as the fixed coefficients

fixed_design <- function(f, data, coefs) {

  tt <- stats::delete.response(stats::terms(f))
  lab <- attr(tt, "term.labels")
  lab <- lab[!grepl("^random\\(", lab)]

  ff <- if (length(lab) == 0) ~ 1 else stats::reformulate(lab)
  if (attr(tt, "intercept") == 0) ff <- stats::update(ff, ~ . - 1)

  mf <- stats::model.frame(ff, data = data, na.action = stats::na.pass)
  mm <- stats::model.matrix(ff, data = mf)

  if (anyNA(mm)) stop("the covariates of the model contain missing values in the population data")

  cn <- names(coefs)[!grepl("random\\(", names(coefs))]

  if (!all(cn %in% colnames(mm))) stop("the covariates ", paste(setdiff(cn, colnames(mm)), collapse = ", "), " were not found in the population data")

  mm[, cn, drop = FALSE]
}


# Evaluate an expression without printing output or messages
# @param expr an expression
#
# @return the value of expr

quiet <- function(expr) {

  out <- NULL
  utils::capture.output(utils::capture.output(out <- suppressMessages(expr), type = "message"), type = "output")
  out
}


# Progress bar shown only in interactive sessions when verbose is TRUE
# @param n the number of steps
# @param verbose TRUE or FALSE
#
# @return a progress bar or NULL

pb_start <- function(n, verbose) {

  if (isTRUE(verbose) && interactive()) utils::txtProgressBar(min = 0, max = n, style = 3) else NULL
}

pb_step <- function(pb, i) {

  if (!is.null(pb)) utils::setTxtProgressBar(pb, i)
}

pb_end <- function(pb) {

  if (!is.null(pb)) close(pb)
}


# Predictions for units of areas without sampled units, from the fixed part of the model
# @param pr the list returned by predictAll
# @param gam the fitted gamlss object
# @param fdis the distribution family
# @param fs the list of formulas of mu, sigma, nu and tau
# @param newdata the non-sampled units
#
# @return pr with the missing predictions replaced

fill_out_of_sample <- function(pr, gam, fdis, fs, newdata) {

  fam <- if (is.function(fdis)) fdis() else fdis
  pars <- c("mu", "sigma", "nu", "tau")

  for (k in seq_along(pars)) {

    p <- pars[k]

    if (is.null(pr[[p]]) || !anyNA(pr[[p]])) next

    coefs <- gam[[paste0(p, ".coefficients")]]
    coefs <- coefs[!grepl("random\\(", names(coefs)) & !is.na(coefs)]
    miss <- is.na(pr[[p]])

    mm <- fixed_design(fs[[k]], newdata[miss, , drop = FALSE], coefs)

    pr[[p]][miss] <- fam[[paste0(p, ".linkinv")]](as.vector(mm %*% coefs))
  }

  pr
}
