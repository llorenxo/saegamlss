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
