#' Export the results of a saegamlss object
#'
#' @description Writes the results contained in an object of class "saegamlss" to a file. The format is chosen with \code{format} or, if \code{format = NULL}, from the extension of \code{file}.
#'
#' @param x An object of class "saegamlss"
#' @param file The path of the file to be written
#' @param format The output format: "csv", "csv2" (semicolon separator and decimal comma), "tsv", "txt", "xlsx", "rds", "rdata", "json", "tex", "html", "dta" (Stata), "sav" (SPSS) or "xpt" (SAS transport file). Default is NULL, i.e. the format is taken from the extension of \code{file}
#' @param n The population to be exported. To be defined only for objects obtained with data_gen(). Default is 1
#' @param overwrite If TRUE an existing file is overwritten. Default is FALSE
#' @param ... Other parameters passed to the writing function
#'
#' @details The results are first transformed with \code{as.data.frame()}. Formats "xlsx", "json", "dta", "sav" and "xpt" require the packages writexl, jsonlite and haven. For "dta", "sav" and "xpt" the dots in the variable names are replaced by underscores, as required by Stata, SPSS and SAS.
#'
#' @return The path of the written file, invisibly
#' @export
#'
#' @examples
#'
#' index_est <- sa_p_index(sample = s_data, y = "y",
#'                         sa = "sa", fdis = "LOGNO",
#'                         sigma.f = TRUE, index = "all")
#'
#' f <- tempfile(fileext = ".csv")
#' export_saegamlss(index_est, file = f)
#' read.csv(f)
#'
#' if (requireNamespace("haven", quietly = TRUE)) {
#'   export_saegamlss(index_est, file = tempfile(fileext = ".dta"))
#'   export_saegamlss(index_est, file = tempfile(fileext = ".sav"))
#'   export_saegamlss(index_est, file = tempfile(fileext = ".xpt"))
#' }
#'
#' @author Lorenzo Mori and Maria Rosaria Ferrante

export_saegamlss <- function(x, file, format = NULL, n = 1, overwrite = FALSE, ...){

  formats <- c("csv", "csv2", "tsv", "txt", "xlsx", "rds", "rdata", "json",
               "tex", "html", "dta", "sav", "xpt")

  if (!inherits(x, "saegamlss")) stop("'x' must be an object of class \"saegamlss\"")
  if (!is.character(file) || length(file) != 1 || nchar(file) == 0) stop("'file' must be a single file path")
  if (!is.logical(overwrite) || length(overwrite) != 1 || is.na(overwrite)) stop("'overwrite' must be TRUE or FALSE")

  if (is.null(format)) {

    ext <- tolower(tools::file_ext(file))

    if (ext == "") stop("'file' has no extension: specify 'format'")

    format <- switch(ext, "rda" = "rdata", "xls" = "xlsx", ext)

  } else {

    format <- tolower(format)
  }

  if (length(format) != 1 || !format %in% formats) stop("'format' must be one of: ", paste(formats, collapse = ", "))
  if (file.exists(file) && !isTRUE(overwrite)) stop("the file '", file, "' already exists: use overwrite = TRUE")
  if (!dir.exists(dirname(file))) stop("the directory '", dirname(file), "' does not exist")

  pkg <- switch(format, "xlsx" = "writexl", "json" = "jsonlite",
                "dta" = "haven", "sav" = "haven", "xpt" = "haven", NULL)

  if (!is.null(pkg) && !requireNamespace(pkg, quietly = TRUE)) stop("the package '", pkg, "' is required for the format \"", format, "\": install.packages(\"", pkg, "\")")

  data <- as.data.frame(x, n = n)

  if (!is.data.frame(data)) data <- as.data.frame(as.list(data))

  if (!"sa" %in% names(data) && !identical(rownames(data), as.character(seq_len(nrow(data))))) {

    data <- data.frame("sa" = rownames(data), data, check.names = FALSE)
  }

  rownames(data) <- NULL

  if (format %in% c("dta", "sav", "xpt")) {

    names(data) <- gsub("[^A-Za-z0-9_]", "_", names(data))
    names(data) <- ifelse(grepl("^[A-Za-z]", names(data)), names(data), paste0("v_", names(data)))
  }

  switch(format,
         "csv" = utils::write.csv(data, file = file, row.names = FALSE, ...),
         "csv2" = utils::write.csv2(data, file = file, row.names = FALSE, ...),
         "tsv" = utils::write.table(data, file = file, sep = "\t", row.names = FALSE, quote = FALSE, ...),
         "txt" = utils::write.table(data, file = file, row.names = FALSE, ...),
         "xlsx" = writexl::write_xlsx(data, path = file, ...),
         "rds" = saveRDS(data, file = file, ...),
         "rdata" = save(data, file = file, ...),
         "json" = jsonlite::write_json(data, path = file, digits = NA, pretty = TRUE, ...),
         "tex" = print(xtable::xtable(data, ...), type = "latex", file = file, include.rownames = FALSE),
         "html" = print(xtable::xtable(data, ...), type = "html", file = file, include.rownames = FALSE),
         "dta" = haven::write_dta(data, path = file, ...),
         "sav" = haven::write_sav(data, path = file, ...),
         "xpt" = haven::write_xpt(data, path = file, version = 8, ...))

  invisible(file)
}
