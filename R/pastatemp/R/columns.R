# Column descriptions of the output tables, and the README saved with every export.
# The descriptions are in inst/extdata/column_dictionary.csv, the same file as the
# Python package's pastatemp/column_dictionary.csv.

#' Column descriptions of the output tables
#'
#' Units and how each value is calculated, for every column of every table
#' PASTA writes. Rows with an empty `table` are general notes; rows with an
#' empty `column` describe the file itself.
#' @return data.frame with columns table, column, units, description.
#' @export
column_dictionary <- function() {
  f <- system.file("extdata", "column_dictionary.csv", package = "pastatemp")
  utils::read.csv(f, colClasses = "character", na.strings = character(0),
                  encoding = "UTF-8", fileEncoding = "UTF-8")
}

wrap_txt <- function(text, indent, width = 92) {
  rest <- if (identical(indent, "- ")) "  " else indent
  paste(strwrap(text, width = width + 1, initial = indent, prefix = rest), collapse = "\n")
}

#' README text describing the columns of a set of output tables
#'
#' For each file, what it holds, then each of its columns with units and how it
#' is calculated. Only the files and columns present are listed. Written as
#' `<prefix>_README_columns.txt` by [save_tables()], [write_pasta()],
#' [tables_to_zip()] and [zip_pasta()].
#' @param tables Named list of data.frames (e.g. [pasta_tables()]).
#' @param prefix File-name prefix.
#' @return One character string.
#' @export
columns_readme <- function(tables, prefix = "PASTA") {
  d <- column_dictionary()
  notes <- d$description[d$table == ""]
  about <- d[d$table != "" & d$column == "", ]
  cols <- d[d$table != "" & d$column != "", ]
  out <- c("PASTA output: column descriptions",
           strrep("=", 33),
           "",
           sprintf("Files %s_<table>.csv, written by pastatemp %s.", prefix,
                   as.character(utils::packageVersion("pastatemp"))),
           "Each column is listed as: name [units], then how it is calculated.",
           "",
           "General notes",
           "-------------",
           vapply(notes, wrap_txt, "", indent = "- ", USE.NAMES = FALSE))
  for (name in names(tables)) {
    x <- tables[[name]]
    if (is.null(x)) next
    fn <- sprintf("%s_%s.csv", prefix, name)
    out <- c(out, "", "", fn, strrep("-", nchar(fn)))
    a <- about$description[about$table == name]
    if (length(a)) out <- c(out, wrap_txt(a[1], ""), "")
    for (cn in names(x)) {
      if (is.list(x[[cn]])) next
      r <- cols[cols$table == name & cols$column == cn, ]
      if (nrow(r)) {
        out <- c(out, sprintf("%s [%s]", cn, r$units[1]), wrap_txt(r$description[1], "    "))
      } else {
        out <- c(out, cn, wrap_txt("(no description)", "    "))
      }
    }
  }
  out <- c(out, "", "", "References", "----------",
           wrap_txt(paste("Johnson, Z.C., et al. (2020). Journal of Hydrology 587, 124929.",
                          "https://doi.org/10.1016/j.jhydrol.2020.124929 (maximum yearly gap)."),
                    "- "),
           wrap_txt("Kelleher, C., et al. (2012). Hydrological Processes 26, 771-785 (thermal sensitivity).",
                    "- "),
           "")
  paste(out, collapse = "\n")
}

#' Write the column README next to the output tables
#' @inheritParams columns_readme
#' @param folder Folder to write `<prefix>_README_columns.txt` to.
#' @return The written path.
#' @export
write_readme <- function(tables, folder, prefix = "PASTA") {
  p <- file.path(folder, paste0(prefix, "_README_columns.txt"))
  con <- file(p, open = "w", encoding = "UTF-8")
  on.exit(close(con))
  writeLines(columns_readme(tables, prefix), con, sep = "\n")
  p
}
