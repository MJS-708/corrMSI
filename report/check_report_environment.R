if (.Platform$OS.type == "windows") suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
packages <- c("rmarkdown", "yaml", "data.table", "dplyr", "tidyr", "purrr", "stringr", "tibble", "ggplot2",
  "scales", "ggrepel", "patchwork", "DT", "ComplexHeatmap", "circlize", "digest", "Matrix", "jsonlite")
present <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
if (!requireNamespace("jsonlite", quietly = TRUE)) { cat("Install R package jsonlite\n"); quit(status = 2) }
if (requireNamespace("rmarkdown",quietly=TRUE) && !rmarkdown::pandoc_available()) {
  candidate <- "C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
  if (dir.exists(candidate)) Sys.setenv(RSTUDIO_PANDOC=candidate)
}
pandoc <- requireNamespace("rmarkdown",quietly=TRUE) && rmarkdown::pandoc_available()
v <- vapply(packages[present], function(p) as.character(utils::packageVersion(p)), character(1))
answer <- list(ready=all(present) && pandoc, R=R.version.string, packages=as.list(v),
  missing=packages[!present], pandoc=pandoc)
cat("CORRMSI_R_ENV=", jsonlite::toJSON(answer,auto_unbox=TRUE), "\n", sep="")
if (!answer$ready) quit(status=2)
