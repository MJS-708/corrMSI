# Render the corrMSI HTML report from a report YAML.
#
#   Rscript report/render_report.R path/to/report_config.yaml
#
# The HTML goes to output_dir from the YAML, or <results folder>/report when it is
# not set. See report/report_config_template.yaml.

args <- commandArgs(trailingOnly = TRUE)
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]]))
  suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
if (length(args) != 1) stop("Usage: Rscript render_report.R <report_config.yaml>")
for (pkg in c("rmarkdown", "yaml")) if (!requireNamespace(pkg, quietly = TRUE)) stop("Install R package: ", pkg)

cfg_path <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
cfg <- yaml::read_yaml(cfg_path)
abs_path <- function(p) if (grepl("^([A-Za-z]:[/\\\\]|/)", p)) p else file.path(dirname(cfg_path), p)

out_dir <- cfg$out_dir
proc_cfg <- if (!is.null(cfg$processing_config)) cfg$processing_config else cfg$pipeline_config
if (is.null(out_dir)) {
  if (is.null(proc_cfg)) stop("The stats-report YAML needs out_dir or processing_config")
  out_dir <- yaml::read_yaml(abs_path(proc_cfg))$io$out_dir
}
out_dir <- abs_path(out_dir)
if (!dir.exists(out_dir)) stop("Results folder not found: ", out_dir)
out_file <- if (is.null(cfg$output)) "spatial_correlation_report.html" else cfg$output
dest <- if (is.null(cfg$output_dir)) file.path(out_dir, "report") else abs_path(cfg$output_dir)
if (file.exists(file.path(dest, out_file))) stop("Report output already exists; choose a new versioned filename: ", file.path(dest, out_file))
dir.create(dest, recursive = TRUE, showWarnings = FALSE)

# pandoc: use RSTUDIO_PANDOC if set, else the copy bundled with RStudio
if (!rmarkdown::pandoc_available()) {
  for (d in c("C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools",
              "C:/Program Files/RStudio/bin/quarto/bin/tools",
              "C:/Program Files/RStudio/bin/pandoc",
              "/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools",
              "/usr/lib/rstudio/resources/app/bin/quarto/bin/tools")) {
    if (dir.exists(d)) { Sys.setenv(RSTUDIO_PANDOC = d); break }
  }
}
if (!rmarkdown::pandoc_available()) stop("pandoc not found - install RStudio or set RSTUDIO_PANDOC")

self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
rmd  <- file.path(dirname(normalizePath(self, winslash = "/")), "spatial_report.Rmd")
# Pass the helper location explicitly because knitting runs in a private folder.
Sys.setenv(CORRMSI_REPORT_DIR = dirname(rmd))

tmp  <- tempfile("corrmsi_report_"); dir.create(tmp)
t0   <- Sys.time()
cat("Rendering", basename(rmd), "from", cfg_path, "...\n")
rmarkdown::render(rmd, params = list(config = cfg_path), output_file = out_file, output_dir = dest,
                  intermediates_dir = tmp, knit_root_dir = tmp, envir = new.env(), quiet = TRUE)
cat(sprintf("Report written: %s  (%.1f min)\n", file.path(dest, out_file),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
