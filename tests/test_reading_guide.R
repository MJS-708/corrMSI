local({
  if (.Platform$OS.type=="windows") suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
  self <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))[1]
  root <- dirname(dirname(normalizePath(self,winslash="/")))
  source(file.path(root,"report/spatial_structure.R"),encoding="UTF-8")
  source(file.path(root,"report/spatial_reading_guide.R"),encoding="UTF-8")
  toy <- sr_toy_data();settings <- ss_settings(list(detection_thresholds=list(example=5)))
  mm <- lapply(split(toy,toy$example),function(d)ss_pattern(d$signal,ss_grid(d,1),"example",settings)$metrics)
  stopifnot(all(vapply(mm,function(m)abs(m$mean_signal-1.9)<1e-12 && abs(m$top_fraction_signal_share-1000/1900)<1e-12 && abs(m$detected_extent_fraction-.1)<1e-12,logical(1))),
    all(sort(vapply(mm,function(m)m$patch_count,numeric(1)))==c(1,100)),
    all(abs(sort(vapply(mm,function(m)m$largest_patch_share,numeric(1)))-c(.01,1))<1e-12))
  fixture <- readRDS(file.path(Sys.getenv("CORRMSI_TEST_OUTPUT",file.path(root,".test-output")),"spatial_structure/synthetic_fixture.rds"))
  value <- fixture$donor;before <- digest::digest(value,algo="sha256")
  display <- sr_metric_data(value)
  pct <- display$metric %in% c("top_fraction_signal_share","detected_extent_fraction","above_zero_fraction","largest_patch_share") & is.finite(display$value)
  stopifnot(all(abs(display$display_value[pct]-100*display$value[pct])<1e-10))
  bands <- sr_band_table(value);stopifnot(nrow(bands)==2L)
  out <- file.path(Sys.getenv("CORRMSI_TEST_OUTPUT",file.path(root,".test-output")),"reading_guide")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  grDevices::cairo_pdf(file.path(out,"guide.pdf"),width=12,height=10)
  print(sr_toy_plot());print(sr_metric_plot(value));print(sr_structure_plot(value));dev.off()
  stopifnot(identical(before,digest::digest(value,algo="sha256")))
  jsonlite::write_json(list(passed=TRUE,numeric_metrics_unchanged=TRUE,illustration_verified=TRUE,display_percentages_verified=TRUE),
    file.path(out,"validation.json"),auto_unbox=TRUE,pretty=TRUE)
  cat("PASS: reading guide display, schematic and unchanged numerical values\n")
})
