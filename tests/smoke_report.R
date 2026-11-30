local({
  if (.Platform$OS.type=="windows") suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
  self <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))[1]
  root <- dirname(dirname(normalizePath(self,winslash="/")))
  out <- Sys.getenv("CORRMSI_TEST_OUTPUT",file.path(root,".test-output"))
  validation <- jsonlite::fromJSON(file.path(out,"pipeline/small_pipeline_validation.json"))
  stopifnot(validation$passed)
  dest <- file.path(out,"report");dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  meta <- file.path(dest,"sample_metadata.csv")
  write.csv(data.frame(sample=c("A","B"),bio_id=c("animal_A","animal_B"),condition=c("Ctrl","Treated"),sex="F"),meta,row.names=FALSE)
  cfg <- list(title="Tiny synthetic report check - not biological evidence",out_dir=validation$output,
    pipeline_config=file.path(out,"pipeline/small_pipeline_fixture/config.yaml"),output_dir=dest,
    conditions=list(A="Ctrl",B="Treated"),design=list(type="unpaired",sample_metadata=meta),
    tissue=list(mask="none"),genes=list(no_cells="zero"),stats=list(level="patient"),sections=list(roc=FALSE),
    spatial_structure=list(pixel_size_um=100,min_pixels=6,breaks_um=c(0,150,300),primary_upper_um=150,
      input_mask_verified=TRUE,physical_scale_verified=TRUE,output_dir=file.path(dest,"structure")))
  path <- file.path(dest,"report.yaml");yaml::write_yaml(cfg,path)
  Sys.setenv(RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools")
  private <- file.path(dest,"intermediates");dir.create(private,recursive=TRUE,showWarnings=FALSE)
  rmarkdown::render(file.path(root,"report/spatial_report.Rmd"),output_file="synthetic_report.html",output_dir=dest,
    params=list(config=path),intermediates_dir=private,knit_root_dir=private,envir=new.env(parent=globalenv()),quiet=TRUE)
  stopifnot(file.info(file.path(dest,"synthetic_report.html"))$size>10000)
  jsonlite::write_json(list(passed=TRUE,synthetic_only=TRUE,full_Rmd_rendered=TRUE),file.path(dest,"validation.json"),auto_unbox=TRUE,pretty=TRUE)
  cat("PASS: full Rmd rendered from tiny masked pipeline output\n")
})
