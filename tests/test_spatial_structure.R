# Independent numerical/statistical checks, runnable with Rscript from any folder.
local({
  if (.Platform$OS.type == "windows") suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
  self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]
  root <- dirname(dirname(normalizePath(self, winslash = "/")))
  source(file.path(root, "report/spatial_structure.R"))
  checks <- character()
  check <- function(label, value) {
    if (!isTRUE(value)) stop("FAILED: ", label)
    checks <<- c(checks, label); cat("PASS:", label, "\n")
  }
  close <- function(a, b, tol = 1e-9) isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tol, check.attributes = FALSE))
  throws <- function(expr) inherits(tryCatch(force(expr), error = function(e) e), "error")
  direct <- function(v, d, lower, upper, cumulative = FALSE) {
    good <- is.finite(v); vv <- v[good]; z <- v - mean(vv); variance <- mean((vv - mean(vv))^2)
    dist <- as.matrix(stats::dist(d[c("x", "y")])) * 100
    w <- 1 * (dist > 0 & dist <= upper & (cumulative | dist > lower))
    w[, !good] <- 0; w[!good, ] <- 0; counts <- rowSums(w)
    lag <- as.numeric(w %*% replace(z, !good, 0)) / counts
    local <- z * lag / variance; local[!good | counts == 0] <- NA_real_
    list(I = ss_mean(local), local = local, counts = counts)
  }
  set.seed(71)
  d <- expand.grid(x = 0:7, y = 0:6)
  d <- d[-c(10,11,18,37), ]; d$sample <- "A"; d$value <- rnorm(nrow(d)) + 4
  d$value[c(4,20)] <- NA_real_
  g <- ss_grid(d, 100); settings <- ss_settings()
  for (mode in c("annulus", "cumulative")) for (band in list(c(0,150),c(150,300),c(300,600))) {
    p <- ss_fft_plan(g, band[1], band[2], mode, settings$max_fft_cells)
    got <- ss_moran(d$value, g, p)
    expected <- direct(d$value, d, band[1], band[2], mode == "cumulative")
    check(paste(mode, paste(band, collapse="-"), "I versus explicit distance weights"), close(got$I, expected$I))
    check(paste(mode, paste(band, collapse="-"), "all local contributions and counts"),
      close(got$local, expected$local) && close(got$neighbours[is.finite(d$value)], expected$counts[is.finite(d$value)]))
    check(paste(mode, paste(band, collapse="-"), "mean local equals global"), close(ss_mean(got$local), got$I))
  }
  p <- ss_fft_plan(g, 0, 150, "annulus", settings$max_fft_cells)
  check("uniform field is undefined", ss_moran(rep(5,nrow(d)),g,p)$status == "zero_variance")
  check("intensity multiplier leaves I unchanged", close(ss_moran(d$value,g,p)$I,ss_moran(d$value*17,g,p)$I))
  p0 <- ss_fft_plan(g, 0, 20, "annulus", settings$max_fft_cells)
  check("no physical neighbours is flagged", ss_moran(d$value,g,p0)$status == "no_neighbours")
  check("duplicate coordinates fail", throws(ss_grid(rbind(d,d[1,]),100)))
  check("irregular coordinates fail", throws(ss_axis_step(c(0,1,2.25,3))))
  check("missing physical pitch fails", throws(ss_analyse(d,"value",data.frame(sample="A",bio_id="a",condition="Ctrl",sex="F"))))
  corners <- expand.grid(x=0:2,y=0:2); corners$sample <- "A"
  cg <- ss_grid(corners,100); bright <- rep(FALSE,9); bright[c(1,5,9)] <- TRUE
  check("4-neighbour patches separate diagonals", identical(ss_components(bright,cg,4)$sizes,c(1L,1L,1L)))
  check("8-neighbour patches connect diagonals", identical(ss_components(bright,cg,8)$sizes,3L))
  s <- ss_settings(list(patch_thresholds = list(m=5),detection_thresholds=list(m=3)))
  value <- c(9,9,0,0,0,0,0,0,0)
  met <- ss_pattern(value,cg,"m",s)$metrics
  check("connected patch area uses physical pitch squared", met$largest_patch_area_um2 == 20000 && met$patch_count == 1)
  check("detection extent uses an absolute calibrated threshold", close(met$detected_extent_fraction,2/9))
  check("exact brightest fraction concentration", close(met$top_fraction_signal_share,.5) && close(met$top_selected_fraction,1/9))
  check("missing detection threshold stays missing", is.na(ss_pattern(value,cg,"m",ss_settings())$metrics$detected_extent_fraction))
  check("uniform quantile field makes no bright patches", ss_pattern(rep(2,9),cg,"m",ss_settings())$metrics$patch_count == 0)
  check("negative signal is not treated as concentration", throws(ss_pattern(c(-1,rep(2,8)),cg,"m",s)))
  # Noninteger coarsening: a constant field must stay constant; coverage stays <=1.
  cd <- expand.grid(x=0:9,y=0:9); cd$sample <- "A"; cd$m <- 7; cd$annotation <- "Airway_1"
  co <- ss_coarsen(cd,"m",33,100,ss_settings(list(min_tissue_fraction=.01)))
  check("area-weighted noninteger coarsening preserves constant signal", all(abs(co$m-7)<1e-10))
  check("coarsened coverage is bounded", all(co$tissue_fraction > 0 & co$tissue_fraction <= 1+1e-9))
  check("coarsening preserves tissue area", close(sum(co$tissue_fraction)*10000,100*33^2))
  check("common grid never upsamples", throws(ss_coarsen(cd,"m",100,50,ss_settings())))
  sparse_roi <- corners[c(1,3,7,9),]
  sparse_grid <- ss_grid(sparse_roi,100,source_steps=c(1,1))
  check("ROI keeps parent spacing across missing rows/columns", sparse_grid$nx==3 && sparse_grid$ny==3)
  check("distant ROI pixels do not become adjacent", sum(ss_fft_plan(sparse_grid,0,150,"annulus",settings$max_fft_cells)$kernel)==8 &&
    all(ss_moran(c(1,2,3,4),sparse_grid,ss_fft_plan(sparse_grid,0,150,"annulus",settings$max_fft_cells))$neighbours==0))
  sparse_roi$m <- 1:4
  sparse_result <- ss_analyse(sparse_roi,"m",data.frame(sample="A",bio_id="a",condition="Ctrl",sex="F"),
    list(pixel_size_um=100,coordinate_step=1,breaks_um=c(0,150,300),primary_upper_um=300,min_pixels=3))
  check("masked sections preserve wholly absent native rows/columns", subset(sparse_result$profiles,upper_um==150)$status=="no_neighbours")
  check("invalid calibrated thresholds fail", throws(ss_settings(list(detection_thresholds=list(m=-1)))))
  pr <- data.frame(lower_um=c(0,150,300), upper_um=c(150,300,600), I=c(.5,.2,-.1),expected_null=0)
  check("annular crossing is interpolated", close(ss_range(pr)$range_um,375))
  pr$I <- c(.5,.3,.1)
  check("positive curve is right-censored", ss_range(pr)$range_status == "right_censored_beyond_maximum")
  # 3 paired donors; raw metric differences match an independent stats::t.test.
  st <- ss_settings(list(design="paired",reference="Ctrl",treatment="Treated"))
  tt <- data.frame(bio_id=rep(c("a","b","c"),2), condition=rep(c("Ctrl","Treated"),each=3),sex="F",value=c(-.2,0,.1,.1,.15,.5))
  fit <- ss_fit(tt,st); expected <- stats::t.test(tt$value[4:6],tt$value[1:3],paired=TRUE)
  check("paired treatment difference stays on raw I scale", close(fit$estimate,mean(c(.3,.15,.4))))
  check("paired test agrees with stats t.test", close(fit$p,expected$p.value) && close(c(fit$conf_low,fit$conf_high),expected$conf.int))
  one <- ss_fit(tt[c(1,4),],st)
  check("single paired donor retains descriptive difference without a test", close(one$estimate,.3) && is.na(one$p) && is.na(one$conf_low) && one$n_pairs==1)
  unpaired <- data.frame(bio_id=paste0("animal",1:14),condition=rep(c("Ctrl","Treated"),each=7),
    sex=rep(c("M","M","M","F","F","F","F"),2),value=seq_len(14)/100+c(.03,-.01,.02,0,.01,-.02,.01,-.02,.02,-.01,.01,-.01,.04,0))
  ust <- ss_settings(list(reference="Ctrl",treatment="Treated",design="unpaired",adjust_sex=TRUE))
  uf <- ss_fit(unpaired,ust)
  unpaired$t <- as.numeric(unpaired$condition=="Treated")
  independent_lm <- stats::lm(value~t+sex,data=unpaired)
  check("sex-adjusted unpaired estimate agrees with independent lm", close(uf$estimate,coef(independent_lm)["t"]) && uf$df==11)
  # Independent leave-one-out HC3 variance: jackknife-adjusted residual outer products.
  xx <- model.matrix(independent_lm); inverse <- solve(crossprod(xx)); meat <- matrix(0,ncol(xx),ncol(xx))
  for (j in seq_len(nrow(xx))) {
    residual_loo <- unpaired$value[j]-sum(xx[j,]*coef(stats::lm(value~t+sex,data=unpaired[-j,])))
    meat <- meat + tcrossprod(xx[j,])*residual_loo^2
  }
  se_hc3 <- sqrt((inverse%*%meat%*%inverse)["t","t"])
  check("HC3 interval matches independent leave-one-out residual calculation", close(uf$conf_high-uf$estimate,qt(.975,11)*se_hc3))
  # Equal section weights rather than weighting large sections/ROIs by pixel n.
  uu <- data.frame(sample=c("s1","s1","s2"), bio_id="a",condition="Ctrl",sex="F",feature="m",metric="local_order",
                   lower_um=0,upper_um=150,value=c(0,2,4))
  bv <- ss_biological_values(uu)
  check("equal section weights in biological summaries", close(bv$value,2.5) && bv$n_selected_units == 3 && bv$n_sections == 2)
  # Synthetic patch/field/shuffled maps and multiple repeated sections.
  lattice <- expand.grid(x=0:11,y=0:9)
  meta <- data.frame(sample=paste0("s",1:12), bio_id=rep(paste0("d",1:3),each=4),
    condition=rep(c("Ctrl","Ctrl","Treated","Treated"),3),sex=rep(c("F","M","F"),each=4))
  pixels <- ss_bind(lapply(seq_len(nrow(meta)),function(j) {
    z <- lattice; z$sample <- meta$sample[j]; z$pixel_id <- paste0("p",seq_len(nrow(z)))
    z$annotation <- ifelse(z$x<6,"Airway_1","Vessel_1")
    z$m <- if (meta$condition[j] == "Ctrl") sample(seq_len(nrow(z)))/nrow(z) + .1 else
      .1 + exp(-((z$x-(4+j/10))^2+(z$y-4)^2)/10)
    z
  }))
  config <- list(pixel_size_um=100,breaks_um=c(0,150,300),primary_upper_um=300,
    physical_scale_verified=TRUE,input_mask_verified=TRUE,design="paired", reference="Ctrl",treatment="Treated",min_pixels=10)
  donor <- ss_analyse(pixels,"m",meta,config)
  check("one biological value per donor and condition", nrow(subset(donor$biological_values,metric=="moran_I"))==12)
  check("primary q only at declared distance", all(is.na(donor$contrasts$q_primary[donor$contrasts$upper_um==150 & !is.na(donor$contrasts$upper_um)])))
  check("spatial treatment contrasts computed", all(subset(donor$contrasts,metric=="moran_I")$test_status=="ok"))
  donor_selected <- donor; donor_selected$settings$inference <- "selected_units"
  donor_selected$contrasts <- ss_contrasts(donor_selected,meta)
  check("selected donor points remain biological averages", all(subset(donor_selected$contrasts,metric=="moran_I")$n_control_units==3) &&
    close(subset(donor_selected$contrasts,metric=="moran_I")$p,subset(donor$contrasts,metric=="moran_I")$p))
  pixel <- ss_analyse(pixels,"m",meta,utils::modifyList(config,list(replicate_level="pixel")))
  check("pixel mean contribution equals donor section I", close(pixel$biological_values$value,subset(donor$biological_values,metric=="moran_I")$value))
  check("pixel view retains true donor n", all(pixel$contrasts$n_pairs==3) && all(pixel$contrasts$n_control_bio==3))
  roi <- ss_analyse(pixels,"m",meta,utils::modifyList(config,list(replicate_level="roi")))
  check("ROI view has two separate polygon units per section", nrow(subset(roi$units,metric=="moran_I"))==48)
  iid <- pixel; iid$settings$inference <- "selected_units"; iid$contrasts <- ss_contrasts(iid,meta)
  check("selected pixel inference explicitly labelled", all(grepl("assumed independent; exploratory",iid$contrasts$inference_unit)))
  check("selected pixel inference uses all points and reports biological n", all(iid$contrasts$n_control_units > 100) && all(iid$contrasts$n_control_bio==3))
  one_points <- subset(pixel$units,bio_id=="d1" & upper_um==150)
  one_point_fit <- ss_fit(one_points,pixel$settings,biological=FALSE)
  check("exploratory independent points can be selected within one donor", is.finite(one_point_fit$p) && one_point_fit$n_control_bio==1 && one_point_fit$n_pairs==1)
  noqc <- donor; noqc$settings$input_mask_verified <- FALSE; noqc$contrasts <- ss_contrasts(noqc,meta)
  check("unverified mask suppresses p and intervals", all(is.na(noqc$contrasts$p)) && all(is.na(noqc$contrasts$conf_low)))
  # report YAML p_values switch: TRUE shows p-values without the verification flags, FALSE hides them
  sw_on <- noqc; sw_on$settings$physical_scale_verified <- FALSE; sw_on$settings$p_values <- TRUE
  sw_on$contrasts <- ss_contrasts(sw_on,meta)
  check("p_values TRUE replaces the mask and scale gates", close(subset(sw_on$contrasts,metric=="moran_I")$p,subset(donor$contrasts,metric=="moran_I")$p))
  none_switch <- sw_on; none_switch$settings$inference <- "none"
  none_switch$contrasts <- ss_contrasts(none_switch,meta)
  check("inference none stays disabled when p_values TRUE", all(is.na(none_switch$contrasts$p)) && all(is.na(none_switch$contrasts$conf_low)))
  single_settings <- donor$settings; single_settings$treatment <- NA_character_
  single_values <- subset(donor$biological_values, condition == donor$settings$reference & metric == "moran_I" & upper_um == 150)
  single_count <- ss_fit(single_values,single_settings)
  check("missing treatment does not count an NA biological replicate", single_count$n_control_bio == 3 && single_count$n_treated_bio == 0 && single_count$n_treated_units == 0)
  sw_off <- donor; sw_off$settings$p_values <- FALSE; sw_off$contrasts <- ss_contrasts(sw_off,meta)
  check("p_values FALSE hides p and intervals", all(is.na(sw_off$contrasts$p)) && all(is.na(sw_off$contrasts$conf_low)) &&
    all(grepl("p_values_off",sw_off$contrasts$test_status)) && all(is.finite(subset(sw_off$contrasts,metric=="moran_I")$estimate)))
  mixed <- donor; mixed$qc$analysis_pixel_um[1] <- 33; mixed$contrasts <- ss_contrasts(mixed,meta)
  check("different physical pixel support blocks tests", all(grepl("different_pixel_support",mixed$contrasts$test_status)))
  missing_id <- meta; missing_id$bio_id[1] <- NA
  blocked <- ss_contrasts(donor,missing_id)
  check("missing biological identity blocks inferential claims", all(is.na(blocked$p)) && all(grepl("biological_ids_unverified",blocked$test_status)))
  # Detection check: the same layout at 6x the abundance, with the same noise and detection floor,
  # raises I; re-simulated at control abundance the change should mostly vanish. A different layout
  # at the same abundance must keep its change.
  dl <- expand.grid(x = 0:29, y = 0:29)
  bump <- exp(-((dl$x - 15)^2 + (dl$y - 14)^2) / 60) + 0.6 * exp(-((dl$x - 6)^2 + (dl$y - 23)^2) / 18)
  floor_at <- function(v, t) { v[v < t] <- 0; v }
  dmeta <- data.frame(sample = paste0("q", 1:4), bio_id = paste0("a", 1:4), condition = c("Ctrl", "Ctrl", "Treated", "Treated"), sex = "F")
  mk <- function(level, layout) ss_bind(lapply(1:4, function(j) {
    z <- dl; z$sample <- dmeta$sample[j]
    base <- if (dmeta$condition[j] == "Ctrl") layout$ctrl else layout$trt
    z$m <- floor_at(level[[dmeta$condition[j]]] * base + rnorm(nrow(z), 0, 0.15), 0.3); z
  }))
  dcfg <- list(pixel_size_um = 100, breaks_um = c(0, 150, 300), primary_upper_um = 300, design = "unpaired",
               reference = "Ctrl", treatment = "Treated", min_pixels = 10, detection_sims = 8L)
  set.seed(5)
  abund <- ss_analyse(mk(list(Ctrl = 1, Treated = 6), list(ctrl = bump, trt = bump)), "m", dmeta, dcfg)
  sa <- subset(ss_detection_summary(abund), upper_um == 300)
  check("detection check: abundance alone raises observed I", sa$observed > 0.1 && sa$high_condition == "Treated")
  check("detection check: matching abundance removes most of that change", abs(sa$abundance_matched) < 0.5 * sa$observed)
  check("detection check: simulated sections reach about the control detection coverage",
    with(subset(abund$detection, simulated & upper_um == 300), all(above_zero_matched < above_zero_observed)))
  shuffled <- sample(bump)
  layout <- ss_analyse(mk(list(Ctrl = 3, Treated = 3), list(ctrl = shuffled, trt = bump)), "m", dmeta, dcfg)
  sl <- subset(ss_detection_summary(layout), upper_um == 300)
  check("detection check: a different layout at equal abundance keeps most of its change",
    sl$observed > 0.2 && sl$abundance_matched > 0.5 * sl$observed)
  rng_px <- mk(list(Ctrl = 1, Treated = 6), list(ctrl = bump, trt = bump))
  before <- .Random.seed; invisible(ss_analyse(rng_px, "m", dmeta, dcfg))
  check("detection check leaves the caller's random stream alone", identical(before, .Random.seed))
  pmeta <- transform(dmeta, bio_id = c("a1", "a2", "a1", "a2")); pcfg <- utils::modifyList(dcfg, list(design = "paired"))
  set.seed(6)
  paired_abund <- ss_analyse(mk(list(Ctrl = 1, Treated = 6), list(ctrl = bump, trt = bump)), "m", pmeta, pcfg)
  sp <- subset(ss_detection_summary(paired_abund), upper_um == 300)
  check("detection check: paired designs match each donor to its own control", sp$n == 2 && abs(sp$abundance_matched) < 0.5 * sp$observed)
  check("detection check can be switched off", nrow(ss_analyse(mk(list(Ctrl = 1, Treated = 6), list(ctrl = bump, trt = bump)), "m", dmeta,
    utils::modifyList(dcfg, list(detection_check = FALSE)))$detection) == 0)
  # Exercise plot construction and rendering, not just formula parsing.
  out <- file.path(Sys.getenv("CORRMSI_TEST_OUTPUT", file.path(root,".test-output")),"spatial_structure")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  grDevices::cairo_pdf(file.path(out,"synthetic_structure_plots.pdf"),width=12,height=8)
  for (r in list(donor,roi,pixel)) {
    for (p in list(ss_profile_plot(r),ss_effect_plot(r),ss_effect_plot(r,TRUE),ss_metric_plot(r),ss_structure_plot(r))) if (!is.null(p)) print(p)
  }
  for (map in ss_map_plots(donor)) for (p in map) print(p)
  dev.off()
  check("all plot families render", file.info(file.path(out,"synthetic_structure_plots.pdf"))$size > 10000)
  ss_write(pixel,file.path(out,"pixel_export_test"))
  manifest <- jsonlite::fromJSON(file.path(out,"pixel_export_test/provenance.json"))
  check("export documents all-unit inference", isTRUE(manifest$tests_use_all_selected_units))
  writeLines(capture.output(warnings()),file.path(out,"spatial_structure_test_warnings.txt"))
  jsonlite::write_json(list(passed=TRUE,n_checks=length(checks),checks=checks),file.path(out,"spatial_structure_tests.json"),pretty=TRUE,auto_unbox=TRUE)
  saveRDS(list(pixels=pixels,metadata=meta,donor=donor,roi=roi,pixel=pixel),file.path(out,"synthetic_fixture.rds"))
  cat(length(checks),"checks passed\n")
})
