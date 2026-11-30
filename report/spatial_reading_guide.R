# Report explanations and display units only. Numerical analysis stays in
# spatial_structure.R; stored metrics, contrasts and p-values are never changed.

sr_band_table <- function(result) {
  s <- result$settings
  lower <- if (s$distance_mode == "annulus") head(s$breaks_um, -1) else rep(0, length(s$breaks_um) - 1)
  upper <- tail(s$breaks_um, -1); n <- length(upper)
  label <- rep("Intermediate tested range", n)
  label[1] <- "Shortest tested range"
  if (n > 1) label[n] <- "Longest tested range"
  meaning <- rep("Similarity across a wider neighbourhood of the section.", n)
  meaning[1] <- "Similarity among nearby pixels: fine-scale spatial organisation."
  if (n > 1) meaning[n] <- "Similarity between more widely separated pixels: broader organisation within the section."
  data.frame(neighbours = if (s$distance_mode == "annulus") paste0(lower, "-", upper, " µm apart") else
    paste0("All pixels within ", upper, " µm"), reading = label, what_it_asks = meaning)
}

sr_metric_data <- function(result) {
  keep <- c("mean_signal", "top_fraction_signal_share", "detected_extent_fraction", "above_zero_fraction",
    "patch_density_per_mm2", "median_patch_area_um2", "largest_patch_share")
  if (result$settings$replicate_level == "pixel") {
    d <- result$metrics[result$metrics$unit_id == "section", ]
    d <- tidyr::pivot_longer(d, dplyr::all_of(keep), names_to = "metric", values_to = "value")
  } else d <- ss_plot_data(result, keep)
  percentage <- c("top_fraction_signal_share", "detected_extent_fraction", "above_zero_fraction", "largest_patch_share")
  d$display_value <- ifelse(d$metric %in% percentage, 100 * d$value, d$value)
  d
}

sr_metric_plot <- function(result) {
  d <- sr_metric_data(result)
  if (!nrow(d)) return(NULL)
  fraction <- format(100 * (1 - result$settings$patch_quantile), trim = TRUE, digits = 3)
  physical <- if (isTRUE(result$settings$physical_scale_verified)) "" else "nominal "
  specs <- list(
    mean_signal = c("Mean signal", "Overall amount", "Signal in input units"),
    top_fraction_signal_share = c(paste0("Signal carried by brightest ", fraction, "%"), "Share of all signal held by the brightest pixels", "% of ALL measured signal"),
    detected_extent_fraction = c("Area above detection threshold", "Area with detectable signal", "% of analysed pixels"),
    above_zero_fraction = c("Pixels above instrument zero", "Quality check; not calibrated detection", "% of analysed pixels"),
    patch_density_per_mm2 = c("Number of separate bright regions", "Separate regions per area", paste0("Regions per ", physical, "mm²")),
    median_patch_area_um2 = c("Typical bright-region area", "Median size across separate bright regions", paste0("Area (", physical, "µm²)")),
    largest_patch_share = c("Bright pixels in the largest region", "Share held by the largest region", "% of ALL retained bright pixels"))
  percentage <- c("top_fraction_signal_share", "detected_extent_fraction", "above_zero_fraction", "largest_patch_share")
  plots <- lapply(names(specs), function(metric) {
    dd <- d[d$metric == metric & is.finite(d$display_value), ]
    spec <- specs[[metric]]
    if (!nrow(dd)) {
      text <- if (metric == "detected_extent_fraction") "Not available\nNeeds a calibrated\ndetection threshold" else
        "Not defined\nNo eligible measurements\nSee coverage / bright-region settings"
      return(ggplot2::ggplot() + ggplot2::annotate("label", x = .5, y = .5, label = text,
        colour = "#596978", fill = "#f1f4f6", linewidth = 0, size = 3.3) +
        ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) + ggplot2::theme_void(base_size = 11) +
        ggplot2::labs(title = spec[1], subtitle = spec[2]) +
        ggplot2::theme(plot.title = ggplot2::element_text(size = 11, face = "bold"),
          plot.subtitle = ggplot2::element_text(size = 9), plot.margin = ggplot2::margin(8, 10, 8, 8)))
    }
    p <- ggplot2::ggplot(dd, ggplot2::aes(condition, display_value, colour = condition)) +
      ggplot2::geom_point(position = ggplot2::position_jitter(width = .09, height = 0, seed = 17), size = 2, alpha = .8) +
      ss_theme() + ss_colours(result) + ggplot2::theme(legend.position = "none",
        plot.title = ggplot2::element_text(size = 11, face = "bold"), plot.subtitle = ggplot2::element_text(size = 9),
        axis.title.y = ggplot2::element_text(size = 9), plot.margin = ggplot2::margin(8, 14, 8, 8)) +
      ggplot2::labs(title = spec[1], subtitle = spec[2], x = NULL, y = spec[3])
    if (metric %in% percentage) p <- p + ggplot2::scale_y_continuous(limits = c(0, 100), breaks = c(0, 25, 50, 75, 100)) else
      p <- p + ggplot2::expand_limits(y = 0)
    p
  })
  known <- all(!is.na(result$qc$bio_id) & nzchar(result$qc$bio_id))
  dots <- if (result$settings$replicate_level == "pixel") "Dots: whole sections for these patch metrics" else
    if (result$settings$replicate_level == "roi") "Dots: individual ROIs" else
      if (known) "Dots: donor/animal averages" else "Dots: sections; biological identity unverified"
  patchwork::wrap_plots(plots, ncol = 3) + patchwork::plot_annotation(
    title = "Amount, detected area and connected bright regions answer different questions",
    caption = paste0(dots, ". Percentage panels use 0-100%; denominators differ and are labelled.\n",
      "A typical region can stay small while one dominant region becomes much larger."))
}

sr_structure_plot <- function(result) {
  d <- result$metrics[result$metrics$unit_id == "section", ]
  f <- unlist(result$settings$plot_features); if (length(f)) d <- d[d$feature %in% f, ]
  d <- d[is.finite(d$top_fraction_signal_share) & is.finite(d$largest_patch_share), ]
  if (!nrow(d)) return(NULL)
  fraction <- format(100 * (1 - result$settings$patch_quantile), trim = TRUE, digits = 3)
  ggplot2::ggplot(d, ggplot2::aes(100 * top_fraction_signal_share, 100 * largest_patch_share, colour = condition)) +
    ggplot2::geom_point(size = 2.5) + ggplot2::facet_wrap(~feature, ncol = 3) + ss_theme() + ss_colours(result) +
    ggplot2::scale_x_continuous(limits = c(0, 100)) + ggplot2::scale_y_continuous(limits = c(0, 100)) +
    ggplot2::labs(x = paste0("Signal carried by brightest ", fraction, "% of pixels (% of all signal)"),
      y = "Bright pixels in largest connected region (% of all bright pixels)",
      title = "Read left-right as signal concentration; read up-down as connectedness",
      subtitle = "One point per section. Near 100% vertically: nearly all bright pixels belong to one region.")
}

sr_toy_data <- function() {
  d <- expand.grid(x = 0:39, y = 0:24)
  block <- d$x >= 15 & d$x < 25 & d$y >= 8 & d$y < 18
  available <- which(d$x %% 3 == 0 & d$y %% 3 == 0)
  scattered <- rep(FALSE, nrow(d)); scattered[available[round(seq(1, length(available), length.out = 100))]] <- TRUE
  stopifnot(sum(block) == 100, sum(scattered) == 100)
  a <- d; a$signal <- ifelse(scattered, 10, 1); a$example <- "100 separate bright pixels"
  b <- d; b$signal <- ifelse(block, 10, 1); b$example <- "The same 100 bright pixels joined together"
  rbind(a, b)
}
sr_toy_plot <- function() {
  d <- sr_toy_data()
  d$bright <- factor(d$signal > 5, levels = c(FALSE, TRUE))
  ggplot2::ggplot(d, ggplot2::aes(x, y, fill = bright)) + ggplot2::geom_raster() + ggplot2::coord_equal() +
    ggplot2::facet_wrap(~example, ncol = 2) +
    ggplot2::scale_fill_manual(values = c("#e8edf1", "#e97835"), labels = c("Low signal = 1", "Bright signal = 10")) +
    ggplot2::theme_void(base_size = 12) + ggplot2::theme(legend.position = "bottom", strip.text = ggplot2::element_text(face = "bold")) +
    ggplot2::labs(fill = NULL, title = "Illustration: same amount and coverage, different connectedness",
      subtitle = "Each map has 1,000 pixels; 100 are bright. Brightest 10% carry 52.6% of total signal in BOTH maps.",
      caption = "Left: largest region holds 1% of bright pixels. Right: largest region holds 100%.\nSynthetic illustration only; these are not tissue measurements. Using an illustrative threshold >5 gives 10% extent in both.")
}
