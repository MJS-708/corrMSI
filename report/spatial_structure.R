# Physical-distance spatial order for the corrMSI report. No input files are changed.
# Row-standardized global I uses all finite pixels; islands are excluded from S0.
# FFTs implement ZERO-PADDED linear convolutions, never toroidal neighbours.
# Local contributions are standardized cross-products, NOT local-Moran p-values.

ss_get <- function(x, key, default = NULL) {
  for (k in strsplit(key, ".", fixed = TRUE)[[1]]) {
    if (!is.list(x) || is.null(x[[k]])) return(default)
    x <- x[[k]]
  }
  x
}
ss_mean <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
ss_bind <- function(x) dplyr::bind_rows(x)
ss_threshold <- function(x, feature) {
  if (is.null(x) || !length(x)) return(NA_real_)
  if (length(x) == 1L && is.null(names(x))) return(as.numeric(x))
  v <- unlist(x)[feature]
  if (!length(v) || is.na(v)) NA_real_ else as.numeric(v)
}

ss_settings <- function(config = list()) {
  defaults <- list(enabled = TRUE, distance_mode = "annulus",
    breaks_um = c(0, 150, 300, 600, 1200), primary_upper_um = 300,
    pixel_size_um = NULL, pixel_size_by_sample = NULL, coordinate_step = 1, common_grid_um = NULL,
    min_tissue_fraction = 0.5, roi_majority_fraction = 0.5,
    physical_scale_verified = FALSE, input_mask_verified = FALSE,
    replicate_level = "donor", inference = "biological", design = "unpaired",
    reference = NULL, treatment = NULL, adjust_sex = TRUE,
    detection_thresholds = NULL, patch_thresholds = NULL,
    patch_quantile = 0.9, patch_connectivity = 8L, min_patch_area_um2 = 0,
    min_pixels = 20L, pixel_display_max = 1500L, pixel_export_max = 5000L,
    roi_column = "annotation", outside_labels = c("", "outside", "outside ROIs", "none", "NA"),
    roi_exclude_regex = NULL, plot_features = NULL, map_features = NULL, map_max_samples = 6L,
    output_dir = NULL, max_grid_cells = 2000000L, max_fft_cells = 16777216L,
    detection_check = TRUE, detection_sims = 20L, detection_seed = 1L)
  z <- utils::modifyList(defaults, config, keep.null = TRUE)
  # YAML vectors can arrive as lists; scalar strings must remain scalar.
  z$breaks_um <- as.numeric(unlist(z$breaks_um))
  if (!is.null(z$coordinate_step)) {
    z$coordinate_step <- as.numeric(unlist(z$coordinate_step))
    if (length(z$coordinate_step) == 1L) z$coordinate_step <- rep(z$coordinate_step, 2)
    if (length(z$coordinate_step) != 2L || any(!is.finite(z$coordinate_step) | z$coordinate_step <= 0))
      stop("coordinate_step must be a positive scalar or x/y pair; null estimates from the full observed grid")
  }
  if (length(z$breaks_um) < 2L || any(!is.finite(z$breaks_um)) ||
      z$breaks_um[1] != 0 || any(diff(z$breaks_um) <= 0))
    stop("spatial_structure.breaks_um must increase strictly from zero")
  if (!z$distance_mode %in% c("annulus", "cumulative")) stop("distance_mode: annulus or cumulative")
  if (!z$replicate_level %in% c("donor", "roi", "pixel")) stop("replicate_level: donor, roi or pixel")
  if (!z$inference %in% c("biological", "selected_units", "none")) stop("inference: biological, selected_units or none")
  if (!z$design %in% c("paired", "unpaired")) stop("design: paired or unpaired")
  if (!z$primary_upper_um %in% z$breaks_um[-1]) stop("primary_upper_um must be a distance upper break")
  if (!is.finite(z$patch_quantile) || z$patch_quantile <= 0 || z$patch_quantile >= 1)
    stop("patch_quantile must be between zero and one")
  if (!z$patch_connectivity %in% c(4L, 8L)) stop("patch_connectivity must be 4 or 8")
  # A value of 0.5 is allowed: the winning ROI must be STRICTLY above it.
  if (z$min_tissue_fraction <= 0 || z$min_tissue_fraction > 1 ||
      z$roi_majority_fraction < 0.5 || z$roi_majority_fraction > 1) stop("Invalid coverage fraction")
  if (z$min_pixels < 3 || z$min_patch_area_um2 < 0) stop("Invalid minimum pixel/patch size")
  for (nm in c("detection_thresholds", "patch_thresholds")) {
    v <- as.numeric(unlist(z[[nm]]))
    if (length(v) && any(!is.finite(v) | v < 0)) stop(nm, " must contain nonnegative finite thresholds or be null")
  }
  for (nm in c("pixel_display_max", "pixel_export_max"))
    if (!is.null(z[[nm]]) && (length(z[[nm]]) != 1 || !is.finite(z[[nm]]) || z[[nm]] < 1))
      stop(nm, " must be null (all) or a positive number")
  z
}

ss_axis_step <- function(x) {
  u <- sort(unique(x)); d <- diff(u)
  if (!length(d)) return(NA_real_)
  step <- min(d[d > 0])
  if (!is.finite(step) || any(abs((u - u[1]) / step - round((u - u[1]) / step)) > 1e-5))
    stop("Coordinates are not a regular lattice; supply a registered raster")
  step
}
ss_grid <- function(d, pitch, max_cells = 2000000L, source_steps = NULL) {
  if (!all(is.finite(d$x)) || !all(is.finite(d$y))) stop("Non-finite spatial coordinates")
  sx <- if (is.null(source_steps)) ss_axis_step(d$x) else source_steps[1]
  sy <- if (is.null(source_steps)) ss_axis_step(d$y) else source_steps[2]
  if (!is.finite(sx)) sx <- sy
  if (!is.finite(sy)) sy <- sx
  if (!is.finite(sx)) { sx <- 1; sy <- 1 }
  if (any(abs((d$x - min(d$x)) / sx - round((d$x - min(d$x)) / sx)) > 1e-5) ||
      any(abs((d$y - min(d$y)) / sy - round((d$y - min(d$y)) / sy)) > 1e-5))
    stop("Coordinates do not follow the parent section lattice")
  ix <- as.integer(round((d$x - min(d$x)) / sx)) + 1L
  iy <- as.integer(round((d$y - min(d$y)) / sy)) + 1L
  nx <- max(ix); ny <- max(iy)
  if (as.double(nx) * ny > max_cells) stop("Raster bounding box exceeds max_grid_cells; crop/register first")
  idx <- ix + (iy - 1L) * nx
  if (anyDuplicated(idx)) stop("Duplicate pixels at the same lattice position within a section/ROI")
  list(nx = nx, ny = ny, index = idx, ix = ix, iy = iy, pitch = pitch,
       x_um = (ix - 1L) * pitch, y_um = (iy - 1L) * pitch,
       source_step_x = sx, source_step_y = sy)
}

# Area-weighted downsampling of square native footprints. No interpolation/upscaling.
# Mask coverage and finite-feature coverage are accounted for separately.
ss_coarsen <- function(d, features, native_um, target_um, settings) {
  if (target_um < native_um * (1 - 1e-8)) stop("common_grid_um must not upsample a native grid")
  g <- ss_grid(d, native_um, settings$max_grid_cells, settings$coordinate_step)
  if (abs(target_um - native_um) < 1e-8) return(d)
  requireNamespace("Matrix", quietly = TRUE) || stop("Install Matrix for common-grid downsampling")
  xx <- g$x_um; yy <- g$y_um
  ox <- min(xx) - native_um / 2; oy <- min(yy) - native_um / 2
  bx <- floor((xx - native_um / 2 - ox) / target_um + 1e-10)
  by <- floor((yy - native_um / 2 - oy) / target_um + 1e-10)
  nx <- ceiling((max(xx) + native_um / 2 - ox) / target_um - 1e-10)
  ny <- ceiling((max(yy) + native_um / 2 - oy) / target_um - 1e-10)
  edges <- list(); q <- 0L
  for (dx in 0:1) for (dy in 0:1) {
    ix <- bx + dx; iy <- by + dy
    wx <- pmax(0, pmin(xx + native_um / 2, ox + (ix + 1) * target_um) -
                       pmax(xx - native_um / 2, ox + ix * target_um))
    wy <- pmax(0, pmin(yy + native_um / 2, oy + (iy + 1) * target_um) -
                       pmax(yy - native_um / 2, oy + iy * target_um))
    area <- wx * wy
    ok <- area > native_um^2 * 1e-10 & ix < nx & iy < ny
    q <- q + 1L
    edges[[q]] <- data.frame(i = ix[ok] + iy[ok] * nx + 1L, j = which(ok), area = area[ok])
  }
  e <- ss_bind(edges)
  a <- Matrix::sparseMatrix(i = e$i, j = e$j, x = e$area, dims = c(nx * ny, nrow(d)))
  covered <- as.numeric(a %*% rep(1, nrow(d)))
  keep <- covered / target_um^2 >= settings$min_tissue_fraction - 1e-9
  ids <- which(keep)
  out <- data.frame(sample = d$sample[1], x = (ids - 1L) %% nx, y = (ids - 1L) %/% nx,
                    pixel_id = paste0("common_", ids), tissue_fraction = covered[ids] / target_um^2)
  for (f in features) {
    v <- as.numeric(d[[f]]); good <- is.finite(v); v[!good] <- 0
    den <- as.numeric(a %*% as.numeric(good))
    value <- as.numeric(a %*% v) / den
    value[den / target_um^2 < settings$min_tissue_fraction - 1e-9] <- NA_real_
    out[[f]] <- value[ids]
  }
  # A coarse pixel belongs to an ROI only when that polygon covers > the declared
  # fraction of its tissue footprint. Mixed boundaries remain unassigned.
  out$annotation <- NA_character_
  rc <- settings$roi_column
  if (rc %in% names(d)) {
    ann <- as.character(d[[rc]])
    labels <- unique(ann[!is.na(ann) & !ann %in% settings$outside_labels])
    best <- rep(0, length(ids))
    for (lab in labels) {
      share <- as.numeric(a %*% as.numeric(!is.na(ann) & ann == lab))[ids] / covered[ids]
      hit <- share > settings$roi_majority_fraction & share > best
      out$annotation[hit] <- lab; best[hit] <- share[hit]
    }
    out[[rc]] <- out$annotation
  }
  out
}

ss_fft_plan <- function(g, lower, upper, mode, max_fft_cells) {
  rx <- min(g$nx - 1L, floor(upper / g$pitch + 1e-9))
  ry <- min(g$ny - 1L, floor(upper / g$pitch + 1e-9))
  dd <- outer((-rx):rx, (-ry):ry, function(a, b) sqrt(a^2 + b^2) * g$pitch)
  k <- 1 * (dd > 0 & dd <= upper + 1e-8 & (mode == "cumulative" | dd > lower + 1e-8))
  nr <- 2^ceiling(log2(g$nx + nrow(k) - 1L)); nc <- 2^ceiling(log2(g$ny + ncol(k) - 1L))
  if (as.double(nr) * nc > max_fft_cells) stop("Distance FFT exceeds max_fft_cells; coarsen/crop or reduce maximum distance")
  kp <- matrix(0, nr, nc); kp[seq_len(nrow(k)), seq_len(ncol(k))] <- k
  list(kernel = k, fk = fft(kp), nr = nr, nc = nc, crop_x = seq_len(g$nx) + rx,
       crop_y = seq_len(g$ny) + ry, grid = g, offsets = sum(k))
}
ss_convolve <- function(mat, plan) {
  p <- matrix(0, plan$nr, plan$nc)
  p[seq_len(nrow(mat)), seq_len(ncol(mat))] <- mat
  z <- Re(fft(fft(p) * plan$fk, inverse = TRUE)) / (plan$nr * plan$nc)
  z[plan$crop_x, plan$crop_y, drop = FALSE]
}
ss_moran <- function(values, grid, plan, min_pixels = 3L) {
  good <- is.finite(values); n <- sum(good)
  local <- rep(NA_real_, length(values)); deg <- rep(0, length(values))
  if (n < min_pixels) return(list(I = NA_real_, local = local, neighbours = deg, n = n, n_valid = 0L, status = "too_few_pixels"))
  v <- values[good]; z <- v - mean(v); variance <- mean(z^2)
  if (!is.finite(variance) || variance <= 0)
    return(list(I = NA_real_, local = local, neighbours = deg, n = n, n_valid = 0L, status = "zero_variance"))
  mask <- field <- matrix(0, grid$nx, grid$ny)
  mask[grid$index[good]] <- 1; field[grid$index[good]] <- z
  degrees <- round(pmax(0, ss_convolve(mask, plan)[grid$index]))
  sums <- ss_convolve(field, plan)[grid$index]
  valid <- good & degrees > 0
  full_z <- values - mean(v)
  local[valid] <- full_z[valid] * (sums[valid] / degrees[valid]) / variance
  deg[good] <- degrees[good]
  list(I = ss_mean(local), local = local, neighbours = deg, n = n, n_valid = sum(valid),
       status = if (!any(valid)) "no_neighbours" else if (any(good & !valid)) "islands_excluded" else "ok")
}

# Flood fill uses an integer raster lookup; no extra dependency or diagonal wrap.
ss_components <- function(selected, grid, connectivity = 8L) {
  nodes <- which(selected); labels <- integer(length(selected))
  if (!length(nodes)) return(list(labels = labels, sizes = integer()))
  lookup <- integer(grid$nx * grid$ny); lookup[grid$index[nodes]] <- nodes
  stack <- integer(length(nodes)); sizes <- integer(length(nodes)); cluster <- 0L
  offsets <- expand.grid(dx = -1:1, dy = -1:1)
  offsets <- offsets[!(offsets$dx == 0 & offsets$dy == 0) &
    (connectivity == 8L | abs(offsets$dx) + abs(offsets$dy) == 1), ]
  for (start in nodes) {
    if (labels[start] != 0L) next
    cluster <- cluster + 1L; top <- 1L; stack[top] <- start; labels[start] <- cluster; size <- 0L
    while (top > 0L) {
      j <- stack[top]; top <- top - 1L; size <- size + 1L
      xx <- grid$ix[j] + offsets$dx; yy <- grid$iy[j] + offsets$dy
      ok <- xx >= 1 & xx <= grid$nx & yy >= 1 & yy <= grid$ny
      near <- lookup[xx[ok] + (yy[ok] - 1L) * grid$nx]
      near <- near[near > 0L]; near <- near[labels[near] == 0L]
      if (length(near)) {
        labels[near] <- cluster; stack[top + seq_along(near)] <- near; top <- top + length(near)
      }
    }
    sizes[cluster] <- size
  }
  list(labels = labels, sizes = sizes[seq_len(cluster)])
}

ss_pattern <- function(values, grid, feature, settings) {
  good <- is.finite(values); v <- values[good]; n <- length(v)
  empty <- list(metrics = data.frame(), patches = rep(FALSE, length(values)))
  if (!n) return(empty)
  if (any(v < 0)) stop("Spatial concentration/patch metrics require nonnegative intensities; negative values found in ", feature)
  total <- sum(v); k <- ceiling((1 - settings$patch_quantile) * n - 1e-10)
  k <- max(1L, min(n, k))
  concentration <- if (total > 0) sum(sort(v, decreasing = TRUE)[seq_len(k)]) / total else NA_real_
  detect <- ss_threshold(settings$detection_thresholds, feature)
  threshold <- ss_threshold(settings$patch_thresholds, feature)
  rule <- if (is.finite(threshold)) "absolute_threshold" else "within_map_quantile_strict"
  if (!is.finite(threshold)) threshold <- as.numeric(stats::quantile(v, settings$patch_quantile, names = FALSE))
  selected <- good & values > max(threshold, 0)
  comp <- ss_components(selected, grid, settings$patch_connectivity)
  area <- comp$sizes * grid$pitch^2
  retained <- which(area >= settings$min_patch_area_um2)
  patches <- selected & comp$labels %in% retained
  sizes <- comp$sizes[retained]; area <- area[retained]
  nselected <- sum(selected); nretained <- sum(sizes)
  m <- data.frame(n_pixels = n, mean_signal = mean(v), above_zero_fraction = mean(v > 0),
    detected_extent_fraction = if (is.finite(detect)) mean(v > detect) else NA_real_, detection_threshold = detect,
    top_fraction_signal_share = concentration, top_selected_fraction = k / n,
    patch_threshold = threshold, patch_rule = rule, patch_selected_fraction = nselected / n,
    patch_retained_fraction = nretained / n, patch_count = length(area),
    patch_density_per_mm2 = length(area) / (n * grid$pitch^2 / 1e6),
    median_patch_area_um2 = if (length(area)) stats::median(area) else NA_real_,
    largest_patch_area_um2 = if (length(area)) max(area) else NA_real_,
    largest_patch_share = if (nretained) max(sizes) / nretained else NA_real_,
    singleton_patch_fraction = if (length(sizes)) mean(sizes == 1) else NA_real_,
    patch_connectivity = settings$patch_connectivity)
  list(metrics = m, patches = patches)
}

ss_range <- function(profile) {
  # Descriptive first crossing of expected-null-centred I. Censored ranges are
  # exported as bounds and are deliberately not passed to ordinary t-tests.
  profile <- profile[order(profile$upper_um), ]; y <- profile$I - profile$expected_null
  x <- (profile$lower_um + profile$upper_um) / 2
  if (!length(y) || any(!is.finite(y))) return(data.frame(range_um = NA_real_, range_status = "incomplete_profile"))
  if (y[1] <= 0) return(data.frame(range_um = NA_real_, range_status = "no_positive_first_band"))
  hit <- which(y <= 0)
  if (!length(hit)) return(data.frame(range_um = max(profile$upper_um), range_status = "right_censored_beyond_maximum"))
  j <- hit[1]; r <- x[j - 1] + (0 - y[j - 1]) * (x[j] - x[j - 1]) / (y[j] - y[j - 1])
  data.frame(range_um = r, range_status = "first_zero_crossing_interpolated")
}

ss_thin <- function(n, limit) {
  if (is.null(limit) || n <= limit) seq_len(n) else unique(as.integer(round(seq(1, n, length.out = limit))))
}

ss_analyse <- function(pixels, features, metadata, config = list()) {
  s <- ss_settings(config)
  required <- c("sample", "x", "y", features)
  if (!all(required %in% names(pixels))) stop("Missing pixel columns: ", paste(setdiff(required, names(pixels)), collapse = ", "))
  if (!all(c("sample", "bio_id", "condition", "sex") %in% names(metadata)) || anyDuplicated(metadata$sample))
    stop("metadata requires one row per sample: sample,bio_id,condition,sex")
  if (!all(unique(pixels$sample) %in% metadata$sample)) stop("Missing sample metadata")
  for (f in features) if (!is.numeric(pixels[[f]])) stop("Non-numeric feature: ", f)
  if (is.null(s$reference)) s$reference <- unique(metadata$condition)[1]
  if (is.null(s$treatment)) s$treatment <- setdiff(unique(metadata$condition), s$reference)[1]
  profiles <- metrics <- maps <- units <- qc <- store <- list(); k <- 0L; m <- 0L; u <- 0L; v <- 0L
  for (sample in unique(as.character(pixels$sample))) {
    raw <- pixels[as.character(pixels$sample) == sample, , drop = FALSE]
    meta <- metadata[metadata$sample == sample, , drop = FALSE]
    pitch <- ss_threshold(s$pixel_size_by_sample, sample)
    if (!is.finite(pitch)) pitch <- as.numeric(s$pixel_size_um)
    if (length(pitch) != 1L || !is.finite(pitch) || pitch <= 0) stop("Declare pixel_size_um or pixel_size_by_sample for ", sample)
    native <- pitch; nraw <- nrow(raw)
    d <- if (is.null(s$common_grid_um)) raw else ss_coarsen(raw, features, pitch, s$common_grid_um, s)
    if (!is.null(s$common_grid_um)) pitch <- s$common_grid_um
    if (!nrow(d)) stop("No pixels retained by common-grid coverage for ", sample)
    fullgrid <- ss_grid(d, pitch, s$max_grid_cells,
      source_steps = if (!is.null(s$common_grid_um) && s$common_grid_um > native) c(1, 1) else s$coordinate_step)
    if (isTRUE(s$detection_check)) store[[sample]] <- list(d = d[, features, drop = FALSE], g = fullgrid,
      sample = sample, bio_id = as.character(meta$bio_id), condition = as.character(meta$condition))
    # Whole-section metrics are always retained, independently of the selected replicate view.
    groups <- list(section = seq_len(nrow(d)))
    if (s$replicate_level == "roi") {
      if (!s$roi_column %in% names(d)) stop("ROI replicate mode needs annotation column: ", s$roi_column)
      a <- as.character(d[[s$roi_column]])
      ok <- !is.na(a) & !a %in% unlist(s$outside_labels)
      if (!is.null(s$roi_exclude_regex)) ok <- ok & !grepl(s$roi_exclude_regex, a, ignore.case = TRUE)
      split_roi <- split(which(ok), a[ok]); names(split_roi) <- paste0("ROI:", names(split_roi))
      groups <- c(groups, split_roi)
    }
    for (group in names(groups)) {
      dd <- d[groups[[group]], , drop = FALSE]
      g <- if (group == "section") fullgrid else ss_grid(dd, pitch, s$max_grid_cells,
        source_steps = c(fullgrid$source_step_x, fullgrid$source_step_y))
      plans <- lapply(seq_len(length(s$breaks_um) - 1L), function(b)
        ss_fft_plan(g, if (s$distance_mode == "annulus") s$breaks_um[b] else 0,
                    s$breaks_um[b + 1], s$distance_mode, s$max_fft_cells))
      for (f in features) {
        values <- as.numeric(dd[[f]])
        pat <- ss_pattern(values, g, f, s)
        p <- list(); primary <- NULL
        for (b in seq_along(plans)) {
          z <- ss_moran(values, g, plans[[b]], s$min_pixels)
          row <- data.frame(sample = sample, bio_id = as.character(meta$bio_id), condition = as.character(meta$condition),
            sex = as.character(meta$sex), unit_id = group, feature = f,
            lower_um = if (s$distance_mode == "annulus") s$breaks_um[b] else 0,
            upper_um = s$breaks_um[b + 1], I = z$I,
            expected_null = if (z$n > 1) -1 / (z$n - 1) else NA_real_,
            n_pixels = z$n, n_with_neighbours = z$n_valid, status = z$status, pixel_size_um = pitch)
          p[[b]] <- row; k <- k + 1L; profiles[[k]] <- row
          selected_group <- (s$replicate_level == "roi" && group != "section") ||
                            (s$replicate_level == "donor" && group == "section")
          if (selected_group) {
            u <- u + 1L
            units[[u]] <- data.frame(row[c("sample", "bio_id", "condition", "sex", "unit_id", "feature", "lower_um", "upper_um")],
                                    metric = "moran_I", value = z$I, n_source_pixels = z$n_valid)
          }
          if (s$replicate_level == "pixel" && group == "section") {
            # Store all pixel values in memory for aggregation/inference. Only the CSV
            # and displayed dots are thinned; tests never use a thinned subset.
            ok <- which(is.finite(z$local))
            if (length(ok)) {
              u <- u + 1L
              units[[u]] <- data.frame(sample = sample, bio_id = as.character(meta$bio_id), condition = as.character(meta$condition),
                sex = as.character(meta$sex), unit_id = paste0("pixel:", groups[[group]][ok]), feature = f,
                lower_um = row$lower_um, upper_um = row$upper_um, metric = "local_order", value = z$local[ok], n_source_pixels = 1L)
            }
          }
          if (s$breaks_um[b + 1] == s$primary_upper_um) primary <- z
        }
        pp <- ss_bind(p); range <- ss_range(pp)
        if (s$distance_mode == "cumulative") range$range_status <- "not_estimated_for_cumulative_weights"
        if (s$distance_mode == "cumulative") range$range_um <- NA_real_
        m <- m + 1L
        met <- if (nrow(pat$metrics)) cbind(pp[1, c("sample", "bio_id", "condition", "sex", "unit_id", "feature", "pixel_size_um")], pat$metrics, range) else NULL
        metrics[[m]] <- met
        if (selected_group && !is.null(met)) {
          secondary <- c("mean_signal", "above_zero_fraction", "detected_extent_fraction", "top_fraction_signal_share",
            "patch_selected_fraction", "patch_retained_fraction", "patch_count", "patch_density_per_mm2",
            "median_patch_area_um2", "largest_patch_area_um2", "largest_patch_share", "singleton_patch_fraction")
          for (metric in secondary) {
            u <- u + 1L
            units[[u]] <- data.frame(met[c("sample", "bio_id", "condition", "sex", "unit_id", "feature")],
              lower_um = NA_real_, upper_um = NA_real_, metric = metric,
              value = if (met$n_pixels >= s$min_pixels) met[[metric]] else NA_real_, n_source_pixels = met$n_pixels)
          }
        }
        mf <- unlist(s$map_features); if (!length(mf)) mf <- head(features, 3)
        if (group == "section" && f %in% mf && match(sample, unique(pixels$sample)) <= s$map_max_samples) {
          v <- v + 1L
          maps[[v]] <- data.frame(sample = sample, condition = as.character(meta$condition), feature = f,
            x_um = g$x_um, y_um = g$y_um, signal = values,
            bright_patch = as.numeric(pat$patches), local_order = primary$local)
        }
      }
    }
    qc[[length(qc) + 1L]] <- data.frame(sample = sample, bio_id = as.character(meta$bio_id), condition = as.character(meta$condition),
      native_pixel_um = native, analysis_pixel_um = pitch, n_input_pixels = nraw, n_analysis_pixels = nrow(d),
      source_step_x = fullgrid$source_step_x, source_step_y = fullgrid$source_step_y,
      physical_scale_verified = isTRUE(s$physical_scale_verified), input_mask_verified = isTRUE(s$input_mask_verified))
  }
  allunits <- ss_bind(units)
  result <- list(settings = s, profiles = ss_bind(profiles), metrics = ss_bind(metrics),
                 maps = ss_bind(maps), units = allunits, qc = ss_bind(qc))
  result$biological_values <- ss_biological_values(allunits)
  result$contrasts <- ss_contrasts(result, metadata)
  result$detection <- if (isTRUE(s$detection_check)) ss_detection(store, features, s) else data.frame()
  result
}

# ---- Detection check: is a change in Moran's I more than a change in abundance? ----------
# Moran's I ignores a pure intensity multiplier, but not noise and a detection floor: a weak map
# near the floor is speckle (low I) and the same layout at higher abundance is smooth (high I).
# For each feature, sections of the higher-abundance condition are re-simulated at the other
# condition's mean signal, noise level and detection floor, and I is recomputed. Noise = the
# other condition's pixel-to-pixel variation (all of it, so real fine speckle counts as noise:
# the check leans towards "explained by abundance"). Descriptive sensitivity check, not a test.
# (Leaving out undetected pixels is no substitute: it keeps the low-abundance condition's noisy
# floor values and can enlarge an abundance-driven change.)
ss_floor <- function(v) {
  p <- v[is.finite(v) & v > 0]
  if (length(p) < 10) NA_real_ else as.numeric(stats::quantile(p, 0.01, names = FALSE))
}
ss_noise_sd <- function(values, grid, plan8) {
  # robust SD of (pixel - mean of its detected 8 neighbours), corrected for the neighbours' own noise
  det <- is.finite(values) & values > 0
  if (sum(det) < 10) return(NA_real_)
  M <- F <- matrix(0, grid$nx, grid$ny)
  M[grid$index[det]] <- 1; F[grid$index[det]] <- values[det]
  cnt <- round(ss_convolve(M, plan8)[grid$index]); sm <- ss_convolve(F, plan8)[grid$index]
  ok <- det & cnt >= 4
  if (sum(ok) < 10) return(NA_real_)
  stats::mad(values[ok] - sm[ok] / cnt[ok]) / sqrt(1 + 1 / mean(cnt[ok]))
}
ss_detection <- function(store, features, s) {
  ref <- s$reference; trt <- s$treatment
  if (!length(store) || is.null(trt) || is.na(trt)) return(data.frame())
  conds <- vapply(store, function(x) x$condition, character(1))
  if (!any(conds == ref) || !any(conds == trt)) return(data.frame())
  bands <- seq_len(length(s$breaks_um) - 1L)
  lower <- if (s$distance_mode == "annulus") s$breaks_um[bands] else rep(0, length(bands))
  prep <- lapply(store, function(x) {
    x$plans <- lapply(bands, function(b) ss_fft_plan(x$g, lower[b], s$breaks_um[b + 1], s$distance_mode, s$max_fft_cells))
    plan8 <- ss_fft_plan(x$g, 0, 1.5 * x$g$pitch, "cumulative", s$max_fft_cells)
    x$stats <- lapply(stats::setNames(features, features), function(f) {
      v <- as.numeric(x$d[[f]]); fin <- is.finite(v)
      list(mean = if (any(fin)) mean(v[fin]) else NA_real_, floor = ss_floor(v),
           noise = ss_noise_sd(v, x$g, plan8), cover = if (any(fin)) mean(v[fin] > 0) else NA_real_)
    })
    x
  })
  # reproducible simulations without changing the caller's random stream
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  } else on.exit(if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()), add = TRUE)
  set.seed(s$detection_seed)
  sims <- max(1L, as.integer(s$detection_sims))
  out <- list()
  for (f in features) {
    means <- vapply(prep, function(x) x$stats[[f]]$mean, numeric(1))
    m_ref <- mean(means[conds == ref], na.rm = TRUE); m_trt <- mean(means[conds == trt], na.rm = TRUE)
    if (!is.finite(m_ref) || !is.finite(m_trt)) next
    high <- if (m_trt >= m_ref) trt else ref; low <- if (high == trt) ref else trt
    for (j in seq_along(prep)) {
      x <- prep[[j]]; st <- x$stats[[f]]; v <- as.numeric(x$d[[f]]); fin <- is.finite(v)
      obs <- vapply(bands, function(b) ss_moran(v, x$g, x$plans[[b]], s$min_pixels)$I, numeric(1))
      matched <- obs; simulated <- FALSE; fct <- NA_real_; add <- NA_real_; tfloor <- NA_real_; mcover <- st$cover
      if (x$condition == high) {
        # target: the same donor's other-condition sections (paired) or every section of the other condition
        tgt <- which(conds == low & (s$design != "paired" | vapply(prep, function(y) identical(y$bio_id, x$bio_id), logical(1))))
        if (length(tgt)) {
          tm <- mean(vapply(prep[tgt], function(y) y$stats[[f]]$mean, numeric(1)), na.rm = TRUE)
          tfloor <- stats::median(vapply(prep[tgt], function(y) y$stats[[f]]$floor, numeric(1)), na.rm = TRUE)
          tnoise <- mean(vapply(prep[tgt], function(y) y$stats[[f]]$noise, numeric(1)), na.rm = TRUE)
          fct <- tm / st$mean
          if (is.finite(fct) && fct > 0 && fct < 1 && is.finite(tfloor)) {
            add <- sqrt(max(0, (if (is.finite(tnoise)) tnoise else 0)^2 - (fct * (if (is.finite(st$noise)) st$noise else 0))^2))
            acc <- matrix(NA_real_, sims, length(bands)); cov <- numeric(sims)
            for (r in seq_len(sims)) {
              z <- fct * v; z[fin] <- z[fin] + stats::rnorm(sum(fin), 0, add)
              z[fin & z < tfloor] <- 0
              for (b in bands) acc[r, b] <- ss_moran(z, x$g, x$plans[[b]], s$min_pixels)$I
              cov[r] <- mean(z[fin] > 0)
            }
            matched <- colMeans(acc, na.rm = TRUE); simulated <- TRUE; mcover <- mean(cov)
          }
        }
      }
      out[[length(out) + 1L]] <- data.frame(sample = x$sample, bio_id = x$bio_id, condition = x$condition, feature = f,
        lower_um = lower, upper_um = s$breaks_um[bands + 1], I_observed = obs,
        I_abundance_matched = matched, simulated = simulated, high_condition = high, scale_factor = fct,
        noise_added_sd = add, target_floor = tfloor, above_zero_observed = st$cover, above_zero_matched = mcover,
        n_simulations = if (simulated) sims else 0L)
    }
  }
  ss_bind(out)
}
# Condition differences of the three views, by feature and band: donors/animals first (equal
# section weights), then the treatment - reference difference (paired: per donor, then the mean).
ss_detection_summary <- function(result) {
  d <- result$detection; s <- result$settings
  if (is.null(d) || !nrow(d)) return(data.frame())
  d$id <- ifelse(is.na(d$bio_id) | !nzchar(d$bio_id), paste0("section:", d$sample), d$bio_id)
  b <- d |> dplyr::group_by(feature, lower_um, upper_um, id, condition, high_condition) |>
    dplyr::summarise(dplyr::across(c(I_observed, I_abundance_matched), ss_mean), .groups = "drop")
  views <- c(observed = "I_observed", abundance_matched = "I_abundance_matched")
  one <- function(z) {
    r <- z[z$condition == s$reference, ]; t <- z[z$condition == s$treatment, ]
    if (s$design == "paired") {
      p <- merge(r, t, by = "id", suffixes = c("_r", "_t"))
      vals <- vapply(views, function(v) ss_mean(p[[paste0(v, "_t")]] - p[[paste0(v, "_r")]]), numeric(1)); n <- nrow(p)
    } else {
      vals <- vapply(views, function(v) ss_mean(t[[v]]) - ss_mean(r[[v]]), numeric(1)); n <- min(nrow(r), nrow(t))
    }
    data.frame(t(vals), n = n)
  }
  keys <- unique(b[c("feature", "lower_um", "upper_um", "high_condition")])
  ss_bind(lapply(seq_len(nrow(keys)), function(i) {
    z <- merge(b, keys[i, , drop = FALSE])
    cbind(keys[i, , drop = FALSE], one(z))
  }))
}

ss_biological_values <- function(units) {
  if (!nrow(units)) return(data.frame())
  units$aggregation_id <- ifelse(is.na(units$bio_id) | !nzchar(units$bio_id),
    paste0("unverified_section:", units$sample), units$bio_id)
  # Equal section weight first, then one value per biological replicate/condition.
  units |>
    dplyr::group_by(sample, aggregation_id, bio_id, condition, sex, feature, metric, lower_um, upper_um) |>
    dplyr::summarise(n_selected_units = sum(is.finite(value)), value = ss_mean(value), .groups = "drop") |>
    dplyr::group_by(aggregation_id, bio_id, condition, sex, feature, metric, lower_um, upper_um) |>
    dplyr::summarise(value = ss_mean(value), n_sections = dplyr::n(), n_selected_units = sum(n_selected_units), .groups = "drop")
}

ss_fit <- function(d, settings, biological = TRUE) {
  ref <- settings$reference; trt <- settings$treatment
  d <- d[is.finite(d$value) & d$condition %in% c(ref, trt), , drop = FALSE]
  n0 <- sum(d$condition == ref, na.rm = TRUE); n1 <- sum(d$condition == trt, na.rm = TRUE)
  # which(): a missing treatment (one-condition report) gives NA comparisons, which must count as no IDs
  nb0 <- length(unique(d$bio_id[which(d$condition == ref & !is.na(d$bio_id) & nzchar(d$bio_id))]))
  nb1 <- length(unique(d$bio_id[which(d$condition == trt & !is.na(d$bio_id) & nzchar(d$bio_id))]))
  ans <- data.frame(estimate = NA_real_, conf_low = NA_real_, conf_high = NA_real_, p = NA_real_, df = NA_real_,
    n_control_units = n0, n_treated_units = n1, n_control_bio = nb0, n_treated_bio = nb1,
    n_pairs = NA_integer_, method = "none", test_status = "insufficient_units")
  if (!length(ref) || !length(trt) || is.na(trt) || n0 < 1 || n1 < 1) return(ans)
  ans$estimate <- mean(d$value[d$condition == trt]) - mean(d$value[d$condition == ref])
  ans$method <- "descriptive unadjusted group-mean difference"
  if (settings$design == "paired" && biological) {
    a <- d[d$condition == ref, c("bio_id", "value")]; b <- d[d$condition == trt, c("bio_id", "value")]
    pair <- merge(a, b, by = "bio_id", suffixes = c("_ref", "_trt"))
    diff <- pair$value_trt - pair$value_ref; n <- length(diff)
    ans$n_pairs <- n; ans$method <- "paired t; raw metric difference"
    ans$n_control_units <- ans$n_treated_units <- ans$n_control_bio <- ans$n_treated_bio <- n
    ans$estimate <- if (n) mean(diff) else NA_real_
    if (n < 2) { ans$method <- "descriptive paired difference; insufficient pairs for a test"; return(ans) }
    est <- mean(diff); se <- stats::sd(diff) / sqrt(n); df <- n - 1L
  } else {
    if (n0 < 2 || n1 < 2) return(ans)
    d$treat <- as.numeric(d$condition == trt)
    rhs <- "treat"
    if (settings$design == "paired" && !biological) {
      # Pixels/ROIs are not individually paired across sections. A donor intercept
      # accounts for the matched design; this option STILL assumes independent residuals.
      tab <- table(d$bio_id, d$condition)
      paired_ids <- rownames(tab)[rowSums(tab > 0) == 2L]
      d <- d[d$bio_id %in% paired_ids, , drop = FALSE]
      if (!nrow(d) || !length(paired_ids)) return(ans)
      ans$n_pairs <- length(paired_ids)
      ans$n_control_units <- sum(d$condition == ref); ans$n_treated_units <- sum(d$condition == trt)
      ans$n_control_bio <- ans$n_treated_bio <- length(paired_ids)
      if (length(paired_ids) > 1) rhs <- c(rhs, "factor(bio_id)")
    } else if (isTRUE(settings$adjust_sex) && all(!is.na(d$sex) & nzchar(d$sex)) && length(unique(d$sex)) > 1L) {
      rhs <- c(rhs, "factor(sex)")
    }
    fit <- stats::lm(stats::reformulate(rhs, response = "value"), data = d)
    x <- stats::model.matrix(fit)
    if (fit$rank < ncol(x) || fit$df.residual < 1 || !"treat" %in% names(stats::coef(fit))) {
      ans$test_status <- "confounded_or_no_residual_df"; return(ans)
    }
    h <- stats::hatvalues(fit)
    if (any(1 - h < 1e-8)) { ans$test_status <- "unit_leverage_one"; return(ans) }
    bread <- solve(crossprod(x)); xe <- x * (stats::residuals(fit) / (1 - h))
    vc <- bread %*% crossprod(xe) %*% bread
    est <- unname(stats::coef(fit)["treat"]); se <- sqrt(max(0, vc["treat", "treat"]))
    df <- fit$df.residual
    ans$method <- paste("OLS + HC3;", paste(rhs, collapse = " + "), "; raw metric difference")
  }
  ans$estimate <- est; ans$df <- df
  if (!is.finite(se) || se <= 0) { ans$test_status <- "zero_or_undefined_standard_error"; return(ans) }
  cv <- stats::qt(0.975, df)
  ans$conf_low <- est - cv * se; ans$conf_high <- est + cv * se
  ans$p <- 2 * stats::pt(-abs(est / se), df); ans$test_status <- "ok"
  ans
}

ss_contrasts <- function(result, metadata) {
  s <- result$settings
  selected_points <- s$inference == "selected_units" && s$replicate_level != "donor"
  d <- if (selected_points) result$units else result$biological_values
  if (!nrow(d)) return(data.frame())
  # A biological ID is mandatory even for the selected-unit view, so true n can
  # be displayed and paired designs cannot silently use a section or sex as donor.
  ids_ok <- all(!is.na(metadata$bio_id) & nzchar(trimws(metadata$bio_id)))
  bio_consistent <- all(vapply(split(metadata, metadata$bio_id), function(z)
    length(unique(z$sex[!is.na(z$sex) & nzchar(z$sex)])) <= 1L &&
      (s$design == "paired" || length(unique(z$condition)) <= 1L), logical(1)))
  comparable <- length(unique(round(result$qc$analysis_pixel_um, 6))) == 1L
  # A report-level p_values switch (TRUE/FALSE) replaces the scale and mask verification gates;
  # without it (NULL, e.g. direct calls) both must be verified.
  switch_gates <- if (!is.null(s$p_values)) { if (!isTRUE(s$p_values)) "p_values_off" } else
    c(if (!isTRUE(s$physical_scale_verified)) "physical_scale_unverified",
      if (!isTRUE(s$input_mask_verified)) "input_mask_unverified")
  gates <- c(switch_gates,
             if (!ids_ok) "biological_ids_unverified", if (!bio_consistent) "inconsistent_biological_metadata",
             if (!comparable) "different_pixel_support_choose_common_grid",
             if (s$design == "unpaired" && isTRUE(s$adjust_sex) &&
                 any(is.na(metadata$sex) | !nzchar(metadata$sex) | tolower(metadata$sex) %in% c("unknown", "na", "unverified"))) "sex_missing_for_adjustment",
             if (s$inference == "none") "inference_disabled")
  keys <- c("feature", "metric", "lower_um", "upper_um")
  groups <- dplyr::group_split(dplyr::group_by(d, dplyr::across(dplyr::all_of(keys))), .keep = TRUE)
  out <- lapply(groups, function(z) {
    fitted <- ss_fit(z, s, biological = !selected_points)
    if (length(gates)) {
      fitted[c("conf_low", "conf_high", "p", "df")] <- NA_real_
      fitted$test_status <- paste(gates, collapse = "; ")
    }
    cbind(z[1, keys, drop = FALSE], fitted,
      inference_unit = if (selected_points) paste0(s$replicate_level, ": assumed independent; exploratory") else "biological replicate",
      treatment = s$treatment, reference = s$reference)
  })
  out <- ss_bind(out)
  out$family <- ifelse(out$metric %in% c("moran_I", "local_order"), "distance_profile", "secondary_metrics")
  out$q_family <- NA_real_; out$q_primary <- NA_real_
  for (fam in unique(out$family)) {
    ii <- which(out$family == fam & is.finite(out$p)); out$q_family[ii] <- stats::p.adjust(out$p[ii], "BH")
  }
  ii <- which(out$family == "distance_profile" & out$upper_um == s$primary_upper_um & is.finite(out$p))
  out$q_primary[ii] <- stats::p.adjust(out$p[ii], "BH")
  out
}

ss_write <- function(result, directory, provenance = list()) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  for (key in c("profiles", "metrics", "biological_values", "contrasts", "qc", "detection"))
    if (!is.null(result[[key]])) utils::write.csv(result[[key]], file.path(directory, paste0(key, ".csv")), row.names = FALSE, na = "")
  units <- result$units
  if (nrow(units) && result$settings$replicate_level == "pixel" && !is.null(result$settings$pixel_export_max)) {
    units <- units |>
      dplyr::group_by(sample, feature, metric, lower_um, upper_um) |>
      dplyr::slice(ss_thin(dplyr::n(), result$settings$pixel_export_max)) |>
      dplyr::ungroup()
  }
  utils::write.csv(units, file.path(directory, "selected_units.csv"), row.names = FALSE, na = "")
  info <- list(created = format(Sys.time(), tz = "UTC", usetz = TRUE),
    settings = result$settings, provenance = provenance,
    n_units_used = nrow(result$units), n_units_exported = nrow(units),
    csv_pixel_rows_may_be_thinned = result$settings$replicate_level == "pixel" && !is.null(result$settings$pixel_export_max),
    tests_use_all_selected_units = TRUE, R = R.version.string,
    packages = vapply(c("dplyr", "ggplot2", "digest", "Matrix"), function(p) as.character(utils::packageVersion(p)), character(1)))
  jsonlite::write_json(info, file.path(directory, "provenance.json"), auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
  invisible(info)
}

ss_cached <- function(pixels, features, metadata, config, input_file, helper_file) {
  s <- ss_settings(config)
  if (is.null(s$output_dir)) stop("Set spatial_structure.output_dir to a new derived-results folder")
  provenance <- list(pixel_csv_sha256 = digest::digest(file = input_file, algo = "sha256"),
    helper_sha256 = digest::digest(file = helper_file, algo = "sha256"),
    metadata_sha256 = digest::digest(metadata, algo = "sha256"))
  key <- digest::digest(list(provenance, features, s), algo = "sha256")
  folder <- file.path(s$output_dir, substr(key, 1, 16)); file <- file.path(folder, "spatial_structure.rds")
  if (file.exists(file)) return(readRDS(file))
  result <- ss_analyse(pixels, features, metadata, s)
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  ss_write(result, folder, c(provenance, list(cache_key = key)))
  tmp <- tempfile("structure_", tmpdir = folder, fileext = ".rds")
  saveRDS(result, tmp)
  if (!file.rename(tmp, file)) stop("Could not finish spatial-structure cache")
  result
}

# Plot functions keep section/donor curves visible rather than implying pixel n.
ss_plot_data <- function(result, metric = NULL, upper = NULL) {
  d <- if (result$settings$replicate_level == "donor") result$biological_values else result$units
  if (!is.null(metric)) d <- d[d$metric %in% metric, , drop = FALSE]
  if (!is.null(upper)) d <- d[!is.na(d$upper_um) & d$upper_um == upper, , drop = FALSE]
  f <- unlist(result$settings$plot_features)
  if (length(f)) d <- d[d$feature %in% f, , drop = FALSE]
  if (nrow(d) && result$settings$replicate_level == "pixel") d <- d |>
    dplyr::group_by(sample, feature, metric, lower_um, upper_um) |>
    dplyr::slice(ss_thin(dplyr::n(), result$settings$pixel_display_max)) |> dplyr::ungroup()
  d
}
ss_theme <- function() ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "bottom",
    strip.text = ggplot2::element_text(face = "bold"), plot.title.position = "plot",
    plot.margin = ggplot2::margin(7, 28, 7, 7))
ss_colours <- function(result) {
  cond <- unique(c(result$settings$reference, result$settings$treatment, as.character(result$qc$condition)))
  cond <- cond[!is.na(cond) & nzchar(cond)]
  # inside the report use its condition colours (greys); standalone use a fixed set
  cols <- if (exists("COND_COLS", inherits = TRUE) && all(cond %in% names(COND_COLS))) COND_COLS[cond] else
    stats::setNames(rep(c("#8c8b84", "#262522", "#2a78d6", "#eb6834"), length.out = length(cond)), cond)
  ggplot2::scale_colour_manual(values = cols, breaks = names(cols))
}
ss_distance_scale <- function(result) {
  s <- result$settings
  if (s$distance_mode == "annulus") ggplot2::scale_x_continuous(
    breaks = (s$breaks_um[-length(s$breaks_um)] + s$breaks_um[-1]) / 2,
    labels = paste(s$breaks_um[-length(s$breaks_um)], s$breaks_um[-1], sep = "-"),
    expand = ggplot2::expansion(mult = .14)) else
      ggplot2::scale_x_continuous(breaks = s$breaks_um[-1], expand = ggplot2::expansion(mult = .14))
}

ss_profile_plot <- function(result) {
  d <- result$biological_values
  d <- d[d$metric %in% c("moran_I", "local_order") & is.finite(d$value), , drop = FALSE]
  d$curve_id <- d$aggregation_id
  f <- unlist(result$settings$plot_features); if (length(f)) d <- d[d$feature %in% f, , drop = FALSE]
  if (!nrow(d)) return(NULL)
  d$distance <- if (result$settings$distance_mode == "annulus") (d$lower_um + d$upper_um) / 2 else d$upper_um
  summary <- d |>
    dplyr::group_by(condition, feature, distance) |>
    dplyr::summarise(mean = mean(value), n_bio = length(unique(bio_id[!is.na(bio_id) & nzchar(bio_id)])),
      se = if (dplyr::n() > 1) stats::sd(value) / sqrt(dplyr::n()) else NA_real_, .groups = "drop")
  summary$ci <- ifelse(summary$n_bio > 1, stats::qt(0.975, pmax(1, summary$n_bio - 1)) * summary$se, NA_real_)
  ggplot2::ggplot(d, ggplot2::aes(distance, value, colour = condition)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey70") +
    ggplot2::geom_line(ggplot2::aes(group = interaction(curve_id, condition)), alpha = .4, linewidth = .45) +
    ggplot2::geom_point(alpha = .6, size = 1.5) +
    ggplot2::geom_errorbar(data = summary, ggplot2::aes(y = mean, ymin = mean - ci, ymax = mean + ci), width = 12, alpha = .6) +
    ggplot2::geom_line(data = summary, ggplot2::aes(y = mean, group = condition), linewidth = 1) +
    ggplot2::facet_wrap(~feature, ncol = 3) + ss_theme() + ss_colours(result) + ss_distance_scale(result) +
    ggplot2::labs(x = if (result$settings$distance_mode == "annulus") "Neighbour distance band (µm)" else "All neighbours within radius (µm)",
      y = if (result$settings$replicate_level == "pixel") "Mean local spatial-order contribution" else "Moran's I",
      title = "Moran's I by neighbour distance", subtitle =
        if (all(!is.na(d$bio_id) & nzchar(d$bio_id))) "Thin curves: biological replicates; thick curves: condition means; bars: descriptive 95% t intervals" else
          "Thin curves: sections with unverified biological identity; thick curves: descriptive condition means")
}

ss_effect_plot <- function(result, primary = FALSE) {
  d <- result$contrasts
  if (!nrow(d)) return(NULL)
  d <- d[d$metric %in% c("moran_I", "local_order") & is.finite(d$estimate), , drop = FALSE]
  f <- unlist(result$settings$plot_features); if (length(f)) d <- d[d$feature %in% f, , drop = FALSE]
  if (primary) d <- d[d$upper_um == result$settings$primary_upper_um, , drop = FALSE]
  if (!nrow(d)) return(NULL)
  if (primary) return(ggplot2::ggplot(d, ggplot2::aes(estimate, reorder(feature, estimate))) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey60") +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = conf_low, xmax = conf_high), orientation = "y", width = .18, na.rm = TRUE) +
    ggplot2::geom_point(size = 2.5) + ss_theme() +
    ggplot2::labs(x = "Treatment − control: raw spatial-order difference", y = NULL,
      title = paste("Primary distance:", result$settings$primary_upper_um, "µm upper bound"),
      subtitle = "95% intervals where inference is eligible; BH q at this distance is reported in the table"))
  d$distance <- if (result$settings$distance_mode == "annulus") (d$lower_um + d$upper_um) / 2 else d$upper_um
  ggplot2::ggplot(d, ggplot2::aes(distance, estimate)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = conf_low, ymax = conf_high), width = 12, na.rm = TRUE) +
    ggplot2::geom_line() + ggplot2::geom_point(size = 2) +
    ggplot2::facet_wrap(~feature, ncol = 3) + ss_theme() + ss_distance_scale(result) +
    ggplot2::labs(x = if (result$settings$distance_mode == "annulus") "Neighbour distance band (µm)" else "All neighbours within radius (µm)", y = "ΔI (treatment − control)",
      title = "Treatment difference by neighbour distance", subtitle =
        if (any(is.finite(d$conf_low))) "Direct differences with 95% intervals using the declared inference unit; shared vertical scale" else
          "Descriptive differences on a shared vertical scale; inference disabled or QC not verified")
}

ss_metric_plot <- function(result) {
  keep <- c("mean_signal", "top_fraction_signal_share", "detected_extent_fraction", "patch_density_per_mm2",
            "median_patch_area_um2", "largest_patch_share", "above_zero_fraction")
  if (result$settings$replicate_level == "pixel") {
    # A patch belongs to a section, never to an individual pixel replicate.
    d <- result$metrics[result$metrics$unit_id == "section", ]
    d <- tidyr::pivot_longer(d, dplyr::all_of(keep), names_to = "metric", values_to = "value")
  } else d <- ss_plot_data(result, keep)
  f <- unlist(result$settings$plot_features); if (length(f)) d <- d[d$feature %in% f, , drop = FALSE]
  d <- d[is.finite(d$value), , drop = FALSE]
  if (!nrow(d)) return(NULL)
  metric_labels <- c(mean_signal = "Mean signal", top_fraction_signal_share = "Brightest-fraction signal share",
    detected_extent_fraction = "Detected tissue fraction", patch_density_per_mm2 = "Bright patches / mm²",
    median_patch_area_um2 = "Median bright-patch area (µm²)", largest_patch_share = "Largest / all bright-patch pixels",
    above_zero_fraction = "Above-zero tissue fraction")
  d$measurement <- factor(unname(metric_labels[d$metric]), levels = unname(metric_labels))
  ggplot2::ggplot(d, ggplot2::aes(condition, value, colour = condition)) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .10, height = 0, seed = 17), alpha = .65, size = 1.6) +
    ggplot2::facet_wrap(ggplot2::vars(feature, measurement), scales = "free_y", ncol = 3,
      labeller = ggplot2::label_wrap_gen(32)) + ss_theme() + ss_colours(result) +
    ggplot2::labs(x = NULL, y = NULL, title = "Extent, concentration and connected bright patches",
      subtitle = if (result$settings$replicate_level == "pixel") "Patch metrics are whole-section summaries; missing detection thresholds leave extent blank" else
        paste("Each dot:", result$settings$replicate_level, "view unit. Extent requires a calibrated threshold"))
}

ss_structure_plot <- function(result) {
  d <- result$metrics[result$metrics$unit_id == "section", ]
  f <- unlist(result$settings$plot_features); if (length(f)) d <- d[d$feature %in% f, , drop = FALSE]
  d <- d[is.finite(d$top_fraction_signal_share) & is.finite(d$largest_patch_share), , drop = FALSE]
  if (!nrow(d)) return(NULL)
  ggplot2::ggplot(d, ggplot2::aes(top_fraction_signal_share, largest_patch_share, colour = condition)) +
    ggplot2::geom_point(size = 2.5) + ggplot2::facet_wrap(~feature, ncol = 3) + ss_theme() + ss_colours(result) +
    ggplot2::labs(x = "Signal share in the brightest selected fraction", y = "Largest patch / all retained bright-patch pixels",
      title = "Concentration and connectedness of bright regions", subtitle = "One dot per section; continuous descriptions, with no automatic diffuse/focal labels")
}

# Colour-bar ticks evenly spaced on a square-root scale (default breaks crowd at the top)
ss_sqrt_breaks <- function(limits) {
  limits <- pmax(as.numeric(limits), 0)
  if (!all(is.finite(limits)) || diff(limits) <= 0) return(limits[1])
  b <- pretty(sqrt(limits), n = 4)^2
  b[b >= limits[1] - 1e-9 * limits[2] & b <= limits[2] * (1 + 1e-9)]
}
ss_num_label <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE, drop0trailing = TRUE)

ss_map_plots <- function(result) {
  d <- result$maps
  if (!nrow(d)) return(list())
  lapply(split(d, d$feature), function(z) {
    common <- list(ggplot2::geom_raster(), ggplot2::coord_equal(), ggplot2::facet_wrap(~sample, ncol = 3),
      ss_theme(), ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank()),
      ggplot2::labs(x = "µm", y = "µm"))
    raw <- ggplot2::ggplot(z, ggplot2::aes(x_um, y_um, fill = signal)) + common +
      ggplot2::scale_fill_viridis_c(na.value = "white", trans = "sqrt", breaks = ss_sqrt_breaks, labels = ss_num_label,
        guide = ggplot2::guide_colourbar(theme = ggplot2::theme(legend.key.width = grid::unit(14, "lines")))) +
      ggplot2::labs(title = paste(unique(z$feature), "— signal"), subtitle = "Shared scale across sections; square-root colour transformation; no smoothing", fill = "Signal")
    patch <- ggplot2::ggplot(z, ggplot2::aes(x_um, y_um, fill = factor(bright_patch, levels = c(0, 1)))) + common +
      ggplot2::scale_fill_manual(values = c("#eeeeee", "#d85828"), labels = c("Other tissue", "Bright patch"), drop = FALSE, na.value = "white") +
      ggplot2::labs(title = "Connected bright-pixel mask", fill = NULL)
    order <- ggplot2::ggplot(z, ggplot2::aes(x_um, y_um, fill = local_order)) + common +
      ggplot2::scale_fill_gradient2(low = "#2468a0", mid = "white", high = "#ba392f", midpoint = 0, na.value = "grey85") +
      ggplot2::labs(title = paste("Local order at", result$settings$primary_upper_um, "µm upper bound"),
        subtitle = "Positive contributions include both high–high and low–low similarity; these are not significance maps", fill = "Contribution")
    list(signal = raw, patch = patch, order = order)
  })
}
