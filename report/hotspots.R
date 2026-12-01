# Hotspots on a section's pixel lattice, and the reference they are compared with.
# key = ix * 1e6 + iy per pixel (lattice_key in spatial_report.Rmd); v = one metabolite per pixel.
#
# Rule "area" (default): seeds = the top (1 - q_seed) of the pixels with signal (above the
# section's floor); a patch grows from its seeds into touching pixels (8-neighbours) above the
# q_grow quantile of those pixels; a patch is kept when it covers at least min_px pixels. Thin
# hotspots (e.g. along an airway wall) survive.
# Rule "width" (older): top pixels kept only where they form a solid width x width block
# (morphological opening), then patches of at least min_px pixels.
# Gate: a section's hotspot is kept only if its area exceeds that of every one of `shuffles`
# shuffles of the section's detected values (same rule, values swapped among detected pixels).
# Speckle near the detection floor then gives "no hotspot" instead of a forced top decile.

HS_NB8 <- c(-1e6 - 1, -1e6, -1e6 + 1, -1, 1, 1e6 - 1, 1e6, 1e6 + 1)

# 8-connected components of mask; label 0 = not in mask
hs_label <- function(key, mask) {
  mask[is.na(mask)] <- FALSE
  lab <- integer(length(mask)); idx <- which(mask)
  if (!length(idx)) return(lab)
  k <- key[idx]; l <- seq_along(idx)
  nbi <- lapply(HS_NB8, function(o) match(k + o, k))
  repeat {
    new <- l
    for (j in nbi) { ok <- !is.na(j); new[ok] <- pmin(new[ok], l[j[ok]]) }
    new <- new[new]                        # pointer jumping: labels stay inside their component
    if (identical(new, l)) break
    l <- new
  }
  lab[idx] <- l; lab
}

# top (1 - q) of pixels, and above the section's floor (a mostly-zero map has no top decile)
hs_seed <- function(v, q) {
  if (!any(is.finite(v))) return(rep(FALSE, length(v)))
  s <- is.finite(v) & v >= stats::quantile(v, q, na.rm = TRUE) & v > min(v, na.rm = TRUE)
  s[is.na(s)] <- FALSE; s
}

hs_open <- function(key, mask, w) {      # pixels inside a solid w x w block of the mask
  if (w <= 1 || !any(mask)) return(mask)
  hk <- key[mask]
  offs <- as.vector(outer(0:(w - 1) * 1e6, 0:(w - 1), "+"))
  full <- Reduce(`&`, lapply(offs, function(o) (hk + o) %in% hk))
  if (!any(full)) return(rep(FALSE, length(mask)))
  key %in% unique(as.vector(outer(hk[full], offs, "+")))
}

hs_size_filter <- function(key, mask, min_px) {
  if (min_px <= 1 || !any(mask)) return(mask)
  lab <- hs_label(key, mask); sz <- tabulate(lab[lab > 0], nbins = max(1L, max(lab)))
  lab > 0 & sz[pmax(lab, 1L)] >= min_px
}

hs_rule <- function(v, key, rule = "area", q_seed = 0.9, q_grow = 0.8, min_px = 1L, width = 1L) {
  if (identical(rule, "width")) {
    seed <- hs_seed(v, q_seed)
    return(if (any(seed)) hs_size_filter(key, hs_open(key, seed, width), min_px) else seed)
  }
  # area rule: quantiles among the pixels with signal (above the floor), so the share of empty
  # pixels (airspace, off-tissue) does not move the threshold
  det <- is.finite(v) & v > min(v, na.rm = TRUE)
  if (!any(det)) return(rep(FALSE, length(v)))
  q <- stats::quantile(v[det], c(q_seed, min(q_grow, q_seed)), names = FALSE)
  seed <- det & v >= q[1]; grow <- det & v >= q[2]
  lab <- hs_label(key, grow)
  sz <- tabulate(lab[lab > 0], nbins = max(1L, max(lab)))
  seeded <- unique(lab[seed & lab > 0])
  keep <- seeded[sz[seeded] >= min_px]
  lab > 0 & lab %in% keep
}

# run expr with a fixed seed, leaving the caller's random stream untouched
hs_with_seed <- function(seed, expr) {
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  } else on.exit(if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
    rm(".Random.seed", envir = globalenv()), add = TRUE)
  set.seed(seed)
  expr
}
hs_seed_of <- function(...) {            # stable integer seed from names (section, metabolite)
  x <- utf8ToInt(paste(..., sep = "|"))
  as.integer(sum(x * seq_along(x)) %% 2147483646L) + 1L
}

hs_gate <- function(v, key, shuffles = 19L, seed = 1L, ...) {
  obs <- hs_rule(v, key, ...)
  area <- sum(obs)
  if (shuffles <= 0 || area == 0) return(list(mask = obs, area = area, null_max = NA_real_, kept = area > 0))
  det <- which(is.finite(v) & v > min(v, na.rm = TRUE))
  null <- hs_with_seed(seed, vapply(seq_len(shuffles), function(r) {
    w <- v; w[det] <- v[det][sample.int(length(det))]; sum(hs_rule(w, key, ...))
  }, numeric(1)))
  kept <- area > max(null)
  list(mask = if (kept) obs else rep(FALSE, length(v)), area = area, null_max = max(null), kept = kept)
}

# ---- reference for "what surrounds a hotspot" ------------------------------------------------
# Stratum per pixel = its zone around each ROI type (inside / rings / "-" = further), so the
# expected mix near a hotspot is the section's own mix at the same distance from each ROI type.
hs_strata <- function(zones, n) {
  if (!length(zones)) return(rep("all", n))
  do.call(paste, c(lapply(zones, function(z) ifelse(is.na(z), "-", z)), sep = "|"))
}
# expected count of each cell type among the selected cells: sum over strata of
# (selected cells in the stratum) x (share of the type among all the section's cells in that stratum)
hs_expected_cells <- function(st_all, type_all, st_sel, levels) {
  if (!length(st_sel)) return(stats::setNames(numeric(length(levels)), levels))
  tab <- unclass(table(factor(st_all), factor(type_all, levels)))
  P <- tab / pmax(rowSums(tab), 1)
  n <- as.vector(table(factor(st_sel, levels = rownames(P))))
  stats::setNames(as.numeric(colSums(P * n)), levels)
}
# expected number of expressing pixels per gene among the selected pixels (X: logical, NA = no cells)
hs_expected_genes <- function(st_all, X_all, st_sel, X_sel) {
  e <- numeric(ncol(X_all))
  for (st in unique(st_sel)) {
    a <- st_all == st; r <- st_sel == st
    rate <- colSums(X_all[a, , drop = FALSE], na.rm = TRUE) / pmax(colSums(!is.na(X_all[a, , drop = FALSE])), 1)
    e <- e + colSums(!is.na(X_sel[r, , drop = FALSE])) * rate
  }
  stats::setNames(e, colnames(X_all))
}
