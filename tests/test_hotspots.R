# Checks of the hotspot rules and the neighbourhood reference (report/hotspots.R).
local({
  if (.Platform$OS.type == "windows") suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
  self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]
  root <- dirname(dirname(normalizePath(self, winslash = "/")))
  source(file.path(root, "report/hotspots.R"))
  checks <- character()
  check <- function(label, value) {
    if (!isTRUE(value)) stop("FAILED: ", label)
    checks <<- c(checks, label); cat("PASS:", label, "\n")
  }
  lattice <- function(nx, ny) { g <- expand.grid(ix = 0:(nx - 1), iy = 0:(ny - 1)); g$key <- g$ix * 1e6 + g$iy; g }

  # components: 8-connected, diagonals join; labels identify whole components
  g <- lattice(6, 6)
  m <- (g$ix <= 1 & g$iy <= 1) | (g$ix == 2 & g$iy == 2) | (g$ix >= 4 & g$iy >= 4)
  lab <- hs_label(g$key, m)
  check("diagonal pixels join a component", length(unique(lab[m])) == 2 && lab[g$ix == 2 & g$iy == 2] == lab[g$ix == 0 & g$iy == 0])
  check("pixels outside the mask have label 0", all(lab[!m] == 0))

  # a thin bright line (1 pixel wide, e.g. along an airway wall) in a dim field
  set.seed(3)
  g <- lattice(30, 30)
  v <- runif(nrow(g), 0, 1)
  line <- g$iy == 15 & g$ix >= 5 & g$ix <= 24
  v[line] <- 10
  area <- hs_rule(v, g$key, "area", q_seed = 0.98, q_grow = 0.97, min_px = 9L)
  width <- hs_rule(v, g$key, "width", q_seed = 0.98, min_px = 9L, width = 3L)
  check("area rule keeps a thin line", all(area[line]))
  check("width rule (opening) deletes a thin line", !any(width[line]))
  # a small speck below the minimum area is dropped
  v2 <- runif(nrow(g), 0, 1); speck <- g$ix %in% 3:4 & g$iy == 3; v2[speck] <- 10
  check("patches below the minimum area are dropped", !any(hs_rule(v2, g$key, "area", q_seed = 0.995, q_grow = 0.99, min_px = 9L)))
  # growth: a seed patch extends into touching pixels above the grow quantile, not into distant ones
  v3 <- rep(0.5, nrow(g)); core <- g$ix %in% 10:12 & g$iy %in% 10:12; rim <- g$ix %in% 9:13 & g$iy %in% 9:13 & !core
  far <- g$ix %in% 25:27 & g$iy %in% 25:27
  v3[core] <- 10; v3[rim] <- 5; v3[far] <- 5; v3[1] <- 0
  grown <- hs_rule(v3, g$key, "area", q_seed = 0.99, q_grow = 0.97, min_px = 4L)   # grow threshold = 5
  check("growth reaches touching bright pixels only", all(grown[core | rim]) && !any(grown[far]))

  # gate: a real blob survives the shuffles, speckle of the same values does not
  blob <- exp(-((g$ix - 15)^2 + (g$iy - 12)^2) / 20)
  set.seed(4); vb <- blob + rnorm(nrow(g), 0, 0.05); vb[vb < 0.1] <- 0
  kept <- hs_gate(vb, g$key, shuffles = 19L, seed = 11L, rule = "area", q_seed = 0.9, q_grow = 0.8, min_px = 9L)
  check("gate keeps a real blob", kept$kept && kept$area > kept$null_max)
  set.seed(5); vs <- sample(vb)
  speckle <- hs_gate(vs, g$key, shuffles = 19L, seed = 11L, rule = "area", q_seed = 0.9, q_grow = 0.8, min_px = 9L)
  check("gate gives no hotspot for speckle", !speckle$kept && !any(speckle$mask))
  set.seed(9); before <- .Random.seed
  invisible(hs_gate(vb, g$key, shuffles = 5L, seed = 1L, rule = "area", min_px = 9L))
  check("gate leaves the caller's random stream alone", identical(before, .Random.seed))
  check("gate is reproducible", identical(hs_gate(vb, g$key, shuffles = 5L, seed = 2L, min_px = 9L)$null_max,
                                          hs_gate(vb, g$key, shuffles = 5L, seed = 2L, min_px = 9L)$null_max))
  check("stable seeds from names", hs_seed_of("s1", "PGE2") == hs_seed_of("s1", "PGE2") && hs_seed_of("s1", "PGE2") != hs_seed_of("s2", "PGE2"))

  # reference: expected mix from the section's own strata (direct standardisation)
  zones <- list(airway = c("inside", "0-100 µm", NA, NA), vessel = c(NA, NA, "inside", NA))
  check("strata combine the zones of every ROI type", identical(hs_strata(zones, 4),
    c("inside|-", "0-100 µm|-", "-|inside", "-|-")) && identical(hs_strata(list(), 3), rep("all", 3)))
  st_all <- rep(c("A", "B"), each = 100)
  type_all <- c(rep(c("T1", "T2"), c(50, 50)), rep(c("T1", "T2"), c(10, 90)))   # T1: 50% in A, 10% in B
  sel <- c(1:10)                                                                 # 10 cells, all in stratum A
  e <- hs_expected_cells(st_all, type_all, st_all[sel], c("T1", "T2"))
  check("expected cells follow the selected cells' strata", isTRUE(all.equal(unname(e), c(5, 5))))
  obs_t1 <- sum(type_all[sel] == "T1")                                           # 10: the first ten cells are T1
  check("a near set inside one stratum is compared with that stratum, not the section",
    obs_t1 - e[["T1"]] == 5 && obs_t1 - 10 * mean(type_all == "T1") == 7)
  X <- matrix(c(rep(TRUE, 40), rep(FALSE, 60), rep(TRUE, 10), rep(NA, 10), rep(FALSE, 80)), ncol = 1, dimnames = list(NULL, "g1"))
  st_px <- rep(c("A", "B"), each = 100)                                         # gene expressed in 40% of A, 10/90 of B
  # selected: 5 pixels of A, and 15 of B of which 5 have no cells (NA) -> 10 count
  eg <- hs_expected_genes(st_px, X, st_px[c(1:5, 101:115)], X[c(1:5, 101:115), , drop = FALSE])
  check("expected genes use non-missing pixels and stratum rates", isTRUE(all.equal(unname(eg), 5 * 0.4 + 10 * (10 / 90))))
  jsonlite::write_json(list(passed = TRUE, n_checks = length(checks), checks = checks),
    file.path(Sys.getenv("CORRMSI_TEST_OUTPUT", tempdir()), "hotspot_tests.json"), pretty = TRUE, auto_unbox = TRUE)
  cat(length(checks), "checks passed\n")
})
