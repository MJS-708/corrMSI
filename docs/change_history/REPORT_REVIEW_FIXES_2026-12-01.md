# Review fixes — 1 December 2026

Changes made after a code and method review of the 30 November version. Each item was accepted
separately. Tests: `tests/test_spatial_structure.R` (now 74 checks), the new `tests/test_hotspots.R`
(15 checks, run by `corrmsi.bat tests`), and Python regressions for the merge check and the launcher.

## Fixes

- **Replicate counts in one-condition reports.** With no treatment condition, the spatial-structure
  contrast table counted one treated biological replicate (an `NA` placeholder). Counts now use
  `which()`, so a one-condition report shows zero treated replicates. No estimate changed.
- **`spatial_structure.inference: none` removed.** `p_values` in the stats-report YAML is the only
  switch for showing p-values; `inference` only says how they are computed (`biological` or
  `selected_units`). Before, a YAML or launcher `--inference none` was silently turned into
  `biological` when `p_values` was true. Now the launcher check and the report stop with a hint
  (`set p_values: false`). Direct calls of the helper with `inference: none` show no p-values,
  whatever `p_values` says.
- **Documentation.** `docs/SPATIAL_STRUCTURE.md` still said that an unverified mask or scale hides
  p-values. Since 29 November `p_values` replaces those gates in launcher reports; the text now says
  so, and that `p_values: true` is not a QC statement.
- **Map colour bars.** The square-root colour scale of the spatial-structure signal maps put its
  default ticks close together at the top, so the labels overlapped. Ticks are now evenly spaced on
  the square-root scale, with a wider bar.
- **LISA legend.** An all-grey panel can also mean a constant partner, not an absent metabolite.

## Detection check (spatial-structure chapter, treatment by distance band)

Moran's I ignores a pure intensity multiplier, but not noise and a detection floor: a weak map near
the floor looks like speckle (low I), and the same layout at higher abundance looks smooth (high I).
For each metabolite, the sections of the condition with more signal are re-simulated at the other
condition's mean signal, pixel-to-pixel noise and detection floor (20 simulations), and I is
recomputed. The figure shows the observed ΔI and the abundance-matched ΔI per band; `detection.csv`
has every section. Paired designs match each donor with its own other-condition section.

- A change that shrinks to about zero after matching follows abundance, not layout.
- Noise = all of the other condition's pixel-to-pixel variation, so real fine speckle counts as
  noise; the check leans towards "explained by abundance". It is descriptive, not a test.
- A second view, leaving out pixels without signal, was tried and dropped: it keeps the low-signal
  condition's noisy floor values and enlarged an abundance-only change in synthetic data.
- Synthetic checks: the same layout at six times the abundance raises I, and matching removes the
  change; a different layout at equal abundance keeps most of it.
- Settings: `spatial_structure.detection_check` (true), `detection_sims` (20), `detection_seed` (1).
  The simulations do not change the caller's random-number stream.

## Hotspots (sections "Hotspots and bright regions" and "Hotspot neighbourhoods")

The hotspot code moved to `report/hotspots.R`; every hotspot is computed once per section and
metabolite and reused by both sections.

- **Area rule** (`hotspot.rule: area`, default). Patches are seeded by the top 10% of the pixels with
  signal and grow into touching pixels above the 80th percentile of those pixels
  (`hotspot.grow_quantile`). A patch must cover at least `min_width_um`² (or `min_area_mm2` if
  larger). The older rule kept only solid square blocks (`min_width_um` wide), which deleted thin
  hotspots, e.g. along an airway wall; it remains as `rule: width`. Quantiles are taken among pixels
  with signal, so the share of empty pixels (airspace, off-tissue) no longer moves the threshold.
- **Gate** (`hotspot.gate_shuffles: 19`; 0 = off). A section's hotspot is kept only if its area
  exceeds that of every one of 19 shuffles of the section's values among its pixels with signal.
  Otherwise the section has no hotspot for that metabolite and is left out of the neighbourhood
  summaries; condition rows then show e.g. "(1/2)". The table of the hotspot section lists the
  hotspot area, the largest shuffle area and the outcome.
- **Anatomy-adjusted reference** (`hotspot.reference: anatomy`, default). Cells and genes near a
  hotspot are compared with the section's own mix at the same distance from each ROI type (inside,
  rings, further), weighted by where the near-hotspot pixels lie: a hotspot beside airways is no
  longer credited with the cells that line every airway. `reference: section` keeps the whole
  section. ROI types near a hotspot are still compared with the whole section.

## Condition values = mean of sections

As chosen on 30 November for correlations, a condition's value is the mean of its sections' own
values, so each animal or donor counts once:

- hotspot share by zone around ROI types, and hotspot enrichment by distance from ROIs: each
  section's hotspot share and zone area, averaged, then their ratio (robust to one tiny hotspot);
- cells and genes near hotspots, and by ring: each section's % and difference, averaged; sections
  without that hotspot are left out;
- metabolites by cell type: each section's log fold (already computed against its own reference),
  averaged with equal weights instead of cell-count weights. A section with few cells of a type
  now counts as much as one with many.

Pooled counts could put a condition's value outside every section's own value, because the "near"
and "whole section" totals weighted the sections differently.

## Statistics units renamed

`stats.level: patient` is now `stats.level: compartment` (one value per section and compartment);
the older name still works. Report texts say "donors/animals" instead of "patients".

## Merge QC (processing, merged acquisitions)

For each section and merged acquisition, the processing step writes `merge_qc.csv` (also in
`run_manifest.json`): share of the acquisition's pixels matched, share of primary pixels covered,
pixels averaged per primary pixel, the centre offset of the matches (lattice phase, not a
registration error) and the shift at which the two signal footprints overlap best ((0, 0) =
registered to within a pixel). The report's overview shows it when present. It appears at the next
processing run of a merged dataset.
