# Report rework — 25 November 2026

Report display only: the pipeline, the stored results and the statistics are unchanged.

## Structure

| Before | After |
|---|---|
| 1 Spatial structure and treatment, 2 Clustering and hotspots, 3 Hotspots vs whole tissue | 1 Spatial structure, 2 Hotspots and bright regions (later sections renumbered, one lower) |
| 1.2 distance profiles for three `plot_features` | 1.2 dropdown with every metabolite: Moran's I and ΔI by distance band |
| 1.3 treatment-difference pages, primary-distance and point plots | 1.3 Control vs treatment by distance band: one figure with every metabolite and band, an arrow from the control mean to the treatment mean (faded where donors disagree, or where groups overlap when unpaired); dots only with one condition |
| 1.5 maps for three metabolites | 1.4 dropdown with every metabolite |
| 1.4 metric panels, one after another | 2.2 dropdown per metabolite |
| 2.1 Moran's I dot plot per section | removed (covered by 1.3 and the table in 2.7) |
| — | 2.5 hotspot enrichment by distance from each ROI type, per metabolite |
| 3 Hotspots vs whole tissue | 2.6 |

## Views

- **Shared layout:** one Control \| change \| treatment layout is used for 1.3, region enrichment (4.2), anatomical correlations (5) and hotspot neighbourhoods per metabolite (11, including genes).
- **Explanations:**
  - Headings and plot titles are statements, not questions.
  - The text explains each statistic with a formula and a worked example: Moran's I and distance bands, ΔI, concentration and clumping, zone enrichment, hotspot/section ratio, Pearson vs Spearman vs bivariate Moran, and the whole-section row in 11.
- **Colours (revised 26 Nov):**
  - Conditions are control blue and treatment red, because greys were hard to tell apart.
  - `condition_colours` in the report YAML overrides this, e.g. to keep a one-condition report in its study's treatment colour.
  - ROI types use brown, cyan, magenta, olive, and so on (replaced on 30 Nov). Neither the conditions nor the pathway groups use these colours, so the ROI heatmap never shows one colour for two meanings.
  - In 1.3, red and blue mean higher and lower, so the control dot there stays grey.
  - PCA loading bars are grey, because red and blue beside the PCA would read as conditions.
  - The ROI heatmap labels its "ROI type" and "Condition" bars.
- **Tables (26 Nov):**
  - Interactive tables are now one table element. The separately scrolling header misaligned inside tabs.
  - Wide tables scroll sideways inside their own box.
  - Fractions show 4 significant figures and counts stay exact.
  - Headers are readable, and columns that are constant for a run (seed, permutations and so on) are dropped.
  - The Run table shows paths with forward slashes. Pandoc read `\results`, `\spatial` and similar as LaTeX commands and dropped them.
  - The 1.1 settings and QC tables have readable headers.
- **Stars:** significance stars appear only for runs with an independent tissue mask. An unmasked run is descriptive throughout.
- **Narrow heatmaps:** heatmaps with up to six partner columns (e.g. Met × ROI) are drawn at their own width.
- **PCA:** one point per ROI polygon, fitted within each condition (ROI types) and within each ROI type (treatment). Each view shows centres, 68% ellipses and the largest loadings. The pixel PCA follows.
- **LISA:** maps always include the `ratios:` pairs and any pairs under the new `lisa.include`. The map images are smaller.

- **1.3 details:**
  - Paired designs use only donors with both conditions for both means. The earlier tiles averaged every donor, while ΔI used complete pairs, so the two could disagree when a donor lacked one condition.
  - Metabolites with signal in fewer than `metabolites.low_detection_fraction` (default 10%) of pixels in either condition are greyed and marked †. Moran's I on a mostly empty map describes a few pixels.
- **Settings described from the run:** the report reads the run's own `pipeline_config_used.yaml` when it exists, so later YAML edits do not change how an earlier run is described.

## Pipeline: cell halo

- The halo is 1 inside each cell, out to its true radius from the cell area, mimicking the cell boundary. Beyond that boundary it extends `halo.radius` DESI pixels with the chosen decay, the same width for every cell type.
- `cell_radius_scalar` no longer applies to the halo. It only sets the radius-rule pixel links: `pixel_to_cell_map.csv`, and `CELL__` columns when `feature_assignment: radius`.
- `cell.radius_assignment.halo.edge` was removed. A YAML that still sets it to `effective_radius` stops with an explanation.
- The run manifest records `cell_halo_edge: true_radius`, and the report describes the halo accordingly. Runs from before this change are described as "within N× a cell's own radius".
- Runs with cell halos must be rerun for their halo columns to change.

## Launcher

- Each report gets its own work folder (`report_<stem>_<time>`), so two reports of the same run can start together.

## Verified

- The test suite passes.
- Cut-down reports render for a paired dataset, a one-condition dataset with cells and genes, and an unpaired dataset with genes (with its pixel-level twin).
- The full reports were re-rendered from the 24–25 Nov runs.
