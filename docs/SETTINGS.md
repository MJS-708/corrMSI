# YAML settings and analysis units

The processing YAML (`<dataset>_processing.yaml`) reads Zarr and produces CSVs. The stats-report YAML (`<dataset>_stats_report.yaml`) reads those CSVs and produces HTML plus spatial-structure tables. The study workbook (`<study>_study.xlsx`) holds the tables both use. The older names (`pipeline` / `report`, `pipeline_config`) still work.

## Processing YAML

| Setting | Meaning / recommended starting point |
|---|---|
| `study_workbook` | Optional study workbook. Processing reads its `pairs` sheet: `map` yes/no chooses which local (LISA) maps are computed (see [Study workbook](#study-workbook)). |
| `io.zarr_path` | Exact SpatialData store. Input is read only. |
| `io.out_dir` | The dataset's results folder, e.g. `<study>/results/spatial_stats/<dataset>`. Each launcher run creates `<io.out_dir>/<YYYYMMDD-HHMMSS>/analysis/`; nothing is overwritten. |
| `detect.*` | Match the correct DESI table, grid and ROI names; presets differ across the four datasets. |
| `features.metabolite_subset` | Null calculates all input metabolites; a list limits calculation. This is different from report `plot_features`, which limits display only. |
| `analysis.require_tissue_mask` | True demands a mask CSV. A mask restricts which pixels are analysed; whether p-values are shown is set separately (`p_values` in the stats-report YAML). The current study configs use false. |
| `analysis.mask_path` | Independent mask CSV covering every original input pixel. |
| `analysis.mask_source` | Real mask method/version. A `REQUIRED` placeholder deliberately fails. |
| `analysis.allow_existing_outputs` | False. The launcher also fixes this to false. |
| `analysis.detection_thresholds` | Optional calibrated per-feature thresholds for upstream extent summaries. Null/missing is not zero extent. |
| `roi.join_roi`, `label_col`, `roi_group_regex` | Annotate exact polygons and group anatomical types. Preserve individual polygon names for ROI replicates. |
| `roi.distance_halo.radius` | ROI-edge decay radius in the native coordinate system. Separate from the report's autocorrelation bands. |
| `roi.distance_halo.physical_pixel_size_um` | Actual scale used for halo checks. Never assume 100 µm for every acquisition. The current Python preset has one scalar; mixed-pitch halo comparisons need acquisition-aware QC/splitting. |
| `cell.coordinate_system` | Coordinate system that cells and pixels are matched in. One name for a single-section zarr (e.g. `section_1`); `"{sample}"`, quoted, for a zarr holding several sections, each in its own coordinate system. Cell types and areas are matched to cells by section (`region_key`) and instance key, so table row names may restart in every section. |
| `cell.radius_assignment.feature_assignment` | `centroid` in publication presets: counts the typed cells assigned to each pixel, including small cells whose radius misses a pixel centre. `radius` is the explicit legacy alternative. |
| `cell.radius_assignment.pixel_feature_mode` | `counts` in publication presets; do not interpret those columns as simple binary cell presence. |
| `cell.radius_assignment.halo.*` | Cell proximity feature, independent of cell-count features. 1 inside each cell (its true radius, from the cell area, mimicking the cell boundary), then `halo.radius` DESI pixels beyond that boundary with the chosen decay; the same width for every cell type. `cell_radius_scalar` does not apply to the halo; it only sets the radius-rule pixel links. The former `halo.edge` setting was removed (25 Nov 2026). |
| `genes.enabled` | Build gene features from assigned cells. Actual `QC__n_cells` separates no cells from cells with zero selected-panel RNA counts. |
| `weights.type`, `knn_k`, `threshold` | Single-scale Python weights for its Moran/LISA outputs. These do not set the multiscale R report bands. |
| `moran.permutations.enabled`, `n` | Explicit randomization count; zero disables it. Presets use 999 initially. Local inference is unavailable with zero permutations. |
| `moran.seed`, `two_tailed` | Stable seed and declared tail convention. Conversion is validated for ESDA 2.8.1; other versions require revalidation. |
| `moran.outputs.global.*` | Select global summaries. Start with univariate only, then prespecify bivariate pairs. |
| `moran.outputs.local.*` | Local Moran maps. The study configs compute all pairs with 999 permutations in the same run (`analysis/local_bv`); the report embeds the top pairs per tab. In bivariate maps, significance depends only on the second map's neighbourhood. |
| `moran.combine.enabled` | Off by default. Combining map p-values is not an animal-level treatment test. |
| `spearman.*`, `pearson.*` | Descriptive coefficients by default. Pixel independence does not justify biological treatment inference. |

Mask format:

```csv
sample,obs_name,include
section_A,original_pixel_name_0,1
section_A,original_pixel_name_1,0
```

These are format examples, not a mask to use. Every input pixel needs an explicit 0/1 or true/false decision. Alternatively use unique composite `pixel_id,include`. Older exported `pixel_id` columns often contain only the original observation name: combine the exact sample with that name when forming a composite ID. The pipeline checks identities and completeness against the actual input population.

## Stats-report YAML

| Setting | Meaning |
|---|---|
| `processing_config` | Path to the processing YAML for its schema and settings (`pipeline_config`, the older name, still works). Relative report paths resolve from the stats-report YAML's folder. |
| `study_workbook` | Optional study workbook: its `samples`, `features` and `cells` sheets replace `design.sample_metadata`, `metabolites.metadata` and `cell_levels.metadata` (a path given in the YAML wins); `pairs` rows with `show: yes` join `lisa.include`. |
| `p_values` | True (default): p-values, significance stars and intervals are shown throughout the report, including the biological contrasts and the spatial-structure chapter. False: descriptive only. At `stats.level: pixel` neighbouring pixels are not independent, so most tests pass. |
| `out_dir` | Leave unset: the launcher reads the newest complete run of `processing_config` (or `--input-dir`). |
| `output_dir`, `output` | Reports folder (`<study>/results/spatial_stats/reports`) and name stem; the launcher writes `<stem>_<run>.html`. |
| `conditions` | Exact sample names mapped to conditions. Do not infer treatment from arbitrary filename substrings. |
| `design.type` | `paired` for matched donors, `unpaired` for independent control and treated animals. |
| `design.sample_metadata` | CSV (or the workbook's `samples` sheet) with exact `sample,bio_id,condition,sex` columns. Repeated sections of one animal share `bio_id`; different animals do not. Sex is not an animal ID. |
| `tissue.mask` | `none`: masking must already have happened in the pipeline. |
| `genes.no_cells` | `na` for corrected exports with actual `QC__n_cells`. Legacy previews may use zero only to read old files; they do not reinterpret gene zeros as tissue. |
| `stats.level` | Units of the older descriptive chapters: `pixel`, `roi` or `compartment` (one value per section and compartment; the older name `patient` still works). Compartment units are not donors: a condition's correlations then pool its sections. |
| `sections.spatial_structure_only` | True ends after the explained spatial chapter; false keeps later report chapters. |
| `metabolites.metadata`, `display_names` | Feature grouping/labels. Keep unresolved isobaric channel identities (e.g. PGE2/PGD2) explicit. |
| `hotspot.*` | Hotspots of the "Hotspots and bright regions" and "Hotspot neighbourhoods" sections (the spatial-structure chapter's bright patches are defined separately). `rule: area` (default): patches seeded by the top `1 - quantile` of the pixels with signal, grown into touching pixels above `grow_quantile` (0.8) of those pixels, at least `min_width_um`² (or `min_area_mm2` if larger) in area; `rule: width` keeps the older square-block opening. `gate_shuffles` (19; 0 = off): a section's hotspot is kept only if larger than in every shuffle of its values, otherwise the section has no hotspot for that metabolite. `reference: anatomy` (default): cells and genes near a hotspot are compared with the section's own mix at the same distance from each ROI type; `section` = the whole section. `rings_um` (e.g. `[30, 90, 300]`) splits cells and genes into rings out from the hotspot edge; unset = one `radius` rim. Condition values are the mean of the sections. |
| `tiles.size`, `tiles.size_um` | "Correlations on tiles": tile size in DESI pixels, or in µm (`size_um` wins). Several sizes (e.g. `size_um: [90, 300, 900]`) give one tab per size and a comparison of the strongest pairs across sizes. |

## Multiscale structure: `spatial_structure`

| Setting | Default / interpretation |
|---|---|
| `enabled` | True. |
| `distance_mode` | `annulus`: lower < separation ≤ upper; closer pairs are excluded. `cumulative`: include every neighbour up to each upper radius. |
| `breaks_um` | `[0,150,300,600,1200]`. First is shortest tested range; middle bands intermediate; last longest tested. These are relative labels, not universal biological thresholds. |
| `primary_upper_um` | 300; must match an upper break and should be prespecified. |
| `coordinate_step` | 1 for corrMSI raw centroid coordinates; preserves wholly missing native rows/columns. An x/y pair is accepted; null estimates from the observed grid and needs additional QC. |
| `pixel_size_um` | Verified physical native pitch. Null uses only a declared pipeline pitch, with verification still required. |
| `pixel_size_by_sample` | Named sample → pitch mapping overrides the scalar. |
| `common_grid_um` | Optional area-weighted downsampling, never upsampling. Unequal analysis pixel supports block treatment tests. |
| `min_tissue_fraction` | 0.5 of a coarse footprint required; finite-feature coverage is checked too. |
| `roi_majority_fraction` | 0.5; coarse ROI assignment needs strictly more than this fraction of its tissue footprint. Mixed boundaries remain unassigned. |
| `input_mask_verified`, `physical_scale_verified` | QC records shown in the report's QC table. In launcher reports `p_values` decides whether intervals and p-values are shown; only direct calls without `p_values` still require both flags. The launcher checks a masked source manifest when mask verification is asserted. |
| `replicate_level` | `donor` means donor/animal whole-section metrics averaged equally within biological replicate. `roi` means polygon-specific I. `pixel` means local contributions whose section mean equals global I. |
| `inference` | How p-values are computed (`p_values` decides whether): `biological` averages selected units within section then sections within animal/donor; paired t or unpaired treatment + optional sex with HC3 uncertainty. `selected_units` assumes independent selected points and is exploratory. (`none` was removed: use `p_values: false`.) |
| `adjust_sex` | True for an adequately replicated, verified unpaired mouse design; irrelevant to paired donor blocking. Unknown sex cannot support sex adjustment. |
| `detection_thresholds` | Calibrated per-feature detection thresholds. Missing extent is shown as unavailable. |
| `detection_check`, `detection_sims`, `detection_seed` | True, 20, 1. With two conditions, the higher-signal condition's sections are re-simulated at the other condition's mean signal, pixel-to-pixel noise and detection floor, and Moran's I is recomputed ("Detection check" in the treatment-by-band subsection, `detection.csv`). A change that vanishes after matching follows abundance, not layout. All of the other condition's pixel-to-pixel variation counts as noise, so the check leans towards "explained by abundance". |
| `patch_quantile` | 0.9. Exact top-fraction signal share is distinct from the strict quantile bright mask; ties affect mask coverage. |
| `patch_thresholds` | Absolute per-feature bright threshold, if supplied, overrides the quantile mask. It is separate from detection thresholds. |
| `patch_connectivity` | 8 (corners connect) or 4 (shared edges only). |
| `min_patch_area_um2` | 0; retains one-pixel components. Raise only with a declared rationale. |
| `min_pixels` | 20 finite pixels for a map/ROI summary used in inference. |
| `plot_features`, `map_features` | Choose displayed features; all detected metabolites are still calculated. |
| `map_max_samples` | 6 example sections. |
| `pixel_display_max`, `pixel_export_max` | 1500 / 5000 per section × feature × band. Only display/CSV rows are thinned; all finite points enter calculations/tests. Null retains all. |
| `max_grid_cells`, `max_fft_cells` | Bounding raster/FFT guards, default 2,000,000 / 16,777,216. Pixel mode can need substantial memory; batch metabolite subsets if necessary. |
| `output_dir` | Settings/input/code-hashed spatial cache. The launcher uses `<run>/spatial_structure_cache`. |

No log transform is applied to Moran's I or ΔI. Uniform maps are undefined, not zero. Bright/dim neighbour similarity is not a physical diffusion measurement. Patch areas count analysis-pixel footprints; coarse partial pixels are not microscopic fraction-weighted tissue areas.

## Study workbook

One `.xlsx` per study in `<study>/scripts/spatial_stats/` (e.g. `my_study.xlsx`), named in both YAMLs with `study_workbook:`. Sheet names are not case sensitive; every sheet is optional; keep the column names in row 1.

| Sheet | Columns | Used for |
|---|---|---|
| `samples` | `sample`, `bio_id`, `condition`, `sex` (+ `status`) | design and biological IDs (was `sample_metadata.csv`) |
| `features` | `Feature`, `Display_name`, `Group`, ... | metabolite names, groups and order (was `feature_metadata.csv`) |
| `cells` | `Cell_type`, `Lineage` (+ `Notes`) | cell-type groups (was `cell_metadata.csv`) |
| `pairs` | `dataset`, `feature`, `partner`, `partner_type`, `map`, `show` | `dataset` is the results-folder name (e.g. `run_a`; blank = all). `map` yes/no: compute the LISA map; when every row of one partner type says yes, all pairs of that type are mapped. `show` yes: always show the map in the report, and the pair in "Across tile sizes". |

Other sheets (README, notes) are ignored. Each run keeps what it used: processing writes the pair lists into `pipeline_config_used.yaml`; a stats report copies the sheets as CSVs into its report folder (`study_workbook/`). Settings that are not tables stay in the YAMLs.

## Direct commands for developers

The classic entrypoints remain available:

```powershell
corrmsi.bat processing path\dataset_processing.yaml     # recommended: checked, versioned run
python -m corrmsi.run_desi_from_config path\dataset_processing.yaml   # direct, from the repo root
Rscript report\render_report.R path\dataset_stats_report.yaml         # no study workbook: CSV paths only
```

Direct Python pipeline paths historically depend on the working directory. The launcher resolves input paths against the source YAML, freezes absolute resolved paths, and selects a new output directory. The R renderer resolves report paths relative to its YAML.

`corrmsi/biological_summary.py` is a mean-intensity CLI; report mode runs it automatically into `<run>/analysis/biological/` when the report has two conditions. It aggregates equal section means within biological replicate before log2 intensity contrasts; it is not the raw-I treatment comparison. The launcher passes `--show-p-values` when the stats-report YAML has `p_values: true` (the default) and `--exploratory-unmasked` (estimates only) when it is false; called directly without either, it requires a masked upstream manifest.
