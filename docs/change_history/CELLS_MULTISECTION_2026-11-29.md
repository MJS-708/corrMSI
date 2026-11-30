# Cells in multi-section zarrs, new names, p-value switch, study workbook — 29 November 2026

## Cell types in multi-section zarrs

A zarr can hold one cell-type table for several sections. The cell step had only been run on
one-section zarrs and could not run on such a table.

| Problem | Fix |
|---|---|
| Cell types and areas were matched to cells by table row name. Such a table can restart its names at 0 in every section, so the lookup stopped with a length-mismatch error (and could mix sections). | `align_series_to_shapes` uses the rows of the cells' own section (`region_key`) matched by `instance_key`. Repeated names without a region annotation now fail with a clear message instead of mismatching. Shapes without a table row are left out. |
| `cell.coordinate_system` took one name for every section. | `"{sample}"` means each section's own coordinate system. A single name still works as before. |
| Pixel positions for the cell step were looked up by table row name in the grid. | Each pixel's own grid centre is mapped with the grid's affine. Row names no longer have to equal grid IDs. |
| A section without its own cell shapes silently used the first section's cells. | With several sections this now stops the run; a single cell-shape element still serves a one-section zarr. |
| Cell area could come from the first table with an `Area` column (a gene table can have one too). | Area comes from the cell-type table when it has one. |
| The cell-vs-pixel unit check looked at the last section only. | All sections are checked. |

One-section runs are unchanged: on an existing one-section zarr the new lookup returns the same type
and area for every cell, and pixel positions agree to 7e-12.

Tests: `tests/smoke_cells_multisection.py` (two sections, repeated row names, different scales, one
dropped type) and four regressions in `tests/test_publication_regressions.py`.

## Names

| Before | Now |
|---|---|
| `<dataset>_pipeline.yaml` and its bat | `<dataset>_processing.yaml` and `<dataset>_processing.bat` |
| `<dataset>_report.yaml` and its bat | `<dataset>_stats_report.yaml` and `<dataset>_stats_report.bat` |
| `corrmsi.bat pipeline` / `report` | `corrmsi.bat processing` / `stats_report` |
| `pipeline_config:` in a report YAML | `processing_config:` |
| `templates/pipeline_example.yaml`, `pipeline_focused_lisa.yaml`, `report_template.yaml` | `processing_example.yaml`, `processing_focused_lisa.yaml`, `stats_report_template.yaml` |

The older words and `pipeline_config` still work. Inside a run folder the file names are unchanged
(`pipeline_config_used.yaml`, `pipeline.log`), so older runs stay readable.

## p-values: one switch

`p_values: true|false` in the stats-report YAML, default true, decides whether p-values, significance
stars and intervals are shown everywhere in the report. That includes the donor/animal contrasts
(`biological_summary --show-p-values`) and the spatial-structure chapter. A tissue mask no longer
decides this. In the spatial-structure chapter, `inference` only chooses how p-values are computed,
and `input_mask_verified` / `physical_scale_verified` are QC records. At `stats.level: pixel`
neighbouring pixels are not independent, so most tests pass; the report says so next to the stars.

Two leftover texts were fixed later the same day, after the first re-render showed them:
- Section 3.2 (donor/animal contrasts) had said intervals and p-values need a tissue-masked run. It now
  follows the switch: 95% t-intervals, with p and BH q in the table.
- The run note had called unmasked runs "exploratory output". It now says "no tissue mask: every
  pixel of the grid is analysed".

An optional `analysis.mask_path` still restricts which pixels are analysed.

### Forest plot axis (30 Nov)

With two or three donors/animals per group a few t-intervals in section 3.2 are tens of log2 units
wide (up to about ±40). The plot's
x axis stretched to fit them, so every other point sat in the middle and the tick labels
overprinted. Now:
- The axis covers every point estimate and at least ×1/4 to ×4.
- An interval that reaches past the axis edge is cut there and ends in an arrow, and the subtitle
  says so.
- There are at most five ticks, kept away from the panel edges.

The numbers in the table are unchanged. The stats reports with two conditions were re-rendered;
one-condition reports have no such plot.

## Study workbook

One `<study>_study.xlsx` per study (`study_workbook:` in both YAMLs), read by the launcher without an
Excel package (`corrmsi/study_workbook.py`):

- **Sheets:** `samples`, `features` and `cells` replace the three CSVs. `pairs` lists every metabolite
  pair per dataset, with `map` (compute the LISA map) and `show` (always show it in the report).
- **What a run keeps:** processing writes the resulting pair lists into its frozen config. A stats
  report copies the sheets as CSVs into its report folder.
- **Built for the existing studies from their CSVs and run outputs.** Every pair is set to `map: yes`,
  the same as before.
- **The replaced CSVs** are in `scripts/spatial_stats/_archive_2026-11-29/`.

Tests: five launcher tests (names, workbook reading, pairs, report tables, bad values) and two R
checks for the p-value switch.

## Study configuration

- **Tissue:** a multi-section zarr can arrive already cut to hand-drawn tissue outlines, so no separate
  mask file is needed. ImageJ `.roi` outlines store coordinates above 32,767 as unsigned 16-bit
  values; read them as unsigned.
- **Cells on:**
  - unassigned and doublet labels dropped; cells counted where their centre falls;
  - a halo beyond each cell's true radius;
  - metabolite × cell outputs for Spearman, Pearson, global Moran and LISA.
- **Report:** the workbook's `cells` sheet groups the cell types into lineages.
