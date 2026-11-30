# Package restructure and study clean-up — 24 November 2026

Made after reviewing the 24 Nov handover. The analysis code is unchanged apart from one opt-in setting (below).
Backups, a move log and `ROLLBACK.ps1` are kept in a local backup folder outside this repository. On 25 Nov, after the new runs had completed, the archived study files and old results were deleted. Zips of the code and of the study scripts remain in the backup folder.

## Repository layout

| Before | After |
|---|---|
| `desi_spatial_helpers.py`, `run_desi_from_config.py`, `publication_utils.py`, `biological_summary.py` (root) | `corrmsi/` package (modules still import each other by plain name; `corrmsi/__init__.py` adds the folder to `sys.path`) |
| `tools/run_corrmsi.py`, `run_corrmsi.bat/.ps1`, `run_publication.ps1` | `corrmsi/run_corrmsi.py` + one root `corrmsi.bat` (`check`, `pipeline`, `report`, `tests`) |
| `tools/check_report_environment.R` | `report/check_report_environment.R` |
| `configs/example_*.yaml`, `report/report_config_template.yaml` | `templates/` |
| `configs/studies/`, `configs/previews/`, `configs/studies.yaml` | removed from the repo (in the backup); study configs now live in each study |
| `NOTEBOOK_SYNC.md`, `report/SPATIAL_STRUCTURE.md`, `report/READING_GUIDE_CHANGES.md` | `docs/`, `docs/change_history/` |
| local figures, outputs and working files | `_local/` (ignored) |

## Launcher behaviour

- `pipeline`: writes `<io.out_dir>/<YYYYMMDD-HHMMSS>/analysis/` with the frozen config, log and manifest. A new run never overwrites an old one.
- `report`:
  - reads the newest complete run, or the run given with `--input-dir`;
  - runs `biological_summary` into `analysis/biological/`; a failure here does not stop the report;
  - writes `<stem>_<run>.html` to `<study>/results/spatial_stats/reports/`.
- Configs without a tissue mask (`analysis.require_tissue_mask: false`) pass the checks and are reported as descriptive.

## Studies

- Each study's `scripts/spatial_stats/`:
  - one pipeline YAML and one report YAML per dataset, one bat per run, a check bat and the metadata CSVs;
  - the superseded files were archived and then deleted on 25 Nov (copies are in the backup zips);
  - each pipeline computes all-pairs local Moran with 999 permutations in the same run;
  - no study requires a mask; airspace pixels stay in the analysis where the study wants them.
- `sample_metadata.csv`: each section's condition, and animal IDs and sexes from the cohort inventory.
- **Results**: earlier results (including the all-pairs LISA folders) were archived, then deleted on 25 Nov once the new runs had completed.

## Report

- Restored the descriptive "Clustering and hotspots" section (per-section Moran's I, concentration × clumping, hotspots relative to anatomy, hotspot strength vs extent). It compares Ctrl with treated, with no test.
- Added the note on bivariate LISA: significance depends only on the second map's neighbourhood.
- Section 3.2 plots donor/animal contrasts from `biological_summary` (descriptive when unmasked).
- Fixed the hotspot table so it no longer fails when a run has no ROI types.
- Fixed "Metabolite ratios" failing with `object 'MM_UNITS' not found` whenever `ratios:` is set. The handover had removed the mixed-model chunk that defined it. The per-unit ratio plot is kept and stays descriptive: there is no mixed-model table.

## Code

- `cell.radius_assignment.halo.edge` is `effective_radius` by default (unchanged behaviour: cell radius × `cell_radius_scalar`); setting it to `cell_radius` measures from the radius derived from the cell area. *Superseded 25 Nov 2026: the setting was removed and the halo always starts at the true cell radius (see REPORT_REWORK_2026-11-25.md).*

## Verified

- Launcher tests (11), Python regression tests (24), the tiny pipeline smoke test, the R report checks and the synthetic report render all pass after the move.
- Cut-down runs of every dataset (3 metabolites, 99 permutations) went end to end through `corrmsi.bat`: pipeline, donor/animal contrasts and every report, including a pixel-level one.
- The full runs of every dataset (all pairs, 999 permutations) completed on 24–25 Nov, together with their reports.
