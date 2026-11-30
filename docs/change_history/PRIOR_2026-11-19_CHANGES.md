# corrMSI staged corrections — 19 November 2026

This is a review copy made from the **current, already modified working files**, not from Git HEAD. The live corrMSI checkout, study scripts, Zarr stores and existing reports have not been replaced. The baseline is preserved in `../baseline`. Use the forward/reverse patch and hash manifest supplied in `../outputs` to review or adopt this change. These are filesystem-staged changes; the live repository's Git index was not altered.

## Corrections

| Area | Correction and consequence |
|---|---|
| Cell identity | CELL features and the legacy gene mapper join on sample + local cell index. Ambiguous identities fail instead of mixing samples. The current spatial gene mapper remains the preferred route. |
| Small-cell coverage | Publication configs count each typed cell in its assigned pixel, rather than requiring its radius to hit a pixel centre. Export the actual feature-assignment links separately. Radius features remain an explicit legacy mode. Halos use geometric edge distance independently of cell-count features. |
| ROI geometry | Preserve polygon holes and all disconnected components; invalid repairs with non-polygonal remnants require review. This intentionally changes the older notebook's exterior-only / largest-piece behaviour. |
| Cell halos | Find the closest **edge** among all cells capable of affecting a pixel, rather than subtracting a radius from the closest centroid. Radii must be finite and non-negative. These remain circular effective-radius approximations. |
| Weights | Estimate spacing by querying a subset against the complete grid. Version the weights-cache key to prevent reuse of the earlier thinned-grid estimate. |
| Permutations | Always pass the declared integer, including zero. Stable seeds are keyed to sample and feature/pair. Local inference is unavailable when permutations are disabled; it is not reported as “no significant pixels.” |
| Tail convention | Explicitly use two-sided analytic global p-values and a declared doubled-minimum-tail permutation convention by default. Preserve raw global permutation p separately. The conversion is validated for ESDA 2.8.1; the runner fails on a different version for permutation inference until revalidated. This is not a new absolute-deviation randomisation test. |
| Missing genes | Global/local Moran use complete cases, rebuilding weights for the observed population; they no longer replace missing observations with their mean. |
| Cell versus RNA coverage | Export actual assigned `QC__n_cells`, independently of whether the selected gene panel has zero counts. No-cell gene measurements are missing; zero-count cells remain real cells. `QC__gene_sum` is for the selected genes, not a full-transcriptome total. |
| One analysis population | Apply an external, independently derived tissue mask before analytical CSVs, hotspot summaries, global/local Moran and pairwise summaries. Validate coverage of every input pixel and write an inclusion ledger. Reporting-side gene-detection masks are rejected. |
| Tissue terminology | Outside annotated ROIs defaults to “outside ROIs,” not validated parenchyma. A validated reference can be named explicitly. |
| Diffuse versus focal | Export separately mean signal, above-zero fraction, calibrated detected extent (missing without a threshold) and brightest-decile signal share. A tied quantile does not manufacture detected area. These do not measure physical diffusion. |
| Treatment inference | Pixel Pearson/Spearman coefficients are descriptive by default. The report's pooled correlation p-values, ROI stars and ROI-level mixed-model treatment inference are removed. Combined Moran output is opt-in and is not an animal-level treatment test. |
| Biological effects | `biological_summary.py` requires an explicit biological-ID manifest. Average section means within animal/donor and condition. Use paired donor differences or animal-level OLS, optionally adjusted for sex, with HC3 uncertainty; compartment interactions are also formed at biological level. One BH family covers all requested contrasts. A tissue-masked run manifest is required for CLI inference. |
| Pairing | Reports require explicit sample metadata for pairing; sex labels cannot masquerade as animal IDs. Renamed-section IDs are left for verification. |
| Spatial coordinates | Require the requested common coordinate system; do not silently switch to a different transform or merge raw lattices without explicit confirmation. DESI observations require region/instance annotations by default. |
| QC | Pass the selected acquisition's grid to overlays and retain the analysed observation IDs. Old positive-mode QC could select a different grid. QC overlays are alignment diagnostics made before the final analysis mask; the inclusion ledger defines the analytical population. |
| Report provenance | New configs do not import old all-pair LISA maps. External LISA directories are rejected to avoid mixing masks/runs. Bivariate Moran heatmaps are not mirrored as if symmetric. ROC defaults off and is labelled apparent/exploratory if enabled. |
| Reproducibility | Protect non-empty pipeline outputs, record code/config/mask hashes and package versions, and fingerprint Zarr **metadata** explicitly without claiming a checksum of all chunks. The launcher keeps Numba caches in a writable local directory. |

## What was verified

- **24 focused regression tests** cover real ESDA calls with fixed seeds and zero permutations, sample-local cell IDs, small-cell coverage, holes/multipart ROIs, nearest edges, full-grid spacing, actual zero-panel cell counts, mask validation, and biological degrees of freedom. The final test log records the result.
- A **real, tiny SpatialData pipeline run passed**: 32 input pixels, 24 retained by an explicit fixture mask, deliberately shuffled observations, two samples, global/local statistics, per-pixel maps, descriptive correlations, provenance and protection against overwriting a prior run. It is synthetic software validation, not biological evidence.
- All report R chunks and the renderer were syntax-checked, and the small synthetic report rendered successfully. Empty ROI/hotspot cases and group typing are handled. See `../build/report_validation.json` and `../build/report_smoke.log`; production reports have not been regenerated.
- The two final PowerPoints were structurally checked, re-imported, rendered and visually reviewed; native charts carry editable embedded data.

## Production inputs still required

The code has **not** been run across the full stores with new masks. Complete the cohort co-registration and verify animal IDs, acquisition pitch/units, polarity and same/adjacent-section relationships. Supply independent H&E/DAPI tissue masks; transcript detection is not a tissue mask. Review landmark error, ROI completeness and the relation between table cell-area units and transformed cell coordinates. The nearest-centre gene assignment remains an explicit approximation (0.75 of pixel spacing), not exact polygon containment. Native positive and merged acquisitions remain different resolutions.

Mask CSV format is `sample,obs_name,include` (include 0/1 or true/false), or a unique composite `pixel_id,include`. `obs_name` is the original DESI observation name: older combined CSVs label that bare name `pixel_id`; prepend `sample__` if using the composite format. Missing masks fail preflight. Audit cell-link tables retain their pre-mask mapping population; analytical pixels and statistics use the retained-pixel ledger.

Default publication configs intentionally avoid all-pairs significance maps and combined map inference. They use 999 permutations for initial global summaries, local inference off and a fixed seed. If local inference is needed, prespecify pairs, spatial null, testing family and enough permutations for the required resolution; two-sided minimum attainable p is approximately `2/(B+1)`. Random-label map nulls do not control for shared anatomy or spatially structured covariates. Spatial shifts/block controls and biological replication remain necessary for neighbourhood claims.

The statistical summaries are a primary starting point, not a claim that small-n t intervals are assumption-free. Treat sex interactions, post-selected classifiers, rare-cell sources, mediation, enzyme activity and causal protection as separate analyses requiring appropriate evidence. Whole-tissue LC–MS agreement requires genuinely matched material and compatible units. Do not rename an unresolved PG channel as chemically pure PGE2.

## Suggested adoption

1. Read the approval sheet and patch; the baseline includes the pre-existing user edits.
2. Check the live source hashes against `change_manifest.json`. The supplied patch was checked against that baseline.
3. Apply the forward patch from the live repository only after deciding to adopt it; use a separate branch/commit and preserve the existing working changes. The review copy can also be run without adopting it.
4. Fill the required masks and explicit metadata under `configs/publication`; fix coordinate registration/units where a strict check identifies ambiguity.
5. Launch a new output version with `run_publication.ps1 -ConfigPath <absolute config path>`. Do not point it at an existing report directory.
6. Run `biological_summary.py` on the verified masked exports with the explicit design and reference/treatment labels, then render a corrected report into a new output filename.

For rollback after adoption, use the supplied reverse patch only while the adopted files still match this staged version. If there are later edits, reverse on a branch or restore the preserved baseline selectively; do not overwrite subsequent work. No rollback is necessary to the live checkout now because it has not been modified.
