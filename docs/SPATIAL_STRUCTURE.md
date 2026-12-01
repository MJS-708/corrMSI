# Spatial structure and treatment

The first numbered chapter of `spatial_report.Rmd` now calculates distance-dependent order, concentration, detected extent, connected-patch metrics, treatment differences and example maps together. Algorithms live in `spatial_structure.R`; `render_report.R` finds that helper even when knitting in a private working folder. The Python pipeline remains the source of the independently masked pixel table.

## The two choices

```yaml
spatial_structure:
  replicate_level: donor       # donor | roi | pixel
  inference: biological        # biological | selected_units (p_values decides whether p-values are shown)
```

| View | Point / estimand | Biological inference |
|---|---|---|
| `donor` | Whole-section global I, averaged equally across sections of each donor/animal and condition | One value per independent donor/animal; paired differences or unpaired treatment + optional sex model |
| `roi` | Global I calculated using only pixels inside each annotated polygon | Equal ROI means within section, then equal section means within donor/animal |
| `pixel` | Local standardized cross-product, using that section's mean and variance | Pixel mean within section equals global I; equal section weights within donor/animal |

`selected_units` fits the selected ROI/pixel values while assuming independent residuals; it is explicitly exploratory. For matched designs with multiple donors it includes donor intercepts, because individual pixels/ROIs are not paired across sections. With one donor the model has only the treatment term; its point-level test provides no independent donor replication. It still does not account for residual spatial or within-section dependence. In `donor` view both inference choices use the biological averages, keeping repeated sections within the same donor. Use `biological` for biological claims. All tables report the independent biological count as well as the point count.

Patch metrics belong to a section or ROI; they are not tested as separate measurements for each pixel. In pixel view they are plotted descriptively per section, while the local-order contributions receive the chosen treatment comparison. To test treatment changes in patch metrics choose `donor` or `roi` with biological inference.

The older `stats.level: pixel | roi | patient` still controls the report's other descriptive chapters. Its legacy `patient` means section × compartment, not true donor aggregation. The new spatial chapter uses the explicit `spatial_structure.replicate_level` setting instead.

## Distances and physical support

```yaml
spatial_structure:
  distance_mode: annulus       # annulus | cumulative
  breaks_um: [0, 150, 300, 600, 1200]
  primary_upper_um: 300        # select before examining treatment effects
  pixel_size_um: 100           # example only: verify the actual acquisition pitch
  pixel_size_by_sample: null   # {section_A: 33, section_B: 40}
  coordinate_step: 1           # x/y lattice-coordinate increment per native pixel
  common_grid_um: null         # optional area-weighted downsampling, >= every native pitch
  min_tissue_fraction: 0.5
  input_mask_verified: false
  physical_scale_verified: false
```

Annular bands use `lower < distance <= upper`; cumulative weights use `0 < distance <= upper`. The zero-distance self-weight is always excluded. These distances are independent of the cell/ROI halo radii. Square, regular DESI lattices are required; this helper is not a general point-cloud or anisotropic-pixel implementation. Coordinates are converted from native lattice steps to a declared physical pitch. `coordinate_step: 1` matches corrMSI's raw centroid lattice; an explicit x/y pair is also accepted. This preserves gaps even when tissue masking removes entire rows or columns. Null estimates spacing from the full observed grid and needs extra QC when complete rows/columns are absent. Every ROI retains its parent section's spacing.

Binary spatial weights are row-standardized. Zero-padded linear FFT convolution computes exactly the same neighbour sums as explicit Euclidean-distance weights, without circular wrap. Missing pixels and holes remain absent. Islands do not contribute to S0; the signal mean and population variance use all finite pixels. Uniform maps have undefined I. Local contributions are `z_i * mean(neighbour z) / population_variance`; their mean over non-island pixels equals global I. They are not local-Moran randomization p-values or high–high classifications.

Different native pitches imply different spatial support even at the same physical neighbour distance. Tests are blocked until analysis pixel sizes agree, optionally after area-weighted downsampling. Downsampling accounts for exact square-footprint overlaps and finite-feature area; it never upsamples. Coarse ROI labels require a polygon to cover strictly more than 50% of the coarse pixel's tissue area, leaving mixed boundaries unassigned. Each section is anchored at its own bounding edge: examine grid-phase and mask sensitivity before publication.

First zero crossings of the expected-null-centred annular profile are descriptive, linearly interpolated between band midpoints. A still-positive final band gives a right-censored bound, not a measured range; a missing band or nonpositive first band has no range estimate. Cumulative curves do not receive a range estimate. Range bounds are not passed to ordinary treatment t-tests. Extend the distance list if the tested window does not reach a drop-off.

## Concentration and patches

```yaml
spatial_structure:
  detection_thresholds: null   # {feature: calibrated detection threshold}
  patch_thresholds: null       # {feature: absolute bright-patch threshold}
  patch_quantile: 0.9
  patch_connectivity: 8        # 4 | 8
  min_patch_area_um2: 0
  min_pixels: 20
```

Intensity and spatial order are separate. Concentration is the fraction of total nonnegative signal in the brightest `ceiling((1 - patch_quantile) * N)` pixels, with the actual selected fraction exported. Detected extent is the fraction above a calibrated threshold; missing thresholds give missing extent, not a zero estimate. Above-zero fraction is exported separately.

An absolute patch threshold, when supplied, takes precedence over the within-map quantile. The quantile rule uses strictly greater values, so ties do not create arbitrary patches. Patches are connected bright pixels; their physical areas, count/density, median/largest area, singleton fraction and largest-patch share are exported along with threshold and retained fraction. Optional minimum area is applied after connected components are identified. A quantile mask does not establish an absolute detection area. No universal diffuse/patchy/focal classifier is imposed.

Patch areas and densities use retained analysis-pixel footprints (`count × pitch²`); extent is the fraction of retained finite analysis pixels. After downsampling these are grid-footprint measurements, not fraction-weighted microscopic tissue areas. Check boundary/mask and grid-phase sensitivity before interpreting absolute areas.

## Inference and outputs

I and morphology contrasts use raw metric differences, without log-transforming I. Biological summaries give sections equal weight. Paired tests use the paired difference and t uncertainty. Unpaired models optionally adjust for sex and use HC3 covariance with residual degrees of freedom. Small-n intervals, as with a few donors or animals, require strong distributional assumptions. Higher signal-to-noise after treatment can change apparent order even when simple intensity scaling alone would leave I invariant.

The primary BH family covers metabolites at the declared primary distance; a profile family covers every metabolite × distance and a secondary family covers other metrics. No pixel-level spatial p-values are generated. In launcher reports, `p_values` in the stats-report YAML decides whether p-values and intervals are shown; it replaces the mask and physical-scale gates, so `p_values: true` is not a QC statement. Missing biological IDs, inconsistent metadata or unequal pixel support still suppress p-values and intervals. Direct calls of the helper without `p_values` also require `input_mask_verified` and `physical_scale_verified`. The verification flags are records of actual QC, not a substitute for performing it.

Derived CSVs and an RDS cache go to `spatial_structure.output_dir/<hash>/`, defaulting under the report output folder. The cache key includes pixel-input SHA256, feature list, metadata, settings and helper-code SHA256. Exported tables are `profiles`, `metrics`, `biological_values`, `contrasts`, `qc`, and `selected_units`; provenance records R/package versions and the settings. The pixel CSV and on-screen points can be thinned deterministically for size; calculations and tests always use all finite selected units. Set display/export limits to null to include every point.

Pixel view retains all selected local contributions in memory. For large cohorts, run a limited metabolite subset per batch if needed; display/export thinning does not reduce the calculation population or its memory requirement. Donor and ROI views avoid storing every pixel contribution.

Set `sections.spatial_structure_only: true` for a focused HTML ending after this chapter; false keeps all later report chapters. Select `plot_features` and `map_features` for readability; all detected metabolites are still calculated and exported.

Tests: `Rscript tests/test_spatial_structure.R` verifies explicit distance weights, missing pixels, patch geometry, physical downsampling, treatment statistics, replicate modes, eligibility gates and plot rendering. R packages: dplyr, tidyr, ggplot2, digest, Matrix, jsonlite; the enclosing report retains its existing dependencies.

Method references: [PySAL Moran](https://pysal.org/esda/stable/generated/esda.Moran.html), [R FFT](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/fft.html). The helper does not depend on the current online PySAL version.
