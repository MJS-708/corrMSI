# corrMSI — handover for software collaboration

24 November 2026

The revision consolidates the audited Python pipeline fixes, the multiscale spatial-analysis report and a repeatable launch workflow. The main question is whether challenge changes an individual metabolite's spatial organisation, while separating amount, detected area and connected bright-region structure.

The numerical changes correct identity, geometry, missing-data and spatial-weight problems that can affect biological interpretation. They were prepared from the existing working files, which already contained uncommitted changes; the baseline is not Git HEAD. The installation package preserves those files before applying the revision. No commit, reset, merge, push or message to collaborators is performed automatically.

## Main implementation changes

- Python helpers preserve ROI holes/components, use sample-aware cell identity, correct full-grid spacing and nearest-edge halo logic, validate coordinate systems and use finite cases without mean filling.
- The runner applies one independent tissue mask before analytical outputs, exports actual assigned-cell counts separately from panel-RNA counts, protects previous results and records provenance. Publication presets use assigned-pixel cell counts; radius features remain a documented legacy alternative.
- Permutations, seeds and tail conventions are explicit. The doubled smaller-tail conversion is tested against ESDA 2.8.1; do not upgrade the library without revalidating its alternative/p-value API.
- Pixel correlations are descriptive by default. `biological_summary.py` performs independent donor/animal mean-intensity comparisons after equal section weighting. It uses log2 signal and must not be reused blindly for Moran's I.
- `report/spatial_structure.R` adds masked distance-band/cumulative Moran profiles, calibrated extent, concentration and connected-region metrics, raw-metric treatment contrasts and separate BH families. It supports donor/animal, ROI and pixel contributions. Biological inference is the default; selected-point independence is explicit and exploratory.
- `report/spatial_reading_guide.R` and the Rmd explain the calculations and denominators. Display conversion to percent does not change stored fractions or inference. Uniform fields, missing calibration, censored range and insufficient replication are handled explicitly.
- The launcher separates preview, pipeline and report modes, resolves input paths, freezes a per-run config, selects new output directories and records logs/manifests. It checks required masks before expensive processing and checks a masked source manifest when a report asserts mask verification.

The complete [file/change/reason/impact table](ALL_CHANGES.html) is supplied as HTML, Markdown and CSV. [Settings](SETTINGS.html) distinguishes Python weights, cell/ROI halos and R physical-distance bands; these are separate parameters.

## Running the revision

From the corrMSI folder:

```powershell
.\run_corrmsi.bat -Mode check -Study <study>
.\run_corrmsi.bat -Mode preview -Study <study>
.\run_corrmsi.bat -Mode tests
```

For corrected data, edit `configs/studies/<study>/pipeline.yaml`, supply the real independent mask and verify acquisition scale. Run pipeline mode, then pass its `analysis` directory to report mode with `-InputDir`. Configure biological identities in `sample_metadata.csv`. The classic Python and Rscript entrypoints remain available. `START_HERE.html` contains the operator walkthrough.

## Validation and current limits

The consolidated release has been exercised through the launcher: 24 focused Python numerical/identity regressions, eight new operational tests, 63 R spatial checks, a tiny real SpatialData masked integration run, a reading-guide check and a full synthetic Rmd render. Reports from earlier exports also render end to end. These checks verify software behaviour and output populations; they do not constitute a corrected production cohort analysis.

The original notebooks are preserved as provenance. Helper corrections intentionally depart from reproduced legacy defects; notebook code/output cells have not been synchronised. When returning to notebooks, import the corrected functions and explicit masks/metadata rather than copying old implementations back. See `NOTEBOOK_SYNC.md`.

The immediate data work is independent tissue masks, verified biological IDs, acquisition pitch mapping and registration QC. Pilot sections and a larger cohort are separate datasets; the cohort's co-registration is incomplete. Several acquisitions of one donor's section (merged and native polarity) do not add biological replication.

Before publication, assess grid/mask/density and signal-to-noise sensitivity, especially possible collapse, inflammatory or other abnormal histology. A bright region is not a histological diagnosis. Retain the ambiguity of isobaric channels (e.g. PGE2/PGD2). Same/adjacent sections, circular cell-radius approximations and nearest-centre gene placement limit cellular-source claims. The Python halo QC currently has a scalar physical pitch while the R structure module supports per-sample pitch; mixed-pitch acquisition comparisons need explicit harmonization or splitting.

The tested core environment is Python 3.11.14, spatialdata 0.5.0, zarr 2.18.7, ESDA 2.8.1 and R 4.6.2 on Windows. Complete tested versions are in `environment_tested.json`; `requirements-tested.txt` is a pinned core list, not a full cross-platform solver lock. No environment was upgraded.

## Review / integration priorities

1. Review the supplied patch against the actual pre-install working snapshot, including the formerly untracked report code. Decide commits/branching with the owner; the live Git index is left untouched.
2. Review effect estimands, small-n uncertainty and the distinction between map randomization and biological treatment inference.
3. Reconcile notebook prototypes with corrected library behaviour; consider migrating the general reusable R methods into a package/module with smaller report responsibilities.
4. Validate a complete masked, registered cohort run with known acquisition supports. Quantify registration uncertainty and retain independent histology labels.
5. Extend performance validation for large pixel-level views; display thinning does not reduce the underlying point-level calculation population.

The installation and cleanup plan is reversible. Original working files, notebooks, generated checkpoints and prior outputs remain recoverable; [validation and rollback](VALIDATION_AND_ROLLBACK.html) explains the records. The collaborator ZIP contains reviewed source and docs, not the private full working-folder backup or research data.
