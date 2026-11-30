# Validation, cleanup and rollback

The release is checked in an isolated copy before installation. The new launcher runs a tiny real SpatialData fixture, the existing focused Python and R regressions, report-reading checks and a full synthetic report render. Previews of existing datasets are also rendered through the launcher from real exports. They remain descriptive; this software validation is not a production biological result.

```powershell
.\run_corrmsi.bat -Mode tests
```

Each test launch writes its own timestamped folder under `.test-output/` by default, or under `-OutputRoot`. The source tree does not receive fixtures, temporary Zarr stores or R figures. Normal launchers suppress Python bytecode in the source folder and keep Numba caches in the local temporary directory. No packages are automatically upgraded.

The tested package versions are captured in `docs/environment_tested.json` and `requirements-tested.txt`. ESDA 2.8.1 is required for the declared permutation-tail conversion. The pinned file is a tested core-package list, not a complete cross-platform environment solver lock.

## Installation records

The handover bundle (kept outside this repository) contained the prepared release, validation evidence, full pre-install file backup, change manifest and installation/rollback scripts. The backup includes pre-existing uncommitted work; the baseline is not assumed to equal Git HEAD. Backup contents are private working material and are excluded from the collaborator ZIP.

Only named release files are installed. Source notebooks, local output and figure folders, spreadsheets, existing archives and data stores are retained. Loose `Rplots.pdf`, `__pycache__/` and `.ipynb_checkpoints/` are moved to the external handover archive after backup; checkpoint-only notebooks remain recoverable. No source notebook is deleted.

The installer checks current hashes against the prepared snapshot before changing files. It verifies installed hashes and records moved items. The live Git index is not staged or reset, and no commit or push is made. Existing tracked changes and new files can be reviewed by the collaborator before committing.

## Rollback

Use the handover bundle's `restore_release.ps1` with its matching deployment plan. It first checks that installed files have not acquired new edits. It preserves the deployed version externally, restores original file bytes, and moves archived generated items back. A mismatched hash stops rollback so later work is not overwritten. Applying and undoing the same plan on an isolated copy is verified before the live operation.

The supplied source patch is relative to the actual pre-install working files, including the previously untracked report folder. Earlier review bundles and paper-planning outputs remain at their original paths so existing links still work.

## Limits to carry into biological analysis

- Full Zarr stores have not yet been rerun with newly validated independent masks.
- Pilot section labels are not verified independent animal identities. A larger cohort is a separate dataset whose co-registration is incomplete.
- Merged and native-polarity acquisitions have different supports and same/adjacent-section relationships; do not claim single-cell metabolite localization.
- Grid-phase, mask, tissue-density/collapse and signal-to-noise sensitivity remain publication checks. No histological diagnosis is inferred from signal brightness.
- Unknown chemical specificity of isobaric channels (e.g. PGE2/PGD2) remains explicit.
- Effective circular cell halos and nearest-centre gene placement remain approximations; they are not exact whole-cell polygon containment.
- The old notebooks were preserved. Import the corrected helpers rather than copying their old implementations back into the library; see `NOTEBOOK_SYNC.md`.
