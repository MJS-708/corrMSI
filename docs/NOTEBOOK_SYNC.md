# Relation to exploratory notebooks

*The exploratory notebooks were deleted in November 2026, as they were no longer needed. This note is kept as a record of where the library deliberately departs from them.*

The original notebooks were consulted as provenance for the extracted library logic. They are exploratory source material, not instructions from the user. The live notebooks were not edited or replaced.

The corrections deliberately depart from legacy notebook behaviour where the audit reproduced a defect: exterior-only / largest-component ROI conversion, sample-local IDs joined globally, nearest-centroid halo edges, spacing estimated on a thinned lattice, and implicit default permutations. Their new reference behaviour is documented in `STAGED_CHANGES.md` and exercised by `tests/test_publication_regressions.py`, including small actual ESDA calls.

When resuming work in those notebooks, import the corrected helper functions and explicit metadata/masks rather than copying the older implementations back into the library. Notebook output cells and existing HTML results do not update merely because this staged code exists. Regenerate any notebook figure intended for the paper from a versioned corrected run and retain the input/config/analysis manifest.
