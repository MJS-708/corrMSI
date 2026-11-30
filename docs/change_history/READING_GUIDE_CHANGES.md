# Report reading guide — 24 November 2026

This revision explains the existing spatial metrics and changes their display. The numerical analysis in `spatial_structure.R`, stored metrics, treatment contrasts, p-values and data are unchanged.

| File | Change | Purpose / impact |
|---|---|---|
| `spatial_report.Rmd` | Added a distance-band table, short/intermediate/longer-range interpretation, the distinction between absolute order and treatment differences, the exact calculation and a dataset-derived worked example. | Explains each curve and prevents reading the difference peak as a patch diameter. |
| `spatial_report.Rmd` | Replaced section 1.4's brief jargon with questions, definitions, denominators and a synthetic illustration. | Separates amount, signal concentration, detected area and connectedness. |
| `spatial_reading_guide.R` | Added report-only tables, example calculations, percentage panels and a schematic using identical intensity distributions with different arrangements. | Percentage panels use 0–100%, physical areas retain their input scale, and unavailable detection measurements remain visibly unavailable. |

“Short” and “longer” refer to the distances tested in a section, not universal biological cutoffs. Successive bands exclude closer pairs; cumulative radii include them. Order at longer separation can reflect smooth fields or anatomy and does not establish diffusion.

Signal concentration is the percentage of total measured signal carried by a selected brightest fraction; it is not chemical concentration. Detected extent needs a calibrated threshold. The largest-region share uses all retained bright pixels as its denominator, not all pixels in a section. A median region size can stay unchanged while a single dominant region grows.

The synthetic illustration uses 1,000 pixels: 100 have signal 10 and 900 have signal 1. Both arrangements have mean 1.9, brightest-decile signal share 52.6%, and 10% extent under an illustrative threshold >5. They differ in connectedness: 100 separate regions versus one region. It is explicitly labelled synthetic.

Validation checks the display conversion, unchanged analysis objects, the illustration's numerical properties and Rmd syntax. Both real-data previews are rendered against the previously validated caches. Input/cache hashes and forward/reverse patches are retained in this revision's outputs; the previous stage and reports are preserved. The live corrMSI checkout is untouched.
