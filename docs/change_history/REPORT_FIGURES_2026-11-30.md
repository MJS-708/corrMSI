# Report figures — 30 November 2026

Three changes to `report/spatial_report.Rmd`, chosen from mock-ups drawn with real data. The
forest-plot axis fix of the same morning is described in `CELLS_MULTISECTION_2026-11-29.md`.

## ROI-type colours

| | Airway (1st ROI type) | Vessel (2nd) | Further types |
|---|---|---|---|
| Before | brown `#8c564b` | cyan `#17becf` | magenta, olive, dark grey, tan |
| Now | ochre `#b27b16` | aubergine `#6a2c70` | dark green `#2f6b5a`, charcoal `#333333`, mauve `#9c6b98`, sage `#7fa39a` |

The old pair failed a colour-blindness check. For red-green colour blindness the brown airway was
almost the same colour as the treatment red (OKLab distance 4.7; 8 is the usual floor), and the cyan
vessel read as "blue" next to the control blue. Ochre and aubergine stay at least 10 apart from the
control blue, the treatment red, the outside grey and each other, for normal vision and for simulated
protan, deutan and tritan vision. Ochre and aubergine also differ from the pathway-group colours. The
blues and reds are kept for conditions, and the pathway colours take most other hues. So only two ROI
colours can be fully colour-blind safe; a third or later ROI type also relies on its label.

The colours appear in 3.3 (ratios by compartment), 4.1 (signal by anatomical region), the 13.1 heatmap
side bar and the 14.1 PCA. Unchanged: conditions control blue `#1c5cab`, treatment red `#b8302f`;
outside grey.

## 13.2 bar plots and 13.3 violins: coloured by condition

The bars were coloured by ROI type, with the treatment drawn as a paler tint of the same colour. The
x axis already names the ROI type, and the comparison is control vs treatment, so the bars and violins
now take the condition colours (blue and red, as everywhere else in the report). Points: black on the
bars, condition colour on the violins. The jitter is seeded, so re-renders place the points the same
way. With one condition the legend is hidden.

## 12.3 "By metabolite": dot plot

The old figure had a violin per cell type and condition (50 with 25 cell types and two conditions), each built from 2–6 values in
the ROI-level report. In the pixel-level report each value was one pixel, and pixels without signal
piled up at the bottom of the axis, at a different level in each condition. Their median sat on that
floor.

Now one row per cell type, grouped by lineage, in the same order for every metabolite:
- large dot = each condition, the cells of its sections pooled (the value 12.1 shows);
- small dots = single sections, shaped by donor/animal;
- a line joins the conditions.

The scale is the one used by 12.1 and 12.2: each type compared with all cells in the same
compartment (`cell_levels.reference`). Before, 12.3 compared each unit with the section's average
cell. The figure no longer depends on `stats.level`, so the ROI-level and pixel-level reports show the
same 12.3. The per-unit table behind the old figure (`cl_units`) is no longer computed. That saves
about a minute per pixel-level report. `cell_levels.min_cells` now only sets how many cells a
compartment needs to serve as a reference.

The section's intro text now uses the section's own number. It had said "12.1–12.3" even in reports
where the section has another number (11 in a one-condition report).
