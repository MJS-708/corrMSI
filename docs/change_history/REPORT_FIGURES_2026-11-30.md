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

## Shorter report text

Every explanatory text in the report now gives the method in one line, what the number and colour
mean, and at most one short example. Sections 9 and 11 were done first, then all other sections,
including the "How to read" table. No calculation, threshold or setting changed. The LISA intro also
says where to choose more maps (`show` in the study workbook's `pairs` sheet).

## Several tile sizes (section 9) and rings around hotspots (section 11)

Chosen from mock-ups drawn with real data.

- **`tiles.size_um`** (µm, or `tiles.size` in pixels) takes one or several sizes. With several, each
  subsection has one tab per size, and a new last subsection compares the 16 strongest pairs across sizes.
  A pair with the same ρ at every size is a local link; one whose ρ grows with the tile reflects shared
  tissue regions. Correlations rise with tile size, and large tiles are few, so their values are noisier.
- **`hotspot.rings_um`** (e.g. `[30, 90, 300]`) splits the surroundings of each hotspot into rings out
  from its edge: in the hotspot, then 0–30, 30–90 and 90–300 µm. "By metabolite" in the hotspot
  neighbourhood section then shows cell types (grouped by lineage) and genes by ring, per condition,
  as % in the ring with the difference from the whole section as colour. ROI types keep their previous
  view. Ring widths are rounded to whole pixels, and the labels give the actual distances.
- The cell-type lineage settings (`cell_levels.metadata`, `group_by`) are now read before the hotspot
  section, which also groups cell types by lineage.

## Control vs treatment comparisons, condition values, labels (later on 30 Nov)

- **Change tabs.** With two conditions, the heatmaps of the Spearman, Pearson and bivariate Moran
  sections, the tile correlations (one per tile size) and the hotspot-neighbourhood overviews each
  have a tab "Δ treatment − control". For hotspot neighbourhoods it is the change of (near hotspot −
  whole section); its top row is the change of the whole section.
- **Condition values = mean of sections.** A condition's correlation is the mean of each section's
  own value, so each animal counts once. Pooling sections had mixed differences between animals into
  the correlation, so a pooled value could be much stronger than any single section's. This applies to
  the anatomical, Spearman, Pearson and tile correlations. At `stats.level: patient` a section has
  too few units for its own correlation, so pooled units remain there.
- **Across tile sizes.** With two conditions, the 16 pairs whose ρ differs most between the
  conditions (at any size); with one condition, the 16 largest |ρ|. Pairs marked `show` in the study
  workbook's `pairs` sheet are always added.
- **By metabolite across tile sizes** (new): ρ against tile size per partner, thick line = condition
  (mean of its sections), thin lines = single sections, as in the distance profiles of section 1.
- **No highlight dots.** The change column of the control | change | treatment figures draws every
  item the same way; the two largest changes are no longer red/blue.
- **Labels.** Tile heatmaps with more than 26 columns no longer print values (they overlapped), and
  keep room for the legend title. Narrow heatmaps wrap their title; long rotated names keep a bottom
  margin; long pathway names shrink to fit their block; facet tick labels no longer touch.
