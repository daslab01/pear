# Pear guide

## 1. Unmix (optional)

- **Experiment folder**: drag in the SpectroFlo export folder (the one holding `Raw/`)
- **Spectra**, pick one:
  - *Single-stain controls* (default): found in `Raw/Reference Group`. Click **Match controls to dyes**, check each row (dye, marker, beads/cells, unstained), fix any "No match"
  - *SpectroFlo library*: drag in the XML export folder (Library › Reference Controls › Export). Pick a gain conversion (Calibrate is exact)
  - *Generic Aurora spectra*: no controls needed, lowest quality
- **Unstained files**: names must contain "Unstained" ("US" is not unstained). Include one per condition. **Gate the cells for autofluorescence…** to leave out debris
- **Method**: *AutoSpectral* (autofluorescence per cell) or *OLS* (matches SpectroFlo)
- **Run**: output folder mirrors `Raw/`; QC in `_AutoSpectral_QC/`. A well recorded twice uses the last recording
- **Spread check** (after Run): complexity index, spread matrix and the pairs most at risk, predicted from the spectra

## 2. Gate

- **Folder to gate**: the output of 1. Unmix, FCS files unmixed on the cytometer (label channels before export), or a study folder
- Skipped files: Beads, Water, Cell control, earlier recordings of a well
- Steps:
  1. **Load**: pools the stained files (up to 500,000 events), suggests gates
  2. **Debris / Singlets / Live**: click corners, **Save gate** (or **Auto-suggest**). Live: correct viability spill first (live + dead cells); viability cofactor here
  3. **Cofactors**: on live stained cells; **Accept all suggested**, or click the best of four per marker
  4. **N×N check** (live cells): the 20 pairs most at risk first, every pair on request; diagonal smears mean a bad spectrum. Post-unmixing compensation is manual only: fix the control first
  5. **Gating tree**: rectangle, polygon or quadrant; double-click a population to open it; drag gates to adjust. **Overlay a control**: FMO or unstained as red contours. Slider under each marker axis: compress or spread the negatives
  6. **Review all files**: double-click a file to give it its own gate
  7. **Run**: writes `_gating/counts.csv`, `frequencies.csv` (% of parent), `frequencies_of_live.csv`, `mfi.csv`, `gates_used.csv`. Optional:
     - **Also give % of** a population (e.g. CD45+)
     - **Counting beads**: draw the bead gate, enter beads per tube and volume → `cells_per_ul.csv`
     - **Export as FCS**: chosen populations per file → `_gating/export/` (for UMAP / FlowSOM elsewhere)

## 3. Figures

- A4 portrait by default
- **Gating-strategy figure**: built automatically from your gates (square plots in a grid); **Rebuild** after changing the tree
- Drag populations onto the page; click a panel to edit it
- **Export PDF / PNG (600 dpi)** to `_gating/`

## Studies (many batches)

- **New study…**, then **+ Add batch…** (or drag in) each unmixed folder; all batches need the same panel
- Gates: study › batch › file; a lower level overrides the one above
- Run writes one set of tables with a `batch` column

## Sharing and archiving

- Everything is saved automatically, after every click, to `Pear workspace.json` (readable text) in the folder
- To share or archive: copy the whole folder (FCS files + `Pear workspace.json`; for a study, with its batch folders beside it)
- To reopen: drag the folder into **2. Gate**

## More

- **More › Compare with SpectroFlo**: same cells, AutoSpectral vs SpectroFlo unmixing
- **Help › Open Plugins & Templates Folder**: gating-tree templates and plugins
- ⓘ beside each Gate step explains why it is done
