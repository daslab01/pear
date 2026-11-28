# Pear: spectral flow cytometry unmixing, gating and figures

macOS app build, plugins and RA install: see `macos/README.md`.

Unmixes raw Cytek Aurora experiment folders with AutoSpectral (Oliver Burton / Adrian Liston lab,
github.com/DrCytometer/AutoSpectral): spectra from your controls, plus autofluorescence fitted cell by cell.

## Run

```
Rscript -e 'shiny::runApp("path/to/app", launch.browser = TRUE)'
```

1. **Browse…** and pick the experiment folder, the one SpectroFlo exports with `Raw/` inside.
2. **Fluorophore spectra**, three sources:
   - **Single-stain controls recorded with this experiment (FCS files)** (auto-detected in `Raw/Reference Group/`):
     click **Draft control file**, check each row's fluorophore, marker and universal negative (fix any
     "No Match"), then run.
   - **SpectroFlo library export (one XML file per control)**: in SpectroFlo, Library › Reference Controls ›
     Export, then point the app at that folder (any number of controls, any panel). The app lists the dyes in the
     experiment (from the `.Expt` file, or from SpectroFlo's `Unmixed/` export; with a Raw-only export, specify
     them by hand, and the app remembers them and the chosen controls for next time) and suggests a library control
     for each; pick the one your SpectroFlo experiment used. Works after the single-stain FCS files have been wiped.
     **Detector gain conversion** (needed: the library stores each control at the gains it was recorded with, and
     SpectroFlo converts them to the experiment's user setting before unmixing):
     - *Calibrate from SpectroFlo's Unmixed/ export in this folder (exact)*: needs an experiment exported as both
       Raw and Unmixed. Fits one factor per detector (on RTK-1: R² 1.00000) and saves it as a profile for that
       user setting (`gain_profiles/`).
     - *Saved profile for this user setting*: reuse a profile; rescaled automatically if detector gains changed.
     - *Approximate*: fit the factors to AutoSpectral's generic Aurora spectra (cosine ≥ 0.987 to SpectroFlo's on
       RTK-1). Use only when there is no profile and no Unmixed export.
     - *None*: library recorded at this experiment's gains.
     **Check spectra** shows each converted spectrum's cosine to the generic and (when calibrated) to SpectroFlo's;
     unmixing stops if any converted spectrum is below 0.90 against the generic one.
   - **Generic Aurora spectra built into AutoSpectral (no controls)**: spectra for the panel parsed from the `.Expt`
     file. Lower quality, and any dye missing from the library is left out (e.g. LIVE/DEAD Blue).
3. **Unstained:** autofluorescence is learned from these files. A file counts as unstained only when its name
   contains "Unstained" ("US" is not taken as unstained: in our plates it means unstimulated, a stained well); those
   with ≥10,000 events are preselected. Any other file can still be picked (listed below them). Include one
   unstained per biological condition if you have them, because activated cells have different AF. Only the
   *cells* of each unstained file are used. **Gate the cells for autofluorescence…** shows each ticked unstained file
   (FSC-A / SSC-A, linear and log) with the automatic cut (dashed grey: events above the file's density dip between
   debris and cells in log FSC-A, searched between 10^5.2 and 10^6, so it follows FSC gain changes). Click corners to
   draw your own gate (or start from the suggested one) and **Save gate for this file** / **for all ticked unstained
   files**; the line under the button says which files use your gate. Include every cell type of the stained wells
   (AutoSpectral learns a set of autofluorescence patterns from these events, then gives each cell the pattern that
   fits it best, so a cell type left out has no pattern) and leave out debris. Gates are saved with the run
   (`_AutoSpectral_QC/af_gates.rds` / `.csv`) and offered again when you reopen that experiment; the log says how
   many events each file kept.
4. **Unmixing method:** *AutoSpectral* (autofluorescence fitted cell by cell), or *OLS with one autofluorescence
   spectrum* (the median unstained cell), which reproduces SpectroFlo's unmixing when the spectra
   match (RTK-1: r ≥ 0.99997 against SpectroFlo's Unmixed export).
5. **Run.** The output folder has the same layout as `Raw/`. A well recorded more than once (same name, later time
   stamp) is unmixed once, from its last recording, as SpectroFlo's Unmixed export does; the earlier recordings show
   as "earlier recording (skipped)" in the summary table and are listed in the log. `_AutoSpectral_QC/` holds the
   spectra, AF spectra, figures, `files_processed.csv`, and for library spectra `spectra_source.csv` and
   `gain_profile_used.csv`. `run_log.txt` holds the log; `run_settings.txt` the settings.

Headless (library mode only): `Rscript unmix_engine.R <experiment_dir> [output_dir]`

## Tab 3: Compare with SpectroFlo

Needs SpectroFlo's `Unmixed/` export of the same acquisitions the app unmixed from `Raw/` (same events, same
order, so every cell is compared with itself). Pick both folders and **Compare** (20,000 cells per file by
default). The unstained file sets each method's positivity threshold (its own 99.5th percentile).

- **Summary:** per marker, correlation of the same cells (arcsinh), robust SD of the unstained in each method and
  their ratio, % positive, agreement (cells both call the same way) and stain index.
- **Cell by cell**, **Spread of the negative**, **Positive cells per tube** (use FMO-like tubes, e.g. RTK-minus,
  to read false positives), **Histograms**, and **AutoSpectral biplots** (`compare.unmixed.data`).
- Everything is written to `<AutoSpectral folder>/_comparison/` (`summary.csv`, `per_file.csv`, figures,
  `comparison.rds`).

## Tab 2: Gate

Works on an unmixed output folder (the one holding `_AutoSpectral_QC/`), or a folder of FCS files unmixed in
SpectroFlo on the Aurora (panel read from each channel's marker name, `$PnS`, so label channels before exporting;
files at the top level count; N×N spectral similarity is blank). It is filled in with the output folder of
the last run in tab 1 (and remembered when the app is reopened); type or browse to change it. Library-XML runs name
the viability dye after its control (e.g. "LD"); the gating steps treat it as "Viability". The step list on the left is a flowchart: current step blue,
earlier steps ticked. Everything is saved to
`<folder>/_gating/state.rds` after each click, so you can stop and resume. Files gated: every unmixed file in the
folder except earlier recordings of a well recorded again later (only the last one is used) and anything named
Beads / Water / Cell control (any case); a file is unstained when its name contains "Unstained".

1. **Load / resume.** Concatenates the fully stained files (no unstained / FMO): every
   event, or 500,000 in total when there are more (an equal share per file; a smaller file gives all its events).
   Kept in `_gating/merged.rds` (rebuilt when files change). Suggests a cofactor per channel plus debris, singlet and
   live gates. **Dot size** (left, under the steps) sets the dots of every plot (default *Small*: one screen pixel per
   event). Plots are drawn as images, so all 500,000 events show without slowing down.
2. **Cofactors.** Per marker: four panels (marker at each cofactor vs the **Y axis** you pick, CD3 by default);
   click the best one and it moves to the next marker.
3. **Debris / Singlets / Live.** Concatenated events with the saved gate (black). Debris shows linear and log FSC/SSC side
   by side; click either to place polygon vertices (magenta), then **Save gate**. Live is LIVE/DEAD against a Y axis
   you choose (CD3 by default, kept per experiment). **Auto-suggest** cuts LD at the valley right of the live peak,
   or at its shoulder when dead cells don't form a separate peak, and keeps everything when there is neither.
4. **N×N unmixing check.** Every marker against every other on concatenated Live events at the chosen cofactors
   (5,000 events). Populations should sit square to the dotted zero lines; diagonal smears or a negative that
   bends / fans out flag a bad spectrum for that pair. Upper triangle: cosine similarity of the two fluorophores'
   spectra (red ≥ 0.90, where some spread is expected).
   **Post-unmixing compensation.** Click any panel to open that pair in a pop-up with two sliders, centre = 0 =
   AutoSpectral as is. Left slider: `Y += k × X` (up lifts the X-positive cells); bottom slider: `X += k × Y`. The
   plot redraws as you drag; type exact values in the boxes (slider spans ±0.2, boxes go further). **Apply** saves
   the pair (magenta frame in the grid). The correction is linear on raw unmixed values,
   `corrected = raw + raw %*% K`, and applies to every later view, gate, `counts.csv` and `mfi.csv`. `K` is kept in
   `state.rds` and written to `_gating/postcomp.csv` (rows = the channel that spills, columns = the channel corrected).
   Untick *Apply post-unmixing correction* to compare with AutoSpectral as is. The app never applies it automatically.
   A warning beside the grid and at the top of the pop-up says why to use it sparingly: leftover spill usually means a
   wrong spectrum (control too dim, beads vs cells, tandem degradation, different autofluorescence, gain mismatch), so
   fix the control and unmix again instead; a diagonal can be real co-expression, which only an FMO or single stain
   tells apart from spill (an automatic correction would erase real signal); it is a manual, subjective edit to report
   in methods (`postcomp.csv`); one `K` is shared by the whole study although batches can differ; and it does not
   reduce spreading error. When any coefficient is set, the grid (and the Run step) shows *Residual spill correction
   is ON: n pairs edited (max |k| = x)*, in red with a caution when any |k| is above 0.05.
5. **Gating tree**. **Show events from**: the concatenated sample (default), or one file (all its
   events up to 500,000, through its own scatter / live gates), e.g. RTK-1, an FMO or the unstained, to place gates
   on it. A single file is drawn on the concatenated sample's axes, so it lines up with the stained samples; the
   population list then gives that file's counts and %. Gates drawn or moved here apply to every file whichever
   sample is shown (per-file changes: Review all files). The plot shows the *open* population (starts at Live); pick
   any X and Y. **Rectangle** / **Polygon**: click, then drag on the plot, then name the gate. **Quadrant**: placed
   at the density valleys of the events shown; name the quadrants to keep. **Cut from this sample** (with a control
   shown): a gate of everything above a percentile of that control's events in the open population (99.5th by
   default, i.e. ~0.5% of the control counts as positive), on X or Y, or on both as a quadrant (e.g. RTK-1 or the
   unstained for two markers it lacks); it is an ordinary rectangle / quadrant afterwards. New
   gates become children of the open population, listed on the right with % of parent. Double-click a population to
   open it. Drag any gate or its edges to adjust (an edge at the plot border is unbounded). Templates save the tree
   *with* gate positions; old structure-only templates still load, with suggested rectangles.
6. **Review all files.** Pick a level (a scatter gate or any tree plot); one 50,000-event thumbnail per file
   (`_gating/sub/` caches them). **Double-click** a file to edit its gate in a pop-up (all of that file's events);
   the change applies to that file only (magenta). **Use the gate for all files** undoes it.
7. **Run.** Gates every file → `_gating/counts.csv` (per file and population: count, parent count, `pct_of_parent`,
   `pct_of_live` = % of that file's Live events, `pct_of_total` = % of all its events; empty when the denominator is 0),
   `frequencies.csv` (one row per file, with a `batch` column in a study, and one column per population: % of
   parent; tree populations are empty for unstained files), `mfi.csv` (median raw per marker per population),
   `gates_used.csv` (every gate per file with its geometry and override flag), `cofactors.csv`,
   `labels/<file>_<8 hex>.rds` (event indices per population; the hex tells apart names like "A 1" and "A_1"). The
   step lists the files written and shows the % of parent table. Text cells (and, in `frequencies.csv`, population
   names in the header) that Excel would run as a formula (starting `=`, `+`, `@`, `-`) start with `'`.

   The plots of the gating strategy (all levels on A4 pages) are made in the **Figures** tab (gating-strategy
   figure). The former Layout step is gone; a layout saved in an older `state.rds` is kept there but not shown.

## Studies: many batches in one workspace

For a cohort run in batches (e.g. 270 patients in 27 batches of 10), gate every batch in one study instead of one
workspace per batch. In Tab 2: **New study…** and pick or make an empty folder (it holds `study.csv` and `_gating/`;
the FCS files stay in each batch's unmixed folder), then **+ Add batch…** for each unmixed output folder. If the first batch
was already gated as an experiment, its gates start the study. All batches must have the same panel (marker names and
fluorophores). The batch's name is its folder name without `_AutoSpectral`. To move a drive, edit the paths in `study.csv`.
Don't rename a batch there, because its gates are keyed by name.

Gates are set at three levels. A lower level overrides the one above:
- **Study**: the gating tree (populations, parents, axes), cofactors, post-unmixing correction, figures,
  plus the default position of every gate. Concatenated = up to 500,000 events from every stained file of every batch.
- **Batch**: click a batch in the study list (left), or pick "Batch …" under *Gate on* / *Show events from*. You see its
  stained files pooled (up to 50,000 events per file), and gates moved there apply to that batch only (orange). In the
  Gating tree, showing one of a batch's files (e.g. its FMO) also edits that batch's gates. New gates are always added
  to every batch, so every batch reports the same populations. **Reset batch to study gates** undoes a batch.
- **File**: as before (Review all files, magenta).

**Promote a batch's gate:** if one batch's version of a gate is better, make it the study gate. In the scatter steps
(with a batch under *Gate on*), click **Make this batch's gate the study gate**. In the Gating tree, use the link under
the plot. Every batch that hasn't moved its own copy follows it.

**Cofactors** are one per marker for the whole study: a cofactor picked while looking at one batch (*Events from*,
in the Cofactors step) applies to every batch. **Re-suggest from the unstained**, with a batch shown, uses that batch's
unstained files. With Concatenated shown, it works out each batch's suggestion and takes the widest per marker, because
a cofactor too small for one batch splits that batch's negatives into two false populations. **Use suggested for all
markers** applies them. Gates keep their raw-intensity edges whenever a cofactor changes.

**Review all files** → *Show*: *One per batch* (one thumbnail per batch, double-click to edit that batch's gate) or the
files of one batch. **Run** writes one `counts.csv` / `mfi.csv` / `gates_used.csv` for the study, with a `batch`
column first (`gates_used.csv` also has `batch_override`). Not per batch yet: the post-unmixing correction (N×N step) is
shared by the whole study.

**Light / dark mode:** ☀ / ☾ at the right of the menu bar (remembered; it starts by following the Mac's appearance).
Plots and the Figures page stay white in dark mode, so what you see is what is exported.

**Histograms.** In the Gating tree, click the Y axis name and pick *Histogram of X* (or choose *Histogram* under Y).
Drag a population from the list on the right onto the plot to overlay it, or add the same population from another
sample (e.g. the FMO under the stained). The legend gives each layer's median (raw, as `mfi.csv`). Gates are drawn on
two-marker plots only.

## Figures tab

Free-form A4 pages (portrait or landscape) for papers and talks, kept per experiment in `state.rds`; several figures
per experiment.

**Gating-strategy figure** (backgating). The first time the Figures tab is opened with a gating tree, it makes a figure
named *Gating strategy*: the whole hierarchy on the concatenated sample, one square 40 mm plot per gated level, 4 per
row and 5 rows per A4 portrait page (more pages when needed), in reading order: All events (FSC-A / SSC-A, cells
gate), Cells (FSC-A / FSC-H, singlet gate), Singlets (Viability / its Y axis, live gate), then, depth first so each
lineage stays together, every population that has child gates, on the axes those children are gated on (one plot per
axis pair when they are on several), with the gates and % drawn. Each plot is headed by the population it shows
("Live cells" for Live) and its axes are labelled marker + fluorochrome. It is an ordinary figure: edit, move, change
the sample (per plot), export as below. Gate moves update it. When populations are added, removed or regated on other
axes, a notice offers **Rebuild**, which replaces the figure (your edits to it too; ⌘Z undoes); nothing is rebuilt
unasked. **Build gating-strategy figure** shows it (or makes it if it was deleted); **Rebuild from current gates** makes
it again. A deleted gating-strategy figure is not made again automatically. Each strategy has its own. Drag a population from the list onto the page (⇧ Shift-drag: it and every gated plot below it), or
**+ Send to Figures** in the Gating tree. Panels move on a 5 mm grid (⌥ for 1 mm), resize from the corner, and get
letters A, B, C in reading order. Click a panel to edit it (population, X, Y or histogram, sample, pseudocolour /
contour / black dots, gates on/off, ranges, title, size); click its axis to change the marker. Drop a population or
another panel on a histogram to overlay it (per-layer colour, normalised to mode or counts, optional offset stack).
*Statistic per file*: % of parent or median of X for every stained file (50,000-event subsamples; Run gives exact
numbers). Gate edits update the figures. Double-click opens the panel in the Gate tab. Delete key, arrows, ⌘Z undo
(this session). **Export PDF** (vector, dots at 300 ppi) / **PNG (600 dpi)**: exactly as shown, to
`_gating/<figure name>.pdf|png`. Axes are labelled marker + fluorochrome (e.g. "c-MET FITC").
Select several panels (⇧/⌘-click, a box dragged on the empty page; ⌘A: every plot on every page, not text labels): edits on the left apply to all of them, and
they move, nudge, duplicate and delete together. **Text** (or T): click the page and type a label (e.g. which file or
FMO a row is); double-click to retype; size, bold and vertical on the left. **Duplicate** (beside + New) copies the
whole figure under a new name, e.g. to swap the markers on the same layout.
**One row per file…** (panel editor): the selected plots become a row repeated for each ticked file (stained files
ticked by default; FMOs and unstained offered), labelled on the left with the file name, at the same size and spacing;
rows that don't fit continue on new pages. **Pages**: ◀ ▶ to move between them, **+ Page**, **Delete page**; the
editor's *Page* box moves the selected panels to another page. Letters run on across pages. Export PDF has one page per
figure page; Export PNG writes `<figure>_p1.png`, `_p2.png`… when there is more than one.

Markers that shift rather than split (EGFR, activation markers, cytokines after PMA) are read out from `mfi.csv`,
not gated.

## Requirements

R ≥ 4.2, `AutoSpectral` + `AutoSpectralRcpp` (`remotes::install_github("DrCytometer/AutoSpectral")`),
`shiny`, `DT`, `callr`, `xml2`, `MASS`, `ggplot2`, `ragg`, `hexbin` (the last five come with AutoSpectral). `flowCore` is optional (tab 2 falls back to
AutoSpectral's FCS reader without it). macOS (the folder picker uses `osascript`).

## Known limits

- Output FCS files carry marker names in `$PnS` (analysis software shows e.g. "CD3" beside "BUV737-A") when the run has
  markers (controls or library XML); generic-library runs keep the dye name. The raw 64-detector `$SPILLOVER` is
  stripped after unmixing, so analysis software no longer offers it as an acquisition matrix. Files unmixed by earlier
  versions lack both: unmix them again.
- Spectral variants (`get.spectral.variants`) are not used yet. Add them once the controls pipeline is validated.
  A SpectroFlo library XML holds one spectrum per control, so library mode can't provide them.
- A gain profile is specific to a user setting. Validate a saved profile on a new day or setting with tab 3.
- AutoSpectral's per-cell AF choice can shift for some dim cells when the spectra change very slightly; population
  numbers are stable (RTK-1: within 3 percentage points between two runs).

## Help for students

Each Gate step has an ⓘ: hover over it (or tab to it) for why the step is done. The foot of each tab lists the R
packages that tab uses, with installed versions; cite them with `citation("<package>")`.

## Security

Desktop use only. The app serves on 127.0.0.1 (this computer) and reads any folder typed into it, so do not deploy it
on a shared or public Shiny server. Files under `plugins/` are run as R code at start, and `_gating/state.rds` files
are loaded as R objects: open only experiment folders and plugins from people you trust.

## Acknowledgements

Developed by Abhi Das and Max Sewell. Unmixing uses AutoSpectral and AutoSpectralRcpp by Oliver Burton and the Adrian
Liston lab (github.com/DrCytometer/AutoSpectral, AGPL-3).

## Licence

Copyright (C) 2026 Abhi Das and Max Sewell. Free software under the GNU Affero General Public License v3.0
(`LICENSE`), the same licence as AutoSpectral: anyone may use, change and share it, and changed versions, including
ones offered as a web service, must be released under the same licence.
