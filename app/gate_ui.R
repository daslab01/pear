# Tab "2. Gate": UI + server. Engine functions in gate_engine.R. State saved on every change to <dir>/_gating/state.rds and
# <dir>/Pear workspace.json (write_workspace).
STEPS <- c("Debris (FSC-A / SSC-A)" = "debris", "Singlets (FSC-A / FSC-H)" = "singlet", "Live (LIVE/DEAD)" = "live",
           "Cofactors" = "cof", "N×N unmixing check" = "nxn", "Gating tree" = "tree", "Review all files" = "review", "Run" = "run")
# (the former Layout step is replaced by the Figures tab's gating-strategy figure; st$layout of old state.rds files is kept, not shown)
# hover text of the (i) next to each step: why the step is done, for students
STEP_INFO <- c(
  cof = paste("Unmixed fluorescence has negative values and a wide range, so it is shown on an arcsinh scale: linear near zero,",
              "logarithmic for bright cells. The cofactor sets where the linear part ends. Too low and the negative cells split",
              "into two false populations; too high and dim positive cells are squashed into the negatives. Chosen on live",
              "stained cells, after the scatter and live gates: their negatives are wider than the unstained's (spillover spreading)."),
  debris = paste("Forward scatter (FSC) roughly reflects cell size, side scatter (SSC) granularity. Debris, platelets and cell",
                 "fragments sit at low FSC. Removing them stops them counting in percentages and adding non-specific signal."),
  singlet = paste("Two cells passing the laser together (a doublet) give about twice the signal area (FSC-A) for a similar",
                  "height (FSC-H), so they fall off the diagonal. Doublets look like false double-positive cells (e.g. a T cell",
                  "stuck to a B cell looks CD3+ CD19+)."),
  live = paste("Dead cells have leaky membranes, so the viability dye gets in and stains them brightly. Dead cells also bind",
               "antibodies non-specifically and are more autofluorescent, so they would appear as false positives.",
               "Spill between the viability dye and other markers is corrected here first, on all singlets (live and dead),",
               "because dead cells are needed to see it and the live gate would otherwise cut off the cells that lean."),
  nxn = paste("Spectral unmixing separates overlapping dyes. If a dye's reference spectrum is wrong, some of its signal is",
              "assigned to another marker and populations lean diagonally instead of sitting square. This plot checks every",
              "pair; small residual errors can be corrected here. Live cells only, so dead cells' non-specific staining and",
              "autofluorescence don't skew the correction; viability is corrected in the Live step instead."),
  tree = paste("Hierarchical gating: each population is a subset of its parent (e.g. Live > T cells > CD4+), reported as % of",
               "parent. Gates are drawn on all stained files pooled, so every sample is gated the same way. FMO controls show",
               "where the negative ends and the positive gate should start."),
  review = paste("Staining and instrument settings vary slightly between samples, so a gate that fits the pooled data can",
                 "miss a population in one file. Check every file and adjust single files only when the population has shifted."),
  run = paste("Applies the gates to every event of every file and writes the counts, % of parent and median fluorescence",
              "intensities (MFI) per population, plus the exact gates used, so the analysis can be reproduced."))
step_choices <- function() lapply(names(STEPS), function(n)
  tagList(n, tags$span(class = "step-info", tabindex = 0, `data-tip` = STEP_INFO[[STEPS[[n]]]], "\u24d8")))
THUMB <- 300; THUMB_COLS <- 5   # review grid (px per thumbnail, per row)
# populations before Live: population -> the scatter / live gate drawn on it, and that gate's population
PRE_POPS <- list(`All events` = c("debris", "Cells"), Cells = c("singlet", "Singlets"), Singlets = c("live", "Live"))
NXN_PX <- 95; NXN_EVENTS <- 10000   # N x N check, every pair: px per panel, concatenated Live events plotted
PAIR_N <- 20; PAIR_PX <- 230; PAIR_COLS <- 5; PAIR_EVENTS <- 25000   # N x N check, the pairs most at risk (default view)
LD_PX <- 150; LD_COLS <- 6; LD_EVENTS <- 10000   # Live step viability check: px per panel, panels per row, concatenated Singlets plotted
# why post-unmixing compensation is a last resort: shown beside the N x N grid and at the top of the pair pop-up
COMP_WHY <- c(
  "Leftover spill after unmixing usually means a spectrum is wrong (control too dim, beads instead of cells, a degraded tandem, different autofluorescence, gain mismatch). Fix the control and unmix again instead.",
  "A diagonal can be real biology: cells that co-express two markers also lie on a diagonal. Only an FMO or a single stain tells co-expression from spill, so an automatic correction would erase real signal.",
  "It is a manual, subjective edit of the data: report it in your methods (the values are written to _gating/postcomp.csv).",
  "One correction applies to the whole study, although batches can differ.",
  "It does not reduce spreading error.")
comp_warn <- function(short = FALSE) div(class = "alert alert-warning", style = "padding:8px 12px;margin:6px 0;font-size:13px;max-width:900px",
  strong("Use post-unmixing compensation sparingly, and never automatically."),
  if (short) span(" It hides a wrong spectrum, can erase real co-expression, and must be reported in methods. Check against an FMO or single stain first.")
  else tags$ul(style = "margin:4px 0 0;padding-left:18px", lapply(COMP_WHY, tags$li)))
COF_STEPS <- c(100, 150, 250, 400, 600, 1000, 1500, 2500, 4000, 6000, 10000, 15000, 25000, 40000)   # axis slider notches (arcsinh cofactor)
CMP_EVENTS <- 15000; CMP_MAX <- 0.2   # compensation editor: events drawn, slider end (fraction of the other channel; the number box goes further)
# compensation editor: R sends raw + base values once ("cmp_data"); dragging redraws in the browser, no round trip.
# X' = bx + kx * ry, Y' = by + ky * rx (base = corrected with this pair's two coefficients at 0), then arcsinh
CMP_JS <- "
(function() {
  var D = null, SUP = '⁰¹²³⁴⁵⁶⁷⁸⁹';
  function val(id) { var v = parseFloat(document.getElementById(id).value); return isFinite(v) ? v : 0; }
  function draw() {
    var cv = document.getElementById('cmp_cv'); if (!D || !cv) return;
    var c = cv.getContext('2d'), W = cv.width, H = cv.height, L = 55, B = 45, w = W - L - 10, h = H - B - 10;
    var kx = val('cmp_kxn'), ky = val('cmp_kyn');
    var px = function(v) { return L + (v - D.xr[0]) / (D.xr[1] - D.xr[0]) * w; }, py = function(v) { return 10 + h - (v - D.yr[0]) / (D.yr[1] - D.yr[0]) * h; };
    c.clearRect(0, 0, W, H); c.save(); c.beginPath(); c.rect(L, 10, w, h); c.clip();
    for (var i = 0; i < D.rx.length; i++) {
      c.fillStyle = D.col[i];
      c.fillRect(px(Math.asinh((D.bx[i] + kx * D.ry[i]) / D.cx)) - 1, py(Math.asinh((D.by[i] + ky * D.rx[i]) / D.cy)) - 1, 2.2, 2.2);
    }
    c.setLineDash([4, 4]); c.strokeStyle = '#777'; c.beginPath(); c.moveTo(px(0), 10); c.lineTo(px(0), 10 + h); c.moveTo(L, py(0)); c.lineTo(L + w, py(0)); c.stroke();
    c.restore(); c.strokeStyle = '#333'; c.strokeRect(L, 10, w, h); c.fillStyle = '#222'; c.font = '11px sans-serif';
    var lab = function(s) { return s.replace(/\\^(\\d)/, function(m, d) { return SUP[d]; }); };
    c.textAlign = 'center'; D.xt.at.forEach(function(a, k) { var x = px(a); if (x >= L && x <= L + w) { c.fillText(lab(D.xt.lab[k]), x, 10 + h + 15); c.fillRect(x, 10 + h, 1, 4); } });
    c.textAlign = 'right'; D.yt.at.forEach(function(a, k) { var y = py(a); if (y >= 10 && y <= 10 + h) { c.fillText(lab(D.yt.lab[k]), L - 6, y + 4); c.fillRect(L - 4, y, 4, 1); } });
    c.font = 'bold 13px sans-serif'; c.textAlign = 'center'; c.fillText(D.xl, L + w / 2, H - 6);
    c.save(); c.translate(14, 10 + h / 2); c.rotate(-Math.PI / 2); c.fillText(D.yl, 0, 0); c.restore();
  }
  function set(k, v) { document.getElementById('cmp_' + k + 'n').value = v; document.getElementById('cmp_' + k + 's').value = v; }
  Shiny.addCustomMessageHandler('cmp_data', function(d) { D = d; set('kx', d.kx); set('ky', d.ky); draw(); });
  $(document).on('input', '#cmp_kxs, #cmp_kys', function() { document.getElementById(this.id.slice(0, -1) + 'n').value = this.value; draw(); });
  $(document).on('input', '#cmp_kxn, #cmp_kyn', function() { document.getElementById(this.id.slice(0, -1) + 's').value = this.value; draw(); });
  $(document).on('click', '#cmp_reset', function() { set('kx', 0); set('ky', 0); draw(); });
  // grid plots (N x N, review): Shiny's own click handler only maps the last panel of a par(mfrow) plot, so send the pixel
  $(document).on('click', '#g_nxn img', function(e) { Shiny.setInputValue('g_nxnclick', {coords_css: {x: e.offsetX, y: e.offsetY}}, {priority: 'event'}); });
  $(document).on('click', '#g_pairs img', function(e) { Shiny.setInputValue('g_pairclick', {coords_css: {x: e.offsetX, y: e.offsetY}}, {priority: 'event'}); });
  $(document).on('click', '#g_ldstrip img', function(e) { Shiny.setInputValue('g_ldclick', {coords_css: {x: e.offsetX, y: e.offsetY}}, {priority: 'event'}); });
  $(document).on('dblclick', '#g_review img', function(e) { Shiny.setInputValue('g_revdbl', {coords_css: {x: e.offsetX, y: e.offsetY}}, {priority: 'event'}); });
  $(document).on('click', '#cmp_ok', function() { Shiny.setInputValue('g_cmp_set', {kx: val('cmp_kxn'), ky: val('cmp_kyn')}, {priority: 'event'}); });
})();
"
# tree plot: a click on an axis name -> input g_axclick {axis, part: "title"}, on its numbers -> part "scale".
# Found from the position in the plot margins (plotly's axis titles don't take clicks); capture phase, before plotly.
AXIS_CLICK_JS <- "function(el) {
  if (el._axclick) return; el._axclick = true;
  el.addEventListener('click', function(e) {
    var s = el._fullLayout && el._fullLayout._size; if (!s) return;
    var b = el.getBoundingClientRect(), x = e.clientX - b.left, y = e.clientY - b.top, ax = null, part;
    if (y > s.t + s.h && x > s.l && x < s.l + s.w) { ax = 'x'; part = y < s.t + s.h + 25 ? 'scale' : 'title'; }
    else if (x < s.l && y > s.t && y < s.t + s.h) { ax = 'y'; part = x > s.l - 38 ? 'scale' : 'title'; }
    if (ax) Shiny.setInputValue('g_axclick', {axis: ax, part: part}, {priority: 'event'});
  }, true);
  var cur = function() { ['.xtick', '.ytick', '.xtitle', '.ytitle'].forEach(function(c) { el.querySelectorAll(c).forEach(function(n) { n.style.cursor = 'pointer'; }); }); };
  cur(); el.on('plotly_afterplot', cur);
}"
# step radio drawn as a flowchart: boxes joined by arrows, current step filled, earlier steps ticked
PIPE_CSS <- "
#g_step .radio { margin: 0 0 20px; position: relative; }
#g_step .radio:not(:last-child)::after { content: '▼'; position: absolute; left: 50%; bottom: -19px; transform: translateX(-50%);
  font-size: 11px; line-height: 19px; color: #9aa9bb; }
#g_step .radio label { display: block; padding: 7px 10px; border: 2px solid #c8d3e0; border-radius: 8px; background: #fff;
  color: #445; text-align: center; cursor: pointer; transition: background .15s, border-color .15s; }
#g_step .radio label:hover { border-color: #2c7be5; }
#g_step .radio input { position: absolute; opacity: 0; }
#g_step .radio:has(input:checked) label { background: #2c7be5; border-color: #2c7be5; color: #fff; font-weight: bold;
  box-shadow: 0 2px 6px rgba(44,123,229,.35); }
#g_step .radio:has(~ .radio input:checked) label { background: #eaf6ee; border-color: #8ccaa2; color: #25683b; }
#g_step .radio:has(~ .radio input:checked) label > span::before { content: '✓ '; }
.step-info { position: relative; margin-left: 6px; font-weight: normal; cursor: help; }
.step-info:hover::after, .step-info:focus::after { content: attr(data-tip); position: absolute; left: 100%; top: -8px; margin-left: 14px;
  width: 320px; z-index: 1000; background: #223; color: #fff; padding: 8px 10px; border-radius: 6px; font-size: 12px; line-height: 1.45;
  text-align: left; font-weight: normal; box-shadow: 0 2px 8px rgba(0,0,0,.3); }
#g_step .radio input:focus-visible + span { outline: 2px solid #2c7be5; outline-offset: 4px; }
"
GATE_AXES <- list(debris = c("FSC-A", "SSC-A"), singlet = c("FSC-A", "FSC-H"), live = c(NA, NA), beads = c("FSC-A", NA))   # live = LIVE/DEAD channel vs st$live_y; beads = FSC-A vs st$beads$y
TEMPLATE_DIR <- normalizePath(Sys.getenv("DLS_TEMPLATES", "templates"))   # macOS app: ~/Library/Application Support/Pear/templates
MERGED <- "Concatenated (all stained files)"
DOT_SIZES <- c("Fine (½ screen pixel)" = "0.5", "Small (1 screen pixel)" = "1", "Medium (2 pixels)" = "2", "Large (3 pixels)" = "3")
HIST <- "Histogram"   # Y axis choice: histogram of the X marker (overlays: drag populations onto it)
LAYER_COLS <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000", "#999999")   # histogram layers (Okabe-Ito)
TREE_W <- 620; TREE_H <- 640   # gating-tree plot (px); minus the margins (55 + 10, 35 + 50) the plotting area is 555 x 555
`%||%` <- function(a, b) if (is.null(a)) b else a
# text for plotly titles / labels / legends, which plotly.js reads as HTML: FCS-derived and user-typed names escaped
ptxt <- function(x) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", x, fixed = TRUE), fixed = TRUE), fixed = TRUE)
# file name for pdf() (and ragg), which read it as a format (%d = page number): a literal % must be %%
dev_file <- function(f) gsub("%", "%%", f, fixed = TRUE)
# gating-strategy tabs (Gate tab and Figures tab); clicks go to input$strat_cmd
strat_bar <- function(st) {
  cmd <- function(x) sprintf("Shiny.setInputValue('strat_cmd', '%s', {priority: 'event'}); return false;", x)
  li <- function(label, x, cls = NULL, title = NULL) tags$li(class = cls, tags$a(href = "#", title = title, onclick = cmd(x), label))
  tags$ul(class = "nav nav-tabs", style = "margin-bottom:12px",
    lapply(seq_along(st$strats), function(i) li(names(st$strats)[i], paste0("open:", i), if (names(st$strats)[i] == st$strat) "active")),
    li("+ New strategy", "new", title = "Another gating tree on the same scatter / live gates, cofactors and corrections"),
    li("Rename", "ren"), li("Delete", "del"))
}
# Populations list: right-click a row for Copy gates / Paste gates here; drop rows dragged from the list onto another row
# (the dragstart is FIG_JS's, which sets the population). Both go to the server, which copies the selection (g$hsels).
HIER_JS <- "
(function() {
  var menu = null;
  function send(n, v) { Shiny.setInputValue(n, v, {priority: 'event'}); }
  function row(e) { return e.target.closest && e.target.closest('#g_hier [data-pop]'); }
  function close() { if (menu) { menu.remove(); menu = null; } }
  function mark(r) { document.querySelectorAll('#g_hier .g-drop').forEach(function(d) { if (d !== r) d.classList.remove('g-drop'); }); if (r) r.classList.add('g-drop'); }
  document.addEventListener('click', close);
  document.addEventListener('keydown', function(e) { if (e.key === 'Escape') close(); });
  document.addEventListener('scroll', close, true);
  document.addEventListener('contextmenu', function(e) { var r = row(e); close(); if (!r) return; e.preventDefault();
    if (!r.dataset.sel) send('g_hsel', {pop: r.dataset.pop, add: false});   // right-click outside the selection selects that row
    menu = document.createElement('div'); menu.className = 'g-ctx'; menu.style.left = e.clientX + 'px'; menu.style.top = e.clientY + 'px';
    [['Copy gates', 'copy'], ['Paste gates here', 'paste']].forEach(function(a) { var d = document.createElement('div'); d.textContent = a[0];
      d.onclick = function() { send('g_hclip', {cmd: a[1], pop: r.dataset.pop}); }; menu.appendChild(d); });
    document.body.appendChild(menu); });
  document.addEventListener('dragover', function(e) { var r = row(e); mark(r); if (r) e.preventDefault(); });
  document.addEventListener('dragend', function() { mark(null); });
  document.addEventListener('drop', function(e) { var r = row(e); mark(null); if (!r) return; e.preventDefault();
    var pop = e.dataTransfer.getData('text/plain'); if (pop && pop !== r.dataset.pop) send('g_hcopyto', {pop: pop, to: r.dataset.pop}); });
})();
"
HIER_CSS <- "
.g-ctx { position: fixed; z-index: 2000; background: #fff; border: 1px solid #ccc; border-radius: 4px; box-shadow: 0 2px 8px rgba(0,0,0,.2); padding: 3px 0; font-size: 13px; }
.g-ctx div { padding: 4px 14px; cursor: pointer; } .g-ctx div:hover { background: #2c7be5; color: #fff; }
#g_hier .g-drop { outline: 2px solid #e83e8c; }
"

# Folder boxes. data-drop-input = the text input a folder dropped there fills in (pearDrop, called by the macOS window
# with the dropped paths and the drop point); drop_box draws it as a dashed drop zone, folder_row as an ordinary row.
folder_row <- function(id, label, btn) div(style = "display:flex;gap:6px", `data-drop-input` = id,
  textInput(id, label, width = "100%"), actionButton(btn, "Browse…", style = if (is.null(label)) NULL else "margin-top:25px"))
drop_box <- function(id, label, btn, hint = NULL) div(class = "drop-zone", `data-drop-input` = id,
  div(strong(label), span(class = "drop-hint", " — drag it here, or Browse…")),
  div(style = "display:flex;flex-wrap:wrap;gap:0 6px", div(style = "flex:1 1 150px", textInput(id, NULL, width = "100%")), actionButton(btn, "Browse…", style = "margin-bottom:6px")),
  if (length(hint)) div(class = "drop-hint", hint))
DROP_HEAD <- tags$head(tags$style(HTML("
  .drop-zone { border: 2px dashed #9aa9bb; border-radius: 8px; padding: 8px 10px 2px; margin-bottom: 10px; background: #f7f9fc; }
  .drop-zone .form-group { margin-bottom: 6px; } .drop-hint { color: #667; font-size: 12px; font-weight: normal; margin-bottom: 6px; }
  .drop-zone.drop-over { border-color: #2c7be5; background: #eaf2fd; }")),
  tags$script(HTML("
  // macOS window: files / folders dropped on it -> pearDrop(absolute paths, x, y in CSS px of the viewport)
  window.pearDrop = function(paths, x, y) {
    document.querySelectorAll('.drop-over').forEach(function(z) { z.classList.remove('drop-over'); });
    var el = document.elementFromPoint(x, y), z = el && el.closest('[data-drop-input]');
    if (!window.Shiny || !Shiny.setInputValue || !paths || !paths.length) return false;
    Shiny.setInputValue('pear_drop', {id: z ? z.getAttribute('data-drop-input') : '', path: String(paths[0])}, {priority: 'event'});
    return !!z;
  };
  ['dragenter', 'dragover'].forEach(function(t) { document.addEventListener(t, function(e) {
    var z = e.target.closest && e.target.closest('.drop-zone');
    document.querySelectorAll('.drop-over').forEach(function(d) { if (d !== z) d.classList.remove('drop-over'); }); if (z) z.classList.add('drop-over'); }); });
  ['dragleave', 'drop'].forEach(function(t) { document.addEventListener(t, function(e) { if (t === 'drop' || !e.relatedTarget)
    document.querySelectorAll('.drop-over').forEach(function(d) { d.classList.remove('drop-over'); }); }); });")))
# a dropped path (text from the window, treated as untrusted): the folder itself, or the folder holding a dropped file
drop_dir <- function(p) { if (!is.character(p) || length(p) != 1 || is.na(p) || !nzchar(p) || nchar(p) > 4096 || grepl("[\x01-\x1f]", p)) return(NULL)
  p <- sub("(.)/+$", "\\1", p); if (!dir.exists(p) && file.exists(p)) dirname(p) else p }

gate_ui <- function() sidebarLayout(
  sidebarPanel(width = 3, tags$style(PIPE_CSS), tags$script(HTML(CMP_JS)), tags$style(HIER_CSS), tags$script(HTML(HIER_JS)),
    drop_box("g_dir", "Folder to gate", "g_pick",
             "The output of 1. Unmix (filled in after a run), or FCS files unmixed on the cytometer (e.g. a SpectroFlo export), or a study folder."),
    actionButton("g_load", "Load / resume", class = "btn-primary"),
    actionButton("g_resume", "Reopen last workspace"),
    actionButton("g_savecopy", "Save workspace copy…"),
    actionButton("g_newstudy", "New study…", title = "A study gates several unmixed experiments (batches) together. Pick or make an empty folder for it, then + Add batch… for each experiment"),
    helpText(sprintf("Saved automatically to %s in this folder: copy the folder (a study: with its batch folders) to share or archive.", WS_FILE)),
    textOutput("g_status"), uiOutput("g_batches"), hr(),
    radioButtons("g_step", "Step", choiceNames = step_choices(), choiceValues = unname(STEPS)),
    selectInput("g_dot", "Dot size (all plots)", DOT_SIZES, selected = "1"),
    conditionalPanel("['debris','singlet','live'].indexOf(input.g_step) >= 0",
      conditionalPanel("input.g_step == 'live'", selectInput("g_livey", "Y axis (kept for this experiment)", NULL),
        selectInput("g_ldcof", "Viability dye cofactor", COFACTORS),
        helpText("The other markers' cofactors are chosen in the Cofactors step, on live cells.")),
      selectInput("g_file", "Gate on", choices = MERGED),
      helpText("Click to add vertices (magenta; the polygon closes itself). 'Concatenated' sets the gate for every file;",
               "a batch (study) sets that batch's gate (orange); a single file sets an override for that file only (or double-click it in Review all files)."),
      actionButton("g_gsuggest", "Auto-suggest"), actionButton("g_gclear", "Clear"),
      actionButton("g_gsave", "Save gate", class = "btn-success"), br(), br(),
      actionButton("g_gunover", "Remove this file's / batch's own gate"),
      conditionalPanel("input.g_file && input.g_file.endsWith('/')", br(),
        actionButton("g_gpromote", "Make this batch's gate the study gate", title = "Every batch without its own gate here follows it")))
  ),
  mainPanel(width = 9, conditionalPanel("['tree','review','run'].indexOf(input.g_step) >= 0", uiOutput("g_strat")), uiOutput("g_main"))
)

gate_server <- function(input, output, session) {
  g <- reactiveValues(dir = NULL, s = NULL, M = NULL, st = NULL, msg = "", loaded = 0, study = NULL, qcdir = NULL, bsel = NULL,
                      open = "Live", hsel = NULL, hsels = NULL, clip = NULL, rv = 0, pending = NULL, ed = NULL, revv = 0, tsample = MERGED,
                      ascale = NULL, axpick = NULL, hov = list(), fsel = NULL, fsels = NULL, finsp = 0, fname = NULL, faxpick = NULL)
  stained <- function() g$s[!g$s$unstained, ]
  # session caches: environments holding the last n entries (e$order = keys, oldest first)
  lru <- function() { e <- new.env(); e$order <- character(); e }
  lru_put <- function(e, key, val, n) { o <- c(setdiff(e$order, key), key)
    if (length(o) > n) { rm(list = o[1], envir = e); o <- o[-1] }; e$order <- o; e[[key]] <- val }
  fcache <- lru()   # rel -> 50k-event subsample (file_sub), the last 60 files (a study can hold hundreds)
  cx <- function(x) apply_comp(x, comp_of(g$st))   # post-unmixing correction on every view; caches stay raw
  fpath <- function(rel) g$s$path[match(rel, g$s$rel)]   # FCS file of rel (in a study: inside its batch folder)
  sub_of <- function(rel) file_sub(g$dir, rel, path = fpath(rel))
  brels <- function() if (length(g$study$batch)) paste0(g$study$batch, "/") else character()   # "<batch>/" = a batch's pooled files
  is_rel <- function(rel) rel %in% c(g$s$rel, brels())
  files_of <- function(rel) { b <- batch_of(rel); m <- merge_set(g$s); m <- m[m$batch %in% b, ]   # a batch's fully stained files (else all its stained)
    if (!nrow(m)) m <- stained()[stained()$batch %in% b, ]; m$rel }
  file_x <- function(rel) {
    if (is_brel(rel)) return(cx(batch_x(rel, 5e4)))
    cx(fcache[[rel]] %||% lru_put(fcache, rel, sub_of(rel), 60)) }
  # a batch's pooled stained files: up to n events, an equal share per file, from the files' 50k subsamples (raw). Last 3 kept.
  bcache <- lru()
  batch_x <- function(rel, n) { key <- paste(rel, n); if (!is.null(bcache[[key]])) return(bcache[[key]])
    f <- files_of(rel); validate(need(length(f), sprintf("Batch %s has no stained files.", batch_of(rel))))
    xs <- withProgress(message = "Reading batch", detail = batch_of(rel), value = 0,
                       lapply(f, function(r) { incProgress(1 / length(f)); sub_of(r) }))
    cols <- colnames(xs[[1]]); k <- fair_share(vapply(xs, nrow, 0), n)
    lru_put(bcache, key, do.call(rbind, Map(function(x, k) x[sort(sample(nrow(x), k)), cols, drop = FALSE], xs, k)), 3) }
  # every event of one file (up to MERGE_CAP), for showing a single sample in the gating tree; the last 3 files are kept
  acache <- lru()
  file_all <- function(rel) {
    if (is_brel(rel)) return(cx(batch_x(rel, MERGE_CAP)))
    cx(acache[[rel]] %||% withProgress(message = "Reading", detail = basename(rel), value = .5,
                                       lru_put(acache, rel, file_events(fpath(rel), MERGE_CAP, c(SCATTER, unname(g$st$panel))), 3)))
  }
  # last result of an expensive step, reused while its inputs (key) are unchanged: gate edits re-run the reactives
  # below, but only the steps whose inputs changed are recomputed (500,000 events)
  memo_env <- new.env()
  memo <- function(name, key, f) { m <- memo_env[[name]]; if (!is.null(m) && identical(m$key, key)) return(m$val)
    v <- f(); memo_env[[name]] <- list(key = key, val = v); v }
  dot <- reactive(as.numeric(input$g_dot %||% "1"))   # dot size, screen pixels
  pmeta <- new.env()    # plotly source -> which shape is which gate, plotted ranges
  save_st <- function(st = g$st) {
    st$saved <- as.numeric(Sys.time())
    revision <- tryCatch(with_output_lock(g$dir, ".pear-workspace.lock", function() {
      if (!identical(g$revision, workspace_revision(g$dir)))
        stop("This workspace changed in another window. Reopen it before editing.")
      write_workspace(g$dir, st, g$study)
      workspace_revision(g$dir)
    }), error = function(e) {
      showNotification(paste("Workspace save failed:", conditionMessage(e)), type = "error", duration = NULL)
      req(FALSE)
    })
    g$revision <- revision
    g$st <- st
  }
  ldch <- function() { p <- g$st$panel; if ("Viability" %in% names(p)) p[["Viability"]] else NA_character_ }
  nxp <- function() g$st$panel[names(g$st$panel) != "Viability"]   # N x N markers: viability is corrected in the Live step
  axes <- function(step) if (step == "live") c(ldch(), g$st$live_y) else if (step == "beads") c("FSC-A", g$st$beads$y %||% "SSC-A") else GATE_AXES[[step]]
  default_ref <- function(st) { p <- st$tree$population; head(c(p[grepl("^CD45\\b", p, ignore.case = TRUE)], ""), 1) }
  marker_ch <- function() c(setNames(g$st$panel, names(g$st$panel)), setNames(SCATTER, SCATTER))   # label -> channel
  ch_label <- function(ch) { m <- marker_ch(); names(m)[match(ch, m)] %||% ch }
  cof_of <- function(v) if (v %in% SCATTER) NA else g$st$cof[[if (v %in% names(g$st$panel)) g$st$panel[[v]] else v]]   # marker or channel

  observeEvent(input$g_pick, updateTextInput(session, "g_dir", value = choose_folder()))
  observeEvent(input$g_resume, {
    d <- get_pref("last_workspace")
    if (!nzchar(d) || !dir.exists(d)) return(showNotification("Choose a workspace folder to reopen.", type = "warning"))
    updateTextInput(session, "g_dir", value = d)
    load_dir(d)
  })
  observeEvent(input$g_savecopy, {
    req(g$st, g$dir)
    d <- choose_folder()
    req(nzchar(d))
    tryCatch({
      write_workspace_copy(d, g$dir, g$st, g$study)
      showNotification(paste("Workspace copy saved in", d), duration = 10)
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  output$g_status <- renderText(g$msg)

  # ---- study: New study… makes study.csv in a folder; + Add batch… appends an unmixed experiment folder and reloads ----
  observeEvent(input$g_newstudy, { d <- choose_folder(); req(nzchar(d))
    if (!is_study(d) && (is_autospectral(d) || length(list.files(d, "\\.fcs$"))))
      return(showNotification("That is an experiment folder. Pick (or make, in the dialog) a separate folder for the study: it holds study.csv and _gating/; the data stay where they are.",
                              type = "error", duration = 15))
    new_study(d); updateTextInput(session, "g_dir", value = d)
    load_dir(d)
  })
  observeEvent(input$g_addbatch, add_batch_dir(choose_folder()))
  observeEvent(input$pear_drop, if (identical(input$pear_drop$id, "g_batchdrop")) add_batch_dir(drop_dir(input$pear_drop$path)))   # dropped on the batch list
  add_batch_dir <- function(b) {
    d <- g$dir
    req(d, !is.null(g$study), length(b) == 1, nzchar(b))
    tryCatch({
      if (!dir.exists(b) || !nrow(list_samples(b))) stop("No unmixed FCS files in that folder.")
      load_dir(d, study_override = study_with_batch(g$study, b))
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  }

  # ---- load: build the concatenated sample + suggested gates once, then resume from state.rds (or Pear workspace.json) ----
  observeEvent(input$g_load, load_dir(sub("/+$", "", path.expand(input$g_dir))))
  load_dir <- function(d, study_override = NULL) tryCatch({
    if (!dir.exists(d)) stop("Folder not found.")
    revision <- workspace_revision(d)
    ls <- load_state(d)
    study <- if (!is.null(study_override)) resolve_study(study_override, d)
      else if (isTRUE(ls$workspace_version == 2) && !is.null(ls$batches)) resolve_study(ls$batches, d)
      else if (is_study(d)) read_study(d)
      else if (!is.null(ls$batches)) resolve_study(ls$batches, d)
    if (!is.null(study) && !nrow(study)) {
      g$dir <- d; g$study <- study; g$st <- NULL; g$s <- NULL; g$M <- NULL; g$qcdir <- NULL; g$bsel <- NULL
      g$loaded <- g$loaded + 1
      return(g$msg <- "Empty study. Add batches to begin.")
    }
    if (!is.null(study)) {
      miss <- !dir.exists(study$dir)
      if (any(miss)) stop("Batch folder(s) not found: ", paste(sprintf("%s (%s)", study$batch[miss], study$stored[miss]), collapse = ", "))
      pn <- lapply(study$dir, read_panel)
      key <- function(p) paste(sort(paste(names(p), p)), collapse = "|")
      bad <- study$batch[vapply(pn, key, "") != key(pn[[1]])]
      if (length(bad)) stop("Batch(es) ", paste(bad, collapse = ", "), " have a different panel from ", study$batch[1], ".")
    }
    samples <- if (is.null(study)) list_samples(d) else study_samples(study)
    if (is.null(samples) || !nrow(samples) || all(samples$unstained)) stop("No unmixed stained FCS files found in ", d, ".")
    qd <- if (is.null(study)) d else study$dir[1]
    panel <- read_panel(qd)
    n_us <- if (is.null(study)) 20000 else max(2000, 20000 %/% nrow(study))
    f1 <- if (!is.null(study) && is.null(ls$st)) load_state(study$dir[1])$st
    st0 <- if (!is.null(ls$st)) migrate_state(ls$st) else if (!is.null(f1)) prefix_rels(migrate_state(f1), study$batch[1])

    # Keep the currently open analysis intact until the new one is validated and saved.
    withProgress(message = "Loading", value = 0, {
      ms <- merge_set(samples)
      if (!nrow(ms)) ms <- samples[!samples$unstained, ]
      mf <- output_path(d, "_gating/merged.rds")
      M <- if (file.exists(mf)) tryCatch(load_merged(mf), error = function(e) NULL)
      rebuild <- !identical(attr(M, "files"), ms$rel) || !identical(attr(M, "cap"), MERGE_CAP) ||
        !identical(attr(M, "stamp"), file_stamp(ms$path))
      if (rebuild) {
        M <- merge_sample(ms, cols = unique(c(SCATTER, unname(panel), unname(st0$panel))),
                          progress = function(i, n, f) setProgress(.05 + .45 * i / n, detail = sprintf("concatenating file %d of %d: %s", i, n, basename(f))),
                          cached = if (!is.null(study)) function(i) file_sub(d, ms$rel[i], path = ms$path[i]))
      }
      if (!is.null(st0)) {
        st <- st0
        st$panel <- label_viability(st$panel)
        if (!length(st$panel) || !all(st$panel %in% colnames(M))) stop("Saved workspace channels do not match these FCS files.")
        up <- samples$path[samples$unstained]
        ur <- st$unstained_raw[intersect(names(st$unstained_raw), up)]
        new <- samples[samples$path %in% setdiff(up, names(ur)), ]
        st$unstained_raw <- c(ur, if (nrow(new)) unstained_raw(new, n_us))
      } else {
        setProgress(.6, detail = "unstained reference + suggestions")
        ur <- unstained_raw(samples, n_us)
        cs <- if (length(ur)) suggest_cofactor(do.call(rbind, ur), panel) else setNames(rep(3000, length(panel)), panel)
        st <- list(panel = panel, cof = as.list(cs), cof_sugg = cs, cof_done = character(), unstained_raw = ur, overrides = list())
      }
      if (is.null(st$live_y)) st$live_y <- if ("CD3" %in% names(st$panel)) st$panel[["CD3"]] else "SSC-A"
      if (is.null(st$tree)) { st$tree <- empty_tree(); st$geom <- list(); st$geom_override <- list() }
      if (is.null(st$comp)) st$comp <- empty_comp(unname(st$panel))
      if (is.null(st$gates)) st$gates <- auto_gates(apply_comp(M, comp_of(st)), st)
      st <- strat_init(st)
      st$figs <- lapply(st$figs, fig_unhide)
      for (n in names(st$strats)) st$strats[[n]]$figs <- lapply(st$strats[[n]]$figs, fig_unhide)
      if (rebuild) {
        output_path(d, "_gating", directory = TRUE)
        save_merged(M, mf)
      }
      if (is.null(ls$st) || !is.null(study_override)) revision <- with_output_lock(d, ".pear-workspace.lock", function() {
        if (!identical(revision, workspace_revision(d))) stop("Workspace changed while it was loading. Open it again.")
        write_workspace(d, st, study)
        workspace_revision(d)
      })
      if (!identical(revision, workspace_revision(d))) stop("Workspace changed while it was loading. Open it again.")
      if (!is.null(study)) tryCatch(write_study(d, study), error = function(e)
        showNotification(paste("Could not update the study index:", conditionMessage(e)), type = "warning"))
    })
    g$dir <- d; g$study <- study; g$s <- samples; g$qcdir <- qd; g$M <- M; g$st <- st; g$revision <- revision
    set_pref("last_workspace", d)
    if (!isTRUE(g$bsel %in% study$batch)) g$bsel <- NULL
    for (e in list(fcache, acache, bcache, deep_cache)) { rm(list = ls(e, all.names = TRUE), envir = e); e$order <- character() }
    for (e in list(memo_env, img_cache, pmeta)) rm(list = ls(e, all.names = TRUE), envir = e)
    if (!is.null(ls$note)) showNotification(ls$note, duration = 15)
    updateSelectInput(session, "g_file", choices = file_choices()); updateSelectInput(session, "g_ovl", choices = ovl_choices(), selected = "")
    mc <- marker_ch(); updateSelectInput(session, "g_livey", choices = mc[!(mc %in% ldch())], selected = g$st$live_y)
    g$open <- "Live"; g$hsel <- NULL; g$tsample <- MERGED; g$loaded <- g$loaded + 1
    tot <- attr(g$M, "total")
    g$msg <- sprintf("%s%d stained + %d unstained files. Concatenated sample: %s events from the %d fully stained files%s. Panel: %s",
                     if (is.null(study)) "" else sprintf("Study of %d batches. ", nrow(study)), sum(!g$s$unstained), sum(g$s$unstained), format(nrow(g$M), big.mark = ","), length(attr(g$M, "files")),
                     if (!is.null(tot) && tot > MERGE_CAP) sprintf(" (%s in total, down-sampled to %s)", format(tot, big.mark = ","), format(MERGE_CAP, big.mark = ",", scientific = FALSE)) else " (all of their events)",
                     paste(names(g$st$panel), collapse = ", "))
  }, error = function(e) {
    g$msg <- paste("Loading failed:", conditionMessage(e),
                   if (!is.null(g$st)) paste("Still open:", basename(g$dir)))
    showNotification(paste("Couldn't load this folder:", conditionMessage(e)), type = "error", duration = 20)
  })
  batch_group <- function() if (length(g$study)) list(Batches = setNames(as.list(brels()), paste("Batch", g$study$batch)))   # dropdown entries
  file_choices <- function() { s <- stained()$rel; c(list(MERGED), batch_group(), list(Files = setNames(as.list(s), s))) }   # "Gate on"

  # ---- study pane: the batches; click one to show and gate it everywhere (its gate edits apply to it only) ----
  output$g_batches <- renderUI({ b <- g$study; req(!is.null(b)); st <- g$st; s <- g$s
    item <- function(nm, label, note = NULL, title = NULL) tags$div(`data-b` = nm, title = title,
      style = sprintf("padding:4px 8px;cursor:pointer;border-radius:4px;%s", if (identical(g$bsel %||% "", nm)) "background:#dbe9ff;font-weight:bold;" else ""),
      onclick = "Shiny.setInputValue('g_bpick', this.dataset.b, {priority: 'event'})", label, note)
    rows <- lapply(seq_len(nrow(b)), function(i) { nm <- b$batch[i]; mv <- length(st$gate_batch[[nm]]) + length(st$geom_batch[[nm]])
      n <- if (!is.null(s)) sprintf("  %d stained, %d unstained", sum(s$batch %in% nm & !s$unstained), sum(s$batch %in% nm & s$unstained))
      item(nm, nm, tagList(span(style = "color:#666;font-weight:normal", n),
                           if (mv) span(style = sprintf("color:%s;font-weight:normal", BATCH_COL), sprintf("  · %d gate(s) moved", mv))), b$dir[i]) })
    tagList(hr(), strong(sprintf("Study: %d batch(es)", nrow(b))),
      helpText("Click a batch to show it in the scatter steps, Gating tree and Review. Gates moved there apply to that batch only (orange);",
               "the gating tree itself is shared, so every batch reports the same populations."),
      div(style = "border:1px solid #ddd;border-radius:4px;max-height:320px;overflow-y:auto;font-size:13px", `data-drop-input` = "g_batchdrop",
          item("", "All batches (study gates)"), rows),
      div(style = "margin-top:6px", actionButton("g_addbatch", "+ Add batch…"),
          actionButton("g_breset", "Reset batch to study gates", title = "Removes the selected batch's own gates (scatter, live and this strategy's tree)")))
  })
  observeEvent(input$g_bpick, { req(g$st); b <- input$g_bpick; g$bsel <- if (nzchar(b)) b
    r <- if (nzchar(b)) paste0(b, "/") else MERGED; g$tsample <- r
    updateSelectInput(session, "g_file", selected = r); updateSelectInput(session, "g_tsample", selected = r)
    updateSelectInput(session, "g_revset", selected = if (nzchar(b)) b else "*") })
  observeEvent(input$g_breset, { b <- g$bsel
    if (is.null(b)) return(showNotification("Click a batch in the study list first.", type = "warning"))
    showModal(modalDialog(title = sprintf("Reset batch %s to the study gates?", b), easyClose = TRUE,
      "Its own scatter / live gates and the gates moved for it in this strategy's tree are removed. Per-file overrides stay.",
      footer = tagList(modalButton("Cancel"), actionButton("g_bresetok", "Reset", class = "btn-danger")))) })
  observeEvent(input$g_bresetok, { b <- g$bsel; req(b); removeModal()
    mod_st(function(st) { st$gate_batch[[b]] <- NULL; st$geom_batch[[b]] <- NULL; st }); g$rv <- g$rv + 1; g$revv <- g$revv + 1 })
  auto_gates <- function(x, st) {   # sequential suggestions on raw matrix x
    gs <- list(debris = suggest_debris(x)); cells <- in_gate(x, gs$debris, st$cof)
    gs$singlet <- suggest_singlet(x, cells); sing <- cells & in_gate(x, gs$singlet, st$cof)
    if ("Viability" %in% names(st$panel)) gs$live <- suggest_live(x, sing, st$cof, st$panel[["Viability"]], st$live_y)
    gs
  }
  observe({ req(g$st, !is.na(ldch())); v <- g$st$cof[[ldch()]]   # kept in step with the Cofactors step and the axis scale panel
    if (!isTRUE(all.equal(suppressWarnings(as.numeric(isolate(input$g_ldcof))), v)))
      updateSelectInput(session, "g_ldcof", choices = sort(unique(c(COFACTORS, v))), selected = v) })
  observeEvent(input$g_ldcof, { req(g$st, !is.na(ldch())); v <- as.numeric(input$g_ldcof)
    if (is.finite(v) && !isTRUE(all.equal(g$st$cof[[ldch()]], v))) mod_st(function(st) recof(st, ldch(), v)) }, ignoreInit = TRUE)
  observeEvent(input$g_livey, { req(g$st, nzchar(input$g_livey)); if (!identical(g$st$live_y, input$g_livey)) { st <- g$st; st$live_y <- input$g_livey; save_st(st) } })

  output$g_main <- renderUI({   # rebuilt only on load / step change, never on gate edits (would reset inputs mid-drag)
    g$loaded; st <- isolate(g$st); req(st)
    switch(input$g_step,
      cof = tagList(
        div(style = "display:flex;gap:8px;align-items:end", selectInput("g_marker", "Marker (x)", names(st$panel)),
            actionButton("g_prev", "◀ Prev"), actionButton("g_next", "Next ▶"),
            selectInput("g_cofy", "Y axis", isolate(marker_ch()), selected = isolate(input$g_cofy) %||% cof_y()),
            if (length(isolate(g$study))) selectInput("g_cofsrc", "Events from", isolate(c(list(MERGED), batch_group())), isolate(g$tsample), width = 260)),
        helpText("Live stained cells. Click the panel with the best transform: negatives a tight symmetric cloud around 0, positives separated,",
                 "no 'pinched' band at 0 (cofactor too low) or squashed populations (too high). Red box = current choice.",
                 "Suggested = the wider of the unstained's and the stained live cells' negatives (spillover spreading widens them).",
                 if (length(isolate(g$study))) "One cofactor per marker for the whole study: a choice made on one batch applies to every batch."),
        div(style = "margin-bottom:10px", actionButton("g_cofuse", "Accept all suggested", class = "btn-primary", title = "Gates keep their raw-intensity edges"),
            actionButton("g_cofsugg", "Re-suggest", title = if (length(isolate(g$study)))
              "Batch shown: its unstained files and live cells. Concatenated: each batch's unstained suggestion and all live cells, the widest per marker (a too-small cofactor splits a broad negative)"
              else "From the unstained files and the live stained cells, the wider per marker")),
        fluidRow(lapply(seq_along(COFACTORS), function(i) column(3, plotOutput(paste0("g_cf", i), height = 320, click = paste0("g_cfc", i))))),
        tableOutput("g_coftab")),
      debris = tagList(fluidRow(
          column(6, plotOutput("g_glin", height = 520, click = "g_glinclick")),
          column(6, plotOutput("g_gplot", height = 520, click = "g_gclick"))),
        textOutput("g_gtext")),
      singlet = tagList(plotOutput("g_gplot", width = 640, height = 640, click = "g_gclick"), textOutput("g_gtext")),
      live = tagList(
        if (!is.na(isolate(ldch()))) tagList(
          h4("1. Correct Viability against each marker"),
          helpText("Viability (y) vs every marker (x), Singlets of the concatenated sample: live and dead cells, so spill both ways",
                   "is visible. Live and dead populations should sit square, not lean.",
                   strong("Click a plot to correct that pair"), "(magenta frame = corrected). Then draw the live gate below."),
          div(style = "overflow:auto;max-height:60vh", plotOutput("g_ldstrip", width = LD_PX * LD_COLS,
              height = LD_PX * ceiling(length(isolate(nxp())) / LD_COLS))),
          h4("2. Live gate")),
        plotOutput("g_gplot", width = 640, height = 640, click = "g_gclick"), textOutput("g_gtext")),
      nxn = tagList(
        radioButtons("g_nxnview", NULL, inline = TRUE, selected = isolate(input$g_nxnview) %||% "pairs",
                     setNames(c("pairs", "all"), c(sprintf("The %d pairs most at risk (%s cells each)", PAIR_N, format(PAIR_EVENTS, big.mark = ",")),
                                                   sprintf("Every pair (%s cells)", format(NXN_EVENTS, big.mark = ","))))),
        helpText("Live events of the concatenated sample at the chosen cofactors (Viability excluded: corrected in the Live step).",
                 "Good unmixing: populations sit square to the dotted zero lines. A diagonal smear, a negative that bends or fans out,",
                 "or a population below zero = spillover / unmixing error for that pair."),
        helpText("Most at risk = highest spread predicted from the spectra (AutoSpectral's hotspot matrix), then the most similar",
                 "spectra (cosine similarity; ≥ 0.90: some spread is expected). Every pair: the upper triangle gives the similarity.",
                 strong("Click a plot to correct that pair"), "(post-unmixing compensation; magenta frame = corrected)."),
        comp_warn(),
        div(style = "display:flex;gap:16px;align-items:center",
            checkboxInput("g_comp_on", "Apply post-unmixing correction (untick = AutoSpectral as is)", !isFALSE(st$comp_on)),
            actionButton("g_comp_clear", "Clear all corrections"), uiOutput("g_comp_n", inline = TRUE)),
        conditionalPanel("input.g_nxnview == 'pairs'", uiOutput("g_pairs_ui")),
        conditionalPanel("input.g_nxnview == 'all'",
          div(style = "overflow:auto;max-height:85vh", plotOutput("g_nxn", width = NXN_PX * length(isolate(nxp())), height = NXN_PX * length(isolate(nxp())))))),
      tree = tagList(fluidRow(
        column(8,
          div(style = "display:flex;gap:12px;align-items:end;flex-wrap:wrap",
              selectInput("g_tsample", "Show events from", isolate(tree_choices()), isolate(g$tsample), width = 400),
              helpText(style = "margin-bottom:15px;max-width:330px",
                       "Pick one sample (e.g. RTK-1 or an FMO) to place gates on it. Gates drawn or moved here still apply to every file.")),
          div(style = "display:flex;gap:10px;align-items:end;flex-wrap:wrap",
              selectInput("g_axx", "X", isolate(axis_choices()), isolate(axes_for(g$open))[1], width = 170),
              selectInput("g_axy", "Y", isolate(c(axis_choices(), HIST)), isolate(axes_for(g$open))[2], width = 170),
              div(style = "margin-bottom:15px", actionButton("g_flip", "⇄ Flip X / Y", title = "Swap the axes; gates are shown and edited transposed")),
              selectInput("g_ptype", "Plot", c("Pseudocolour" = "pseudo", "Contour + outliers" = "contour"), width = 170),
              selectInput("g_ovl", "Overlay a control (red contours)", isolate(ovl_choices()), isolate(input$g_ovl) %||% "", width = 260),
              div(style = "margin-bottom:15px", strong("New gate: "),
                  actionButton("g_drect", "▭ Rectangle"), actionButton("g_dpoly", "✎ Polygon"), actionButton("g_dquad", "✛ Quadrant"),
                  actionButton("g_dcut", "⊢ Cut from this sample",
                               title = "Show a control (FMO, RTK-1 or unstained) first: puts the gate's edge at a percentile of its events")),
              div(style = "margin-bottom:15px", actionButton("g_lfig", "+ Send to Figures", title = "Adds this plot (with its histogram overlays) to the figure open in the Figures tab"))),
          uiOutput("g_crumb"),
          plotly::plotlyOutput("g_biv", width = paste0(TREE_W, "px"), height = paste0(TREE_H, "px")),
          uiOutput("g_axsliders"), uiOutput("g_tnote"), uiOutput("g_hopts"), uiOutput("g_ascale"),
          helpText("Click an axis name to plot another marker on it (Y: or a histogram of X); click an axis's numbers to set its range."),
          helpText("Rectangle / Polygon: click the button, then drag on the plot (polygon = draw the outline freehand), then name it.",
                   "Drag a gate or its edges to adjust; an edge dragged to the plot border is unbounded.",
                   "Quadrant: placed at the density valleys of the events shown.",
                   "Overlay a control: an FMO or the unstained as red contours over the sample shown, gated the same way, to place the gate edge.",
                   "Cut from this sample: with a control shown, makes a gate of everything above a percentile of the control",
                   "(99.5th by default), i.e. about 0.5% of the control counts as positive.",
                   "Every gate applies to every file; fix single files in Review all files.")),
        column(4,
          h4("Populations"), helpText("Click to select (⇧/⌘-click: several), double-click to open (plot its events). Right-click to copy gates and paste",
                                       "them onto another population, or drag them onto it: copies with everything gated below them."),
          uiOutput("g_hier"),
          div(style = "margin-top:8px", actionButton("g_hopenbtn", "Open"), actionButton("g_hren", "Rename"),
              actionButton("g_hdel", "Delete (+ children)")),
          hr(), strong("Templates"),
          fluidRow(column(8, selectInput("g_template", NULL, c("", templates_all()), width = "100%")),
                   column(4, actionButton("g_tload", "Load"))),
          helpText("Loading replaces this strategy's tree (+ New strategy first to keep it). Gate positions come from the experiment the template was saved",
                   "from; check them (cofactors differ)."),
          fluidRow(column(8, textInput("g_tname", NULL, placeholder = "template name")), column(4, actionButton("g_tsave", "Save")))))),
      review = tagList(
        div(style = "display:flex;gap:10px;align-items:end",
            selectInput("g_revlevel", "Gate", review_levels(st), selected = isolate(input$g_revlevel), width = 380),
            if (length(isolate(g$study))) selectInput("g_revset", "Show", isolate(rev_sets()), isolate(g$bsel) %||% "*", width = 260),
            helpText(style = "margin-bottom:15px", "50,000 events per file (or batch). Double-click one to edit its gate (magenta = file override, orange = batch gate).")),
        uiOutput("g_review_ui")),
      run = tagList(
        fluidRow(
          column(4, selectInput("g_refpop", "Also give % of", c("(none)" = "", st$tree$population), st$ref_pop %||% default_ref(st), width = "100%"),
                 helpText("e.g. CD45+: each population below it as % of it (frequencies_of_<name>.csv). % of parent and % of Live are always written.")),
          column(4, selectizeInput("g_exppops", "Export as FCS", c("Live" = "live", st$tree$population), st$export_pops, multiple = TRUE, width = "100%",
                                   options = list(placeholder = "none")),
                 helpText("Each file's events in these populations, to _gating/export/<population>/, e.g. live CD45+ for UMAP or FlowSOM in OMIQ, FlowJo or R.")),
          column(4, checkboxInput("g_beads", "Counting beads: give cells per µL", isTRUE(st$beads$on)),
                 conditionalPanel("input.g_beads",
                   div(style = "display:flex;gap:6px", numericInput("g_beadn", "Beads per tube", st$beads$n %||% NA, min = 1, width = "50%"),
                       numericInput("g_beadvol", "Sample volume (µL)", st$beads$vol %||% NA, min = 0.001, width = "50%"))))),
        conditionalPanel("input.g_beads", div(style = "border:1px solid #ddd;border-radius:6px;padding:8px 12px;margin-bottom:10px",
          strong("Bead gate"), helpText("All events, concatenated sample. Click the corners around the beads, then Save gate. Make sure the Debris gate leaves the beads out."),
          div(style = "display:flex;gap:10px;align-items:end", selectInput("g_beady", "Y axis", isolate(marker_ch()), st$beads$y %||% "SSC-A", width = 200),
              actionButton("g_bclear", "Clear"), actionButton("g_bsave", "Save gate", class = "btn-success")),
          plotOutput("g_bplot", width = 480, height = 480, click = "g_bclick"), textOutput("g_btext"))),
        actionButton("g_run", "Gate every file", class = "btn-primary"),
        helpText("Writes to _gating/ (strategies after the first: _gating/<name>/): counts.csv (count, % of parent, % of Live, % of all events),",
                 "frequencies.csv (% of parent: one row per file, one column per population), frequencies_of_live.csv, mfi.csv,",
                 "gates_used.csv (every gate per file), cofactors.csv, labels/*.rds"),
                    uiOutput("g_runcomp"), uiOutput("g_written"), tableOutput("g_counts"))
    )
  })

  # ---- cofactors ----
  cof_y <- function() if ("CD3" %in% names(g$st$panel)) g$st$panel[["CD3"]] else "SSC-A"
  cof_rel <- reactive(if (is.null(input$g_cofsrc) || input$g_cofsrc == MERGED || !is_rel(input$g_cofsrc)) NULL else input$g_cofsrc)
  # live stained cells (concatenated, or one batch's), through their scatter / live gates
  cof_data <- reactive({ req(g$st); rel <- cof_rel(); if (is.null(rel)) return(merged_live())
    x <- file_all(rel); x[scatter_steps(x, gates_for(g$st, rel), g$st$cof)$live, , drop = FALSE] })
  cof_suggest <- function(quiet = FALSE) { ur <- g$st$unstained_raw; grp <- g$s$batch[match(names(ur), g$s$path)]
    grp[is.na(grp)] <- ""; b <- batch_of(cof_rel()); if (!is.null(b)) { ur <- ur[grp == b]; grp <- grp[grp == b] }
    ch <- unname(g$st$panel); x <- cof_data()
    if (nrow(x) < 1000 && !length(ur)) return(if (!quiet) showNotification("No unstained files or live cells to suggest from here.", type = "warning"))
    us <- if (length(ur)) suggest_widest(ur, grp, ch) else setNames(rep(1000, length(ch)), ch)   # no unstained: the stained cells alone
    sg <- combine_cof(us, if (nrow(x) >= 1000) suggest_cofactor_stained(x, ch) else NULL)
    if (!identical(g$st$cof_sugg[ch], sg)) mod_st(function(st) { st$cof_sugg[ch] <- sg; st })
    if (!quiet) showNotification(sprintf("Suggested from %s%s, the wider per marker.", if (length(ur)) sprintf("%d unstained file(s) and ", length(ur)) else "",
                                         if (is.null(b)) "the live stained cells" else paste("batch", b, "live cells"))) }
  observeEvent(input$g_cofsugg, { req(g$st); cof_suggest() })
  observeEvent(list(input$g_step, g$loaded), if (identical(input$g_step, "cof") && !is.null(g$st)) cof_suggest(quiet = TRUE))   # each visit: from the gates as they are now
  observeEvent(input$g_cofuse, { req(g$st); mod_st(function(st) { for (ch in unname(st$panel)) st <- recof(st, ch, st$cof_sugg[[ch]]); st }) })
  lapply(seq_along(COFACTORS), function(i) {
    output[[paste0("g_cf", i)]] <- renderPlot({
      req(input$g_marker); x <- cof_data(); ch <- g$st$panel[[input$g_marker]]; yc <- input$g_cofy %||% cof_y()
      if (yc == ch) yc <- if ("CD45" %in% names(g$st$panel) && input$g_marker != "CD45") g$st$panel[["CD45"]] else "SSC-A"
      par(mar = c(4, 4, 2.5, 1))
      dens_plot(asinh(x[, ch] / COFACTORS[i]), tf(x[, yc], yc, g$st$cof), sprintf("%s  (cofactor %d)", input$g_marker, COFACTORS[i]), ch_label(yc),
                n = 2e5, dot = dot(), logax = c(FALSE, yc %in% SCATTER), cof = c(COFACTORS[i], cof_of(yc)),
                main = sprintf("%d%s", COFACTORS[i], if (g$st$cof_sugg[[ch]] == COFACTORS[i]) "  (suggested)" else ""))
      abline(v = 0, col = "grey50", lty = 3)
      if (g$st$cof[[ch]] == COFACTORS[i]) box(col = "red", lwd = 4)
    })
    observeEvent(input[[paste0("g_cfc", i)]], {
      ch <- g$st$panel[[input$g_marker]]; st <- g$st; st$cof[[ch]] <- COFACTORS[i]; st$cof_done <- union(st$cof_done, input$g_marker)
      save_st(st); step_marker(1)
    })
  })
  step_marker <- function(k) { m <- names(g$st$panel); j <- match(input$g_marker, m) + k; if (j >= 1 && j <= length(m)) updateSelectInput(session, "g_marker", selected = m[j]) }
  observeEvent(input$g_next, step_marker(1)); observeEvent(input$g_prev, step_marker(-1))
  output$g_coftab <- renderTable({
    req(g$st); p <- g$st$panel
    data.frame(marker = names(p), channel = p, chosen = sapply(p, function(ch) g$st$cof[[ch]]), suggested = g$st$cof_sugg[p],
               confirmed = names(p) %in% g$st$cof_done)
  })

  output$g_nxn <- renderPlot({
    req(g$st, input$g_nxnview == "all"); x <- merged_live(); validate(need(nrow(x) >= 100, "Fewer than 100 Live events: set the Debris / Singlets / Live gates first."))
    x <- x[sample(nrow(x), min(NXN_EVENTS, nrow(x))), , drop = FALSE]; p <- nxp(); K <- comp_of(g$st)
    nxn_plot(sapply(p, function(ch) asinh(x[, ch] / g$st$cof[[ch]])), paste0(names(p), "\n", sub("-A$", "", p)), spectra_cosine(g$qcdir %||% g$dir, p),
             if (!is.null(K)) K[p, p, drop = FALSE])
  })
  pairs <- reactive({ req(g$st); p <- nxp(); r <- risky_pairs(read_spectra(g$qcdir %||% g$dir), unname(p))
    if (!is.null(r)) head(r, PAIR_N) })
  output$g_pairs_ui <- renderUI({ r <- pairs()
    if (is.null(r)) return(helpText(strong("No spectra in this folder"), "(_AutoSpectral_QC/fluorophore_spectra_used.csv, written by 1. Unmix), so the pairs at risk",
                                   "can't be ranked: use 'Every pair'."))
    plotOutput("g_pairs", width = PAIR_PX * PAIR_COLS, height = PAIR_PX * ceiling(nrow(r) / PAIR_COLS)) })
  output$g_pairs <- renderPlot({
    req(input$g_nxnview == "pairs"); r <- pairs(); req(r); x <- merged_live()
    validate(need(nrow(x) >= 100, "Fewer than 100 Live events: set the Debris / Singlets / Live gates first."))
    x <- x[sample(nrow(x), min(PAIR_EVENTS, nrow(x))), , drop = FALSE]; ch <- unique(c(r$a, r$b))
    v <- sapply(setNames(ch, ch), function(c) asinh(x[, c] / g$st$cof[[c]])); K <- comp_of(g$st)
    pair_grid(v, r, setNames(paste0(ch_label(ch), " (", sub("-A$", "", ch), ")"), ch), if (!is.null(K)) K[ch, ch, drop = FALSE], PAIR_COLS)
  })
  observeEvent(input$g_pairclick, { r <- pairs(); req(r); cc <- input$g_pairclick$coords_css
    k <- floor(cc$y / PAIR_PX) * PAIR_COLS + floor(cc$x / PAIR_PX) + 1; req(floor(cc$x / PAIR_PX) < PAIR_COLS, k <= nrow(r))
    open_cmp(r$a[k], r$b[k], live_idx()) })
  output$g_ldstrip <- renderPlot({
    req(g$st, !is.na(ldch())); r <- sing_idx(); validate(need(length(r) >= 100, "Fewer than 100 Singlets: set the Debris / Singlets gates first."))
    x <- cx(g$M[sample(r, min(LD_EVENTS, length(r))), , drop = FALSE]); p <- nxp(); ld <- ldch()
    ld_strip(sapply(unname(p), function(ch) asinh(x[, ch] / g$st$cof[[ch]])), asinh(x[, ld] / g$st$cof[[ld]]), names(p), ld, comp_of(g$st), LD_COLS)
  })

  # ---- post-unmixing compensation: click an N x N (or Live step viability) panel, drag the two sliders, Apply ----
  observeEvent(input$g_nxnclick, {
    cc <- input$g_nxnclick$coords_css; p <- nxp(); i <- floor(cc$y / NXN_PX) + 1; j <- floor(cc$x / NXN_PX) + 1
    req(i <= length(p), j <= length(p), i != j); if (i < j) { k <- i; i <- j; j <- k }   # upper triangle = same pair
    open_cmp(p[[j]], p[[i]], live_idx())
  })
  observeEvent(input$g_ldclick, {   # viability pairs: Singlets (live + dead), not Live
    cc <- input$g_ldclick$coords_css; p <- nxp(); k <- floor(cc$y / LD_PX) * LD_COLS + floor(cc$x / LD_PX) + 1
    req(floor(cc$x / LD_PX) < LD_COLS, k <= length(p)); open_cmp(p[[k]], ldch(), sing_idx())
  })
  open_cmp <- function(a, b, rows) {   # a = x channel, b = y channel, rows of g$M to draw
    g$cmp <- c(a, b); K <- g$st$comp
    if (isFALSE(g$st$comp_on)) showNotification("Correction is switched off; the editor shows the saved corrections, and Apply switches them back on.", type = "warning")
    K0 <- K; K0[a, b] <- K0[b, a] <- 0
    r <- g$M[rows, , drop = FALSE]; r <- r[sample(nrow(r), min(CMP_EVENTS, nrow(r))), , drop = FALSE]; base <- apply_comp(r, K0)
    kx <- K[b, a]; ky <- K[a, b]
    cofx <- g$st$cof[[a]]; cofy <- g$st$cof[[b]]; vx <- asinh((base[, a] + kx * r[, b]) / cofx); vy <- asinh((base[, b] + ky * r[, a]) / cofy)
    o <- order(dens_rank(vx, vy)); col <- PSEUDO(length(o))   # densest drawn last; colour follows the cell as it moves
    lim <- function(v) { q <- quantile(v, c(.001, .999), names = FALSE); q + c(-.15, .15) * diff(q) }; xr <- lim(vx); yr <- lim(vy)
    tk <- function(cof, r) { t <- asinh_ticks(cof, r); list(at = t$at[t$lab != ""], lab = t$lab[t$lab != ""]) }
    sl <- function(id, vertical) tags$input(id = id, type = "range", min = -CMP_MAX, max = CMP_MAX, step = 0.0005, value = 0,
      style = if (vertical) "writing-mode:vertical-lr;direction:rtl;height:520px;width:24px" else "width:525px;margin-left:55px")
    num <- function(id) tags$input(id = id, type = "number", step = 0.0005, value = 0, style = "width:85px")
    xl <- ch_label(a); yl <- ch_label(b)
    showModal(modalDialog(title = sprintf("Post-unmixing compensation: %s vs %s", xl, yl), size = "l", easyClose = FALSE,
      comp_warn(short = TRUE),
      div(style = "display:flex;align-items:center;gap:6px", sl("cmp_kys", TRUE), tags$canvas(id = "cmp_cv", width = 580, height = 575)),
      div(style = "margin-left:30px", sl("cmp_kxs", FALSE)),
      div(style = "display:flex;gap:30px;margin:10px 0 0 30px",
          div(strong(sprintf("%s  +=  ", yl)), num("cmp_kyn"), sprintf(" × %s  (left slider)", xl)),
          div(strong(sprintf("%s  +=  ", xl)), num("cmp_kxn"), sprintf(" × %s  (bottom slider)", yl))),
      helpText("Centre = AutoSpectral as is. Left slider up lifts the", xl, "positive cells; bottom slider right pushes the", yl,
               "positive cells right. Aim: each population square to the dotted zero lines. Arrow keys on a slider = fine steps."),
      footer = tagList(actionButton("cmp_reset", "Reset pair to 0"), modalButton("Cancel"), actionButton("cmp_ok", "Apply", class = "btn-success"))))
    session$sendCustomMessage("cmp_data", list(rx = r[o, a], ry = r[o, b], bx = base[o, a], by = base[o, b], cx = cofx, cy = cofy, col = col,
      kx = kx, ky = ky, xr = xr, yr = yr, xt = tk(cofx, xr), yt = tk(cofy, yr), xl = xl, yl = yl))
  }
  observeEvent(input$g_cmp_set, {
    a <- g$cmp[1]; b <- g$cmp[2]; v <- input$g_cmp_set
    mod_st(function(st) { st$comp[b, a] <- v$kx; st$comp[a, b] <- v$ky; st$comp_on <- TRUE; st })
    write_comp(g$st, g$dir); updateCheckboxInput(session, "g_comp_on", value = TRUE); removeModal()
    showNotification(sprintf("Saved to %s", file.path(g$dir, "_gating/postcomp.csv")))
  })
  observeEvent(input$g_comp_on, { req(g$st); if (!identical(!isFALSE(g$st$comp_on), input$g_comp_on)) mod_st(function(st) { st$comp_on <- input$g_comp_on; st }) }, ignoreInit = TRUE)
  observeEvent(input$g_comp_clear, { req(g$st); mod_st(function(st) { st$comp[] <- 0; st }); write_comp(g$st, g$dir) })
  output$g_comp_n <- renderUI({ req(g$st); comp_status(g$st) })
  comp_status <- function(st) { cs <- comp_summary(st$comp); if (!cs$pairs) return(NULL)   # N x N step and Run step
    on <- !isFALSE(st$comp_on); big <- cs$max > COMP_STRONG
    span(style = sprintf("color:%s;font-weight:600", if (big && on) "#b00" else "#a0a"),
      sprintf("Residual spill correction is %s: %d pair%s edited (max |k| = %s)%s", if (on) "ON" else "OFF (saved, not applied)", cs$pairs,
              if (cs$pairs == 1) "" else "s", format(signif(cs$max, 2)), if (on) "." else ""),
      if (big && on) span(sprintf(" Caution: |k| above %s is a large edit, almost always a wrong spectrum rather than residual spill. Check the controls and unmix again.", COMP_STRONG))) }

  # ---- scatter / live gate editor: the main step view (id "g_g") and the per-file pop-up from Review (id "g_m") ----
  # data for a step: concatenated sample or that file's 50k subsample, restricted to the parent gate
  step_data <- function(step, rel) {
    x <- if (is.null(rel)) cx(g$M) else if (is_brel(rel)) file_all(rel) else file_x(rel)
    if (step != "beads") x <- x[x[, "FSC-A"] < SAT & x[, "SSC-A"] < SAT & x[, "FSC-A"] > 0, , drop = FALSE]   # beads: every event, as Run counts them
    gs <- if (is.null(rel)) g$st$gates else gates_for(g$st, rel)
    if (step %in% c("singlet", "live")) x <- x[in_gate(x, gs$debris, g$st$cof), , drop = FALSE]
    if (step == "live") x <- x[in_gate(x, gs$singlet, g$st$cof), , drop = FALSE]
    list(x = x, gate = gs[[step]], override = !is.null(rel) && !is.null(own_gate(g$st, rel, step)))
  }
  densify <- function(gx, gy, k = 40) {   # straight edges in log space become curves on a linear plot
    i <- c(seq_along(gx), 1); t <- seq(0, 1, length.out = k)
    list(x = unlist(lapply(seq_along(gx), function(j) gx[i[j]] + t * (gx[i[j + 1]] - gx[i[j]]))),
         y = unlist(lapply(seq_along(gx), function(j) gy[i[j]] + t * (gy[i[j + 1]] - gy[i[j]]))))
  }
  scatter_editor <- function(id, step_r, rel_r) {
    poly <- reactiveVal(list(x = numeric(), y = numeric()))
    dat <- reactive({ req(g$st, step_r() %in% names(GATE_AXES))
      validate(need(step_r() != "live" || !is.na(ldch()), "No viability dye in this panel, so there is no live gate: go on to the next step."))
      step_data(step_r(), rel_r()) })
    observeEvent(list(step_r(), rel_r()), poly(list(x = numeric(), y = numeric())))
    title <- function(d) sprintf("%s  —  %s%s", step_r(), tree_label(rel_r()), if (!d$override) "" else if (is_brel(rel_r())) "  [batch gate]" else "  [file override]")
    output[[paste0(id, "plot")]] <- renderPlot({
      d <- dat(); a <- axes(step_r()); x <- d$x; p <- poly()
      dens_plot(tf(x[, a[1]], a[1], g$st$cof), tf(x[, a[2]], a[2], g$st$cof), ch_label(a[1]), ch_label(a[2]), dot = dot(),
                logax = a %in% SCATTER, cof = c(cof_of(a[1]), cof_of(a[2])), main = paste(title(d), if (step_r() == "debris") "(log)" else ""))
      if (!is.null(d$gate)) {
        if (identical(d$gate$yvar, a[2])) draw_gate(d$gate, gate_col(rel_r(), step_r()))
        else { abline(v = range(d$gate$x), lty = 2, lwd = 2); mtext(sprintf("saved gate was drawn against %s: LD range shown", ch_label(d$gate$yvar)), 3, .2, cex = .8) }
      }
      if (length(p$x)) { polygon(p$x, p$y, border = "magenta", lwd = 2, lty = 2); points(p$x, p$y, pch = 19, col = "magenta") }
    })
    output[[paste0(id, "lin")]] <- renderPlot({   # debris only: same events and gate on linear axes
      d <- dat(); x <- d$x; p <- poly()
      dens_plot(x[, "FSC-A"], x[, "SSC-A"], "FSC-A", "SSC-A", dot = dot(), si = TRUE, main = paste(title(d), "(linear)"))
      if (!is.null(d$gate)) { q <- densify(d$gate$x, d$gate$y); polygon(10^q$x, 10^q$y, border = "black", lwd = 2) }
      if (length(p$x)) { q <- densify(p$x, p$y); polygon(10^q$x, 10^q$y, border = "magenta", lwd = 2, lty = 2); points(10^p$x, 10^p$y, pch = 19, col = "magenta") }
    })
    output[[paste0(id, "text")]] <- renderText({
      d <- dat(); if (is.null(d$gate)) return("No gate saved for this step.")
      sprintf("Saved gate keeps %.1f%% of %s parent events shown.", 100 * mean(in_gate(d$x, d$gate, g$st$cof)), format(nrow(d$x), big.mark = ","))
    })
    add <- function(x, y) { p <- poly(); poly(list(x = c(p$x, x), y = c(p$y, y))) }
    observeEvent(input[[paste0(id, "click")]], { e <- input[[paste0(id, "click")]]; add(e$x, e$y) })
    observeEvent(input[[paste0(id, "linclick")]], { e <- input[[paste0(id, "linclick")]]; add(log10(max(e$x, 1e3)), log10(max(e$y, 1e3))) })
    observeEvent(input[[paste0(id, "clear")]], poly(list(x = numeric(), y = numeric())))
    observeEvent(input[[paste0(id, "suggest")]], {
      if (step_r() == "live" && is.na(ldch())) return(showNotification("No viability dye in this panel.", type = "warning"))
      x <- dat()$x; s <- step_r()
      if (s == "beads") return(showNotification("Click the corners around the bead cloud.", type = "warning"))
      gs <- switch(s, debris = suggest_debris(x), singlet = suggest_singlet(x, rep(TRUE, nrow(x))),
                   live = suggest_live(x, rep(TRUE, nrow(x)), g$st$cof, ldch(), g$st$live_y))
      poly(gs[c("x", "y")])
    })
    observeEvent(input[[paste0(id, "save")]], {
      p <- poly(); if (length(p$x) < 3) return(showNotification("Need at least 3 vertices (or Auto-suggest).", type = "warning"))
      a <- axes(step_r()); if (anyNA(a)) return(showNotification("No viability dye in this panel.", type = "warning"))
      gate <- c(p, list(xvar = a[1], yvar = a[2])); st <- g$st; rel <- rel_r()
      if (is.null(rel)) st$gates[[step_r()]] <- gate else { k <- own_slot(rel, "gates"); st[[k[1]]][[k[2]]][[step_r()]] <- gate }
      save_st(st); poly(list(x = numeric(), y = numeric())); showNotification("Gate saved.")
    })
    observeEvent(input[[paste0(id, "unover")]], { rel <- rel_r(); req(rel, own_gate(g$st, rel, step_r()))
      k <- own_slot(rel, "gates"); mod_st(function(st) { st[[k[1]]][[k[2]]][[step_r()]] <- NULL; st }) })
  }
  cur_rel <- reactive(if (is.null(input$g_file) || input$g_file == MERGED) NULL else input$g_file)
  observeEvent(input$g_gpromote, { rel <- cur_rel(); req(is_brel(rel)); b <- batch_of(rel); step <- input$g_step
    if (is.null(g$st$gate_batch[[b]][[step]])) return(showNotification("This batch has no gate of its own at this step.", type = "warning"))
    mod_st(function(st) promote_batch(st, b, steps = step)); showNotification(sprintf("Batch %s's %s gate is now the study gate.", b, step)) })
  own_gate <- function(st, rel, step) { k <- own_slot(rel, "gates"); st[[k[1]]][[k[2]]][[step]] }   # rel's own scatter / live gate, or NULL
  # colour of a scatter / live gate drawn for rel: magenta = that file's own, orange = its batch's (study), black = study / all files
  gate_col <- function(rel, step) if (is.null(rel)) "black" else
    if (!is_brel(rel) && !is.null(g$st$overrides[[rel]][[step]])) "magenta" else
    if (!is.null(g$st$gate_batch[[batch_of(rel)]][[step]])) BATCH_COL else "black"
  scatter_editor("g_g", reactive(input$g_step), cur_rel)
  scatter_editor("g_m", reactive(g$ed$level), reactive(g$ed$rel))
  scatter_editor("g_b", reactive(if (identical(input$g_step, "run") && isTRUE(input$g_beads)) "beads" else "none"), reactive(NULL))   # Run: counting beads
  # Run settings, saved with the analysis
  set_st <- function(k, v) if (!is.null(g$st) && !identical(g$st[[k]], v)) mod_st(function(st) { st[[k]] <- v; st })
  observeEvent(input$g_refpop, set_st("ref_pop", if (nzchar(input$g_refpop)) input$g_refpop), ignoreInit = TRUE)
  observeEvent(input$g_exppops, set_st("export_pops", as.character(input$g_exppops)), ignoreInit = TRUE, ignoreNULL = FALSE)
  observeEvent(list(input$g_beads, input$g_beadn, input$g_beadvol, input$g_beady), { req(g$st, !is.null(input$g_beads))
    num <- function(v) if (is.numeric(v) && length(v) == 1 && is.finite(v)) v
    set_st("beads", list(on = isTRUE(input$g_beads), n = num(input$g_beadn), vol = num(input$g_beadvol), y = input$g_beady %||% "SSC-A")) }, ignoreInit = TRUE)

  # ---- gating tree: open a population, pick X / Y, draw named gates; children listed on the right ----
  axis_choices <- function() c(names(g$st$panel)[names(g$st$panel) != "Viability"], SCATTER)
  # every template is listed; one using markers this panel lacks is refused on Load with the missing names
  templates_all <- function() { f <- list.files(TEMPLATE_DIR, "\\.csv$", full.names = TRUE); setNames(f, sub("[.]csv$", "", basename(f))) }
  us_all <- reactive({ req(g$st); if (length(g$st$unstained_raw)) do.call(rbind, g$st$unstained_raw) })
  # what the Live events depend on (concatenated sample, or file rel with its own scatter / live gates)
  live_key <- function(st, rel = NULL) list(g$loaded, rel, if (is.null(rel)) st$gates else gates_for(st, rel), st$cof, comp_of(st), st$panel)
  steps_m <- reactive({ req(g$st); st <- g$st   # debris / singlet / live membership of g$M's rows
    memo("steps_m", live_key(st), function() scatter_steps(cx(g$M), st$gates, st$cof)) })
  live_idx <- reactive(which(steps_m()$live)); sing_idx <- reactive(which(steps_m()$singlets))
  merged_live <- reactive({ req(g$st); memo("merged_live", live_key(g$st), function() cx(g$M[live_idx(), , drop = FALSE])) })
  memb <- reactive({ req(g$st); st <- g$st
    memo("memb", c(live_key(st), list(st$tree, st$geom)), function() gate_tree(merged_live(), st$tree, st$geom, st)) })
  # events shown in the gating tree: the concatenated sample (default) or one file picked in "Show events from" (all
  # its events up to MERGE_CAP, through its own gates, i.e. as Run will gate it). x = Live events, M = membership.
  tree_rel <- reactive({ r <- input$g_tsample; if (is.null(r) || r == MERGED || is.null(g$s) || !is_rel(r)) NULL else r })
  # where gate edits in the Gating tree go: the study (concatenated, or one experiment) or, in a study, the batch shown
  # (a batch, or one of its files, e.g. its FMO). NULL = study / all files, "<batch>/" = that batch.
  scope_rel <- function(rel = tree_rel()) if (is.null(rel) || !length(g$study)) NULL else paste0(batch_of(rel), "/")
  set_geom <- function(st, rel, ch) {   # gate positions ch (gid -> geometry) saved at the level of rel (NULL = study / all files)
    if (is.null(rel)) st$geom[names(ch)] <- ch else { k <- own_slot(rel, "geom"); st[[k[1]]][[k[2]]][names(ch)] <- ch }
    st }
  drop_geom <- function(st, rel, gids) { k <- own_slot(rel, "geom")   # back to the level above for these gates
    if (!is.null(st[[k[1]]][[k[2]]])) st[[k[1]]][[k[2]]][gids] <- NULL
    st }
  bovr_of <- function(st, rel) if (!is.null(rel)) names(st$geom_batch[[batch_of(rel)]])   # tree gates moved for rel's batch
  observeEvent(input$g_tsample, g$tsample <- input$g_tsample)
  tree_dat <- reactive({
    req(g$st); rel <- tree_rel(); if (is.null(rel)) return(list(x = merged_live(), M = memb(), rel = NULL))
    st <- g$st; gs <- gates_for(st, rel); gm <- geom_for(st, rel)
    x <- memo("tree_x", live_key(st, rel), function() { x <- file_all(rel); x[scatter_steps(x, gs, st$cof)$live, , drop = FALSE] })
    list(x = x, M = memo("tree_M", c(live_key(st, rel), list(st$tree, gm)), function() gate_tree(x, st$tree, gm, st)), rel = rel)
  })
  tree_label <- function(rel) if (is.null(rel)) "concatenated" else if (is_brel(rel)) paste("batch", batch_of(rel)) else basename(rel)
  tree_choices <- function() {   # "Show events from": concatenated first, then the files grouped
    s <- g$s; if (is.null(s)) return(MERGED)
    fmo <- grepl("FMO", basename(s$rel), ignore.case = TRUE) & !s$unstained; grp <- function(r) if (length(r)) setNames(r, r)
    c(setNames(list(MERGED), sprintf("Concatenated: %d fully stained files, %s events", length(attr(g$M, "files")), format(nrow(g$M), big.mark = ","))),
      batch_group(), Filter(length, list(`Stained samples` = grp(s$rel[!s$unstained & !fmo]), FMO = grp(s$rel[fmo]), Unstained = grp(s$rel[s$unstained]))))
  }
  pop_mask <- function(p, M, n) if (p == "Live") rep(TRUE, n) else M[, p]
  # control overlay (gating tree): FMOs and unstained first, then the other stained files
  ovl_choices <- function() { s <- g$s; if (is.null(s)) return(c("None" = ""))
    fmo <- grepl("FMO", basename(s$rel), ignore.case = TRUE) & !s$unstained; grp <- function(r) if (length(r)) setNames(r, r)
    c(list(None = ""), Filter(length, list(FMO = grp(s$rel[fmo]), Unstained = grp(s$rel[s$unstained]), `Other samples` = grp(s$rel[!s$unstained & !fmo])))) }
  # events of population p in control file rel (its 50k subsample), through its own gates as Run gates it
  ctrl_pop <- function(rel, p) { st <- g$st; x <- file_x(rel); key <- live_key(st, rel); gm <- geom_for(st, rel)
    live <- memo(paste0("ovl_x", rel), key, function() x[scatter_steps(x, gates_for(st, rel), st$cof)$live, , drop = FALSE])
    M <- memo(paste0("ovl_M", rel), c(key, list(st$tree, gm)), function() gate_tree(live, st$tree, gm, st))
    if (p != "Live" && !(p %in% colnames(M))) return(live[0, , drop = FALSE])
    live[pop_mask(p, M, nrow(live)), , drop = FALSE] }
  mod_st <- function(f) save_st(f(g$st))

  # remembered axes per opened population; else the axes its first child gate was drawn on
  axes_for <- function(p) { t <- g$st$tree
    g$st$axes[[p]] %||% (if (any(t$parent == p)) unlist(t[match(p, t$parent), c("x", "y")])) %||%
      c(if ("CD3" %in% names(g$st$panel)) "CD3" else axis_choices()[1], "SSC-A") }
  open_pop <- function(p) {
    g$open <- p; a <- axes_for(p); updateSelectInput(session, "g_axx", selected = a[1]); updateSelectInput(session, "g_axy", selected = a[2])
  }
  observeEvent(list(input$g_axx, input$g_axy), {
    req(g$st, input$g_axx, input$g_axy); a <- c(input$g_axx, input$g_axy)
    if (!identical(g$st$axes[[g$open]], a)) mod_st(function(st) { st$axes[[g$open]] <- a; st })
  }, ignoreInit = TRUE)
  # g$hsel: the population Open / Rename / Delete act on (the last clicked); g$hsels: every selected one (⇧/⌘-click), copied
  observeEvent(input$g_hsel, { e <- input$g_hsel
    g$hsels <- if (!isTRUE(e$add)) e$pop else if (e$pop %in% g$hsels) setdiff(g$hsels, e$pop) else c(g$hsels, e$pop)
    g$hsel <- if (length(g$hsels)) g$hsels[length(g$hsels)] })
  observeEvent(g$hsel, if (!isTRUE(g$hsel %in% g$hsels)) g$hsels <- g$hsel, ignoreNULL = FALSE)   # set elsewhere: it alone
  paste_gates <- function(pops, to) {
    r <- copy_gates(g$st, pops, to); if (!length(r$new)) return(showNotification("Nothing to paste there.", type = "warning"))
    mod_st(function(st) r$st); g$hsel <- r$new[1]; g$rv <- g$rv + 1
    showNotification(sprintf("Under %s: %s. Rename them if needed.", to, paste(r$new, collapse = ", ")), duration = 12)
  }
  observeEvent(input$g_hclip, { e <- input$g_hclip; req(g$st)
    if (e$cmd == "copy") { g$clip <- setdiff(g$hsels, "Live"); if (length(g$clip)) showNotification(paste("Copied:", paste(g$clip, collapse = ", "))) }
    else if (!length(g$clip)) showNotification("Right-click a population and Copy gates first.", type = "warning")
    else paste_gates(g$clip, e$pop) })
  observeEvent(input$g_hcopyto, { e <- input$g_hcopyto; req(g$st, e$pop %in% c("Live", g$st$tree$population))
    paste_gates(if (e$pop %in% g$hsels) g$hsels else e$pop, e$to) })
  observeEvent(input$g_hopen, { g$hsel <- input$g_hopen; open_pop(input$g_hopen) })
  observeEvent(input$g_hopenbtn, { req(g$hsel); open_pop(g$hsel) })

  output$g_crumb <- renderUI({
    req(g$st); t <- g$st$tree; p <- g$open; path <- p
    while (p != "Live") { p <- t$parent[t$population == p]; path <- c(p, path) }
    d <- tree_dat(); n <- sum(pop_mask(g$open, d$M, nrow(d$x)))
    div(style = "font-size:15px;margin-bottom:4px", strong(paste(path, collapse = " ▸ ")),
        sprintf("  (%s events, %s)", format(n, big.mark = ","), tree_label(d$rel)))
  })
  output$g_tnote <- renderUI({   # where edits go (study), and whether the file shown has its own version of a gate on this plot
    rel <- tree_rel(); req(g$st, input$g_axx, input$g_axy); sc <- scope_rel(rel)
    o <- if (!is.null(rel) && !is_brel(rel)) intersect(unique(plot_rows(g$open, input$g_axx, input$g_axy)$gid), names(g$st$geom_override[[rel]])) else character()
    tagList(if (length(g$study)) div(style = sprintf("color:%s;margin:4px 0", BATCH_COL),
      if (is.null(sc)) "Gates moved here set the study gates: every batch that hasn't moved its own."
      else tagList(sprintf("Gates moved here apply to batch %s only (orange = moved for this batch). New gates are added to every batch.", batch_of(sc)),
                   if (length(intersect(biv_view()$rows$gid, bovr_of(g$st, sc)))) actionLink("g_tpromote", "Make this batch's gates on this plot the study gates"))),
    if (length(o)) div(style = "color:#a0a;margin:4px 0", sprintf("%s has its own version of %s (set in Review all files), which Run uses for this file. The gates drawn here are the ones for all other files.",
                                                   basename(rel), paste(g$st$tree$population[g$st$tree$gid %in% o], collapse = ", "))))
  })

  output$g_hier <- renderUI({   # counts and % of parent in the sample shown (concatenated, or the file picked)
    req(g$st); t <- g$st$tree; d <- tree_dat(); M <- d$M; n0 <- nrow(d$x)
    cnt <- c(Live = n0, colSums(M)); par_n <- function(p) cnt[[if (p == "Live") "Live" else t$parent[t$population == p]]]
    row <- function(p, depth) {
      pct <- if (p == "Live") "" else sprintf("%.1f%%", 100 * cnt[[p]] / max(1, par_n(p)))
      ax <- if (p == "Live") "" else { i <- match(p, t$population); sprintf("%s / %s", t$x[i], t$y[i]) }
      tags$div(`data-pop` = p, `data-figpop` = p, draggable = "true", title = ax,
        `data-sel` = if (p %in% g$hsels) "1",
        style = sprintf("padding:3px 6px 3px %dpx;cursor:pointer;user-select:none;border-radius:4px;%s%s", 6 + 16 * depth,
                        if (p %in% g$hsels) "background:#dbe9ff;" else "", if (p == g$open) "font-weight:bold;" else ""),
        onclick = "Shiny.setInputValue('g_hsel', {pop: this.dataset.pop, add: event.shiftKey || event.metaKey || event.ctrlKey}, {priority: 'event'})",
        ondblclick = "Shiny.setInputValue('g_hopen', this.dataset.pop, {priority: 'event'})",
        if (p == g$open) "▶ ", p, span(style = "color:#666;font-weight:normal", sprintf("  %s  %s", pct, format(cnt[[p]], big.mark = ","))))
    }
    walk <- function(p, depth) c(list(row(p, depth)), unlist(lapply(t$population[t$parent == p], walk, depth + 1), recursive = FALSE))
    tagList(div(style = "color:#666;font-size:12px;margin-bottom:3px", sprintf("Counts and %% of parent in: %s", tree_label(d$rel))),
            div(style = "border:1px solid #ddd;border-radius:4px;max-height:520px;overflow-y:auto;font-size:13px", walk("Live", 0)))
  })

  observeEvent(input$g_tpromote, { sc <- scope_rel(); req(sc); b <- batch_of(sc)
    mod_st(function(st) promote_batch(st, b, biv_view()$rows$gid)); g$rv <- g$rv + 1
    showNotification(sprintf("Batch %s's gates on this plot are now the study gates.", b)) })

  # plotly plot with the gates in `rows` as editable shapes; pmeta[[src]] maps shape index -> gate. The events are an
  # image laid under the axes (dot_image), so every event is drawn, as small as one pixel, at any event count.
  rng <- function(v) { q <- plot_lim(v); q + c(-.05, .05) * diff(q) }
  cl <- function(v, lim) min(max(v, lim[1]), lim[2])
  img_cache <- new.env()   # src -> last image: redrawn only when the events, axes, size or dot size change
  hash <- function(x) if (requireNamespace("rlang", quietly = TRUE) && exists("hash", asNamespace("rlang"))) rlang::hash(x) else
    paste(vapply(x, function(v) sum(as.numeric(v) * seq_along(v)), 0), collapse = "|")
  dot_image <- function(src, xv, yv, xr, yr, w, h, col = NULL) {   # w, h: plotting area, screen px -> PNG data URI at the screen's pixel density
    pr <- session$clientData$pixelratio %||% 1; d <- max(1, round(dot() * pr))      # device pixels per dot
    W <- round(w * pr); H <- round(h * pr); key <- hash(list(xv, yv, xr, yr, W, H, d, col))
    if (!identical(img_cache[[src]]$key, key)) {
      idx <- dens_index(xv, yv, c(xr, yr), max(1, W %/% d), max(1, H %/% d)); if (!is.null(col)) idx[!is.na(idx)] <- 1L   # col: one colour, no density
      idx <- idx[pmin(nrow(idx), (seq_len(H) - 1) %/% d + 1), pmin(ncol(idx), (seq_len(W) - 1) %/% d + 1), drop = FALSE]   # dot = d x d pixels
      png <- if (is.null(col)) index_png(idx) else index_png(idx, col)
      img_cache[[src]] <- list(key = key, uri = paste0("data:image/png;base64,", gsub("[\r\n]", "", jsonlite::base64_enc(png))))
    }
    img_cache[[src]]$uri
  }
  # axis ranges of population p on axes xa / ya in the concatenated sample. One file is drawn on these same axes (one scale
  # for all samples), so an FMO and the stained samples line up; NULL = use the file's own range
  concat_lim <- function(p, xa, ya) {
    M <- memb(); x <- merged_live(); if (p != "Live" && !(p %in% colnames(M))) return(NULL)
    m <- pop_mask(p, M, nrow(x)); if (sum(m) < 20) return(NULL)
    list(x = rng(axis_val(x, xa, g$st)[m]), y = rng(axis_val(x, ya, g$st)[m]))
  }
  gate_plotly <- function(src, xv, yv, xa, ya, rows, geom, ovr = character(), title = "", size = c(TREE_W, TREE_H), lim = NULL, ptype = "pseudo", bovr = character(), ovl = NULL) {
    xr <- lim$x %||% rng(xv); yr <- lim$y %||% rng(yv); u <- c(xr, yr); shapes <- list(); who <- character(); role <- character(); ann <- list()
    for (gid in unique(rows$gid)) {
      gm <- geom[[gid]]; r1 <- rows[rows$gid == gid, ]; if (is.null(gm)) next
      ln <- list(color = if (gid %in% ovr) "magenta" else if (gid %in% bovr) BATCH_COL else "black", width = 1.5)
      sh <- switch(r1$shape[1],
        rect = list(list(type = "rect", x0 = cl(gm$x0, xr), x1 = cl(gm$x1, xr), y0 = cl(gm$y0, yr), y1 = cl(gm$y1, yr), fillcolor = "rgba(0,0,0,0.04)")),
        poly = list(list(type = "path", path = paste0("M", paste(gm$x, gm$y, sep = ",", collapse = "L"), "Z"), fillcolor = "rgba(0,0,0,0.04)")),
        quad = list(list(type = "line", x0 = gm$cx, x1 = gm$cx, y0 = yr[1], y1 = yr[2]), list(type = "line", x0 = xr[1], x1 = xr[2], y0 = gm$cy, y1 = gm$cy)))
      shapes <- c(shapes, lapply(sh, function(s) c(s, list(line = ln))))
      who <- c(who, rep(gid, length(sh))); role <- c(role, switch(r1$shape[1], rect = "rect", poly = "poly", quad = c("qv", "qh")))
      for (k in seq_len(nrow(r1))) {
        p <- label_xy(r1$shape[k], gm, r1$quad[k], u); q <- r1$quad[k]
        ann[[length(ann) + 1]] <- list(x = p[1], y = p[2], showarrow = FALSE, font = list(size = 12), bgcolor = "rgba(255,255,255,0.75)",
          text = sprintf("<b>%s</b> %.1f%%", ptxt(r1$population[k]), 100 * mean(in_shape(xv, yv, r1$shape[k], q, gm))),
          xanchor = switch(r1$shape[k], rect = "left", poly = "center", quad = if (substr(q, 1, 1) == "+") "right" else "left"),
          yanchor = switch(r1$shape[k], rect = "top", poly = "middle", quad = if (substr(q, 2, 2) == "+") "top" else "bottom"))
      }
    }
    pmeta[[src]] <- list(who = who, role = role, xr = xr, yr = yr)
    mg <- list(l = 55, r = 10, t = 35, b = 50)
    ct <- if (ptype == "contour") contour_overlay(xv, yv, u)   # contour: lines + the outlying events as black dots
    img <- list(source = if (is.null(ct)) dot_image(src, xv, yv, xr, yr, size[1] - mg$l - mg$r, size[2] - mg$t - mg$b)
                         else dot_image(src, xv[ct$out], yv[ct$out], xr, yr, size[1] - mg$l - mg$r, size[2] - mg$t - mg$b, col = "#000000"),
                xref = "x", yref = "y", x = xr[1], y = yr[2], sizex = diff(xr), sizey = diff(yr), sizing = "stretch", xanchor = "left", yanchor = "top", layer = "below")
    p <- plotly::plot_ly(x = xr, y = yr, type = "scatter", mode = "markers", marker = list(size = 1, opacity = 0), hoverinfo = "none", source = src)   # invisible: sets up the axes
    if (!is.null(ct)) p <- plotly::add_trace(p, x = ct$x, y = ct$y, type = "scatter", mode = "lines", line = list(color = "black", width = .8), hoverinfo = "none", inherit = FALSE)
    if (length(ovl$x) >= 50) { oc <- contour_overlay(ovl$x, ovl$y, u, probs = c(.02, .1, .3, .5, .7, .9))   # control: red contours over the events
      p <- plotly::add_trace(p, x = oc$x, y = oc$y, type = "scatter", mode = "lines", line = list(color = "#d62728", width = 1.4), hoverinfo = "none", inherit = FALSE) }
    p |>
      plotly::layout(xaxis = c(list(title = ptxt(xa), range = xr, zeroline = FALSE, showgrid = FALSE, fixedrange = TRUE), ply_ticks(xa, xr)),
                     yaxis = c(list(title = ptxt(ya), range = yr, zeroline = FALSE, showgrid = FALSE, fixedrange = TRUE), ply_ticks(ya, yr)),
                     title = list(text = ptxt(title), font = list(size = 13)), dragmode = FALSE, shapes = shapes, annotations = ann, images = list(img),
                     newshape = list(line = list(color = "magenta", width = 2), fillcolor = "rgba(255,0,255,0.05)"),
                     margin = mg, plot_bgcolor = "white", showlegend = FALSE) |>
      plotly::config(edits = list(shapePosition = TRUE), displayModeBar = FALSE, doubleClick = FALSE) |> plotly::event_register("plotly_relayout")
  }
  ply_ticks <- function(v, lim) {   # plotly ticks: arcsinh axes in raw units, scatter (log10) as 10^k
    sup <- function(l) sub("^(-?)10\\^(\\d)$", "\\110<sup>\\2</sup>", l)
    if (v %in% SCATTER) return(list(tickvals = 3:7, ticktext = sup(paste0("10^", 3:7))))
    t <- asinh_ticks(cof_of(v), lim); list(tickvals = c(t$at, t$minor), ticktext = c(sup(t$lab), rep("", length(t$minor))), ticklen = 6)
  }
  # relayout event -> list(changed = gid -> new geometry, new = geometry of a newly drawn shape). e[["shapes"]], not
  # e$shapes: $ partial-matches a lone "shapes[0].path" (dragging a polygon), which used to end the session.
  ub <- function(lo, hi, lim) { a <- sort(c(lo, hi)); tol <- .02 * diff(lim)   # edge at the plot border = unbounded
    c(if (a[1] <= lim[1] + tol) -Inf else a[1], if (a[2] >= lim[2] - tol) Inf else a[2]) }
  path_xy <- function(p) { v <- as.numeric(regmatches(p, gregexpr("-?[0-9.]+(e[-+]?[0-9]+)?", p))[[1]]); list(x = v[c(TRUE, FALSE)], y = v[c(FALSE, TRUE)]) }
  shape_geom <- function(s, m) if (identical(s$type, "path")) c(list(shape = "poly"), path_xy(s$path)) else {
    xs <- ub(as.numeric(s$x0), as.numeric(s$x1), m$xr); ys <- ub(as.numeric(s$y0), as.numeric(s$y1), m$yr)
    list(shape = "rect", x0 = xs[1], x1 = xs[2], y0 = ys[1], y1 = ys[2]) }
  read_relayout <- function(src, geom) {
    m <- pmeta[[src]]
    req(m)
    e <- plotly::event_data("plotly_relayout", source = src, priority = "event")
    req(e)
    if (!is.null(e[["shapes"]])) { sh <- e[["shapes"]]; s <- if (is.data.frame(sh)) as.list(sh[nrow(sh), ]) else sh[[length(sh)]]; return(list(new = shape_geom(s, m))) }
    keys <- grep("^shapes\\[", names(e), value = TRUE); req(length(keys)); out <- list()
    for (k in unique(as.integer(sub("^shapes\\[(\\d+)\\].*", "\\1", keys)))) {
      gid <- m$who[k + 1]; gm <- out[[gid]] %||% geom[[gid]]; v <- function(nm) e[[sprintf("shapes[%d].%s", k, nm)]]
      gm <- switch(m$role[k + 1],
        rect = { r <- list(x0 = v("x0") %||% cl(gm$x0, m$xr), x1 = v("x1") %||% cl(gm$x1, m$xr), y0 = v("y0") %||% cl(gm$y0, m$yr), y1 = v("y1") %||% cl(gm$y1, m$yr))
                 s <- shape_geom(r, m); s$shape <- NULL; s },
        poly = if (!is.null(v("path"))) path_xy(v("path")) else gm,
        qv = { x <- c(v("x0"), v("x1")); if (length(x)) gm$cx <- mean(as.numeric(x)); gm },
        qh = { y <- c(v("y0"), v("y1")); if (length(y)) gm$cy <- mean(as.numeric(y)); gm })
      out[[gid]] <- gm
    }
    list(changed = out)
  }

  plot_rows <- function(p, xa, ya) { t <- g$st$tree; t[t$parent == p & t$x == xa & t$y == ya, , drop = FALSE] }
  # events of population p plotted in the gating tree. tree_dat's sample is down-sampled (MERGE_CAP over all files), so
  # a small population has few events there: below DEEP_MIN it is read again from every event of the files, through
  # the same gates, and up to DEEP_MIN of them are shown (an equal share per file). Kept for the last 4 populations;
  # editing gates drawn on p's own plot (its children) doesn't re-read, editing p's gate or an ancestor's does.
  DEEP_MIN <- 2e5
  deep_cache <- lru()
  pop_events <- function(p, d) {
    x <- d$x[pop_mask(p, d$M, nrow(d$x)), , drop = FALSE]
    down <- if (is.null(d$rel)) attr(g$M, "total") > nrow(g$M) else is_brel(d$rel) || nrow(acache[[d$rel]]) >= MERGE_CAP
    if (nrow(x) >= DEEP_MIN || !isTRUE(down)) return(x)
    st <- g$st; t <- st$tree; line <- p; while (line[1] != "Live") line <- c(t$parent[t$population == line[1]], line)
    ta <- t[t$population %in% line, , drop = FALSE]; gs <- if (is.null(d$rel)) st$gates else gates_for(st, d$rel); gm <- geom_for(st, d$rel)
    files <- if (is.null(d$rel)) attr(g$M, "files") else if (is_brel(d$rel)) files_of(d$rel) else d$rel
    key <- hash(list(p, d$rel, live_key(st, d$rel), ta, gm[ta$gid], files))
    if (!is.null(deep_cache[[key]])) return(deep_cache[[key]])
    out <- withProgress(message = sprintf("Reading every %s event", p), value = 0, lapply(seq_along(files), function(i) {
      setProgress(i / length(files), detail = basename(files[i]))
      x <- cx(file_events(fpath(files[i]), Inf, c(SCATTER, unname(st$panel)))); x <- x[scatter_steps(x, gs, st$cof)$live, , drop = FALSE]
      if (p == "Live") x else x[gate_tree(x, ta, gm, st)[, p], , drop = FALSE] }))
    k <- fair_share(vapply(out, nrow, 0), DEEP_MIN)
    x <- do.call(rbind, Map(function(x, k) x[sort(sample(nrow(x), k)), , drop = FALSE], out, k))
    lru_put(deep_cache, key, x, 4)
  }
  # the tree plot as shown: gates drawn on these two axes either way round; flipped ones (drawn on Y / X) transposed
  biv_view <- function() {
    t <- g$st$tree; xa <- input$g_axx; ya <- input$g_axy
    rows <- t[t$parent == g$open & ((t$x == xa & t$y == ya) | (t$x == ya & t$y == xa)), , drop = FALSE]
    fl <- rows$x != xa; geom <- geom_for(g$st, scope_rel())
    for (gid in unique(rows$gid[fl])) geom[[gid]] <- tgeom(rows$shape[rows$gid == gid][1], geom[[gid]])
    rows$quad[fl] <- rev_quad(rows$quad[fl])
    list(rows = rows, geom = geom, flipped = unique(rows$gid[fl]))
  }
  # axis transform for marker / scatter v, raw intensity <-> plotted units; st$axrange[[v]] = user range (raw)
  ax_fwd <- function(r, v) if (v %in% SCATTER) log10(pmax(r, 1e3)) else asinh(r / cof_of(v))
  ax_inv <- function(u, v) if (v %in% SCATTER) 10^u else sinh(u) * cof_of(v)
  user_lim <- function(v) { r <- g$st$axrange[[v]]; if (length(r) == 2) ax_fwd(r, v) }
  output$g_biv <- plotly::renderPlotly({
    g$rv; req(g$st, input$g_axx, input$g_axy); d <- tree_dat(); x <- pop_events(g$open, d)
    validate(need(nrow(x) >= 20, "Fewer than 20 events in this population."))
    if (input$g_axy == HIST) return(tree_hist(x, d) |> htmlwidgets::onRender(AXIS_CLICK_JS))
    v <- biv_view(); xa <- input$g_axx; ya <- input$g_axy
    cl <- if (!is.null(d$rel)) concat_lim(g$open, xa, ya)
    lim <- list(x = user_lim(xa) %||% cl$x, y = user_lim(ya) %||% cl$y); lim <- lim[!vapply(lim, is.null, TRUE)]
    ov <- NULL; ovr <- input$g_ovl %||% ""
    if (nzchar(ovr) && is_rel(ovr)) { o <- ctrl_pop(ovr, g$open)
      ov <- list(x = axis_val(o, xa, g$st), y = axis_val(o, ya, g$st))
      if (nrow(o) < 50) showNotification(sprintf("%s has only %d %s events: too few for contours.", basename(ovr), nrow(o), g$open), type = "warning", id = "ovl_few") }
    gate_plotly("biv", axis_val(x, xa, g$st), axis_val(x, ya, g$st), xa, ya, v$rows, v$geom,
                title = sprintf("%s  (%s, %s events shown)%s", g$open, tree_label(d$rel), format(nrow(x), big.mark = ","),
                                if (length(ov$x) >= 50) sprintf("  · red: %s (%s events)", basename(ovr), format(length(ov$x), big.mark = ",")) else ""),
                lim = if (length(lim)) lim, ptype = input$g_ptype %||% "pseudo", bovr = bovr_of(g$st, scope_rel()), ovl = ov) |>
      htmlwidgets::onRender(AXIS_CLICK_JS)
  })
  # Plotly registers relayout when the widget renders. Wait for an actual browser event.
  observeEvent(input[["plotly_relayout-biv"]], {
    req(input$g_axy != HIST); v <- biv_view(); r <- read_relayout("biv", v$geom)
    if (!is.null(r$new)) return(ask_name(r$new))
    req(length(r$changed))
    for (gid in intersect(names(r$changed), v$flipped)) r$changed[[gid]] <- tgeom(g$st$tree$shape[g$st$tree$gid == gid][1], r$changed[[gid]])
    sc <- scope_rel(); mod_st(function(st) set_geom(st, sc, r$changed))
  })
  observeEvent(input$g_flip, { req(input$g_axx, input$g_axy, !is_hist()); x <- input$g_axx
    updateSelectInput(session, "g_axx", selected = input$g_axy); updateSelectInput(session, "g_axy", selected = x) })
  # click an axis name: pick the marker for it; click its numbers: the scale panel below the plot
  observeEvent(input$g_axclick, { a <- input$g_axclick; req(g$st, a$axis %in% c("x", "y"))
    cur <- input[[paste0("g_ax", a$axis)]]
    if (a$part == "scale") return(g$ascale <- a$axis)
    g$axpick <- a$axis
    showModal(modalDialog(title = sprintf("%s axis: plot which marker?", toupper(a$axis)), easyClose = TRUE, footer = modalButton("Cancel"),
      radioButtons("g_axpick", NULL, c(axis_choices(), if (a$axis == "y") c("Histogram of X" = HIST)), cur, inline = TRUE)))
  })
  observeEvent(input$g_axpick, { a <- g$axpick; req(a); id <- paste0("g_ax", a)
    if (!identical(input$g_axpick, input[[id]])) { updateSelectInput(session, id, selected = input$g_axpick); removeModal() } })
  output$g_ascale <- renderUI({
    a <- g$ascale; req(g$st, a); v <- input[[paste0("g_ax", a)]]; req(v, v != HIST)
    r <- g$st$axrange[[v]]; sc <- v %in% SCATTER; f <- function(n) signif(n, 3)
    div(style = "border:1px solid #ccc;border-radius:4px;padding:8px 12px;margin:6px 0;max-width:600px;background:#fafafa",
      div(style = "display:flex;justify-content:space-between", strong(sprintf("Scale of %s (%s axis)", v, toupper(a))),
          actionLink("g_asclose", "✕ close")),
      div(style = "display:flex;gap:10px;align-items:end;flex-wrap:wrap",
        numericInput("g_asmin", "Minimum (raw)", if (length(r)) f(r[1]) else NA, width = 130),
        numericInput("g_asmax", "Maximum (raw)", if (length(r)) f(r[2]) else NA, width = 130),
        div(style = "margin-bottom:15px", actionButton("g_asset", "Apply range"), actionButton("g_asauto", "Auto range"))),
      if (!sc) helpText("To compress or spread the negatives, use the slider under the plot."))
  })
  observeEvent(input$g_asclose, g$ascale <- NULL)
  as_var <- function() { req(g$ascale); input[[paste0("g_ax", g$ascale)]] }
  observeEvent(input$g_asset, { v <- as_var(); r <- c(input$g_asmin, input$g_asmax)
    if (any(!is.finite(r)) || r[1] >= r[2] || (v %in% SCATTER && r[2] <= 1e3))
      return(showNotification("Range: two numbers, minimum below maximum (raw intensity, as on the axis).", type = "error"))
    mod_st(function(st) { st$axrange[[v]] <- r; st }) })
  observeEvent(input$g_asauto, { v <- as_var(); mod_st(function(st) { st$axrange[[v]] <- NULL; st }) })
  # ---- axis sliders under the gating plot: compress / spread the negatives of a marker axis (its arcsinh cofactor, like
  # FlowJo's width basis). One notch = one step of COF_STEPS; changes that marker everywhere, gates keep their raw edges.
  cof_step <- function(v) which.min(abs(log(COF_STEPS / v)))
  output$g_axsliders <- renderUI({
    input$g_step; g$loaded; st <- isolate(g$st); req(st, input$g_axx, input$g_axy)   # not on every gate edit: would reset a slider mid-drag
    one <- function(a, v) if (!(v %in% SCATTER) && v != HIST && v %in% names(st$panel)) div(class = "ax-slider",
      div(style = "display:flex;align-items:center;gap:8px;max-width:560px;font-size:12px", strong(style = "width:110px", sprintf("%s (%s) negatives", v, toupper(a))),
          span(style = "color:#667", "spread out"),
          div(style = "flex:1", sliderInput(paste0("g_axs", a), NULL, 1, length(COF_STEPS), isolate(cof_step(cof_of(v))), step = 1, ticks = FALSE, width = "100%")),
          span(style = "color:#667", "compressed")))
    div(style = "margin:4px 0 0 55px", tags$style(".ax-slider .irs-single, .ax-slider .irs-min, .ax-slider .irs-max { display: none; } .ax-slider .form-group { margin-bottom: 0; }"),
        one("x", input$g_axx), one("y", input$g_axy))
  })
  lapply(c("x", "y"), function(a) {
    s <- debounce(reactive(input[[paste0("g_axs", a)]]), 350)
    observeEvent(s(), { v <- input[[paste0("g_ax", a)]]; req(g$st, v, v %in% names(g$st$panel)); k <- s(); req(is.numeric(k), k >= 1, k <= length(COF_STEPS))
      ch <- g$st$panel[[v]]; new <- COF_STEPS[k]
      if (cof_step(g$st$cof[[ch]]) != k) mod_st(function(st) recof(st, ch, new)) }, ignoreInit = TRUE)
  })
  draw_mode <- function(m) plotly::plotlyProxyInvoke(plotly::plotlyProxy("g_biv", session), "relayout", list(dragmode = m))
  # histogram (Y = HIST): gates are drawn on two-marker plots only
  is_hist <- function() if (identical(input$g_axy, HIST)) { showNotification("Gates are drawn on two-marker plots: click the Y axis name and pick a marker.", type = "warning"); TRUE } else FALSE
  observeEvent(input$g_drect, if (!is_hist()) draw_mode("drawrect"))
  observeEvent(input$g_dpoly, if (!is_hist()) draw_mode("drawclosedpath"))
  side <- function(m, s) if (s == "") "" else paste0(m, s)
  ask_name <- function(gm) {   # name a newly drawn rectangle / polygon
    g$pending <- gm; s <- function(lo, hi) if (is.infinite(hi) && is.finite(lo)) "+" else if (is.infinite(lo) && is.finite(hi)) "-" else ""
    def <- if (gm$shape == "rect") trimws(paste(side(input$g_axx, s(gm$x0, gm$x1)), side(input$g_axy, s(gm$y0, gm$y1)))) else ""
    showModal(modalDialog(title = sprintf("Name the new gate (child of %s)", g$open), textInput("g_pname", NULL, def),
      footer = tagList(actionButton("g_pcancel", "Cancel"), actionButton("g_pok", "Add", class = "btn-success")), easyClose = FALSE))
  }
  quad_modal <- function(note = NULL) {   # name the four children of the quadrant in g$pending
    q <- c("++", "+-", "-+", "--")
    showModal(modalDialog(title = sprintf("Quadrant on %s: name the populations to keep (leave blank to skip)", g$open), note,
      fluidRow(lapply(seq_along(q), function(i) column(6, textInput(paste0("g_q", i), q[i],
        paste(side(input$g_axx, substr(q[i], 1, 1)), side(input$g_axy, substr(q[i], 2, 2))))))),
      footer = tagList(actionButton("g_pcancel", "Cancel"), actionButton("g_pok", "Add", class = "btn-success")), easyClose = FALSE))
  }
  observeEvent(input$g_dquad, {   # quadrant: centre at the valleys of the open population (events shown), then name the four children
    req(g$st, input$g_axx, input$g_axy, !is_hist()); d <- tree_dat(); x <- d$x[pop_mask(g$open, d$M, nrow(d$x)), , drop = FALSE]; req(nrow(x) >= 20)
    g$pending <- c(list(shape = "quad"), suggest_quad(axis_val(x, input$g_axx, g$st), axis_val(x, input$g_axy, g$st)))
    quad_modal()
  })
  observeEvent(input$g_pcancel, { removeModal(); g$pending <- NULL; g$rv <- g$rv + 1 })
  names_ok <- function(nm) all(nzchar(nm)) && !any(nm %in% c("Live", g$st$tree$population)) && !anyDuplicated(nm)
  add_gate <- function(gm, nm, quad = "") {   # new gate(s) on the current X / Y, children of the open population
    gid <- new_gid(g$st$tree)
    rows <- data.frame(population = nm, parent = g$open, x = input$g_axx, y = input$g_axy, shape = gm$shape, quad = quad, gid = gid)
    gm$shape <- NULL
    mod_st(function(st) { st$tree <- rbind(st$tree, rows); st$geom[[gid]] <- gm; st })
    g$hsel <- rows$population[1]; g$rv <- g$rv + 1
  }
  observeEvent(input$g_pok, {
    gm <- g$pending; req(gm); quads <- c("++", "+-", "-+", "--")
    nm <- if (gm$shape == "quad") trimws(vapply(1:4, function(i) input[[paste0("g_q", i)]], "")) else trimws(input$g_pname)
    keep <- nzchar(nm)
    if (!any(keep) || !names_ok(nm[keep])) return(showNotification("Names must be non-empty, unique and not 'Live'.", type = "error"))
    removeModal(); add_gate(gm, nm[keep], if (gm$shape == "quad") quads[keep] else ""); g$pending <- NULL
  })

  # ---- cut from a control: with one sample shown (FMO, RTK-1, unstained), a gate of everything above a percentile of
  # its events in the open population, on X or Y (the other axis unlimited). Applies to every file like any gate. ----
  cut_axes <- function() { a <- c(X = input$g_axx, Y = input$g_axy); a[!(a %in% SCATTER)] }
  observeEvent(input$g_dcut, {
    req(g$st, input$g_axx, input$g_axy, !is_hist()); d <- tree_dat()
    if (is.null(d$rel)) return(showNotification(paste("First pick the control under 'Show events from' (an FMO, RTK-1 or the unstained):",
                                                      "the cut is placed on its events."), type = "warning", duration = 10))
    a <- cut_axes(); if (!length(a)) return(showNotification("Both axes are scatter: put a marker on X or Y.", type = "warning"))
    ch <- setNames(names(a), sprintf("%s (%s axis)", a, names(a))); if (length(a) == 2) ch <- c(ch, "Both: quadrant" = "XY")
    showModal(modalDialog(title = sprintf("Cut from %s, on %s events", basename(d$rel), g$open), easyClose = FALSE,
      radioButtons("g_cut_ax", "Cut on", ch, inline = TRUE),
      numericInput("g_cut_pct", "Percentile of this sample's events (the gate is everything above it)", 99.5, min = 50, max = 99.99, step = 0.1),
      conditionalPanel("input.g_cut_ax != 'XY'", textInput("g_cut_name", "Name of the new gate", side(a[[1]], "+"))),
      helpText("99.5 leaves about 0.5% of this control's events in the gate: the false-positive rate you accept.",
               "Set it on an FMO that lacks this marker (or the unstained), then switch 'Show events from' back to",
               "Concatenated or a stained sample to read the positives. The cut is an ordinary rectangle gate",
               "(or quadrant): drag its edge to adjust it. 'Both' (e.g. on the unstained) puts a quadrant's centre at",
               "that percentile on both axes."),
      footer = tagList(modalButton("Cancel"), actionButton("g_cut_ok", "Add gate", class = "btn-success"))))
  })
  observeEvent(input$g_cut_ax, { a <- cut_axes()[input$g_cut_ax]; req(!is.na(a)); updateTextInput(session, "g_cut_name", value = side(a, "+")) }, ignoreInit = TRUE)
  observeEvent(input$g_cut_ok, {
    d <- tree_dat(); req(d$rel, input$g_cut_ax); ax <- input$g_cut_ax; p <- input$g_cut_pct; nm <- trimws(input$g_cut_name %||% "")
    if (!is.numeric(p) || is.na(p) || p <= 0 || p >= 100) return(showNotification("Percentile: a number between 0 and 100, e.g. 99.5.", type = "error"))
    if (ax != "XY" && !names_ok(nm)) return(showNotification("Name empty or already used.", type = "error"))
    x <- d$x[pop_mask(g$open, d$M, nrow(d$x)), , drop = FALSE]
    if (nrow(x) < 50) return(showNotification(sprintf("Only %d %s events in %s: too few for a percentile.", nrow(x), g$open, basename(d$rel)), type = "error"))
    cut_at <- function(v) quantile(axis_val(x, v, g$st), p / 100, names = FALSE)
    if (ax == "XY") {   # quadrant centred at the control's percentile on both axes; name its quadrants next
      g$pending <- list(shape = "quad", cx = cut_at(input$g_axx), cy = cut_at(input$g_axy))
      return(quad_modal(helpText(sprintf("Centre: the %s percentile of %s on %s and on %s.", p, basename(d$rel), input$g_axx, input$g_axy))))
    }
    a <- cut_axes()[[ax]]; ct <- cut_at(a)
    gm <- if (ax == "X") list(shape = "rect", x0 = ct, x1 = Inf, y0 = -Inf, y1 = Inf) else list(shape = "rect", x0 = -Inf, x1 = Inf, y0 = ct, y1 = Inf)
    removeModal(); add_gate(gm, nm)
    showNotification(sprintf("%s = %s above %s (%s percentile of %s, %s). Applies to every file.", nm, a,
                             format(signif(sinh(ct) * cof_of(a), 3), big.mark = ","), p, basename(d$rel), g$open), duration = 12)
  })

  observeEvent(input$g_hren, {
    req(g$hsel, g$hsel != "Live")
    showModal(modalDialog(title = paste("Rename", g$hsel), textInput("g_rnname", NULL, g$hsel),
      footer = tagList(modalButton("Cancel"), actionButton("g_rnok", "Rename", class = "btn-success"))))
  })
  observeEvent(input$g_rnok, {
    old <- g$hsel; new <- trimws(input$g_rnname)
    if (!nzchar(new) || new %in% c("Live", g$st$tree$population)) return(showNotification("Name empty or already used.", type = "error"))
    mod_st(function(st) { t <- st$tree; t$population[t$population == old] <- new; t$parent[t$parent == old] <- new; st$tree <- t
      if (length(st$axes)) names(st$axes)[names(st$axes) == old] <- new
      if (length(st$layout)) st$layout$pop[st$layout$pop == old] <- new
      rn <- function(l) { if (identical(l$pop, old)) l$pop <- new; l }   # figure panels and their histogram layers
      st$figs <- lapply(st$figs, function(F) { F$panels <- lapply(F$panels, function(p) { p <- rn(p); p$layers <- lapply(p$layers, rn); p }); F }); st })
    if (g$open == old) g$open <- new
    g$hsel <- new; removeModal(); g$rv <- g$rv + 1
  })
  observeEvent(input$g_hdel, {
    p <- g$hsel; req(p, p != "Live"); gone <- c(p, descendants(g$st$tree, p))
    mod_st(function(st) { st$tree <- st$tree[!st$tree$population %in% gone, ]; keep <- unique(st$tree$gid)
      st$geom <- st$geom[names(st$geom) %in% keep]; st$geom_override <- lapply(st$geom_override, function(o) o[names(o) %in% keep])
      st$geom_batch <- lapply(st$geom_batch, function(o) o[names(o) %in% keep])
      st$axes[gone] <- NULL; st })
    if (g$open %in% gone) g$open <- "Live"
    g$hsel <- NULL; g$rv <- g$rv + 1; showNotification(paste("Deleted:", paste(gone, collapse = ", ")))
  })
  observeEvent(input$g_tload, {
    req(nzchar(input$g_template))
    miss <- setdiff(axis_case(template_axes(input$g_template), g$st$panel), c(names(g$st$panel), SCATTER))
    if (length(miss)) return(showNotification(paste0("Template uses markers not in this panel: ", paste(miss, collapse = ", "),
      ". Rename them in ", basename(input$g_template), " (x / y columns, in ", TEMPLATE_DIR, ") to this panel's names: ", paste(names(g$st$panel), collapse = ", ")),
      type = "error", duration = NULL))
    withProgress(message = "Loading template", { tp <- read_template(input$g_template, merged_live(), g$st, us_all()) })
    mod_st(function(st) { st$tree <- tp$tree; st$geom <- tp$geom; st$geom_override <- list(); st$geom_batch <- list(); st$axes <- list(); st })
    g$open <- "Live"; g$hsel <- NULL; g$rv <- g$rv + 1
    showNotification(sprintf("Loaded %d populations. Previous tree replaced.", nrow(tp$tree)))
  })
  observeEvent(input$g_tsave, {
    nm <- gsub("[^A-Za-z0-9_-]", "_", input$g_tname); req(nzchar(nm), nrow(g$st$tree))
    f <- file.path(TEMPLATE_DIR, paste0(nm, ".csv")); write_template(g$st, f); showNotification(paste("Saved", f))
  })

  # ---- review: every file at one gate level; double-click a file to fix its gate in a pop-up ----
  review_levels <- function(st) {
    sc <- intersect(c("debris", "singlet", "live"), names(st$gates)); t <- st$tree
    lv <- unique(t[c("parent", "x", "y")])
    c(setNames(sc, sc), setNames(sprintf("tree|%s|%s|%s", lv$parent, lv$x, lv$y), sprintf("%s:  %s / %s", lv$parent, lv$x, lv$y)))
  }
  rev_sets <- function() c("One per batch (batch gates)" = "*", setNames(g$study$batch, paste("Files of batch", g$study$batch)))
  rev_rels <- reactive({ s <- stained()$rel; if (!length(g$study)) return(s)   # thumbnails of the review grid
    v <- input$g_revset %||% "*"; if (v == "*") brels() else s[stained()$batch %in% v] })
  output$g_review_ui <- renderUI({ req(input$g_revlevel); n <- length(rev_rels())
    plotOutput("g_review", width = THUMB * THUMB_COLS, height = THUMB * ceiling(n / THUMB_COLS)) })
  # one file's events at a level: list(xv, yv, labels, draw = function to overlay the gate(s))
  level_view <- function(rel, level, st) {
    x <- file_x(rel); gs <- gates_for(st, rel); sc <- scatter_steps(x, gs, st$cof)
    if (!startsWith(level, "tree|")) {
      gate <- gs[[level]]; x <- x[switch(level, debris = rep(TRUE, nrow(x)), singlet = sc$cells, live = sc$singlets), , drop = FALSE]
      col <- gate_col(rel, level)
      return(list(xv = tf(x[, gate$xvar], gate$xvar, st$cof), yv = tf(x[, gate$yvar], gate$yvar, st$cof), logax = c(gate$xvar, gate$yvar) %in% SCATTER,
                  cof = c(cof_of(gate$xvar), cof_of(gate$yvar)),
                  pct = sprintf("%.0f%%", 100 * mean(in_gate(x, gate, st$cof))), draw = function() draw_gate(gate, col)))
    }
    l <- strsplit(level, "|", fixed = TRUE)[[1]]; live <- x[sc$live, , drop = FALSE]; gm <- geom_for(st, rel)
    M <- gate_tree(live, st$tree, gm, st); x <- live[pop_mask(l[2], M, nrow(live)), , drop = FALSE]
    rows <- st$tree[st$tree$parent == l[2] & st$tree$x == l[3] & st$tree$y == l[4], ]; xv <- axis_val(x, l[3], st); yv <- axis_val(x, l[4], st)
    list(xv = xv, yv = yv, logax = l[3:4] %in% SCATTER, cof = c(cof_of(l[3]), cof_of(l[4])), pct = "",
         draw = function() draw_tree_rows(rows, gm, xv, yv, names(st$geom_override[[rel]]), bovr = bovr_of(st, rel)))
  }
  output$g_review <- renderPlot({
    g$revv; req(input$g_revlevel, g$st); st <- isolate(g$st); s <- rev_rels(); req(length(s))
    par(mfrow = c(ceiling(length(s) / THUMB_COLS), THUMB_COLS), mar = c(2, 2, 2, .5), mgp = c(1, .3, 0), tcl = -.2)
    withProgress(message = "Reading files (first time only)", value = 0, for (i in seq_along(s)) {
      incProgress(1 / length(s), detail = s[i]); v <- level_view(s[i], input$g_revlevel, st)
      dens_plot(v$xv, v$yv, "", "", n = 5e4, dot = dot(), logax = v$logax, cof = v$cof, cex.main = .75, cex.axis = .6,
                main = sprintf("%s  %s", substr(tree_label(s[i]), 1, 30), v$pct))
      v$draw()
    })
  })
  observeEvent(input$g_revdbl, {
    cc <- input$g_revdbl$coords_css; j <- floor(cc$y / THUMB) * THUMB_COLS + floor(cc$x / THUMB) + 1; req(j <= length(rev_rels()))
    rel <- rev_rels()[j]; lv <- input$g_revlevel; g$ed <- list(level = lv, rel = rel); who <- if (is_brel(rel)) "this batch" else "this file"
    body <- if (!startsWith(lv, "tree|")) tagList(
        if (lv == "debris") fluidRow(column(6, plotOutput("g_mlin", height = 420, click = "g_mlinclick")), column(6, plotOutput("g_mplot", height = 420, click = "g_mclick")))
        else plotOutput("g_mplot", width = 560, height = 560, click = "g_mclick"),
        textOutput("g_mtext"),
        div(actionButton("g_msuggest", "Auto-suggest"), actionButton("g_mclear", "Clear"), actionButton("g_msave", paste("Save for", who), class = "btn-success"),
            actionButton("g_munover", if (is_brel(rel)) "Use the study gate" else "Use the gate for all files")),
        helpText("Click to add vertices, then Save for", paste0(who, ".")))
      else tagList(plotly::plotlyOutput("g_mbiv", width = "560px", height = "580px"),
                   helpText("Drag a gate or its edges: the change applies to", who, "only", if (is_brel(rel)) "(orange)." else "(magenta)."),
                   actionButton("g_mtreerevert", if (is_brel(rel)) "Use the study gates on this plot" else "Use the gates for all files on this plot"))
    showModal(modalDialog(title = tree_label(rel), size = "l", body, footer = actionButton("g_mdone", "Done", class = "btn-primary")))
  })
  observeEvent(input$g_mdone, { removeModal(); g$ed <- NULL; g$revv <- g$revv + 1 })
  ed_rows <- reactive({ l <- strsplit(g$ed$level, "|", fixed = TRUE)[[1]]; list(l = l, rows = plot_rows(l[2], l[3], l[4])) })
  output$g_mbiv <- plotly::renderPlotly({
    req(g$ed, startsWith(g$ed$level, "tree|")); e <- ed_rows(); rel <- g$ed$rel; st <- g$st; gm <- geom_for(st, rel)
    x <- memo("ed_x", live_key(st, rel), function() { x <- file_all(rel); x[scatter_steps(x, gates_for(st, rel), st$cof)$live, , drop = FALSE] })
    M <- memo("ed_M", c(live_key(st, rel), list(st$tree, gm)), function() gate_tree(x, st$tree, gm, st))
    x <- x[pop_mask(e$l[2], M, nrow(x)), , drop = FALSE]
    validate(need(nrow(x) >= 20, "Fewer than 20 events in this population for this file."))
    gate_plotly("mbiv", axis_val(x, e$l[3], st), axis_val(x, e$l[4], st), e$l[3], e$l[4], e$rows, gm,
                ovr = names(st$geom_override[[rel]]), title = sprintf("%s  (%s)", e$l[2], tree_label(rel)), size = c(560, 580),
                lim = concat_lim(e$l[2], e$l[3], e$l[4]), bovr = bovr_of(st, rel))
  })
  observeEvent(input[["plotly_relayout-mbiv"]], {
    req(g$ed); rel <- g$ed$rel; r <- read_relayout("mbiv", geom_for(g$st, rel)); req(length(r$changed))
    mod_st(function(st) set_geom(st, rel, r$changed))
  })
  observeEvent(input$g_mtreerevert, {
    rel <- g$ed$rel; gids <- unique(ed_rows()$rows$gid)
    mod_st(function(st) drop_geom(st, rel, gids))
  })

  # ---- histogram (Y axis = HIST): the open population on X, plus overlays g$hov = list(pop, sample, col) dragged from
  # the population list or added from another sample (e.g. the FMO under the stained). Legend gives each median. ----
  layer_label <- function(l) sprintf("%s · %s", l$pop, tree_label(if (nzchar(l$sample)) l$sample))
  layer_vals <- function(l, xa) lay_view(l$pop, xa, xa, if (nzchar(l$sample)) l$sample)$xv   # NULL if the population / file is gone
  med_raw <- function(v, a) format(signif(ax_inv(median(v), a), 3), big.mark = ",")   # median, raw intensity (as mfi.csv)
  next_col <- function(L) setdiff(LAYER_COLS, vapply(L, `[[`, "", "col"))[1] %||% LAYER_COLS[1]
  tree_hist <- function(x, d) {
    xa <- input$g_axx; base <- list(pop = g$open, sample = sample_of(tree_rel()), col = LAYER_COLS[1])
    L <- c(list(c(base, list(v = axis_val(x, xa, g$st)))), lapply(g$hov, function(l) c(l, list(v = layer_vals(l, xa)))))
    L <- Filter(function(l) length(l$v) >= 10, L)
    xr <- user_lim(xa) %||% (if (!is.null(d$rel)) concat_lim(g$open, xa, xa)$x) %||% rng(L[[1]]$v)
    norm <- if (isFALSE(input$g_hnorm)) "count" else "mode"; pmeta[["biv"]] <- NULL
    p <- plotly::plot_ly(source = "biv"); top <- 0
    for (l in L) { h <- hist_curve(l$v, xr, norm); top <- max(top, h$y)
      p <- plotly::add_trace(p, x = h$x, y = h$y, type = "scatter", mode = "lines", fill = "tozeroy", hoverinfo = "name",
                             name = ptxt(sprintf("%s  (median %s)", layer_label(l), med_raw(l$v, xa))), line = list(color = l$col, width = 1.5), fillcolor = paste0(l$col, "30")) }
    p |> plotly::layout(xaxis = c(list(title = ptxt(xa), range = xr, zeroline = FALSE, showgrid = FALSE, fixedrange = TRUE), ply_ticks(xa, xr)),
                        yaxis = list(title = if (norm == "mode") "% of max" else "Events", range = c(0, 1.08 * top + 12 * top / 100 * length(L)), showgrid = FALSE, fixedrange = TRUE),   # headroom: legend
                        title = list(text = ptxt(sprintf("%s  (%s)", g$open, tree_label(d$rel))), font = list(size = 13)),
                        legend = list(x = 1, xanchor = "right", y = 1, bgcolor = "rgba(255,255,255,0.7)"),
                        margin = list(l = 55, r = 10, t = 35, b = 50), plot_bgcolor = "white", showlegend = TRUE) |>
      plotly::config(displayModeBar = FALSE, doubleClick = FALSE)
  }
  hov_add <- function(pop, sample) {
    if (any(vapply(g$hov, function(l) l$pop == pop && l$sample == sample, TRUE)) || (pop == g$open && sample == sample_of(tree_rel())))
      return(showNotification("Already on the plot.", type = "warning"))
    g$hov <- c(g$hov, list(list(pop = pop, sample = sample, col = next_col(c(list(list(col = LAYER_COLS[1])), g$hov)))))
  }
  output$g_hopts <- renderUI({ req(identical(input$g_axy, HIST), g$st)
    chip <- function(l, i = NULL) span(style = sprintf("display:inline-block;margin:2px 6px 2px 0;padding:1px 8px;border-radius:10px;border:2px solid %s", l$col),
      layer_label(l), if (!is.null(i)) tags$a(href = "#", style = "margin-left:6px;color:#888;text-decoration:none", title = "Remove",
        onclick = sprintf("Shiny.setInputValue('g_hovrm', %d, {priority: 'event'}); return false;", i), "\u2715"))
    div(style = "border:1px solid #ccc;border-radius:4px;padding:8px 12px;margin:6px 0;max-width:620px;background:#fafafa",
      div(strong("Overlaid: "), chip(list(pop = g$open, sample = sample_of(tree_rel()), col = LAYER_COLS[1])), lapply(seq_along(g$hov), function(i) chip(g$hov[[i]], i))),
      div(style = "display:flex;gap:10px;align-items:end;flex-wrap:wrap;margin-top:6px",
          selectInput("g_hovs", sprintf("Add %s from", g$open), tree_choices(), width = 300),
          div(style = "margin-bottom:15px", actionButton("g_hovadd", "+ Overlay"), actionButton("g_hovclr", "Clear overlays")),
          div(style = "margin-bottom:5px", checkboxInput("g_hnorm", "Normalise to mode", !isFALSE(isolate(input$g_hnorm))))),
      helpText(style = "margin:0", "Or drag a population from the list on the right onto the plot (from the sample shown)."))
  })
  observeEvent(input$g_hovadd, { req(input$g_hovs); hov_add(g$open, sample_of(input$g_hovs)) })
  observeEvent(input$g_hovrm, g$hov <- g$hov[-input$g_hovrm])
  observeEvent(input$g_hovclr, g$hov <- list())
  observeEvent(input$g_hdrop, {
    if (!identical(input$g_axy, HIST)) return(showNotification("Overlays need a histogram: click the Y axis name and pick 'Histogram of X'.", type = "warning", duration = 8))
    hov_add(input$g_hdrop, sample_of(tree_rel()))
  })

  # ---- plots of a population on X / Y (Figures tab): population and axis lists, events and gates as Run applies them ----
  lay_pops <- function() c(names(PRE_POPS), "Live", g$st$tree$population)
  lay_axes <- function() c(names(g$st$panel), SCATTER)
  pre_axes <- function(p) { gt <- g$st$gates[[PRE_POPS[[p]][1]]]; if (is.null(gt)) c("FSC-A", "SSC-A") else c(ch_label(gt$xvar), ch_label(gt$yvar)) }
  sample_of <- function(r) if (is.null(r) || r == MERGED) "" else r
  # events of one plot + a function drawing its gates; rel NULL = concatenated sample. NULL if the population or file is gone.
  lay_view <- function(pop, xa, ya, rel) {
    st <- g$st; if (!(pop %in% lay_pops()) || (!is.null(rel) && !is_rel(rel))) return(NULL)
    x <- if (is.null(rel)) cx(g$M) else file_x(rel); gs <- if (is.null(rel)) st$gates else gates_for(st, rel); key <- live_key(st, rel)
    sc <- memo(paste0("lay_sc", rel), key, function() scatter_steps(x, gs, st$cof))
    if (pop %in% names(PRE_POPS)) {
      s <- PRE_POPS[[pop]]; gate <- gs[[s[1]]]; gc <- gate_col(rel, s[1])
      x <- x[switch(pop, `All events` = rep(TRUE, nrow(x)), Cells = sc$cells, Singlets = sc$singlets), , drop = FALSE]
      xv <- axis_val(x, xa, st); yv <- axis_val(x, ya, st)
      return(list(xv = xv, yv = yv, draw = function() if (!is.null(gate) && identical(c(ch_label(gate$xvar), ch_label(gate$yvar)), c(xa, ya))) {
        draw_gate(gate, gc)   # label inside the gate, near its top-left (live / dead cut: the live side, at the top)
        gate_label(sprintf("%s %.1f%%", s[2], 100 * mean(pip(xv, yv, gate))), function(x, y) pip(x, y, gate), mean(gate$x), mean(gate$y), .75)
      }))
    }
    live <- x[sc$live, , drop = FALSE]; gm <- geom_for(st, rel)
    M <- memo(paste0("lay_M", rel), c(key, list(st$tree, gm)), function() gate_tree(live, st$tree, gm, st))
    x <- live[pop_mask(pop, M, nrow(live)), , drop = FALSE]; xv <- axis_val(x, xa, st); yv <- axis_val(x, ya, st)
    list(xv = xv, yv = yv, draw = function() draw_tree_rows(plot_rows(pop, xa, ya), gm, xv, yv, if (!is.null(rel)) names(st$geom_override[[rel]]), bovr = bovr_of(st, rel)))
  }
  open_in_gate <- function(pop, xa, ya, rel) {   # a plot (population on X / Y) in its gating step, showing sample rel ("" = concatenated)
    rel <- if (nzchar(rel)) rel
    if (!(pop %in% lay_pops())) return(showNotification("That population has been deleted.", type = "warning"))
    if (pop %in% names(PRE_POPS)) {   # scatter / live steps show the concatenated sample or one stained file
      updateSelectInput(session, "g_file", selected = if (!is.null(rel) && rel %in% c(brels(), stained()$rel)) rel else MERGED)
      return(updateRadioButtons(session, "g_step", selected = PRE_POPS[[pop]][1]))
    }
    g$tsample <- rel %||% MERGED; g$open <- g$hsel <- pop
    mod_st(function(st) { st$axes[[pop]] <- c(xa, ya); st })
    updateSelectInput(session, "g_tsample", selected = g$tsample)   # already on the tree step: g_main isn't rebuilt
    updateSelectInput(session, "g_axx", selected = xa); updateSelectInput(session, "g_axy", selected = ya)
    updateRadioButtons(session, "g_step", selected = "tree")
  }

  # ---- run ----
  output$g_runcomp <- renderUI({ req(g$st); s <- comp_status(g$st); if (!is.null(s) && !isFALSE(g$st$comp_on)) div(style = "margin:8px 0", s, " Report it in your methods (postcomp.csv).") })
  observeEvent(input$g_run, {
    req(g$st, g$s, g$dir)
    if (!nrow(g$st$tree)) showNotification("No gating tree: scatter / live gates only.", type = "warning")
    withProgress(message = "Gating", value = 0, {
      cn <- tryCatch(run_gating(g$dir, g$st, function(i, n, f) incProgress(1 / n, detail = f), strat_out(g$dir, g$st), s = g$s),
                     error = function(e) { showNotification(conditionMessage(e), type = "error", duration = NULL); req(FALSE) })
      fw <- attr(cn, "freq"); fw$file <- basename(fw$file)
      output$g_counts <- renderTable(fw, digits = 2, na = "")
      wr <- attr(cn, "written"); output$g_written <- renderUI(div(style = "margin:8px 0", strong(sprintf("Written to %s:", dirname(wr[1]))),
        tags$ul(lapply(basename(wr), function(f) tags$li(if (f == "labels") sprintf("labels/ (%d .rds, one per file)", length(list.files(wr[length(wr)])))
          else if (f == "export") sprintf("export/ (%d FCS files)", length(list.files(file.path(dirname(wr[1]), "export"), recursive = TRUE))) else f))),
        strong("% of parent per file (frequencies.csv):")))
    })
    showNotification(paste("Done:", strat_out(g$dir, g$st)), duration = 15)
  })

  # ---- gating strategies: tabs above the tree / review / run steps and the Figures tab ----
  output$g_strat <- renderUI({ req(g$st); strat_bar(g$st) })
  output$fig_strat <- renderUI({ req(g$st); strat_bar(g$st) })
  strat_switch <- function(f) { mod_st(f); g$open <- "Live"; g$hsel <- NULL; g$loaded <- g$loaded + 1 }   # loaded: rebuild the views
  strat_name <- function(nm) { nm <- trimws(nm %||% "")
    keys <- tolower(strategy_file_name(c(names(g$st$strats), "labels", "export", "sub")))
    if (!nzchar(nm) || tolower(strategy_file_name(nm)) %in% keys) {
      showNotification("Choose a name with a distinct output folder.", type = "error"); return(NULL)
    }
    nm }
  observeEvent(input$strat_cmd, { req(g$st); cmd <- input$strat_cmd; ns <- names(g$st$strats)
    ok <- function(id, label) tagList(modalButton("Cancel"), actionButton(id, label, class = "btn-primary"))
    if (startsWith(cmd, "open:")) { to <- ns[as.integer(sub("open:", "", cmd))]
      if (!is.na(to) && to != g$st$strat) strat_switch(function(st) strat_open(st, to)) }
    else if (cmd == "new") showModal(modalDialog(title = "New gating strategy", easyClose = TRUE,
      textInput("strat_nm", "Name", paste("Strategy", length(ns) + 1)),
      radioButtons("strat_from", "Start from", c("A copy of the open strategy (tree and figures)" = "copy",
                                                 "An empty tree (scatter / live gates, cofactors and corrections are shared)" = "empty")),
      footer = ok("strat_newok", "Create")))
    else if (cmd == "ren") showModal(modalDialog(title = "Rename strategy", easyClose = TRUE, textInput("strat_rn", "Name", g$st$strat),
      footer = ok("strat_renok", "Rename")))
    else if (cmd == "del") { if (length(ns) < 2) return(showNotification("The only strategy can't be deleted.", type = "warning"))
      showModal(modalDialog(title = paste0("Delete ", g$st$strat, "?"), "Its gating tree and figures are removed. Outputs already written stay.",
                            easyClose = TRUE, footer = ok("strat_delok", "Delete"))) } })
  observeEvent(input$strat_newok, { nm <- strat_name(input$strat_nm); req(nm); removeModal()
    strat_switch(function(st) strat_open(st, nm, if (input$strat_from == "copy") st$strat else NA)) })
  observeEvent(input$strat_renok, { nm <- strat_name(input$strat_rn); req(nm); removeModal()
    mod_st(function(st) { names(st$strats)[names(st$strats) == st$strat] <- nm; st$strat <- nm; st }) })
  observeEvent(input$strat_delok, { removeModal()
    strat_switch(function(st) { old <- st$strat; ns <- names(st$strats); st <- strat_open(st, ns[ns != old][max(1, match(old, ns) - 1)])
      st$strats[[old]] <- NULL; st }) })

  fs <- fig_server; environment(fs) <- environment(); fs(input, output, session)   # Figures tab (figures.R), on this tab's state and helpers
}
