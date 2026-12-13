# Shiny front end: tab 1 unmix_engine.R (+ spectroflo_library.R), tab 2 gate_engine.R (UI in gate_ui.R), tab 3 figures.R;
# More > Compare with SpectroFlo: compare_engine.R.  Run:  Rscript -e 'shiny::runApp("path/to/app", launch.browser = TRUE)'
if (getRversion() < "4.4.0") stop("Pear requires R 4.4 or newer.")
library(shiny)
# Pear's files are UTF-8 (×, …, —): make sure R reads and shows them so, whatever locale the Mac passes in
if (!isTRUE(l10n_info()[["UTF-8"]])) invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
source("storage.R", local = TRUE, encoding = "UTF-8")
source("spectroflo_library.R", local = TRUE, encoding = "UTF-8")
source("unmix_engine.R", local = TRUE, encoding = "UTF-8")
source("gate_engine.R", local = TRUE, encoding = "UTF-8")
source("gate_ui.R", local = TRUE, encoding = "UTF-8")
source("figures.R", local = TRUE, encoding = "UTF-8")
source("af_gate_ui.R", local = TRUE, encoding = "UTF-8")
source("compare_engine.R", local = TRUE, encoding = "UTF-8")
ENGINE <- normalizePath("unmix_engine.R")

# Native macOS folder picker (browsers can't hand a local folder path to Shiny).
choose_folder <- function() {
  p <- suppressWarnings(system2("/usr/bin/osascript", c("-e", shQuote("POSIX path of (choose folder)")),
                                stdout = TRUE, stderr = FALSE))
  if (length(p)) sub("/$", "", p) else ""
}

# Remembered between sessions: last SpectroFlo library folder.
PREFS <- file.path(Sys.getenv("DLS_TEMPLATES", "templates"), "..", "prefs.rds")
read_prefs <- function() if (file.exists(PREFS)) tryCatch(read_rds_data(PREFS), error = function(e) list()) else list()   # the user's own file
get_pref <- function(k, default = "") { p <- read_prefs(); if (is.null(p[[k]])) default else p[[k]] }
set_pref <- function(k, v) { p <- read_prefs(); p[[k]] <- v; try(atomic_write(PREFS, function(tmp) saveRDS(p, tmp)), silent = TRUE) }

DROP_IDS <- c("exp", "ctrl", "xml_dir", "out", "g_dir", "cmp_sf", "cmp_as")   # text inputs a dropped folder may fill in
pick_id <- function(dye) paste0("xp_", gsub("[^A-Za-z0-9]", "_", dye))
# cells gates for autofluorescence saved by the last run into an output folder (unmix_engine.R writes af_gates.rds)
saved_af_gates <- function(out) tryCatch({
  if (!nzchar(out) || !dir.exists(out)) return(list())
  check_unmix_complete(out)
  f <- output_path(out, "_AutoSpectral_QC/af_gates.rds")
  if (file.exists(f)) read_rds_data(f) else list()
}, error = function(e) list())

# Where a run is, from the lines run_unmix() has written to run_log.txt so far.
run_stage <- function(lines, alive, exit_status = NA) {
  has <- function(p) any(grepl(p, lines))
  last <- function(p) { k <- grep(p, lines); if (length(k)) lines[max(k)] else NA_character_ }
  run <- "progress-bar-striped active"
  if (!alive && identical(as.integer(exit_status), 0L) && has("^== Done")) return(list(pct = 100, cls = "progress-bar-success",
                                   text = paste0(sub("^== ", "", last("^== Done")), ". Next: 2. Gate (the folder is filled in there).")))
  if (has("^Error|Error in |Execution halted") || (!alive && (is.na(exit_status) || exit_status != 0)))
    return(list(pct = 100, cls = "progress-bar-danger", text = "Stopped with an error: see the log on the right."))
  if (has("^\\[[0-9]+/[0-9]+\\]")) {
    l <- last("^\\[[0-9]+/[0-9]+\\]")
    i <- as.integer(sub("^\\[([0-9]+)/.*$", "\\1", l)); n <- as.integer(sub("^\\[[0-9]+/([0-9]+)\\].*$", "\\1", l))
    f <- basename(sub(" \\([0-9]+ events\\)$", "", sub("^\\[[0-9]+/[0-9]+\\] ", "", l)))
    return(list(pct = round(50 + 50 * (i - 1) / n), cls = run, text = sprintf("Unmixing file %d of %d: %s", i, n, f)))
  }
  if (has("^== Unmixing")) return(list(pct = 50, cls = run, text = "Starting to unmix the files"))
  if (has("autofluorescence variation")) return(list(pct = 46, cls = run, text = "Autofluorescence: saving figures"))
  if (has("^Refine:")) return(list(pct = 35, cls = run, text = "Autofluorescence: refining spectra for unusual cells (the slowest step, several minutes)"))
  if (has("first pass")) return(list(pct = 25, cls = run, text = "Autofluorescence: matching every unstained cell"))
  if (has("self-organizing map")) return(list(pct = 15, cls = run, text = "Autofluorescence: finding the spectra in the unstained tube"))
  if (has("^== Autofluorescence")) return(list(pct = 10, cls = run, text = "Autofluorescence: reading the unstained tube"))
  if (has("^== Spectra")) return(list(pct = 5, cls = run, text = "Preparing the spectra"))
  list(pct = 2, cls = run, text = "Starting R")
}

# Plugins: each plugins/*.R defines `tab` (a tabPanel) and optionally `server(input, output, session)`; see macos/README.md
PLUGINS <- lapply(list.files(Sys.getenv("DLS_PLUGINS", "plugins"), "\\.R$", full.names = TRUE), function(f) {
  e <- new.env(parent = environment())
  tryCatch({ sys.source(f, e); e }, error = function(err) { message("plugin ", basename(f), " failed: ", conditionMessage(err)); NULL })
})
PLUGINS <- Filter(function(e) !is.null(e) && exists("tab", e, inherits = FALSE), PLUGINS)

SPECTRA_SOURCES <- c(
  "Single-stain controls of this experiment (default)" = "controls",
  "SpectroFlo library (XML export)" = "spectroflo_xml",
  "Generic Aurora spectra (no controls)" = "library")
GAIN_MODES <- c(
  "Calibrate from SpectroFlo's Unmixed/ export in this folder (exact)" = "spectroflo",
  "Saved profile for this user setting" = "saved",
  "Approximate: match the library to the generic Aurora spectra" = "generic",
  "None: library recorded at this experiment's gains" = "none")

# Foot of each tab: the R packages that tab uses (installed versions), the app's authors and licence.
pkg_footer <- function(pkgs) {
  v <- vapply(pkgs, function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) "not installed"), "")
  div(style = "clear:both;margin-top:30px;padding:8px 0 14px;border-top:1px solid #ddd;color:#666;font-size:12px",
      "R packages used on this page: ", paste(sprintf("%s %s", pkgs, v), collapse = " · "),
      sprintf(" (R %s).", getRversion()), br(),
      "Unmixing by AutoSpectral (Oliver Burton, Adrian Liston lab). Pear was developed by Abhi Das and Max Sewell.", br(),
      "\u00a9 2026 Abhi Das and Max Sewell. Free software under the GNU AGPL v3.0 (see LICENSE); comes with no warranty.")
}

# Light / dark mode: ☀ / ☾ in the navbar, remembered in this browser; first visit follows the Mac's appearance.
# Dark = the whole page inverted (one rule covers every inline colour), with plots, images and the Figures page
# inverted back, so dot plots, pseudocolour and exported figures look exactly as in light mode (white paper).
THEME_HEAD <- tags$head(
  tags$style(HTML("
    html { background: #fff; }
    html[data-theme='dark'] { filter: invert(.92) hue-rotate(180deg); }
    html[data-theme='dark'] img:not(#fig_page img), html[data-theme='dark'] canvas, html[data-theme='dark'] video,
    html[data-theme='dark'] .js-plotly-plot, html[data-theme='dark'] #fig_page { filter: invert(1) hue-rotate(180deg); }
    #theme_toggle { cursor: pointer; font-size: 17px; }")),
  tags$script(HTML("
    (function() {
      var KEY = 'daspect-theme', root = document.documentElement;
      function saved() { try { return localStorage.getItem(KEY); } catch (e) { return null; } }
      function apply(t) { root.setAttribute('data-theme', t); var b = document.getElementById('theme_toggle');
        if (b) { b.textContent = t === 'dark' ? '\u2600' : '\u263e'; b.title = t === 'dark' ? 'Light mode' : 'Dark mode'; } }
      var mq = window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)');
      apply(saved() || (mq && mq.matches ? 'dark' : 'light'));
      if (mq && mq.addEventListener) mq.addEventListener('change', function(e) { if (!saved()) apply(e.matches ? 'dark' : 'light'); });
      document.addEventListener('DOMContentLoaded', function() {
        var nav = document.querySelector('.navbar .navbar-collapse') || document.querySelector('.navbar .container-fluid'); if (!nav) return;
        var ul = document.createElement('ul'); ul.className = 'nav navbar-nav navbar-right'; ul.style.marginRight = '6px';
        ul.innerHTML = '<li><a id=\"theme_toggle\" href=\"#\" role=\"button\"></a></li>'; nav.appendChild(ul);
        document.getElementById('theme_toggle').addEventListener('click', function(e) { e.preventDefault();
          var t = root.getAttribute('data-theme') === 'dark' ? 'light' : 'dark'; try { localStorage.setItem(KEY, t); } catch (err) {} apply(t); });
        apply(root.getAttribute('data-theme'));
      });
    })();")))

ui <- do.call(navbarPage, c(list(span(tags$img(src = "pear.png", alt = "", height = 28, style = "margin:-6px 6px -4px 0;vertical-align:baseline"), "Pear"),
                                 windowTitle = "Pear", id = "main_tab", header = tagList(THEME_HEAD, DROP_HEAD),
 tabPanel("1. Unmix (optional)",
  sidebarLayout(
    sidebarPanel(width = 5,
      h4("1. Experiment folder"),
      drop_box("exp", "The export folder holding Raw/", "pick_exp"),
      tableOutput("summary"),
      h4("2. Fluorophore spectra"),
      radioButtons("mode", NULL, SPECTRA_SOURCES),
      conditionalPanel("input.mode == 'controls'",
        drop_box("ctrl", "Single-stain controls folder", "pick_ctrl",
                 "One FCS file per dye, plus unstained (e.g. Raw/Reference Group: filled in when the experiment has one)."),
        actionButton("draft", "Match controls to dyes"),
        helpText("Pear guesses each control's dye, marker and unstained from its file name. Check every row in the table: right dye,",
                 "marker, beads or cells, universal.negative? Fix any 'No match' (double-click a cell), then Run."),
        selectizeInput("lib_over", "Use the Aurora library spectrum instead of the control for", choices = NULL, multiple = TRUE),
        helpText("For a bad control (contaminated, mislabelled, degraded tandem). Run stops and names any spectrum unlike the library.")),
      conditionalPanel("input.mode == 'spectroflo_xml'",
        drop_box("xml_dir", "SpectroFlo library export folder", "pick_xml", "SpectroFlo: Library > Reference Controls > Export (one XML file per control)."),
        selectizeInput("xml_dyes", "Dyes in this experiment", choices = NULL, multiple = TRUE),
        uiOutput("xml_dye_note"),
        uiOutput("xml_picks_ui"),
        strong("Detector gain conversion"),
        helpText("Converts the library spectra to this experiment's detector gains, as SpectroFlo does."),
        radioButtons("gain_mode", NULL, GAIN_MODES),
        conditionalPanel("input.gain_mode == 'saved'", selectInput("gain_profile", "Profile", choices = NULL)),
        actionButton("check_xml", "Check spectra"),
        uiOutput("gain_info")),
      conditionalPanel("input.mode == 'library'",
        selectizeInput("panel", "Panel", choices = NULL, multiple = TRUE),
        uiOutput("panel_warn")),
      h4("3. Unstained sample(s) for autofluorescence"),
      selectizeInput("unst", NULL, choices = NULL, multiple = TRUE, width = "100%"),
      af_gate_ui(),
      h4("4. Unmixing method"),
      radioButtons("method", NULL, c("AutoSpectral: autofluorescence fitted cell by cell" = "AutoSpectral",
                                     "OLS with one autofluorescence spectrum (as SpectroFlo does)" = "OLS")),
      h4("5. Output"),
      div(`data-drop-input` = "out", textInput("out", "Output folder", width = "100%")),
      actionButton("run", "Run unmixing", class = "btn-primary"),
      uiOutput("run_progress")
    ),
    mainPanel(width = 7,
      tags$style(HTML(".shiny-output-error-validation { color: #b00; font-weight: 600; }")),   # "do this first" messages in red
      tags$script(HTML("var dlsScrollTo = null;   // scroll an output into view once it has rendered (Run -> progress bar)
        Shiny.addCustomMessageHandler('scroll_to', function(id) { dlsScrollTo = id; });
        $(document).on('shiny:value', function(e) {
          if (dlsScrollTo && e.name === dlsScrollTo) { var id = dlsScrollTo; dlsScrollTo = null;
            setTimeout(function() { var el = document.getElementById(id); if (el) el.scrollIntoView({behavior: 'smooth', block: 'center'}); }, 250); }
        });")),
      DT::DTOutput("ctrl_table"),
      conditionalPanel("input.mode == 'spectroflo_xml'", DT::DTOutput("xml_table"), plotOutput("xml_plot", height = 300)),
      uiOutput("spread_ui"),
      h4("Log"),
      tags$pre(style = "height:520px;overflow-y:scroll;font-size:11px", textOutput("log"))
    )
  ),
  pkg_footer(c("shiny", "DT", "callr", "flowCore", "xml2", "MASS", "AutoSpectral", "AutoSpectralRcpp"))
 ),
 tabPanel("2. Gate", gate_ui(), pkg_footer(c("shiny", "flowCore", "KernSmooth", "plotly", "png", "jsonlite", "ragg", "AutoSpectral"))),
 tabPanel(FIG_TAB, fig_ui(), pkg_footer(c("shiny", "ragg", "KernSmooth", "jsonlite"))),
 navbarMenu("More", tabPanel("Compare with SpectroFlo",
  sidebarLayout(
    sidebarPanel(width = 4,
      folder_row("cmp_sf", "SpectroFlo Unmixed folder", "pick_cmp_sf"),
      folder_row("cmp_as", "AutoSpectral output folder (this app)", "pick_cmp_as"),
      numericInput("cmp_n", "Cells per file", 20000, min = 2000, max = 2e5, step = 1000),
      actionButton("cmp_run", "Compare", class = "btn-primary"),
      helpText("Both folders hold the same acquisitions: SpectroFlo's Unmixed/ export, and this app's unmixing of Raw/.",
               "Each cell is compared with itself. The unstained file sets each method's positivity threshold",
               "(99.5th percentile). Results and figures go to <AutoSpectral folder>/_comparison/.")),
    mainPanel(width = 8,
      tabsetPanel(id = "cmp_tabs",
        tabPanel("Summary", DT::DTOutput("cmp_table"),
          helpText("r: correlation of the same cells (arcsinh scale). Unstained spread: robust SD of the unstained;",
                   "spread ratio < 1 means AutoSpectral leaves a tighter negative. % positive: share of cells above",
                   "the method's own unstained threshold (median over stained tubes). Agreement: cells both methods",
                   "call the same way. SI: stain index against the unstained.")),
        tabPanel("Cell by cell", selectInput("cmp_file", "File", choices = NULL, width = "100%"), plotOutput("cmp_cells", height = 900)),
        tabPanel("Spread of the negative", plotOutput("cmp_spread", height = 600)),
        tabPanel("Positive cells per tube", selectizeInput("cmp_pos_ch", "Channels", choices = NULL, multiple = TRUE, width = "100%"),
                 plotOutput("cmp_pos", height = "auto")),
        tabPanel("Histograms", selectInput("cmp_hist_ch", "Channel", choices = NULL), plotOutput("cmp_hist", height = 900)),
        tabPanel("AutoSpectral biplots", selectInput("cmp_bi_file", "File", choices = NULL, width = "100%"),
                 selectizeInput("cmp_bi_ch", "Channels (paired in order: 1-2, 3-4, …)", choices = NULL, multiple = TRUE, width = "100%"),
                 actionButton("cmp_bi_go", "Draw"), imageOutput("cmp_bi", height = "auto"))
      ))
  ), pkg_footer(c("shiny", "DT", "ggplot2", "ragg", "flowCore", "AutoSpectral"))))),
 lapply(PLUGINS, `[[`, "tab")))

server <- function(input, output, session) {
  lib_names <- rownames(library_spectra())
  rv <- reactiveValues(scan = NULL, ctrl_csv = NULL, job = NULL, log_file = NULL, gain = NULL, gain_note = NULL,
                       cal = NULL, cmp = NULL, cal_picks = NULL, updating_picks = FALSE, check_log = character(),
                       run_started = NULL, af_gates = list())
  auto_dir <- reactiveValues(g = "", cmp = "")
  scratch <- private_dir(tempdir(), "pear-session-")
  session$onSessionEnded(function() {
    if (!is.null(rv$job) && rv$job$is_alive()) rv$job$kill()
    unlink(scratch, recursive = TRUE)
  })

  observeEvent(input$pick_exp, updateTextInput(session, "exp", value = choose_folder()))
  observeEvent(input$pick_ctrl, updateTextInput(session, "ctrl", value = choose_folder()))
  observeEvent(input$pick_xml, updateTextInput(session, "xml_dir", value = choose_folder()))
  observeEvent(input$pick_cmp_sf, updateTextInput(session, "cmp_sf", value = choose_folder()))
  observeEvent(input$pick_cmp_as, updateTextInput(session, "cmp_as", value = choose_folder()))
  observeEvent(input$pear_drop, {   # a folder dropped on a folder box (pearDrop): as if typed or picked with Browse…
    id <- input$pear_drop$id; p <- drop_dir(input$pear_drop$path)
    if (identical(id, "g_batchdrop")) return()                          # study batch list: gate_server adds it
    if (!isTRUE(id %in% DROP_IDS)) return(showNotification("Drop folders on a folder box.", duration = 5))
    if (!is.null(p)) updateTextInput(session, id, value = p)
  })
  updateTextInput(session, "xml_dir", value = get_pref("xml_dir"))

  # Panel dye names of the chosen experiment (.Expt, else SpectroFlo's Unmixed/ export); empty when neither exists,
  # e.g. a Raw-only export: then the user picks the dyes (remembered between sessions).
  exp_ok <- reactive(nzchar(input$exp) && dir.exists(input$exp))
  exp_panel <- reactive(if (exp_ok()) tryCatch(experiment_panel(input$exp), error = function(e) character()) else character())

  observeEvent(input$exp, {
    req(dir.exists(input$exp))
    root <- experiment_root(input$exp)
    if (!identical(root, sub("/+$", "", path.expand(input$exp)))) {   # picked Raw/ or Unmixed/ (or a folder inside)
      showNotification(sprintf("Using the experiment folder \"%s\", the one that holds Raw/%s.", basename(root),
                               if (dir.exists(file.path(root, "Unmixed"))) " and Unmixed/" else ""), duration = 8)
      updateTextInput(session, "exp", value = root)
      return()                                                        # runs again with the corrected folder
    }
    sc <- tryCatch(scan_experiment(input$exp), error = function(e) { showNotification(conditionMessage(e), type = "error"); NULL })
    req(sc)
    rv$scan <- sc
    rv$ctrl_csv <- NULL
    rv$af_gates <- saved_af_gates(paste0(input$exp, "_AutoSpectral"))   # cells gates of the last run into the default output
    u <- sc[sc$role == "unstained", ]; o <- sc[sc$role == "sample", ]   # unstained = "unstain" in the name (not "US")
    lab <- function(d) setNames(d$path, sprintf("%s (%s ev)", d$rel, format(d$events, big.mark = ",")))
    updateSelectizeInput(session, "unst", choices = Filter(length, list(`Named unstained` = lab(u), `Other files (pick only if truly unstained)` = lab(o))),
                         selected = u$path[u$events >= 10000])   # skip tiny unstained wells, too few cells for AF
    panel <- exp_panel()
    updateSelectizeInput(session, "panel", choices = lib_names, selected = intersect(panel, lib_names))
    ctrl <- unique(dirname(sc$path[sc$role == "control"]))
    updateTextInput(session, "ctrl", value = if (length(ctrl)) ctrl[1] else "")
    has_xml <- nzchar(input$xml_dir) && dir.exists(input$xml_dir)
    updateRadioButtons(session, "mode", selected = if (length(ctrl)) "controls" else if (has_xml) "spectroflo_xml" else "library")
    updateRadioButtons(session, "gain_mode", selected = if (dir.exists(file.path(input$exp, "Unmixed"))) "spectroflo" else
                         if (length(saved_gain_profiles())) "saved" else "generic")
    updateTextInput(session, "out", value = paste0(input$exp, "_AutoSpectral"))
    updateTextInput(session, "cmp_sf", value = if (dir.exists(file.path(input$exp, "Unmixed"))) file.path(input$exp, "Unmixed") else "")
    updateTextInput(session, "cmp_as", value = paste0(input$exp, "_AutoSpectral")); auto_dir$cmp <- paste0(input$exp, "_AutoSpectral")
    if (!length(ctrl) && !has_xml) showNotification("No reference controls found — defaulting to generic spectra. Pick a SpectroFlo library export to use your own.", type = "warning", duration = 10)
  })

  output$summary <- renderTable({
    req(rv$scan); s <- rv$scan
    data.frame(role = names(table(s$role)), files = as.integer(table(s$role)),
               events = as.integer(tapply(s$events, s$role, sum)))
  })

  output$panel_warn <- renderUI({
    req(input$exp); miss <- setdiff(exp_panel(), lib_names)
    if (length(miss)) div(style = "color:#b00", "In experiment but not in library (will be left out, its signal spreads into the others): ",
                          strong(paste(miss, collapse = ", ")))
  })

  # ---- SpectroFlo library export (XML) ----
  xml_lib <- reactive({
    req(input$mode == "spectroflo_xml", nzchar(input$xml_dir), dir.exists(input$xml_dir))
    tryCatch({ l <- read_spectroflo_xml(input$xml_dir); set_pref("xml_dir", input$xml_dir); l },
             error = function(e) { showNotification(conditionMessage(e), type = "error"); NULL })
  })
  observe({
    l <- xml_lib(); req(l)
    panel <- exp_panel()
    dyes <- sort(unique(l$meta$fluorophore))
    remembered <- as.character(unlist(get_pref("xml_dyes", character())))
    current <- isolate(input$xml_dyes)
    sel <- if (length(panel)) panel else if (length(current)) current else remembered
    updateSelectizeInput(session, "xml_dyes", choices = unique(c(panel, remembered, dyes)), selected = sel)
  })
  output$xml_dye_note <- renderUI({
    req(input$mode == "spectroflo_xml")
    red  <- function(...) div(style = "color:#b00;font-weight:600;margin:-6px 0 10px", ...)
    grey <- function(...) div(style = "color:#666;margin:-6px 0 10px", ...)
    if (!length(input$xml_dyes)) return(red(
      "Specify at least one dye above (click the box and type a name). ",
      if (!exp_ok()) "Or pick the experiment folder in step 1: its dyes fill in automatically if it has an .Expt file or an Unmixed/ export."
      else if (!length(exp_panel())) "This experiment folder has no .Expt file or Unmixed/ export, so its dyes can't be read automatically. Your choice is remembered for next time."))
    if (exp_ok() && !length(exp_panel()))
      return(grey("Dyes chosen by hand (this folder has no .Expt file or Unmixed/ export); remembered for next time."))
    NULL
  })
  output$xml_picks_ui <- renderUI({
    l <- xml_lib(); req(l, length(input$xml_dyes) > 0)
    remembered <- get_pref("xml_picks", list())
    tagList(helpText("Library control used for each dye (marker · beads/cells · recorded):"),
      lapply(input$xml_dyes, function(d) {
        cand <- xml_candidates(l, d); id <- pick_id(d)
        prev <- isolate(input[[id]]); rp <- remembered[[d]]
        ch <- c("(not in library: leave out)" = "", setNames(cand, vapply(cand, function(i) xml_label(l, i), "")))
        selectInput(id, d, choices = ch, width = "100%",
                    selected = if (!is.null(prev) && prev %in% ch) prev else if (!is.null(rp) && rp %in% ch) rp else
                               if (length(cand)) cand[1] else "")
      }))
  })
  xml_picks <- reactive({
    d <- input$xml_dyes; req(length(d) > 0)
    setNames(vapply(d, function(x) { v <- input[[pick_id(x)]]; if (is.null(v) || !nzchar(v)) NA_character_ else v }, ""), d)
  })
  remember_xml_choices <- function() {     # dyes + chosen control per dye, reused when a panel can't be read
    p <- tryCatch(xml_picks(), error = function(e) NULL)
    if (length(input$xml_dyes)) set_pref("xml_dyes", input$xml_dyes)
    if (length(p)) set_pref("xml_picks", modifyList(get_pref("xml_picks", list()), as.list(p[!is.na(p)])))
  }
  observe({
    p <- saved_gain_profiles()
    us <- if (!is.null(rv$scan)) user_setting_of(rv$scan$path[rv$scan$role != "control"][1]) else NA
    sel <- if (!is.na(us) && file.exists(profile_file_for(us))) profile_file_for(us) else if (length(p)) p[[1]] else NULL
    updateSelectInput(session, "gain_profile", choices = p, selected = sel)
  })

  # Works out the gain profile for the chosen mode; returns what run_unmix() takes as `gain`.
  resolve_gain <- function(progress = NULL) {
    l <- xml_lib(); picks <- xml_picks(); sc <- rv$scan
    first <- sc$path[sc$role != "control"][1]
    us <- user_setting_of(first)
    switch(input$gain_mode,
      none = { rv$gain_note <- "No conversion: library spectra used as stored."; rv$cal <- NULL; NULL },
      generic = {
        gp <- calibrate_from_generic(l, library_spectra())
        rv$cal <- gp; rv$gain_note <- sprintf("Approximate profile from %d dye-detector values shared with the generic Aurora spectra.", gp$n_cells)
        gp$gain },
      saved = {
        if (!length(input$gain_profile) || !nzchar(input$gain_profile) || !file.exists(input$gain_profile))
          stop("No saved gain profile yet. Calibrate once on an experiment exported as both Raw and Unmixed (the first option).")
        rv$cal <- NULL; rv$gain_note <- paste("Using the saved profile", basename(input$gain_profile), "(converted to this experiment's detector gains).")
        input$gain_profile },
      spectroflo = {
        if (!dir.exists(file.path(input$exp, "Unmixed")))
          stop("This experiment folder has no Unmixed/ export, so there is nothing to calibrate against. ",
               "Choose \"Saved profile for this user setting\", or export the experiment from SpectroFlo as both Raw and ",
               "Unmixed into the same folder and pick that folder (the one holding Raw/ and Unmixed/).")
        tw <- vapply(sc$path[sc$role != "control"], function(p) unmixed_twin(input$exp, p), "")
        ok <- which(!is.na(tw))
        if (!length(ok)) stop("Unmixed/ is here, but none of its files match the Raw files by name. Export Raw and ",
                              "Unmixed of the same tubes, or choose \"Saved profile for this user setting\".")
        i <- ok[which.max(sc$events[sc$role != "control"][ok])]
        cal <- calibrate_from_spectroflo(names(tw)[i], tw[i], l, picks, match = TRUE, progress = progress)
        f <- save_gain_profile(cal, profile_file_for(us), us, detector_gains(names(tw)[i]))
        rv$cal <- cal
        sw <- cal$switched
        if (length(sw)) {      # show the controls SpectroFlo used in the dropdowns, and remember them
          rv$cal_picks <- cal$picks_used; rv$updating_picks <- TRUE
          for (d in sw) updateSelectInput(session, pick_id(d), selected = cal$picks_used[[d]])
          u <- cal$picks_used[!is.na(cal$picks_used)]
          set_pref("xml_picks", modifyList(get_pref("xml_picks", list()), as.list(u)))
        } else rv$cal_picks <- cal$picks_used
        rv$gain_note <- paste0(
          sprintf("Calibrated on %s: matches SpectroFlo exactly (R-squared %.5f, fit residual %.3f). ", basename(names(tw)[i]),
                  min(cal$r2), cal$resid_sd),
          if (length(sw)) sprintf("Switched %s to the library control%s SpectroFlo used for this experiment: %s. ",
                                  if (length(sw) == 1) "one dye" else paste(length(sw), "dyes"), if (length(sw) == 1) "" else "s",
                                  paste(vapply(sw, function(d) xml_label(l, cal$picks_used[[d]]), ""), collapse = "; ")) else "",
          sprintf("Saved as profile '%s' for later experiments with this user setting.", basename(sub("\\.csv$", "", f))))
        f })
  }
  # Check spectra (and Run, when it has to work the gain out first): progress bar + a line in the log either way.
  gain_with_progress <- function(what) {
    t0 <- Sys.time(); rv$gain_note <- NULL
    log_line(what, ": ", names(GAIN_MODES)[GAIN_MODES == input$gain_mode])
    g <- withProgress(message = what, value = 0.02, {
      tryCatch(resolve_gain(progress = function(v, d) setProgress(value = v, detail = d)), error = function(e) {
        msg <- conditionMessage(e); if (!nzchar(msg)) msg <- "Stopped: something it needs is missing (experiment folder, dyes or profile)."
        showNotification(msg, type = "error", duration = 15); log_line("  Stopped: ", msg); structure(list(), class = "gain_failed") })
    })
    if (inherits(g, "gain_failed")) return(NULL)
    log_line("  ", rv$gain_note, sprintf(" (%.0f s)", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    g
  }
  observeEvent(input$check_xml, {
    if (is.null(tryCatch(xml_lib(), error = function(e) NULL)))
      return(showNotification("Pick the SpectroFlo library export folder first (and check the path exists).", type = "error"))
    if (is.null(rv$scan)) return(showNotification("Pick the experiment folder first (step 1).", type = "error"))
    if (!length(input$xml_dyes)) return(showNotification("Specify at least one dye first.", type = "error"))
    remember_xml_choices()
    rv$gain <- gain_with_progress("Checking spectra")
    if (!is.null(rv$gain_note)) showNotification("Spectra checked: see the table on the right and the note under the button.", duration = 6)
  })
  output$gain_info <- renderUI({ req(rv$gain_note); div(style = "margin-top:8px;color:#333", rv$gain_note) })
  xml_check <- reactive({
    l <- xml_lib(); req(l)
    validate(need(length(input$xml_dyes) > 0, "Specify at least one dye under 'Dyes in this experiment' on the left."))
    picks <- xml_picks()
    validate(need(any(!is.na(picks)), "No library control is picked for any dye yet: choose one for each dye on the left."))
    g <- tryCatch(as_gain(rv$gain, detector_gains(rv$scan$path[rv$scan$role != "control"][1])), error = function(e) NULL)
    raw <- xml_spectra(l, picks, NULL); conv <- xml_spectra(l, picks, g)
    gen <- library_spectra()
    cs <- function(a, b) sum(a * b) / sqrt(sum(a^2) * sum(b^2))
    d <- rownames(conv)
    tab <- data.frame(dye = d, control = unname(picks[d]),
      `vs generic, as stored` = vapply(d, function(i) if (i %in% rownames(gen)) cs(raw[i, ], gen[i, colnames(raw)]) else NA, 0),
      `vs generic, converted` = vapply(d, function(i) if (i %in% rownames(gen)) cs(conv[i, ], gen[i, colnames(conv)]) else NA, 0),
      check.names = FALSE)
    if (!is.null(rv$cal$spectroflo_spectra)) {
      sf <- rv$cal$spectroflo_spectra
      tab$`vs SpectroFlo, as stored` <- vapply(d, function(i) if (i %in% rownames(sf)) cs(raw[i, ], sf[i, colnames(raw)]) else NA, 0)
      tab$`vs SpectroFlo, converted` <- vapply(d, function(i) if (i %in% rownames(sf)) cs(conv[i, ], sf[i, colnames(conv)]) else NA, 0)
    }
    list(tab = tab, raw = raw, conv = conv)
  })
  output$xml_table <- DT::renderDT({
    x <- xml_check()
    DT::formatRound(DT::datatable(x$tab, rownames = FALSE, options = list(dom = "t", pageLength = 60, scrollX = TRUE),
                                  caption = "Spectrum similarity (cosine; 1 = same shape). Unmixing stops if any converted spectrum is below 0.90 against the generic one. Click a row to plot that dye."),
                    columns = 3:ncol(x$tab), digits = 3)
  })
  output$xml_plot <- renderPlot({
    x <- xml_check(); validate(need(nrow(x$conv) > 0, "No spectra to plot yet."))
    sel <- input$xml_table_rows_selected; i <- if (length(sel)) sel[1] else 1
    d <- rownames(x$conv)[i]
    df <- rbind(data.frame(det = factor(colnames(x$raw), colnames(x$raw)), v = x$raw[d, ], what = "XML, as stored"),
                data.frame(det = factor(colnames(x$conv), colnames(x$conv)), v = x$conv[d, ], what = "XML, converted to this experiment"))
    ggplot2::ggplot(df, ggplot2::aes(det, v, colour = what, group = what)) + ggplot2::geom_line(linewidth = 0.8) +
      ggplot2::scale_colour_manual(values = c("#898781", "#2a78d6"), name = NULL) +
      ggplot2::labs(x = NULL, y = "share of peak", title = paste0(d, " (click a table row to switch dye)")) +
      ggplot2::theme_minimal(11) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, size = 7), legend.position = "top")
  })

  observeEvent(input$ctrl, { rv$ctrl_csv <- NULL }, ignoreInit = TRUE)
  observeEvent(input$draft, {
    req(dir.exists(input$ctrl))
    rv$ctrl_csv <- tryCatch(draft_control_file(input$ctrl, private_dir(scratch, "controls-")),
                            error = function(e) { showNotification(conditionMessage(e), type = "error"); NULL })
  })

  output$ctrl_table <- DT::renderDT({
    req(rv$ctrl_csv, input$mode == "controls")
    DT::datatable(read.csv(rv$ctrl_csv, check.names = FALSE), editable = "cell",
                  options = list(pageLength = 50, dom = "t", scrollX = TRUE))
  })
  observeEvent(rv$ctrl_csv, {   # library-spectrum choices: this control file's fluorophores that the library has
    f <- intersect(read.csv(rv$ctrl_csv, check.names = FALSE)$fluorophore, rownames(library_spectra()))
    updateSelectizeInput(session, "lib_over", choices = f, selected = intersect(isolate(input$lib_over), f))
  })
  observeEvent(input$ctrl_table_cell_edit, {   # write edits straight back to the CSV AutoSpectral reads
    d <- read.csv(rv$ctrl_csv, check.names = FALSE)
    d <- DT::editData(d, input$ctrl_table_cell_edit, rownames = FALSE)
    atomic_write(rv$ctrl_csv, function(tmp) write.csv(d, tmp, row.names = FALSE, na = ""))
  })

  observeEvent(input$run, {
    req(rv$scan, nzchar(input$out))
    if (!length(input$unst)) return(showNotification("Pick at least one unstained file.", type = "error"))
    if (input$mode == "controls" && is.null(rv$ctrl_csv)) return(showNotification("Click Match controls to dyes and check the table first.", type = "error"))
    if (input$mode == "library" && !length(input$panel)) return(showNotification("Panel is empty.", type = "error"))
    if (input$mode == "spectroflo_xml") {
      if (is.null(xml_lib())) return(showNotification("Pick the SpectroFlo library export folder.", type = "error"))
      if (!length(input$xml_dyes)) return(showNotification("Specify at least one dye first.", type = "error"))
      if (all(is.na(xml_picks()))) return(showNotification("No library controls picked.", type = "error"))
      remember_xml_choices()
      if (is.null(rv$gain) && input$gain_mode != "none") rv$gain <- gain_with_progress("Preparing spectra")
      if (is.null(rv$gain) && input$gain_mode != "none") return()
    }
    if (!is.null(rv$job) && rv$job$is_alive()) return(showNotification("Already running: see the progress bar under the Run button.", type = "warning"))
    rv$run_dir <- tryCatch(reserve_unmix_dir(input$out), error = function(e) {
      showNotification(conditionMessage(e), type = "error"); NULL
    })
    req(rv$run_dir)
    rv$run_seen <- FALSE
    rv$log_file <- tempfile("run-", tmpdir = scratch, fileext = ".txt")
    rv$run_started <- Sys.time()
    showNotification("Unmixing started. Progress shows under the Run button; details in the log.", duration = 8)
    session$sendCustomMessage("scroll_to", "run_progress")
    args <- list(exp_dir = input$exp, out_dir = rv$run_dir, mode = input$mode, unstained = input$unst,
                 panel = input$panel, controls_dir = input$ctrl, control_csv = if (input$mode == "controls") rv$ctrl_csv, method = input$method,
                 library_override = if (input$mode == "controls") input$lib_over,
                 af_gates = rv$af_gates[intersect(names(rv$af_gates), input$unst)])   # unstained files without one: automatic cut
    if (input$mode == "spectroflo_xml") {
      picks_run <- xml_picks()
      if (!is.null(rv$cal_picks)) picks_run[intersect(names(rv$cal_picks), names(picks_run))] <- rv$cal_picks[intersect(names(rv$cal_picks), names(picks_run))]
      args <- c(args, list(xml_dir = input$xml_dir, xml_picks = picks_run, gain = if (input$gain_mode == "none") NULL else rv$gain))
    }
    rv$job <- callr::r_bg(function(engine, args) {
                            source(file.path(dirname(engine), "storage.R"), encoding = "UTF-8")
                            source(file.path(dirname(engine), "spectroflo_library.R"), encoding = "UTF-8")
                            source(engine, encoding = "UTF-8")
                            do.call(run_unmix, args) },
                          list(engine = ENGINE, args = args), stdout = rv$log_file, stderr = "2>&1",
                          env = c(callr::rcmd_safe_env(), DLS_GAIN_PROFILES = gain_profile_dir()))
  })
  reset_gain <- function() { rv$gain <- NULL; rv$gain_note <- NULL; rv$cal <- NULL; rv$cal_picks <- NULL; rv$updating_picks <- FALSE }
  observeEvent(list(input$xml_dyes, input$gain_mode, input$xml_dir, input$gain_profile), reset_gain(), ignoreInit = TRUE)
  observeEvent(xml_picks(), {
    p <- xml_picks(); cp <- rv$cal_picks
    if (!is.null(cp)) {
      k <- intersect(names(cp), names(p)); same <- identical(unname(p[k]), unname(cp[k]))
      if (same) { rv$updating_picks <- FALSE; return() }   # dropdowns now show the calibration's controls
      if (isTRUE(rv$updating_picks)) return()               # still catching up after a calibration switched them
    }
    reset_gain()                                            # the user changed a control: recalibrate before running
  }, ignoreInit = TRUE)

  log_line <- function(...) rv$check_log <- c(isolate(rv$check_log), paste0(format(Sys.time(), "%H:%M:%S  "), ...))
  output$log <- renderText({
    run <- if (!is.null(rv$log_file)) {
      if (!is.null(rv$job) && rv$job$is_alive()) invalidateLater(2000)
      if (file.exists(rv$log_file)) tail(readLines(rv$log_file, warn = FALSE), 300) else character()
    } else character()
    out <- c(rv$check_log, if (length(run)) c("", "---- unmixing ----", run))
    if (length(out)) paste(out, collapse = "\n") else "Messages from Check spectra and Run unmixing appear here."
  })

  # Gate and Compare follow tab 1: once a run has finished (or the output folder already holds one), fill in the unmixed
  # folder there, unless a different folder has been typed in by hand. The last one is remembered for next time.
  prefill_unmixed <- function(out) isolate({
    if (!length(out) || !nzchar(out) || !dir.exists(out) || file.exists(file.path(out, UNMIX_INCOMPLETE))) return(invisible())
    if (!any(file.exists(file.path(out, "_AutoSpectral_QC", c("fcs_control_file.csv", "files_processed.csv"))))) return(invisible())
    gd <- input$g_dir %||% ""; ca <- input$cmp_as %||% ""
    if (!nzchar(gd) || identical(gd, auto_dir$g)) { updateTextInput(session, "g_dir", value = out); auto_dir$g <- out }
    if (!nzchar(ca) || identical(ca, auto_dir$cmp)) { updateTextInput(session, "cmp_as", value = out); auto_dir$cmp <- out }
    set_pref("last_out", out)
  })
  observe({                                                    # a run just finished
    if (is.null(rv$job)) return()
    if (rv$job$is_alive()) { invalidateLater(2000); return() }
    if (isTRUE(isolate(rv$run_seen))) return()
    rv$run_seen <- TRUE
    out <- isolate(rv$run_dir)
    tryCatch(atomic_write(output_path(out, "run_log.txt"), function(tmp) {
      if (!file.copy(isolate(rv$log_file), tmp)) stop("Could not copy the Unmix log.")
    }), error = function(e) showNotification(conditionMessage(e), type = "warning"))
    if (identical(isolate(rv$job$get_exit_status()), 0L)) {
      updateTextInput(session, "out", value = out)
      prefill_unmixed(out)
      rv$spread_v <- isolate(rv$spread_v %||% 0) + 1
    }
  })
  # spread check: the output folder's spectra (after a run, or a folder that already holds one)
  spread <- reactive({ rv$spread_v; o <- input$out; req(length(o) == 1, nzchar(o), dir.exists(o)); tryCatch(spread_qc(o), error = function(e) NULL) })
  output$spread_ui <- renderUI({ q <- spread(); req(q); p <- head(q$pairs, 10)
    tagList(h4("Spread check (from the spectra used)"),
      helpText("Higher = more spillover spreading between the two dyes after unmixing: dim markers on such pairs are hard to resolve.",
               "Complexity index: the whole panel (SpectroFlo's measure; higher = harder to unmix). Written to _AutoSpectral_QC/spread_matrix.csv.",
               "From AutoSpectral's hotspot matrix; it predicts spread from the spectra alone, so check the pairs at risk in 2. Gate › N×N."),
      tags$table(class = "table table-condensed", style = "max-width:520px;font-size:12px",
        tags$tr(tags$th("Pairs most at risk"), tags$th("spread"), tags$th("similarity")),
        lapply(seq_len(nrow(p)), function(i) tags$tr(tags$td(sprintf("%s / %s", sub("-A$", "", p$a[i]), sub("-A$", "", p$b[i]))),
                                                     tags$td(sprintf("%.1f", p$spread[i])), tags$td(sprintf("%.2f", p$similarity[i]))))),
      plotOutput("spread_plot", height = 640, width = 680)) })
  output$spread_plot <- renderPlot({ q <- spread(); req(q); spread_plot(q$H, q$ci) })
  observeEvent(input$out, prefill_unmixed(input$out), ignoreInit = TRUE)
  observe(prefill_unmixed(get_pref("last_out")))               # app start: the last run's folder

  # Progress bar under the Run button, read from the run log (stages of run_unmix, then one step per file).
  output$run_progress <- renderUI({
    req(rv$log_file)
    alive <- !is.null(rv$job) && rv$job$is_alive()
    if (alive) invalidateLater(1500)
    lines <- if (file.exists(rv$log_file)) readLines(rv$log_file, warn = FALSE) else character()
    st <- run_stage(lines, alive, if (!alive && !is.null(rv$job)) rv$job$get_exit_status() else NA)
    secs <- as.numeric(difftime(Sys.time(), rv$run_started, units = "secs"))
    tagList(
      div(class = "progress", style = "height:22px;margin:12px 0 4px",
          div(class = paste("progress-bar", st$cls), role = "progressbar", style = sprintf("width:%d%%;min-width:2.5em", st$pct),
              sprintf("%d%%", st$pct))),
      div(style = "font-size:13px;color:#333", st$text,
          if (alive) span(style = "color:#777", sprintf("  (%d min %02d s so far)", as.integer(secs %/% 60), as.integer(floor(secs %% 60))))))
  })

  # ---- More > Compare with SpectroFlo ----
  observeEvent(input$cmp_run, {
    req(dir.exists(input$cmp_sf), dir.exists(input$cmp_as))
    rv$cmp <- withProgress(message = "Reading both versions of every file", value = 0, {
      tryCatch(compare_unmixings(input$cmp_sf, input$cmp_as, n = input$cmp_n,
                                 progress = function(i, n, f) incProgress(1 / n, detail = basename(f))),
               error = function(e) { showNotification(conditionMessage(e), type = "error", duration = 15); NULL })
    })
    req(rv$cmp)
    try(save_comparison_figures(rv$cmp), silent = TRUE)
    f <- rv$cmp$pairs$rel; st <- f[!rv$cmp$pairs$unstained]
    ch <- setNames(rv$cmp$channels, rv$cmp$labels[rv$cmp$channels])
    updateSelectInput(session, "cmp_file", choices = f, selected = st[which.max(vapply(rv$cmp$data[st], function(d) d$n_cells, 0))])
    updateSelectizeInput(session, "cmp_pos_ch", choices = ch, selected = ch)
    updateSelectInput(session, "cmp_hist_ch", choices = ch)
    updateSelectInput(session, "cmp_bi_file", choices = f, selected = st[1])
    updateSelectizeInput(session, "cmp_bi_ch", choices = ch, selected = head(ch, 4))
    showNotification(paste("Compared", nrow(rv$cmp$pairs), "files. Written to", rv$cmp$out_dir), duration = 8)
  })
  output$cmp_table <- DT::renderDT({
    req(rv$cmp); s <- rv$cmp$summary
    t <- data.frame(Marker = s$marker, r = s$r, `Unstained spread, SpectroFlo` = s$unstained_rsd_sf,
                    `Unstained spread, AutoSpectral` = s$unstained_rsd_as, `Spread ratio` = s$spread_ratio,
                    `% pos SpectroFlo` = s$pos_sf, `% pos AutoSpectral` = s$pos_as, `Agreement %` = s$agree,
                    `SI SpectroFlo` = s$si_sf, `SI AutoSpectral` = s$si_as, check.names = FALSE)
    DT::formatRound(DT::formatRound(DT::datatable(t, rownames = FALSE, options = list(dom = "t", pageLength = 60, scrollX = TRUE)),
                                    c("r", "Spread ratio"), 3), c(3, 4, 6:10), 1)
  })
  output$cmp_cells <- renderPlot({ req(rv$cmp, input$cmp_file); plot_cell_by_cell(rv$cmp, input$cmp_file) })
  output$cmp_spread <- renderPlot({ req(rv$cmp); plot_unstained_spread(rv$cmp) })
  output$cmp_pos <- renderPlot({ req(rv$cmp, length(input$cmp_pos_ch)); plot_positivity(rv$cmp, input$cmp_pos_ch) },
                               height = function() 120 + 300 * positivity_rows(length(input$cmp_pos_ch)))
  output$cmp_hist <- renderPlot({ req(rv$cmp, input$cmp_hist_ch); plot_histograms(rv$cmp, input$cmp_hist_ch) })
  bi <- eventReactive(input$cmp_bi_go, {
    req(rv$cmp, input$cmp_bi_file, length(input$cmp_bi_ch) >= 2)
    plot_biplots_autospectral(rv$cmp, input$cmp_bi_file, input$cmp_bi_ch, title = "biplots_selected")
  })
  output$cmp_bi <- renderImage({ f <- bi(); req(file.exists(f)); list(src = f, width = "100%", alt = "AutoSpectral biplots") }, deleteFile = FALSE)

  # ---- tab 1, step 3: cells gate per unstained file for autofluorescence (af_gate_ui.R) ----
  af_gate_server(input, output, session, rv)
  observeEvent(input$out, { g <- saved_af_gates(input$out); if (length(g) && !length(rv$af_gates)) rv$af_gates <- g }, ignoreInit = TRUE)
}

# Only the app's own window may use it: any web page can reach 127.0.0.1, and httpuv checks neither Host (DNS
# rebinding) nor Origin (a page opening ws://127.0.0.1:<port>/websocket/ would drive the app with the user's files)
local_req <- function(req) { h <- req$HTTP_HOST %||% ""; o <- req$HTTP_ORIGIN %||% ""
  grepl("^127\\.0\\.0\\.1:[0-9]+$", h) && (!nzchar(o) || identical(o, paste0("http://", h))) }
shinyApp(function(req) if (local_req(req)) ui else httpResponse(403, "text/plain", "Forbidden: open the app at http://127.0.0.1:<port>/"),
         function(input, output, session) {
  if (!local_req(session$request)) return(session$close())
  server(input, output, session); gate_server(input, output, session)
  for (p in PLUGINS) if (is.function(p$server)) p$server(input, output, session)
})
