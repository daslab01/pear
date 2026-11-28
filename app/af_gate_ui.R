# Tab 1, step 3: which events of each unstained file are cells, for learning autofluorescence. AutoSpectral learns a
# set of autofluorescence patterns from these events and later gives every cell the pattern that fits it best, so the
# gate decides which patterns exist: every cell type of the stained wells in, debris out. One gate per unstained file
# on log FSC-A / log SSC-A (the Gate tab's scale, log10 of max(value, 1000)); a file without one uses the automatic
# cut (af_cells in unmix_engine.R). Gates are passed to run_unmix() and saved with the run (af_gates.rds).
AFG_EVENTS <- 1e5   # events shown per file

af_gate_ui <- function() tagList(
  actionButton("afg_open", "Gate the cells for autofluorescence…"),
  uiOutput("afg_status"))

af_gate_server <- function(input, output, session, rv) {
  cache <- new.env()   # path -> on-scale FSC-A / SSC-A, up to AFG_EVENTS (shown and used for the % kept)
  ev <- function(p) {
    if (is.null(cache[[p]])) withProgress(message = "Reading", detail = basename(p), value = .5, {
      x <- read_raw(p)[, c("FSC-A", "SSC-A"), drop = FALSE]
      x <- x[x[, 1] > 0 & x[, 1] < SAT & x[, 2] < SAT, , drop = FALSE]
      if (nrow(x) > AFG_EVENTS) { set.seed(1); x <- x[sort(sample(nrow(x), AFG_EVENTS)), , drop = FALSE] }
      cache[[p]] <- x })
    cache[[p]]
  }
  lg <- function(v) log10(pmax(v, 1e3))
  suggest <- function(p) { ct <- af_cell_cut(ev(p)[, "FSC-A"]); list(x = c(ct, 6.7, 6.7, ct), y = c(2.9, 2.9, 6.7, 6.7)) }
  kept <- function(p, gt) { x <- ev(p); mean(pip(lg(x[, "FSC-A"]), lg(x[, "SSC-A"]), gt)) }
  draft <- reactiveVal(list(x = numeric(), y = numeric()))   # corners clicked so far (magenta)
  empty <- function() draft(list(x = numeric(), y = numeric()))
  ticked <- function() { u <- input$unst; if (length(u)) u else character() }

  observeEvent(input$afg_open, {
    u <- ticked(); if (!length(u)) return(showNotification("Tick at least one unstained file first.", type = "warning"))
    empty()
    showModal(modalDialog(title = "Cells for autofluorescence", size = "l", easyClose = FALSE,
      selectInput("afg_file", "Unstained file", setNames(u, basename(u)), width = "100%"),
      fluidRow(column(6, plotOutput("afg_lin", height = 400, click = "afg_lin_click")),
               column(6, plotOutput("afg_log", height = 400, click = "afg_log_click"))),
      uiOutput("afg_text"),
      div(style = "margin-top:8px",
          actionButton("afg_suggest", "Start from the suggested gate"), actionButton("afg_clear", "Clear corners"),
          actionButton("afg_save", "Save gate for this file", class = "btn-success"),
          actionButton("afg_save_all", "Save for all ticked unstained files"), actionButton("afg_auto", "Back to automatic")),
      helpText("Click on either plot to add corners (magenta); the gate closes itself. Black = the gate saved for this",
               "file; dashed grey = the automatic cut used when you save nothing. Include every cell type of your stained",
               "wells (lymphocytes, monocytes, organoid and stellate cells), leave out the debris at the bottom left."),
      footer = modalButton("Done")))
  })
  observeEvent(input$afg_file, empty())
  gate_of <- function(p) rv$af_gates[[p]]
  overlay <- function(p, to) {   # to: identity (log plot) or function back to linear values
    sv <- gate_of(p); d <- draft()
    dz <- function(g, k = 40) { i <- c(seq_along(g$x), 1); t <- seq(0, 1, length.out = k)   # straight in log = curved in linear
      list(x = unlist(lapply(seq_along(g$x), function(j) g$x[i[j]] + t * (g$x[i[j + 1]] - g$x[i[j]]))),
           y = unlist(lapply(seq_along(g$x), function(j) g$y[i[j]] + t * (g$y[i[j + 1]] - g$y[i[j]])))) }
    if (is.null(sv)) { s <- dz(suggest(p)); polygon(to(s$x), to(s$y), border = "grey40", lwd = 2, lty = 2) }
    else { s <- dz(sv); polygon(to(s$x), to(s$y), border = "black", lwd = 2) }
    if (length(d$x)) { s <- if (length(d$x) >= 3) dz(d) else d
      polygon(to(s$x), to(s$y), border = "magenta", lwd = 2, lty = 2); points(to(d$x), to(d$y), pch = 19, col = "magenta") }
  }
  output$afg_log <- renderPlot({
    p <- input$afg_file; req(p); x <- ev(p)
    dens_plot(lg(x[, "FSC-A"]), lg(x[, "SSC-A"]), "FSC-A", "SSC-A", logax = c(TRUE, TRUE), main = paste(basename(p), "(log)"))
    overlay(p, identity)
  })
  output$afg_lin <- renderPlot({
    p <- input$afg_file; req(p); x <- ev(p)
    dens_plot(x[, "FSC-A"], x[, "SSC-A"], "FSC-A", "SSC-A", si = TRUE, main = paste(basename(p), "(linear)"))
    overlay(p, function(v) 10^v)
  })
  output$afg_text <- renderUI({
    p <- input$afg_file; req(p); sv <- gate_of(p); d <- draft(); n <- format(nrow(ev(p)), big.mark = ",")
    pct <- function(gt) sprintf("%.1f%%", 100 * kept(p, gt))
    tagList(
      div(if (is.null(sv)) sprintf("No gate saved: the automatic cut keeps %s of the %s events shown.", pct(suggest(p)), n)
          else sprintf("Saved gate keeps %s of the %s events shown.", pct(sv), n)),
      if (length(d$x) >= 3) div(style = "color:#a0a", sprintf("New gate (magenta) keeps %s.", pct(d))))
  })
  add <- function(x, y) { d <- draft(); draft(list(x = c(d$x, x), y = c(d$y, y))) }
  observeEvent(input$afg_log_click, { e <- input$afg_log_click; add(e$x, e$y) })
  observeEvent(input$afg_lin_click, { e <- input$afg_lin_click; add(lg(e$x), lg(e$y)) })
  observeEvent(input$afg_clear, empty())
  observeEvent(input$afg_suggest, { p <- input$afg_file; req(p); draft(suggest(p)) })
  save_to <- function(files) {
    d <- draft(); if (length(d$x) < 3) return(showNotification("Click at least 3 corners first (or start from the suggested gate).", type = "warning"))
    small <- files[vapply(files, function(p) sum(pip(lg(ev(p)[, "FSC-A"]), lg(ev(p)[, "SSC-A"]), d)) < 1000, TRUE)]
    if (length(small)) return(showNotification(paste("This gate holds fewer than 1,000 events in:", paste(basename(small), collapse = ", "),
                                                     "- too few to learn autofluorescence from. Make it bigger."), type = "error", duration = 10))
    g <- rv$af_gates; for (p in files) g[[p]] <- d; rv$af_gates <- g; empty()
    showNotification(sprintf("Gate saved for %s. The next run learns autofluorescence from the events inside it.",
                             if (length(files) == 1) basename(files) else paste(length(files), "files")))
  }
  observeEvent(input$afg_save, { req(input$afg_file); save_to(input$afg_file) })
  observeEvent(input$afg_save_all, save_to(ticked()))
  observeEvent(input$afg_auto, { p <- input$afg_file; req(p); g <- rv$af_gates; g[[p]] <- NULL; rv$af_gates <- g; empty() })

  output$afg_status <- renderUI({   # one line per ticked unstained file
    u <- ticked(); req(length(u))
    div(style = "font-size:12px;color:#555;margin:6px 0 10px", lapply(u, function(p) {
      sv <- gate_of(p); k <- if (!is.null(cache[[p]])) sprintf(", %.0f%% of events", 100 * kept(p, if (is.null(sv)) suggest(p) else sv)) else ""
      div(strong(basename(p)), ": ", if (is.null(sv)) span(paste0("automatic cut (debris left out)", k)) else span(style = "color:#25683b", paste0("your gate", k)))
    }))
  })
}
