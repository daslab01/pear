# Shiny server logic with shiny::testServer (no browser): the Gate tab (gate_server) and the AF cells gate (af_gate_server).

test_that("gate_server: Load builds the concatenated sample, suggests gates and cofactors, saves the workspace", {
  e1 <- make_events(3000, seed = 1); e2 <- make_events(3000, seed = 2); u <- make_events(3000, seed = 3, pops = c(A = 0, B = 0, C = 1))
  d <- make_unmixed_dir(files = list("p/S1.fcs" = e1$x, "p/S2.fcs" = e2$x, "p/U Unstained.fcs" = u$x, "p/FMO CD4.fcs" = e1$x))
  testServer(gate_server, {
    session$setInputs(g_dir = d, g_load = 1)
    expect_false(is.null(g$st), info = g$msg)
    expect_match(g$msg, "3 stained \\+ 1 unstained files")
    expect_identical(attr(g$M, "files"), c("p/S1.fcs", "p/S2.fcs"))   # FMO and unstained not concatenated
    expect_identical(nrow(g$M), 6000L)
    expect_identical(g$st$panel, PANEL)
    expect_true(all(unlist(g$st$cof) %in% COFACTORS))
    expect_identical(sort(names(g$st$gates)), c("debris", "live", "singlet"))
    expect_identical(g$st$live_y, "BUV395-A")                          # CD3 by default
    expect_true(file.exists(file.path(d, WS_FILE))); expect_true(file.exists(file.path(d, "_gating/merged.rds")))
    expect_match(output$g_status, "Concatenated sample")
    # gate every file with a tree set in the state, through the Run button
    st <- g$st; st$tree <- truth_tree(); st$geom <- truth_geom(); st$gates <- truth_gates(); g$st <- st
    session$setInputs(g_run = 1)
    cn <- read_counts(file.path(d, "_gating"))
    expect_identical(count_of(cn, "p/S1.fcs", "CD4T"), sum(e1$truth$CD4T))
    expect_identical(count_of(cn, "p/U Unstained.fcs", "live"), sum(u$truth$live))
    save_st()
  })
  # reopening resumes from the workspace (tree kept) and reuses merged.rds
  testServer(gate_server, {
    session$setInputs(g_dir = paste0(d, "/"), g_load = 1)
    expect_identical(g$st$tree$population, truth_tree()$population)
    expect_identical(g$st$strat, "Strategy 1")
  })
})

test_that("gate_server: a folder without stained files reports what it found instead of failing", {
  d <- make_unmixed_dir(files = list("p/U Unstained.fcs" = make_events(200)$x, "p/Beads.fcs" = make_events(200)$x))
  testServer(gate_server, {
    session$setInputs(g_dir = d, g_load = 1)
    expect_null(g$st)
    session$setInputs(g_dir = file.path(d, "nope"), g_load = 2)
    expect_null(g$st)
  })
})

test_that("gate_server: a study loads its batches and refuses batches with different panels", {
  root <- tempfile("study_"); dir.create(root); e <- make_events(1500, seed = 4)
  b1 <- make_unmixed_dir(file.path(root, "B1_AutoSpectral"), files = list("p/S.fcs" = e$x, "p/U Unstained.fcs" = e$x))
  b2 <- make_unmixed_dir(file.path(root, "B2_AutoSpectral"), files = list("p/S.fcs" = e$x))
  sd <- file.path(root, "study"); dir.create(sd); new_study(sd); add_batch(sd, b1); add_batch(sd, b2)
  testServer(gate_server, {
    session$setInputs(g_dir = sd, g_load = 1)
    expect_match(g$msg, "Study of 2 batches")
    expect_identical(g$s$rel, c("B1/p/S.fcs", "B1/p/U Unstained.fcs", "B2/p/S.fcs"))
  })
  write.csv(data.frame(fluorophore = c("BUV395", "BV421"), marker = c("CD3", "CD8")), file.path(b2, "_AutoSpectral_QC/fcs_control_file.csv"), row.names = FALSE)
  unlink(file.path(sd, "_gating"), recursive = TRUE)
  testServer(gate_server, {
    session$setInputs(g_dir = sd, g_load = 1)
    expect_null(g$st)                                                  # different panel: notification, nothing loaded
  })
})

test_that("af_gate_server: suggested gate, save for one / all ticked files, back to automatic", {
  u1 <- write_fcs(make_events(5000, seed = 1)$x, tempfile(fileext = ".fcs")); u2 <- write_fcs(make_events(5000, seed = 2)$x, tempfile(fileext = ".fcs"))
  # rv is tab 1's app-wide state: one shared object passed in (newer Shiny re-evaluates a default argument per access)
  rv0 <- reactiveValues(af_gates = list()); srv <- af_gate_server; formals(srv)$rv <- rv0
  testServer(srv, {
    session$setInputs(unst = c(u1, u2), afg_file = u1, afg_save = 1)
    expect_length(rv$af_gates, 0)                                       # no corners yet: nothing saved
    session$setInputs(afg_suggest = 1)
    expect_length(draft()$x, 4)
    k <- kept(u1, draft()); expect_gt(k, .85); expect_lt(k, .95)        # ~90% cells, 10% debris
    session$setInputs(afg_save = 2)
    expect_identical(names(rv$af_gates), u1); expect_length(draft()$x, 0)
    session$setInputs(afg_log_click = list(x = 5.5, y = 3))
    session$setInputs(afg_log_click = list(x = 6.7, y = 3.01)); session$setInputs(afg_log_click = list(x = 6.7, y = 6.7))
    session$setInputs(afg_lin_click = list(x = 10^5.5, y = 10^6.7))
    expect_equal(draft()$x, c(5.5, 6.7, 6.7, 5.5))
    session$setInputs(afg_save_all = 1)
    expect_setequal(names(rv$af_gates), c(u1, u2))
    session$setInputs(afg_auto = 1); expect_identical(names(rv$af_gates), u2)
    session$setInputs(afg_log_click = list(x = 3, y = 3)); session$setInputs(afg_log_click = list(x = 3.1, y = 3)); session$setInputs(afg_log_click = list(x = 3, y = 3.1))
    session$setInputs(afg_save = 3)                                     # a gate with < 1,000 events is refused
    expect_identical(names(rv$af_gates), u2)
  })
})

test_that("gate_server: N x N warning and correction status; Run lists the files written and shows % of parent", {
  e1 <- make_events(3000, seed = 41); d <- make_unmixed_dir(files = list("p/S1.fcs" = e1$x))
  testServer(gate_server, {
    session$setInputs(g_dir = d, g_load = 1, g_step = "nxn")
    expect_match(output$g_main$html, "never automatically"); expect_match(output$g_main$html, "co-expression")
    expect_error(output$g_comp_n$html %||% stop("none"))                  # nothing set: no status
    st <- g$st; st$comp["BUV395-A", "BV421-A"] <- .02; g$st <- st; session$flushReact()
    expect_match(output$g_comp_n$html, "Residual spill correction is ON: 1 pair edited \\(max \\|k\\| = 0.02\\)")
    expect_false(grepl("Caution", output$g_comp_n$html))
    st <- g$st; st$comp["BV421-A", "BUV395-A"] <- -.08; g$st <- st; session$flushReact()
    expect_match(output$g_comp_n$html, "1 pair edited \\(max \\|k\\| = 0.08\\).*Caution")
    st <- g$st; st$comp_on <- FALSE; g$st <- st; session$flushReact(); expect_match(output$g_comp_n$html, "OFF")
    st <- g$st; st$comp_on <- TRUE; st$tree <- truth_tree(); st$geom <- truth_geom(); st$gates <- truth_gates(); g$st <- st
    session$setInputs(g_step = "run", g_run = 1)
    expect_match(output$g_written$html, "frequencies.csv"); expect_match(output$g_written$html, "labels/ \\(1 .rds, one per file\\)")
    expect_match(output$g_counts, "CD4T"); expect_match(output$g_runcomp$html, "Report it in your methods")
    expect_false(grepl("layout", output$g_main$html, ignore.case = TRUE))
  })
})


test_that("gate_server waits for rendered Plotly widgets and saves relayout edits", {
  sample <- "p/S.fcs"
  d <- make_unmixed_dir(files = setNames(list(make_events(2000, seed = 1)$x), sample))
  expect_no_warning(testServer(gate_server, {
    session$setInputs(g_dir = d, g_load = 1)
    st <- g$st; st$tree <- truth_tree(); st$geom <- truth_geom(); st$gates <- truth_gates()
    g$st <- st
    xa <- st$tree$x[1]; ya <- st$tree$y[1]
    session$setInputs(g_axx = xa, g_axy = ya)
    invisible(output$g_biv)
    mid <- function(src) mean(pmeta[[src]]$xr)
    edge <- mid("biv")
    edit <- function(value) jsonlite::toJSON(setNames(list(value), "shapes[0].x0"), auto_unbox = TRUE, digits = NA)
    session$setInputs(`plotly_relayout-biv` = edit(edge))
    expect_equal(read_workspace(d)$state$geom$g1$x0, edge)

    g$ed <- list(level = paste("tree", "Live", xa, ya, sep = "|"), rel = sample)
    session$flushReact()
    invisible(output$g_mbiv)
    override <- edge + diff(pmeta[["mbiv"]]$xr) / 10
    session$setInputs(`plotly_relayout-mbiv` = edit(override))
    st <- read_workspace(d)$state
    expect_equal(st$geom_override[[sample]]$g1$x0, override)
    expect_equal(st$geom$g1$x0, edge)
  }))
})
