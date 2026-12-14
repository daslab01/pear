# Gating-strategy figure (Figures tab): strategy_spec turns the tree + pre-gating plots into ordered square panels on an
# A4 grid; gate_server builds it as an ordinary figure, auto-made on the first visit, rebuilt only when asked.

PRE3 <- list(`All events` = c("FSC-A", "SSC-A"), Cells = c("FSC-A", "FSC-H"), Singlets = c("Viability", "CD3"))
tree_of <- function(...) { r <- list(...)   # each: c(population, parent, x, y)
  data.frame(population = vapply(r, `[`, "", 1), parent = vapply(r, `[`, "", 2), x = vapply(r, `[`, "", 3), y = vapply(r, `[`, "", 4),
             shape = "rect", quad = "", gid = paste0("g", seq_along(r)), stringsAsFactors = FALSE) }
in_a4 <- function(sp) all(sp$x >= 0 & sp$y >= 0 & sp$x + sp$w <= 210 & sp$y + sp$h <= 297)

test_that("empty tree: just the pre-gating panels (and only those with a gate)", {
  sp <- strategy_spec(empty_tree(), PRE3)
  expect_identical(sp$pop, names(PRE3)); expect_identical(sp$heading, names(PRE3)); expect_identical(sp$xa, c("FSC-A", "FSC-A", "Viability"))
  expect_identical(nrow(strategy_spec(NULL, PRE3)), 3L)
  expect_identical(strategy_spec(empty_tree(), PRE3[1:2])$pop, c("All events", "Cells"))   # no live gate (no viability dye)
  expect_identical(nrow(strategy_spec(empty_tree())), 0L)
})

test_that("simple tree: pre-gating, then one panel per population with child gates; square, same size, reading order", {
  sp <- strategy_spec(truth_tree(), PRE3)   # Live -> T, DN (CD3 / CD4); T -> CD4T (CD3 / CD4)
  expect_identical(sp$pop, c("All events", "Cells", "Singlets", "Live", "T"))
  expect_identical(sp$heading, c("All events", "Cells", "Singlets", "Live cells", "T"))
  expect_identical(sp$xa[4:5], c("CD3", "CD3")); expect_identical(sp$ya[4:5], c("CD4", "CD4"))
  expect_identical(sp$row, c(1, 1, 1, 1, 2)); expect_identical(sp$col, c(1, 2, 3, 4, 1)); expect_identical(sp$page, rep(1, 5))
  expect_identical(sp$x, c(10, 60, 110, 160, 10)); expect_identical(sp$y, c(20, 20, 20, 20, 75))
  expect_true(all(sp$w == sp$h) && length(unique(sp$w)) == 1 && sp$w[1] == GS_SIDE); expect_true(in_a4(sp))
})

test_that("branching tree: each lineage stays together, depth first in tree order; children on two axis pairs = two panels", {
  t <- tree_of(c("CD45+", "Live", "CD45", "SSC-A"), c("CD3+ T cells", "CD45+", "CD3", "CD19"), c("B cells", "CD45+", "CD3", "CD19"),
               c("NK cells", "CD45+", "CD56", "SSC-A"), c("CD4+", "CD3+ T cells", "CD4", "CD8"), c("CD8+", "CD3+ T cells", "CD4", "CD8"),
               c("gd T", "CD3+ T cells", "gdTCR", "CD3"), c("Treg", "CD4+", "CD25", "FOXP3"), c("TIM3+", "NK cells", "TIM3", "SSC-A"))
  sp <- strategy_spec(t, PRE3)
  expect_identical(sp$pop, c(names(PRE3), "Live", "CD45+", "CD45+", "CD3+ T cells", "CD3+ T cells", "CD4+", "NK cells"))
  expect_identical(paste(sp$xa, sp$ya)[4:10], c("CD45 SSC-A", "CD3 CD19", "CD56 SSC-A", "CD4 CD8", "gdTCR CD3", "CD25 FOXP3", "TIM3 SSC-A"))
  expect_false(any(c("B cells", "CD8+", "Treg", "TIM3+", "gd T") %in% sp$pop))   # leaves: drawn as gates in their parent's panel
  expect_identical(sp$page, rep(1, 10)); expect_identical(sp$row, c(1, 1, 1, 1, 2, 2, 2, 2, 3, 3)); expect_true(in_a4(sp))
  t2 <- rbind(t, tree_of(c("loop", "loop", "CD3", "CD4"))); expect_identical(strategy_spec(t2, PRE3)$pop, sp$pop)   # unreachable / cyclic rows ignored
})

test_that("deep tree (> 20 panels) overflows onto a second A4 page, starting again at the top left", {
  n <- 25; t <- do.call(tree_of, lapply(seq_len(n), function(i) c(paste0("P", i), if (i == 1) "Live" else paste0("P", i - 1), "CD3", "CD4")))
  sp <- strategy_spec(t, PRE3)   # 3 pre-gating + Live + P1..P24 (P25 is a leaf)
  expect_identical(nrow(sp), 28L); expect_identical(sp$pop[4:6], c("Live", "P1", "P2")); expect_identical(sp$pop[28], "P24")
  expect_equal(sp$page, rep(1:2, c(20, 8))); expect_identical(sp$row[20], 5); expect_identical(sp$col[20], 4)
  expect_identical(c(sp$row[21], sp$col[21], sp$x[21], sp$y[21]), c(1, 1, GS_X0, GS_Y0)); expect_true(in_a4(sp))
  expect_identical(max(strategy_spec(t, PRE3, cols = 3, rows = 4)$page), 3)
})

test_that("gate_server: the gating-strategy figure is made on the first Figures visit, follows gate edits, offers a rebuild, exports", {
  op <- options(pear.no_open = TRUE); on.exit(options(op))
  e1 <- make_events(3000, seed = 31); e2 <- make_events(3000, seed = 32)
  d <- make_unmixed_dir(files = list("p/S1.fcs" = e1$x, "p/S2.fcs" = e2$x))
  testServer(gate_server, {
    session$setInputs(g_dir = d, g_load = 1)
    expect_false("layout" %in% STEPS)
    session$setInputs(main_tab = FIG_TAB); expect_length(g$st$figs, 0)   # no tree yet: nothing made
    st <- g$st; st$tree <- truth_tree(); st$geom <- truth_geom(); st$gates <- truth_gates(); g$st <- st
    session$setInputs(main_tab = "2. Gate"); session$setInputs(main_tab = FIG_TAB)
    expect_length(g$st$figs, 1); F <- g$st$figs[[1]]
    expect_identical(F$name, GS_NAME); expect_identical(F$auto, "strategy"); expect_identical(g$fname, GS_NAME); expect_true(g$st$gs_made)
    expect_identical(F$orient, "portrait"); expect_identical(FIG_PAGES[[F$orient]], c(210, 297))   # A4 portrait by default
    pl <- Filter(function(p) p$kind == "plot", F$panels)
    expect_identical(vapply(pl, `[[`, "", "pop"), c("All events", "Cells", "Singlets", "Live", "T"))
    expect_identical(vapply(pl, `[[`, "", "xa")[3:5], c("Viability", "CD3", "CD3"))
    expect_true(all(vapply(pl, function(p) p$sample == "" && p$w == p$h, TRUE)))   # concatenated, square
    expect_identical(vapply(pl, `[[`, "", "title")[4], "Live cells")
    expect_error(output$fig_gsnote)                                       # up to date: no notice
    # moving a gate is not a tree change: no notice, the panels draw the new position (they read st$geom)
    st <- g$st; st$geom$g1$x0 <- 2; g$st <- st; session$flushReact(); expect_error(output$fig_gsnote)
    # a new population: the figure is left alone, a rebuild is offered
    st <- g$st; st$tree <- rbind(st$tree, tree_of(c("X", "DN", "CD4", "SSC-A"))[, names(st$tree)]); st$tree$gid[4] <- "g4"
    st$geom$g4 <- list(x0 = 1, x1 = Inf, y0 = -Inf, y1 = Inf); g$st <- st; session$flushReact()
    expect_match(output$fig_gsnote$html, "Gating tree changed"); expect_identical(g$st$figs[[1]]$panels, F$panels)
    session$setInputs(fig_gsre2 = 1); pl <- Filter(function(p) p$kind == "plot", g$st$figs[[1]]$panels)
    expect_identical(vapply(pl, `[[`, "", "pop"), c("All events", "Cells", "Singlets", "Live", "T", "DN")); expect_error(output$fig_gsnote)
    session$setInputs(fig_undo = 1); expect_length(Filter(function(p) p$kind == "plot", g$st$figs[[1]]$panels), 5)   # ⌘Z undoes a rebuild
    session$setInputs(fig_gsre = 1)
    session$setInputs(fig_pdf = 1, fig_png = 1)
    out <- strat_out(d, g$st); expect_true(file.exists(file.path(out, "Gating_strategy.pdf"))); expect_true(file.exists(file.path(out, "Gating_strategy.png")))
    # deleted: not made again on the next visit; the button makes it again
    session$setInputs(fig_rm = 1, fig_rmok = 1); expect_length(g$st$figs, 0)
    session$setInputs(main_tab = "2. Gate"); session$setInputs(main_tab = FIG_TAB); expect_length(g$st$figs, 0)
    session$setInputs(fig_gsbuild = 1); expect_identical(g$st$figs[[1]]$auto, "strategy")
    save_st()
  })
  # an old state.rds with a Layout-step layout still loads (kept, not shown)
  st <- read_workspace(d)$state; st$layout <- data.frame(pop = "T", x = "CD3", y = "CD4", sample = "", stringsAsFactors = FALSE)
  unlink(c(file.path(d, WS_FILE), file.path(d, "Pear workspace.previous.json")))
  saveRDS(st, file.path(d, "_gating/state.rds"))
  testServer(gate_server, {
    session$setInputs(g_dir = d, g_load = 1)
    expect_false(is.null(g$st), info = g$msg); expect_identical(g$st$layout$pop, "T"); expect_identical(g$st$figs[[1]]$auto, "strategy")
  })
})
