# Gating tree, templates (old structure-only and new with positions), strategies, state migration, figures helper.

test_that("gate_tree: children see only their parent's events; missing geometry = empty population", {
  e <- make_events(3000, seed = 1); x <- e$x[e$truth$live, ]; tr <- e$truth[e$truth$live, ]
  st <- truth_state(); M <- gate_tree(x, st$tree, st$geom, st)
  expect_equal(colSums(M), c(T = sum(tr$T), CD4T = sum(tr$CD4T), DN = sum(tr$DN)))
  expect_false(any(M[, "CD4T"] & !M[, "T"]))
  g <- st$geom; g$g1 <- NULL; M2 <- gate_tree(x, st$tree, g, st)
  expect_identical(sum(M2[, "T"]), 0L); expect_identical(sum(M2[, "CD4T"]), 0L)
  expect_identical(dim(gate_tree(x[0, ], st$tree, st$geom, st)), c(0L, 3L))
})

test_that("descendants / new_gid / copy_gates", {
  t <- truth_tree(); expect_identical(descendants(t, "T"), "CD4T"); expect_identical(descendants(t, "CD4T"), character())
  expect_identical(new_gid(t), "g4"); expect_identical(new_gid(empty_tree()), "g1")
  st <- list(tree = t, geom = truth_geom(), axes = list())
  cg <- copy_gates(st, "DN", "T")
  expect_identical(cg$new, "DN in T"); expect_identical(tail(cg$st$tree$parent, 1), "T"); expect_identical(cg$st$geom$g4, truth_geom()$g3)
})

test_that("copy_gates swaps the parent's name only as a whole word", {
  st <- list(tree = truth_tree(), geom = truth_geom(), axes = list())
  expect_identical(copy_gates(st, "CD4T", "DN")$new, "CD4T in DN")   # "T" inside "CD4T" is not the parent's name
})

test_that("write_template -> read_template round trip keeps tree and gate positions", {
  st <- truth_state(); f <- tempfile(fileext = ".csv"); write_template(st, f)
  expect_identical(template_axes(f), c("CD3", "CD4"))
  st2 <- st; st2$panel <- c(cd3 = "BUV395-A", Cd4 = "BV421-A", Viability = "LDBlue-A")   # other spelling: axis_case maps it
  tp <- read_template(f, NULL, st2)
  expect_identical(tp$tree$x, c("cd3", "cd3", "cd3")); expect_identical(tp$tree$y, c("Cd4", "Cd4", "Cd4"))
  expect_identical(names(tp$tree), TREE_COLS); expect_identical(tp$tree$population, st$tree$population)
  expect_equal(tp$geom, st$geom, tolerance = 1e-5)
})

test_that("write_template / read_template with a gate that has no geometry: empty geom, gate left without a position", {
  st <- truth_state(); st$geom$g2 <- NULL; f <- tempfile(fileext = ".csv")
  expect_no_error(write_template(st, f))
  expect_identical(read.csv(f, colClasses = "character", na.strings = character())$geom[2], "")
  tp <- read_template(f, NULL, st); expect_null(tp$geom$g2); expect_equal(tp$geom$g1, st$geom$g1)
})

test_that("bundled structure-only templates load with suggested rectangles on synthetic data", {
  for (f in list.files(app_file("templates"), "\\.csv$", full.names = TRUE)) {
    ax <- setdiff(template_axes(f), SCATTER)
    set.seed(1); n <- 4000
    panel <- setNames(paste0(ax, "_ch-A"), ax)
    x <- cbind(`SSC-A` = 10^rnorm(n, 5.5, .2), sapply(panel, function(ch) ifelse(runif(n) < .4, sinh(rnorm(n, 4, .3)), rnorm(n, 0, .3)) * 1000))
    colnames(x) <- c("SSC-A", unname(panel))
    st <- list(panel = panel, cof = as.list(setNames(rep(1000, length(panel)), panel)))
    us <- x[, ]; us[, unname(panel)] <- rnorm(n * length(panel), 0, 300)
    tp <- read_template(f, x, st, us)
    t <- tp$tree
    expect_identical(names(t), TREE_COLS, info = basename(f))
    expect_true(all(t$parent %in% c("Live", t$population)), info = basename(f))
    expect_true(all(match(t$parent[t$parent != "Live"], t$population) < match(t$population[t$parent != "Live"], t$population)))
    expect_identical(sort(names(tp$geom)), sort(t$gid)); expect_true(all(t$shape == "rect"))
    for (gm in tp$geom) expect_true(all(c("x0", "x1", "y0", "y1") %in% names(gm)) && gm$x0 <= gm$x1 && gm$y0 <= gm$y1)
    M <- gate_tree(x, t, tp$geom, st); expect_true(all(colSums(M) >= 0))
  }
})

test_that("legacy suggest_tree: '+' and '-' of the same cut partition the parent", {
  e <- make_events(4000, seed = 2); x <- e$x[e$truth$live, ]
  t <- data.frame(population = c("CD3p", "CD3n"), parent = "Live", x = "CD3", y = "CD4", xgate = c("+", "-"), ygate = "", method = "tallest")
  r <- suggest_tree(x, t, truth_state())
  expect_identical(r$CD3p$x0, r$CD3n$x1)
  v <- axis_val(x, "CD3", truth_state())
  expect_identical(sum(v >= r$CD3p$x0) + sum(v < r$CD3p$x0), nrow(x))
  expect_identical(sum(v >= r$CD3p$x0), sum(e$truth$T[e$truth$live]))
})

test_that("migrate_state converts rectangle-per-population state", {
  old <- list(tree = data.frame(population = "T", parent = "Live", x = "CD3", y = "CD4", xgate = "+", ygate = "", method = "tallest"),
              rects = list(T = list(x0 = 2, x1 = Inf, y0 = -Inf, y1 = Inf)), rect_override = list(f1 = list(T = list(x0 = 1, x1 = Inf, y0 = -Inf, y1 = Inf))))
  m <- migrate_state(old)
  expect_identical(names(m$tree), TREE_COLS); expect_identical(m$geom$g1$x0, 2); expect_identical(m$geom_override$f1$g1$x0, 1)
  expect_null(m$rects); expect_identical(migrate_state(m), m)
})

test_that("strategies: open / copy / empty, outputs in _gating or _gating/<name>", {
  s1 <- strat_init(truth_state())
  s2 <- strat_open(s1, "B", s1$strat); expect_identical(s2$tree, s1$tree)
  s3 <- strat_open(s2, "C/x y", NA); expect_identical(nrow(s3$tree), 0L)
  s4 <- strat_open(s3, "Strategy 1"); expect_identical(s4$tree, s1$tree)
  td <- tempfile(); dir.create(file.path(td, "_gating"), recursive = TRUE)
  expect_identical(basename(strat_out(td, s4)), "_gating")
  expect_identical(basename(strat_out(td, strat_open(s4, "C/x y"))), "C_x_y")
})

test_that("fig_unhide drops panels more than half covered by a later panel on the same page", {
  F <- list(panels = list(list(x = 0, y = 0, w = 10, h = 10), list(x = 2, y = 2, w = 10, h = 10),
                          list(x = 50, y = 0, w = 10, h = 10, page = 2), list(x = 50, y = 0, w = 10, h = 10)))
  expect_identical(length(fig_unhide(F)$panels), 3L)
  expect_identical(fig_unhide(list(panels = list()))$panels, list())
})

test_that("run_stage reads progress from the run log", {
  expect_identical(run_stage(character(), TRUE)$pct, 2)
  expect_identical(run_stage(c("== Spectra (library)"), TRUE)$pct, 5)
  s <- run_stage(c("== Unmixing 4 files (OLS)", "[3/4] plate/A 1 (1,000 events).fcs (1000 events)"), TRUE)
  expect_identical(s$pct, round(50 + 50 * 2 / 4)); expect_match(s$text, "file 3 of 4")
  expect_identical(run_stage(c("== Done: 4/4 files"), FALSE, 0L)$cls, "progress-bar-success")
  expect_identical(run_stage(c("Error in foo"), FALSE, 1L)$cls, "progress-bar-danger")
  expect_identical(run_stage(c("== Spectra"), FALSE, 1L)$cls, "progress-bar-danger")   # died without "Error"
})
