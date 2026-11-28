# Transforms, cofactor suggestion, density valleys, automatic scatter / live gates.

test_that("tf: log10 for scatter (floored at 1e3), arcsinh(v / cofactor) for markers", {
  expect_equal(tf(c(10, 1e3, 1e6), "FSC-A", list()), c(3, 3, 6))
  expect_equal(tf(c(-1000, 0, 3000), "BV421-A", list(`BV421-A` = 1000)), asinh(c(-1, 0, 3)))
  expect_equal(tf(c(NA, Inf), "BV421-A", list(`BV421-A` = 1000)), c(NA, Inf))
  expect_length(tf(1, "missing-A", list(`BV421-A` = 1000)), 0)    # no cofactor for the channel: silently empty, not an error
  st <- list(panel = PANEL, cof = COF1)
  x <- cbind(`FSC-A` = c(1, 1e5), `BV421-A` = c(0, 1000))
  expect_equal(axis_val(x, "FSC-A", st), c(3, 5)); expect_equal(axis_val(x, "CD4", st), asinh(c(0, 1)))
})

test_that("suggest_cofactor: 3 x robust SD of the unstained, snapped to 1000 / 3000 / 5000 / 10000", {
  set.seed(1)
  us <- cbind(a = rnorm(2e4, 0, 300), b = rnorm(2e4, 0, 1000), c = rnorm(2e4, 0, 1700), d = rnorm(2e4, 0, 3500), e = rnorm(2e4, 0, 5))
  expect_identical(suggest_cofactor(us, colnames(us)), c(a = 1000, b = 3000, c = 5000, d = 10000, e = 1000))
  expect_identical(suggest_cofactor(us, c("b", "a")), c(b = 3000, a = 1000))   # keyed by channel, in the order asked
})

test_that("suggest_cofactor ignores NA in the unstained, 3000 for a channel with none", {
  us <- cbind(a = c(rnorm(1000, 0, 300), NA), b = rnorm(1001, 0, 300))
  expect_identical(suggest_cofactor(us, c("a", "b")), c(a = 1000, b = 1000))
  us[, "b"] <- NA; expect_identical(suggest_cofactor(us, c("a", "b")), c(a = 1000, b = 3000))
})

test_that("suggest_widest takes the widest per channel across batches", {
  set.seed(1)
  us1 <- cbind(c1 = rnorm(3000, 0, 300), c2 = rnorm(3000, 0, 1000)); us2 <- cbind(c1 = rnorm(3000, 0, 3500), c2 = rnorm(3000, 0, 300))
  expect_identical(suggest_widest(list(f1 = us1, f2 = us2, f3 = us1), c("B1", "B2", "B1"), c("c1", "c2")), c(c1 = 10000, c2 = 3000))
})

test_that("valley finds the dip between negative and positive peaks; NA when unimodal or too few events", {
  set.seed(1)
  v <- c(rnorm(5000, 0, .5), rnorm(5000, 4, .5)); expect_true(valley(v) > 1 && valley(v) < 3)
  expect_true(is.na(valley(rnorm(5000))))
  expect_true(is.na(valley(c(rnorm(20), rnorm(20, 5)))))           # < 50 events
  expect_true(is.na(valley(c(NA, Inf, rnorm(10)))))
  v3 <- c(rnorm(5000, 0, .4), rnorm(5000, 2.5, .4), rnorm(2000, 6, .4))
  expect_lt(valley(v3, pick = "first"), 2); expect_gt(valley(v3, pick = "last"), 3.5)
  expect_true(is.na(valley(c(rnorm(5000, 4), rnorm(5000, 8)), neg0 = -3, pick = "first")))   # no negative near neg0
})

test_that("suggest_quad centres on the valleys, median when unimodal", {
  set.seed(2); xv <- c(rnorm(3000, 0, .4), rnorm(3000, 4, .4)); yv <- rnorm(6000, 1, .3)
  q <- suggest_quad(xv, yv)
  expect_true(q$cx > 1 && q$cx < 3); expect_equal(q$cy, median(yv))
})

test_that("dead_cut: valley right of the live peak, NA for a single Gaussian", {
  set.seed(1)
  expect_lt(abs(dead_cut(c(rnorm(8000, 2, .4), rnorm(1500, 3.4, .4))) - 3.1), .35)
  expect_true(is.na(dead_cut(rnorm(5000))))
})

test_that("automatic debris / singlet suggestions recover the synthetic classes (realistic FSC spread)", {
  e <- make_events(20000, seed = 11, cell_log_fsc = 5.85, cell_sd = .2); x <- e$x; tr <- e$truth; cof <- COF1
  db <- suggest_debris(x); cells <- in_gate(x, db, cof)
  expect_gt(mean(cells[tr$cells]), .99); expect_lt(mean(cells[!tr$cells]), .01)
  expect_true(db$x[1] >= DEBRIS_WIN[1] && db$x[1] <= DEBRIS_WIN[2])
  sg <- suggest_singlet(x, cells); sing <- cells & in_gate(x, sg, cof)
  expect_gt(mean(sing[tr$singlets]), .97); expect_lt(mean(sing[tr$cls == "doublet"]), .05)
})

test_that("suggest_live keeps live and drops dead when the two LD peaks overlap", {
  set.seed(2); n <- 9500; ld <- c(rnorm(8000, 2, .4), rnorm(1500, 3.4, .4)) * 1  # asinh units
  x <- cbind(`LDBlue-A` = sinh(ld) * 1000, `SSC-A` = 1e5)
  g <- suggest_live(x, rep(TRUE, n), COF1, "LDBlue-A", "SSC-A")
  expect_lt(abs(g$x[2] - 3.1), .35); expect_identical(g$xvar, "LDBlue-A")
  g1 <- suggest_live(cbind(`LDBlue-A` = rnorm(5000, 0, 300), `SSC-A` = 1e5), rep(TRUE, 5000), COF1, "LDBlue-A", "SSC-A")
  expect_true(all(in_gate(cbind(`LDBlue-A` = rnorm(5000, 0, 300), `SSC-A` = 1e5), g1, COF1)))   # no dead peak: keep all
})

test_that("dead_cut: well-separated live / dead peaks are cut in the gap (no dead cells kept, no live lost)", {
  set.seed(1)
  for (sep in c(2, 3, 5)) {
    v <- c(rnorm(9000, 0, .3), rnorm(1000, sep, .3)); ct <- dead_cut(v)
    expect_lt(mean(v[9001:10000] < ct), .01, label = paste("dead cells called live, separation", sep))
    expect_gt(mean(v[1:9000] < ct), .99, label = paste("live cells kept, separation", sep))
  }
  set.seed(4); expect_true(is.na(dead_cut(rnorm(10000))))   # one population: no cut
})

test_that("suggest_singlet follows the singlets even when doublets dominate the high-FSC-A bins", {
  for (dbl in c(.05, .15)) {
    e <- make_events(20000, seed = 3, cell_log_fsc = 5.85, cell_sd = .12, doublet = dbl); x <- e$x; tr <- e$truth
    cells <- in_gate(x, suggest_debris(x), COF1); sing <- cells & in_gate(x, suggest_singlet(x, cells), COF1)
    expect_lt(mean(sing[tr$cls == "doublet"]), .05, label = paste("doublets kept at", dbl))
    expect_gt(mean(sing[tr$singlets & cells]), .95, label = paste("singlets kept at", dbl))
  }
})

test_that("af_cell_cut / af_cells keep the cells, and fall back to every event when too few", {
  e <- make_events(20000, seed = 5); k <- af_cells(e$x)
  expect_gt(mean(k[e$truth$cells]), .99); expect_lt(mean(k[!e$truth$cells]), .01)
  ct <- attr(k, "cut"); expect_true(ct >= AF_DEBRIS_WIN[1] && ct <= AF_DEBRIS_WIN[2])
  small <- make_events(500, seed = 5)$x; expect_true(all(af_cells(small)))    # < 1000 cells: all events
})

test_that("fair_share: all events when they fit, else equal shares with small files given in full", {
  expect_identical(fair_share(c(10, 20), 100), c(10, 20))
  expect_identical(fair_share(c(6e4, 2e5, 1.5e5, 2.5e5, 1.2e5), 5e5), c(6e4, 1.1e5, 1.1e5, 1.1e5, 1.1e5))
  k <- fair_share(c(0, 1, 1e6, 1e6), 1000); expect_identical(k, c(0, 1, 499, 499)); expect_lte(sum(k), 1000)
  expect_identical(fair_share(numeric(), 10), numeric())
})

test_that("recof keeps rectangle / quadrant gates on the same raw-intensity edges", {
  set.seed(3); x <- cbind(`BUV395-A` = sinh(rnorm(3000, 2, 2)) * 1000, `BV421-A` = sinh(rnorm(3000, 2, 2)) * 1000)
  st <- list(panel = PANEL[1:2], cof = list(`BUV395-A` = 1000, `BV421-A` = 1000),
             tree = data.frame(population = c("R", "Q"), parent = "Live", x = "CD3", y = "CD4", shape = c("rect", "quad"), quad = c("", "+-"), gid = c("g1", "g2")),
             geom = list(g1 = list(x0 = 1, x1 = 3, y0 = -Inf, y1 = 2), g2 = list(cx = 1.5, cy = 0.5)),
             gates = list(live = list(x = c(-1, 2, 2, -1), y = c(-1, -1, 9, 9), xvar = "BUV395-A", yvar = "SSC-A")))
  before <- gate_tree(x, st$tree, st$geom, st)
  st2 <- recof(st, "BUV395-A", 5000); after <- gate_tree(x, st2$tree, st2$geom, st2)
  expect_identical(before, after); expect_equal(st2$cof[["BUV395-A"]], 5000)
  expect_equal(st2$gates$live$x, asinh(1000 * sinh(st$gates$live$x) / 5000))
  expect_identical(st2$geom$g1$y1, 2)                              # the other axis is untouched
  expect_identical(recof(st, "BUV395-A", 1000), st)                # same cofactor: no change
})

test_that("asinh_ticks: zero always labelled, labels never closer than 7% of the range", {
  t <- asinh_ticks(1000, c(-1, 9))
  expect_true("0" %in% t$lab)
  kept <- t$at[nzchar(t$lab)]; expect_true(all(diff(sort(kept)) > .07 * 10))
})

test_that("plot_lim, hist_curve and dens_index handle non-finite values and tiny inputs", {
  expect_equal(plot_lim(c(1, NA, Inf, 3)), c(1, 3))
  h <- hist_curve(c(1, NA), c(0, 2)); expect_length(h$x, 0)
  h <- hist_curve(rnorm(1000), c(-3, 3)); expect_equal(max(h$y), 100)
  m <- dens_index(c(NA, 1), c(1, NA), c(0, 1, 0, 1), 5, 4); expect_true(all(is.na(m))); expect_identical(dim(m), c(4L, 5L))
  set.seed(1); m <- dens_index(c(rnorm(2000), 1e9), c(rnorm(2000), -1e9), c(-4, 4, -4, 4), 40, 30)   # outliers land on edge cells
  expect_true(all(m[!is.na(m)] %in% 1:100)); expect_false(is.na(m[30, 40]))
})
