# Pear 1.2: cofactors from stained live cells, spread from spectra, and the Run extras (% of a reference
# population, counting beads -> cells per µL, gated populations exported as FCS).

test_that("stained-cell cofactor suggestion follows the negatives' spread and keeps the wider of the two", {
  set.seed(5); x <- cbind(a = c(rnorm(5000, 0, 1000), sinh(rnorm(3000, 5, .3)) * 1000), b = abs(rnorm(8000, 5e4, 1e3)))
  s <- suggest_cofactor_stained(x, c("a", "b"))
  expect_identical(unname(s[["a"]]), 3000)          # 3 x SD 1000
  expect_true(is.na(s[["b"]]))                       # no negatives: no opinion
  expect_identical(combine_cof(c(a = 1000, b = 5000), s), c(a = 3000, b = 5000))
  expect_identical(combine_cof(c(a = 10000, b = 1000), s), c(a = 10000, b = 1000))   # unstained wider: kept
})

test_that("spread matrix: orthogonal spectra don't spread, similar ones do, and the riskiest pair comes first", {
  S <- rbind(D1 = c(1, 0, 0, 0), D2 = c(0, 1, 0, 0), D3 = c(0, 0, 1, 0))
  H <- spread_matrix(S); expect_equal(unname(H), diag(3), tolerance = 1e-8); expect_equal(complexity_index(S), 1)
  S2 <- rbind(D1 = c(1, .9, 0, 0), D2 = c(.9, 1, 0, 0), D3 = c(0, 0, 1, .1))
  H2 <- spread_matrix(S2); expect_gt(H2["D1", "D2"], 1); expect_lt(H2["D1", "D3"], .01); expect_gt(complexity_index(S2), 5)
  r <- risky_pairs(S2, c(m1 = "D1-A", m2 = "D2-A", m3 = "D3-A"))
  expect_identical(c(r$a[1], r$b[1]), c("D1-A", "D2-A")); expect_identical(nrow(r), 3L); expect_equal(r$similarity[1], cosine_of(S2)[1, 2])
  expect_null(risky_pairs(NULL, "D1-A")); expect_null(risky_pairs(S2, c("X-A", "D1-A")))   # one known dye: no pair
  d <- tempfile(); dir.create(file.path(d, "_AutoSpectral_QC"), recursive = TRUE)
  write.csv(S2, file.path(d, "_AutoSpectral_QC/fluorophore_spectra_used.csv"))
  q <- spread_qc(d); expect_true(file.exists(file.path(d, "_AutoSpectral_QC/spread_matrix.csv"))); expect_equal(q$H, H2, tolerance = 1e-6)
  expect_null(spread_qc(tempdir()))
  pdf(NULL); on.exit(dev.off()); expect_silent(spread_plot(q$H, q$ci))
})

bead_events <- function(n, seed = 9) { set.seed(seed)
  cbind(`FSC-A` = 10^rnorm(n, 5, .02), `FSC-H` = 10^rnorm(n, 4.9, .02), `SSC-A` = 10^rnorm(n, 6.3, .02), `SSC-H` = 10^rnorm(n, 6.2, .02),
        `BUV395-A` = rnorm(n, 0, 300), `BV421-A` = rnorm(n, 0, 300), `LDBlue-A` = rnorm(n, 0, 300)) }

test_that("Run: % of a reference population, cells per µL from counting beads, gated FCS export", {
  e1 <- make_events(6000, seed = 31); e2 <- make_events(4000, seed = 32, pops = c(A = .1, B = .6, C = .3)); u <- make_events(1500, seed = 33)
  d <- make_unmixed_dir(files = list("plate/S1.fcs" = rbind(e1$x, bead_events(400)), "plate/S2.fcs" = rbind(e2$x, bead_events(250, 10)),
                                     "plate/U Unstained.fcs" = u$x))
  st <- truth_state(); st$ref_pop <- "T"; st$export_pops <- c("CD4T", "live")
  st$gates$beads <- list(x = c(4.9, 5.1, 5.1, 4.9), y = c(6.2, 6.2, 6.4, 6.4), xvar = "FSC-A", yvar = "SSC-A")
  st$beads <- list(on = TRUE, n = 50000, vol = 100)
  cn <- run_gating(d, st); out <- file.path(d, "_gating")
  pc <- function(f, p, col) cn[[col]][cn$file == f & cn$population == p]
  tr <- e1$truth
  expect_equal(pc("plate/S1.fcs", "CD4T", "pct_of_T"), 100 * sum(tr$CD4T) / sum(tr$T), tolerance = 1e-6)
  expect_equal(pc("plate/S1.fcs", "T", "pct_of_T"), 100)
  expect_true(is.na(pc("plate/S1.fcs", "DN", "pct_of_T")))                     # not below T
  expect_true(all(is.na(cn$pct_of_T[cn$file == "plate/U Unstained.fcs"])))
  expect_identical(pc("plate/S1.fcs", "live", "bead_events"), 400L)
  expect_equal(pc("plate/S1.fcs", "CD4T", "cells_per_ul"), sum(tr$CD4T) / 400 * 50000 / 100, tolerance = 1e-6)
  expect_equal(pc("plate/S2.fcs", "live", "cells_per_ul"), sum(e2$truth$live) / 250 * 500, tolerance = 1e-6)
  expect_identical(count_of(cn, "plate/S1.fcs", "live"), sum(tr$live))       # beads fall outside the debris gate
  fT <- read.csv(file.path(out, "frequencies_of_T.csv"), check.names = FALSE); expect_identical(names(fT), c("file", "cells", "singlets", "live", "T", "CD4T", "DN"))
  expect_equal(fT$CD4T[1], pc("plate/S1.fcs", "CD4T", "pct_of_T"))
  fl <- read.csv(file.path(out, "frequencies_of_live.csv"), check.names = FALSE); expect_equal(fl$DN[2], pc("plate/S2.fcs", "DN", "pct_of_live"))
  ab <- read.csv(file.path(out, "cells_per_ul.csv"), check.names = FALSE); expect_equal(ab$CD4T[1], pc("plate/S1.fcs", "CD4T", "cells_per_ul"))
  f <- file.path(out, "export/CD4T/plate_S1.fcs"); expect_true(file.exists(f))
  x <- flowCore::exprs(flowCore::read.FCS(f, transformation = FALSE, truncate_max_range = FALSE))
  expect_identical(nrow(x), sum(tr$CD4T)); expect_equal(unname(x[, "BUV395-A"]), unname(e1$x[tr$CD4T, "BUV395-A"]), tolerance = 1e-4)
  expect_true(file.exists(file.path(out, "export/live/plate_S2.fcs"))); expect_false(file.exists(file.path(out, "export/live/plate_U Unstained.fcs")))
  expect_true(all(file.path(out, c("frequencies_of_T.csv", "cells_per_ul.csv", "export")) %in% attr(cn, "written")))
  expect_identical(basename(tail(attr(cn, "written"), 1)), "labels")
  # settings off again: their files go, the default schema is back
  cn2 <- run_gating(d, truth_state())
  expect_false(any(file.exists(file.path(out, c("frequencies_of_T.csv", "cells_per_ul.csv", "export")))))
  expect_identical(names(cn2), c("file", "population", "parent", "count", "parent_count", "pct_of_parent", "pct_of_live", "pct_of_total"))
})

test_that("Run settings survive the workspace file", {
  st <- truth_state(); st$ref_pop <- "T"; st$export_pops <- c("CD4T"); st$beads <- list(on = TRUE, n = 5e4, vol = NULL, y = "SSC-A")
  d <- tempfile(); dir.create(d); write_workspace(d, st); w <- read_workspace(d)$state
  expect_identical(w$ref_pop, "T"); expect_identical(w$export_pops, "CD4T"); expect_identical(w$beads$n, 5e4); expect_true(w$beads$on)
})

test_that("gate_server 1.2: steps start at Debris, cofactors from live cells, pairs at risk, control overlay, Run settings", {
  e1 <- make_events(4000, seed = 41); e2 <- make_events(4000, seed = 42); u <- make_events(3000, seed = 43, pops = c(A = 0, B = 0, C = 1))
  d <- make_unmixed_dir(files = list("p/S1.fcs" = e1$x, "p/S2.fcs" = e2$x, "p/U Unstained.fcs" = u$x, "p/FMO CD4.fcs" = e1$x))
  S <- rbind(BUV395 = c(1, .2, 0, 0), BV421 = c(.1, 1, .8, 0), LDBlue = c(0, .9, 1, .1))
  write.csv(S, file.path(d, "_AutoSpectral_QC/fluorophore_spectra_used.csv"))
  expect_identical(unname(STEPS[1:5]), c("debris", "singlet", "live", "cof", "nxn"))
  testServer(gate_server, {
    session$setInputs(g_dir = d, g_load = 1)
    st <- g$st; st$tree <- truth_tree(); st$geom <- truth_geom(); st$gates <- truth_gates(); g$st <- st
    expect_identical(nrow(cof_data()), sum(e1$truth$live) + sum(e2$truth$live))   # live stained cells
    session$setInputs(g_step = "cof"); expect_true(all(g$st$cof_sugg %in% COFACTORS))
    session$setInputs(g_cofuse = 1); expect_identical(unlist(g$st$cof[unname(PANEL)]), g$st$cof_sugg[unname(PANEL)])
    session$setInputs(g_ldcof = "10000"); expect_identical(g$st$cof[["LDBlue-A"]], 10000)
    session$setInputs(g_step = "nxn", g_nxnview = "pairs")
    expect_identical(c(pairs()$a[1], pairs()$b[1]), c("BUV395-A", "BV421-A"))         # Viability left out
    expect_silent(output$g_pairs)
    expect_identical(nrow(ctrl_pop("p/FMO CD4.fcs", "T")), sum(e1$truth$T))
    expect_identical(nrow(ctrl_pop("p/U Unstained.fcs", "T")), 0L)
    expect_true("p/FMO CD4.fcs" %in% unlist(ovl_choices()))
    session$setInputs(g_step = "tree", g_axx = "CD3", g_axy = "CD4", g_ovl = "p/FMO CD4.fcs"); expect_true(length(output$g_biv) > 0)
    session$setInputs(g_step = "run", g_refpop = "T", g_exppops = "CD4T", g_beads = TRUE, g_beadn = 5e4, g_beadvol = 50, g_beady = "SSC-A")
    expect_identical(g$st$ref_pop, "T"); expect_identical(g$st$export_pops, "CD4T"); expect_identical(g$st$beads$vol, 50)
    for (p in list(c(4.9, 6.2), c(5.1, 6.2), c(5.1, 6.4))) session$setInputs(g_bclick = list(x = p[1], y = p[2]))
    session$setInputs(g_bsave = 1); expect_identical(g$st$gates$beads$yvar, "SSC-A")
    session$setInputs(g_run = 1)
    cn <- read_counts(file.path(d, "_gating"))
    expect_true(all(c("pct_of_T", "bead_events", "cells_per_ul") %in% names(cn)))
    expect_true(file.exists(file.path(d, "_gating/export/CD4T/p_S1.fcs")))
    w <- read_workspace(d)$state; expect_identical(w$ref_pop, "T"); expect_identical(w$gates$beads$yvar, "SSC-A")
  })
})

test_that("gate_server: the negatives slider under a gating plot changes that marker's cofactor, gates keep their raw edges", {
  e1 <- make_events(4000, seed = 51); d <- make_unmixed_dir(files = list("p/S1.fcs" = e1$x))
  testServer(gate_server, {
    session$setInputs(g_dir = d, g_load = 1)
    st <- g$st; st$tree <- truth_tree(); st$geom <- truth_geom(); st$gates <- truth_gates(); st$cof <- COF1; g$st <- st   # geometry drawn at cofactor 1000
    session$setInputs(g_step = "tree", g_axx = "CD3", g_axy = "CD4")
    expect_match(as.character(output$g_axsliders$html), "g_axsx"); expect_match(as.character(output$g_axsliders$html), "g_axsy")
    before <- colSums(memb())
    k <- match(10000, COF_STEPS); session$setInputs(g_axsx = k); session$elapse(500)
    expect_identical(g$st$cof[["BUV395-A"]], 10000); expect_identical(g$st$cof[["BV421-A"]], 1000)
    expect_equal(g$st$geom$g1$x0, asinh(1000 * sinh(2.5) / 10000))      # same raw edge
    expect_identical(colSums(memb()), before)                           # same cells in every gate
    session$setInputs(g_axy = "SSC-A"); expect_false(grepl("g_axsy", as.character(output$g_axsliders$html)))   # scatter axis: no slider
  })
})
