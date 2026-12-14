# run_gating end to end on synthetic FCS files with known populations: counts, MFIs, labels, outputs,
# post-unmixing compensation, study / batch / file gate precedence, and degenerate files.

pops_truth <- c(cells = "cells", singlets = "singlets", live = "live", T = "T", CD4T = "CD4T", DN = "DN")

test_that("counts.csv matches the ground truth exactly, with parent counts", {
  e1 <- make_events(5000, seed = 1); e2 <- make_events(3000, seed = 2, pops = c(A = .1, B = .6, C = .3))
  d <- make_unmixed_dir(files = list("plate/S1.fcs" = e1$x, "plate/S2.fcs" = e2$x))
  cn <- run_gating(d, truth_state())
  for (k in list(list("plate/S1.fcs", e1), list("plate/S2.fcs", e2))) {
    f <- k[[1]]; tr <- k[[2]]$truth
    expect_identical(count_of(cn, f, "all"), nrow(tr))
    for (p in names(pops_truth)) expect_identical(count_of(cn, f, p), sum(tr[[pops_truth[[p]]]]), info = paste(f, p))
    expect_identical(cn$parent_count[cn$file == f & cn$population == "CD4T"], sum(tr$T))
    expect_identical(cn$parent_count[cn$file == f & cn$population == "T"], sum(tr$live))
    expect_true(is.na(cn$parent_count[cn$file == f & cn$population == "all"]))
  }
  csv <- read_counts(file.path(d, "_gating")); expect_identical(csv$count, cn$count)
  expect_identical(names(csv), c("file", "population", "parent", "count", "parent_count", "pct_of_parent", "pct_of_live", "pct_of_total"))   # no batch column outside a study
})

test_that("counts.csv frequencies (% of parent / Live / all events) and frequencies.csv match the ground truth", {
  e1 <- make_events(20000, seed = 21); e2 <- make_events(6000, seed = 22, pops = c(A = .1, B = .6, C = .3)); u <- make_events(2000, seed = 23)
  d <- make_unmixed_dir(files = list("plate/S1.fcs" = e1$x, "plate/S2.fcs" = e2$x, "plate/U Unstained.fcs" = u$x))
  cn <- run_gating(d, truth_state()); out <- file.path(d, "_gating")
  pc <- function(f, p, col) cn[[col]][cn$file == f & cn$population == p]
  for (k in list(list("plate/S1.fcs", e1$truth), list("plate/S2.fcs", e2$truth))) { f <- k[[1]]; tr <- k[[2]]
    expect_equal(pc(f, "CD4T", "pct_of_parent"), 100 * sum(tr$CD4T) / sum(tr$T), tolerance = 1e-5, info = f)
    expect_equal(pc(f, "T", "pct_of_parent"), 100 * sum(tr$T) / sum(tr$live), tolerance = 1e-5, info = f)
    expect_equal(pc(f, "live", "pct_of_parent"), 100 * sum(tr$live) / sum(tr$singlets), tolerance = 1e-5, info = f)
    expect_equal(pc(f, "CD4T", "pct_of_live"), 100 * sum(tr$CD4T) / sum(tr$live), tolerance = 1e-5, info = f)
    expect_equal(pc(f, "live", "pct_of_live"), 100); expect_equal(pc(f, "all", "pct_of_total"), 100)
    expect_equal(pc(f, "DN", "pct_of_total"), 100 * sum(tr$DN) / nrow(tr), tolerance = 1e-5, info = f)
    expect_true(is.na(pc(f, "all", "pct_of_parent")))
  }
  # the populations were drawn with known proportions (A 30%, B 20%, C 50% of live; 10% dead; 10% debris; 5% doublets)
  expect_equal(pc("plate/S1.fcs", "CD4T", "pct_of_parent"), 60, tolerance = .05)        # A / (A + B)
  expect_equal(pc("plate/S1.fcs", "DN", "pct_of_live"), 50, tolerance = .05)
  expect_equal(pc("plate/S1.fcs", "cells", "pct_of_total"), 90, tolerance = .02)
  expect_equal(pc("plate/S2.fcs", "CD4T", "pct_of_parent"), 100 / 7, tolerance = .1)    # .1 / .7
  csv <- read_counts(out); expect_equal(csv$pct_of_live, cn$pct_of_live)
  fw <- read.csv(file.path(out, "frequencies.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  expect_identical(names(fw), c("file", "cells", "singlets", "live", "T", "CD4T", "DN"))
  expect_identical(fw$file, c("plate/S1.fcs", "plate/S2.fcs", "plate/U Unstained.fcs"))
  for (p in names(fw)[-1]) expect_equal(fw[[p]][1:2], c(pc("plate/S1.fcs", p, "pct_of_parent"), pc("plate/S2.fcs", p, "pct_of_parent")), info = p)
  expect_true(all(is.na(fw[3, c("T", "CD4T", "DN")]))); expect_false(is.na(fw$live[3]))   # unstained: scatter / live only
  wr <- attr(cn, "written"); expect_true(all(file.exists(wr))); expect_true(all(c("counts.csv", "frequencies.csv", "labels") %in% basename(wr)))
})

test_that("frequencies: a 0-event parent gives NA, not NaN / Inf; study files get the batch column; formula-like names are quoted", {
  e <- make_events(2000, seed = 24); st <- truth_state(); st$geom$g1 <- list(x0 = Inf, x1 = Inf, y0 = -Inf, y1 = Inf)   # T empty
  st$tree$population[st$tree$population == "DN"] <- "=HYPERLINK(1)"
  d <- make_unmixed_dir(files = list("p/=S.fcs" = e$x)); cn <- run_gating(d, st)
  expect_identical(cn$pct_of_parent[cn$population == "CD4T"], NA_real_); expect_identical(cn$pct_of_parent[cn$population == "T"], 0)
  fw <- read.csv(file.path(d, "_gating/frequencies.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  expect_true("'=HYPERLINK(1)" %in% names(fw)); expect_identical(fw$file, "p/=S.fcs")
  expect_false(any(grepl("^[=+@]", c(names(fw), unlist(fw[vapply(fw, is.character, TRUE)])))))
  expect_true("'=HYPERLINK(1)" %in% read_counts(file.path(d, "_gating"))$population)
  root <- tempfile("study_"); dir.create(root)
  b1 <- make_unmixed_dir(file.path(root, "B1_AutoSpectral"), files = list("p/S.fcs" = e$x))
  sd <- file.path(root, "study"); dir.create(sd); new_study(sd); add_batch(sd, b1); s <- study_samples(read_study(sd))
  run_gating(sd, truth_state(), out = file.path(sd, "_gating"), s = s)
  fs <- read.csv(file.path(sd, "_gating/frequencies.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  expect_identical(names(fs)[1:2], c("batch", "file")); expect_identical(fs$batch, "B1")
})

test_that("comp_summary: pairs edited (both directions = one pair) and the largest |k|", {
  K <- empty_comp(c("a", "b", "c")); expect_identical(comp_summary(K), list(pairs = 0L, max = 0)); expect_identical(comp_summary(NULL)$pairs, 0L)
  K["a", "b"] <- .02; K["b", "a"] <- -.01; expect_identical(comp_summary(K)$pairs, 1L)
  K["c", "a"] <- -.08; cs <- comp_summary(K); expect_identical(cs$pairs, 2L); expect_equal(cs$max, .08); expect_gt(cs$max, COMP_STRONG)
})

test_that("mfi.csv = median raw value per marker per population (>= 20 events); labels hold event indices", {
  e <- make_events(4000, seed = 3); d <- make_unmixed_dir(files = list("p/S.fcs" = e$x))
  run_gating(d, truth_state()); out <- file.path(d, "_gating")
  x <- read_raw(file.path(d, "p/S.fcs")); tr <- e$truth
  m <- read.csv(file.path(out, "mfi.csv"), stringsAsFactors = FALSE)
  expect_setequal(unique(m$population), c("live", "T", "CD4T", "DN"))   # all / cells / singlets have no MFI row
  for (p in c("live", "T", "CD4T", "DN")) for (mk in names(PANEL))
    expect_equal(m$median_raw[m$population == p & m$marker == mk], median(x[tr[[p]], PANEL[[mk]]]), info = paste(p, mk))
  lab <- readRDS(file.path(out, "labels", paste0(file_key("p/S.fcs"), ".rds"))); expect_match(file_key("p/S.fcs"), "^p_S_[0-9a-f]{8}$")
  expect_identical(names(lab), c("cells", "singlets", "live", "T", "CD4T", "DN"))
  expect_identical(lab$CD4T, which(tr$CD4T)); expect_identical(lab$live, which(tr$live))
  cf <- read.csv(file.path(out, "cofactors.csv")); expect_identical(cf$marker, names(PANEL)); expect_identical(cf$cofactor, c(1000L, 1000L, 1000L))
  gu <- read.csv(file.path(out, "gates_used.csv"), stringsAsFactors = FALSE)
  expect_identical(gu$geom[gu$population == "T"], "2.5;Inf;-Inf;Inf"); expect_false(any(gu$file_override)); expect_false(any(gu$batch_override))
})

test_that("populations under 20 events get no MFI row", {
  e <- make_events(4000, seed = 4, pops = c(A = .003, B = .5, C = .497)); d <- make_unmixed_dir(files = list("p/S.fcs" = e$x))
  run_gating(d, truth_state()); m <- read.csv(file.path(d, "_gating/mfi.csv"))
  expect_lt(sum(e$truth$CD4T), 20); expect_false("CD4T" %in% m$population)
})

test_that("unstained files get scatter / live gates only (no tree populations)", {
  e <- make_events(2000, seed = 5)
  d <- make_unmixed_dir(files = list("p/A Unstained.fcs" = e$x, "p/S.fcs" = e$x))
  cn <- run_gating(d, truth_state())
  expect_setequal(cn$population[cn$file == "p/A Unstained.fcs"], c("all", "cells", "singlets", "live"))
  expect_identical(count_of(cn, "p/A Unstained.fcs", "live"), sum(e$truth$live))
  gu <- read.csv(file.path(d, "_gating/gates_used.csv")); expect_false("p/A Unstained.fcs" %in% gu$file)
})

test_that("no gating tree / no live gate (no viability dye): scatter gates only", {
  e <- make_events(1500, seed = 6); d <- make_unmixed_dir(files = list("p/S.fcs" = e$x))
  st <- truth_state(); st$tree <- NULL; st$gates$live <- NULL
  cn <- run_gating(d, st)
  expect_identical(count_of(cn, "p/S.fcs", "live"), sum(e$truth$singlets))
  expect_false(file.exists(file.path(d, "_gating/gates_used.csv")))
})

test_that("post-unmixing compensation: corrected = raw + raw %*% K, applied before gating and MFI", {
  e <- make_events(4000, seed = 7); x <- e$x
  x[, "BV421-A"] <- x[, "BV421-A"] + 0.3 * x[, "BUV395-A"]          # 30% CD3 spill into CD4: CD3+CD4- cells look CD4+
  d <- make_unmixed_dir(files = list("p/S.fcs" = x)); st <- truth_state()
  cn0 <- run_gating(d, st)
  expect_identical(count_of(cn0, "p/S.fcs", "CD4T"), sum(e$truth$T))  # every T cell called CD4+
  st$comp["BUV395-A", "BV421-A"] <- -0.3
  cn1 <- run_gating(d, st)
  expect_identical(count_of(cn1, "p/S.fcs", "CD4T"), sum(e$truth$CD4T))
  st$comp_on <- FALSE; expect_null(comp_of(st))
  cn2 <- run_gating(d, st); expect_identical(cn2$count, cn0$count)    # switched off: as AutoSpectral left it
  # the formula itself
  K <- empty_comp(c("a", "b", "c")); K["a", "b"] <- .2; K["c", "a"] <- -.5
  m <- cbind(a = c(1, 2), b = c(10, 20), c = c(4, 0), z = c(7, 7))
  r <- apply_comp(m, K)
  expect_equal(r[, "a"], m[, "a"] - .5 * m[, "c"]); expect_equal(r[, "b"], m[, "b"] + .2 * m[, "a"]); expect_equal(r[, "z"], m[, "z"])
  expect_identical(apply_comp(m, empty_comp(c("a", "b"))), m)
})

test_that("write_comp: postcomp.csv with marker names, rows = from, columns = into", {
  d <- tempfile(); dir.create(file.path(d, "_gating"), recursive = TRUE)
  st <- list(panel = PANEL, comp = empty_comp(unname(PANEL))); st$comp["BUV395-A", "BV421-A"] <- -0.1
  write_comp(st, d); k <- read.csv(file.path(d, "_gating/postcomp.csv"), row.names = 1, check.names = FALSE)
  expect_identical(rownames(k), names(PANEL)); expect_identical(colnames(k), names(PANEL)); expect_equal(k["CD3", "CD4"], -0.1)
})

test_that("study: gate precedence study < batch < file, batch column, override flags", {
  root <- tempfile("study_"); dir.create(root)
  e <- make_events(2000, seed = 8)
  b1 <- make_unmixed_dir(file.path(root, "Run 1_AutoSpectral"), files = list("p/S1.fcs" = e$x, "p/S2.fcs" = e$x))
  b2 <- make_unmixed_dir(file.path(root, "Run-2_AutoSpectral"), files = list("p/S1.fcs" = e$x, "p/S2.fcs" = e$x))
  sd <- file.path(root, "study"); dir.create(sd); new_study(sd)
  expect_identical(add_batch(sd, b1), "Run_1"); expect_identical(add_batch(sd, b2), "Run-2")
  expect_error(add_batch(sd, b1), "already batch")
  b <- read_study(sd); s <- study_samples(b)
  expect_identical(s$rel, c("Run_1/p/S1.fcs", "Run_1/p/S2.fcs", "Run-2/p/S1.fcs", "Run-2/p/S2.fcs")); expect_identical(s$batch, rep(b$batch, each = 2))
  st <- truth_state()
  none <- list(x0 = Inf, x1 = Inf, y0 = -Inf, y1 = Inf)               # gate that holds nothing
  st$geom_batch <- list(`Run-2` = list(g1 = none))                     # batch 2: T empty
  st$geom_override <- list(`Run_1/p/S2.fcs` = list(g1 = none),         # one file of batch 1: T empty
                           `Run-2/p/S2.fcs` = list(g1 = truth_geom()$g1))   # file beats its batch: T back
  st$gate_batch <- list(Run_1 = list(live = list(x = c(-10, 99, 99, -10), y = c(0, 0, 8, 8), xvar = "LDBlue-A", yvar = "SSC-A")))   # batch 1 keeps dead cells
  out <- file.path(sd, "_gating"); cn <- run_gating(sd, st, out = out, s = s)
  tr <- e$truth
  expect_identical(count_of(cn, "Run_1/p/S1.fcs", "T"), sum(tr$singlets & tr$pop %in% c("A", "B")))   # study tree gate, batch live gate
  expect_identical(count_of(cn, "Run_1/p/S1.fcs", "live"), sum(tr$singlets))
  expect_identical(count_of(cn, "Run_1/p/S2.fcs", "T"), 0L)
  expect_identical(count_of(cn, "Run-2/p/S1.fcs", "T"), 0L)
  expect_identical(count_of(cn, "Run-2/p/S2.fcs", "T"), sum(tr$T))
  expect_identical(count_of(cn, "Run-2/p/S2.fcs", "live"), sum(tr$live))
  csv <- read_counts(out); expect_identical(names(csv)[1], "batch"); expect_identical(unique(csv$batch), c("Run_1", "Run-2"))
  gu <- read.csv(file.path(out, "gates_used.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  t1 <- gu[gu$population == "T", ]
  expect_identical(t1$batch_override, c(FALSE, FALSE, TRUE, TRUE)); expect_identical(t1$file_override, c(FALSE, TRUE, FALSE, TRUE))
  expect_identical(names(gu)[1], "batch")
})

test_that("promote_batch / prefix_rels / own_slot keep the study layering consistent", {
  st <- list(geom = list(g1 = "S"), geom_batch = list(B = list(g1 = "Bg")), gates = list(live = "S"), gate_batch = list(B = list(live = "Bl")))
  p <- promote_batch(st, "B", "g1", "live")
  expect_identical(geom_for(p, "X/f.fcs")$g1, "Bg"); expect_identical(gates_for(p, "X/f.fcs")$live, "Bl")
  expect_identical(geom_for(list(geom = list(g1 = 1)), NULL), list(g1 = 1))
  expect_null(batch_of("")); expect_null(batch_of(character()))
})

test_that("degenerate files: single event, Inf values, all debris", {
  e <- make_events(1000, seed = 9)
  one <- e$x[which(e$truth$CD4T)[1], , drop = FALSE]
  inf <- e$x; inf[6:10, "BV421-A"] <- Inf; inf[1:5, "BUV395-A"] <- -Inf
  deb <- make_events(300, seed = 9, debris = .999, doublet = 0)$x
  d <- make_unmixed_dir(files = list("p/one.fcs" = one, "p/inf.fcs" = inf, "p/debris.fcs" = deb))
  cn <- run_gating(d, truth_state())
  expect_identical(count_of(cn, "p/one.fcs", "CD4T"), 1L)
  xr <- read_raw(file.path(d, "p/inf.fcs")); expect_true(is.infinite(xr[6, "BV421-A"]))   # FCS kept the infinite values
  tr <- e$truth; i <- seq_len(nrow(tr))
  expect_identical(count_of(cn, "p/inf.fcs", "T"), sum(tr$T & !(i %in% 1:5)))           # CD3 = -Inf: not T
  expect_identical(count_of(cn, "p/inf.fcs", "CD4T"), sum(tr$CD4T & !(i %in% 1:5)) + sum(tr$T[6:10] & !tr$CD4T[6:10]))   # CD4 = Inf: CD4+
  expect_false(anyNA(cn$count))
  expect_identical(count_of(cn, "p/debris.fcs", "live"), 0L)
})

test_that("NaN events (flowCore cannot write them; AutoSpectral output can hold them) are never counted in a gate", {
  e <- make_events(2000, seed = 13); x <- e$x; x[1:5, "BUV395-A"] <- NaN; x[11:15, "FSC-A"] <- NaN; x[21:25, "LDBlue-A"] <- NA
  st <- truth_state(); sc <- scatter_steps(x, st$gates, st$cof); tr <- e$truth; i <- seq_len(nrow(tr))
  expect_false(anyNA(unlist(sc)))
  expect_identical(sum(sc$cells), sum(tr$cells & !(i %in% 11:15)))
  expect_identical(sum(sc$live), sum(tr$live & !(i %in% c(11:15, 21:25))))
  M <- gate_tree(x[sc$live, ], st$tree, st$geom, st)
  # rectangles / quadrants give NA (not FALSE) for NaN events; run_gating tolerates this because v[idx[NA]] <- TRUE is a no-op
  expect_true(anyNA(M[, "T"]))
  expect_identical(sum(M[, "T"], na.rm = TRUE), sum(tr$T & !(i %in% c(1:5, 11:15, 21:25))))
})

test_that("an empty FCS file (0 events) is gated without error", {
  e <- make_events(500, seed = 10)
  d <- make_unmixed_dir(files = list("p/S.fcs" = e$x)); write_fcs_min(e$x[0, , drop = FALSE], file.path(d, "p/empty.fcs"))
  expect_identical(fcs_events(file.path(d, "p/empty.fcs")), 0)
  r <- tryCatch(run_gating(d, truth_state()), error = function(err) err)
  expect_false(inherits(r, "error"), info = if (inherits(r, "error")) conditionMessage(r))
  if (!inherits(r, "error")) { expect_identical(count_of(r, "p/empty.fcs", "all"), 0L); expect_identical(count_of(r, "p/empty.fcs", "CD4T"), 0L) }
  s <- list_samples(d)
  expect_no_warning(M <- merge_sample(s, cap = 100))
  expect_identical(nrow(M), 100L)
  expect_true(all(M[, ".file"] == match("p/S.fcs", s$rel)))
})

test_that("NaN values written to the FCS file are gated like missing events (run_gating end to end)", {
  e <- make_events(1500, seed = 14); x <- e$x; x[1:5, "BUV395-A"] <- NaN; x[11:15, "FSC-A"] <- NaN
  d <- make_unmixed_dir(); write_fcs_min(x, file.path(d, "p/nan.fcs"))
  cn <- run_gating(d, truth_state()); tr <- e$truth; i <- seq_len(nrow(tr))
  expect_identical(count_of(cn, "p/nan.fcs", "cells"), sum(tr$cells & !(i %in% 11:15)))
  expect_identical(count_of(cn, "p/nan.fcs", "T"), sum(tr$T & !(i %in% c(1:5, 11:15))))
  m <- read.csv(file.path(d, "_gating/mfi.csv"))
  # the MFI of a population holding a NaN event is NA (median without na.rm): live CD3 here
  expect_true(is.na(m$median_raw[m$population == "live" & m$marker == "CD3"]) || !any(tr$live[1:5]))
})

test_that("a file lacking a panel marker stops run_gating with a message naming the file and the marker", {
  e <- make_events(500, seed = 11)
  d <- make_unmixed_dir(files = list("p/S.fcs" = e$x, "p/noCD4.fcs" = e$x[, colnames(e$x) != "BV421-A"]))
  expect_error(run_gating(d, truth_state()), "p/noCD4.fcs has no channel for CD4 (BV421-A)", fixed = TRUE)
})

test_that("merge_sample / save_merged / load_merged: concatenated sample with per-file share and float32 round trip", {
  a <- make_events(3000, seed = 1)$x; b <- make_events(500, seed = 2)$x
  d <- make_unmixed_dir(files = list("p/a.fcs" = a, "p/b.fcs" = b)); s <- list_samples(d)
  M <- merge_sample(s, cap = 1000)
  expect_identical(as.vector(table(M[, ".file"])), c(500L, 500L)); expect_identical(attr(M, "total"), 3500)
  M2 <- merge_sample(s, cap = 1e5); expect_identical(nrow(M2), 3500L)      # everything when it fits
  f <- tempfile(fileext = ".rds"); save_merged(M, f); L <- load_merged(f)
  expect_equal(unclass(L)[, 1:7], unclass(M)[, 1:7], tolerance = 1e-6, ignore_attr = TRUE)
  expect_identical(attr(L, "files"), attr(M, "files")); expect_identical(attr(L, "stamp"), attr(M, "stamp"))
  writeLines("x", f); expect_null(load_merged(f))
})

test_that("auto suggestions + run_gating recover the truth within a few percent (whole automatic pipeline)", {
  e <- make_events(20000, seed = 12, cell_log_fsc = 5.85, cell_sd = .2); d <- make_unmixed_dir(files = list("p/S.fcs" = e$x))
  x <- read_raw(file.path(d, "p/S.fcs")); st <- truth_state()
  gs <- list(debris = suggest_debris(x)); cells <- in_gate(x, gs$debris, st$cof)
  gs$singlet <- suggest_singlet(x, cells); sing <- cells & in_gate(x, gs$singlet, st$cof)
  gs$live <- suggest_live(x, sing, st$cof, "LDBlue-A", "SSC-A"); st$gates <- gs
  q <- suggest_quad(axis_val(x[sing, ], "CD3", st), axis_val(x[sing, ], "CD4", st)); st$geom$g3 <- q
  st$geom$g1 <- list(x0 = q$cx, x1 = Inf, y0 = -Inf, y1 = Inf); st$geom$g2 <- list(x0 = -Inf, x1 = Inf, y0 = q$cy, y1 = Inf)
  cn <- run_gating(d, st)
  for (p in c("live", "T", "CD4T", "DN"))
    expect_lt(abs(count_of(cn, "p/S.fcs", p) / sum(e$truth[[p]]) - 1), .05, label = p)   # loose: see the dead_cut bug
})
