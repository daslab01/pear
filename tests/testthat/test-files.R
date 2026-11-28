# File discovery and classification: unstained / US / Beads / Water, duplicate recordings, odd names, panels.

small <- function(n = 50, seed = 1) make_events(n, seed = seed)$x

test_that("earlier_recording keeps only the last recording of a well (same folder + name)", {
  rr <- c("P/w/A4 CD3 FULL_2026_10_16_20_34_45 AutoSpectral.fcs", "P/w/A4 CD3 FULL_2026_10_16_20_58_38 AutoSpectral.fcs",
          "P/w/A5_2026_10_16_20_50_23 AutoSpectral.fcs", "P/x/A4 CD3 FULL_2026_10_16_19_00_00 AutoSpectral.fcs", "P/Tube_001.fcs",
          "P/Tube_001.fcs")                                               # no time stamp: never "earlier"
  expect_identical(earlier_recording(rr), c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE))
  raw <- c("Raw/A1_2026_01_01_10_00_00.fcs", "Raw/A1_2026_01_01_09_59_59.FCS", "Raw/A1_2026_01_02_00_00_00.fcs")
  expect_identical(earlier_recording(raw), c(TRUE, TRUE, FALSE))       # upper-case .FCS too
  expect_identical(earlier_recording(character()), logical())
})

test_that("earlier_recording is the same function in gate_engine.R and unmix_engine.R", {
  pick <- function(f) { for (e in parse(app_file(f), keep.source = FALSE))
    if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("earlier_recording"))) return(e[[3]]) }
  expect_identical(pick("gate_engine.R"), pick("unmix_engine.R"))
})

test_that("list_samples: unstained by name only, Beads / Water / cell controls and QC folders skipped, latest recording kept", {
  d <- make_unmixed_dir(files = setNames(rep(list(small()), 11), c(
    "plate/A1 Unstained_2026_01_01_10_00_00 AutoSpectral.fcs", "plate/A2 US stim_2026_01_01_10_01_00 AutoSpectral.fcs",
    "plate/A3 FULL_2026_01_01_10_02_00 AutoSpectral.fcs", "plate/A3 FULL_2026_01_01_11_02_00 AutoSpectral.fcs",
    "plate/A4 FMO CD4_2026_01_01_10_03_00 AutoSpectral.fcs", "plate/Beads_2026_01_01_10_04_00 AutoSpectral.fcs",
    "plate/Water.fcs", "plate/LD cell control.fcs", "_gating/sub/x.fcs", "controls_used/y.fcs", "top_level.fcs")))
  s <- list_samples(d)
  expect_setequal(s$rel, c("plate/A1 Unstained_2026_01_01_10_00_00 AutoSpectral.fcs", "plate/A2 US stim_2026_01_01_10_01_00 AutoSpectral.fcs",
                           "plate/A3 FULL_2026_01_01_11_02_00 AutoSpectral.fcs", "plate/A4 FMO CD4_2026_01_01_10_03_00 AutoSpectral.fcs"))
  expect_identical(s$unstained[grepl("Unstained", s$rel)], TRUE)
  expect_false(any(s$unstained[grepl("US stim", s$rel)]))              # "US" = unstimulated, a stained well
  expect_identical(merge_set(s)$rel, c("plate/A2 US stim_2026_01_01_10_01_00 AutoSpectral.fcs", "plate/A3 FULL_2026_01_01_11_02_00 AutoSpectral.fcs"))
  expect_true(all(is.na(s$batch)))
})

test_that("list_samples: SpectroFlo folders (no _AutoSpectral_QC) include top-level files; .FCS upper case found", {
  d <- tempfile("sf_"); write_fcs(small(), file.path(d, "a.fcs")); write_fcs(small(), file.path(d, "B UNSTAINED.FCS"))
  s <- list_samples(normalizePath(d)); expect_setequal(s$rel, c("a.fcs", "B UNSTAINED.FCS")); expect_identical(sum(s$unstained), 1L)
})

test_that("list_samples: Beads / Water exclusion ignores case", {
  d <- tempfile("sf_"); for (f in c("beads.fcs", "WATER.fcs", "Beads.fcs", "sample.fcs")) write_fcs(small(), file.path(d, f))
  s <- list_samples(normalizePath(d))
  expect_identical(s$rel, "sample.fcs")
})

test_that("list_samples: an experiment folder whose *path* contains '_gating' keeps its files", {
  root <- file.path(tempfile("proj_"), "my_gating_runs")
  d <- make_unmixed_dir(file.path(root, "exp1_AutoSpectral"), files = list("plate/s1.fcs" = small()))
  expect_identical(list_samples(d)$rel, "plate/s1.fcs")   # the filter looks at the path inside d only
})

test_that("list_samples with a trailing slash still gives correct relative paths", {
  d <- make_unmixed_dir(files = list("plate/s1.fcs" = small()))
  expect_identical(list_samples(paste0(d, "/"))$rel, "plate/s1.fcs")
})

test_that("file names with spaces, quotes and unicode are read, gated and written", {
  nm <- c("plate/Unstained café ü.fcs", "plate/it's \"quoted\" (1)+[2].fcs", "plate/CD3 BUV395 – µ.fcs")
  e <- make_events(800, seed = 9)
  d <- make_unmixed_dir(files = setNames(rep(list(e$x), 3), nm))
  s <- list_samples(d); expect_setequal(s$rel, nm)
  expect_identical(s$unstained, grepl("Unstained", s$rel))             # unicode in the name
  for (p in s$path) expect_identical(fcs_events(p), 800)
  cn <- run_gating(d, truth_state(), s = s)
  expect_setequal(unique(cn$file), nm)
  expect_true(all(file.exists(file.path(d, "_gating/labels", paste0(file_key(nm), ".rds")))))
  x <- read_counts(file.path(d, "_gating")); expect_setequal(unique(x$file), nm)   # round-trips through CSV
})

test_that("fcs_events reads $TOT from the header; matches the data", {
  e <- make_events(1234); f <- write_fcs(e$x, tempfile(fileext = ".fcs"))
  expect_identical(fcs_events(f), 1234)
  expect_identical(nrow(read_raw(f)), 1234L)
})

test_that("file_events drops off-scale scatter and FSC-A <= 0, and caps the count", {
  x <- small(200); x[1, "FSC-A"] <- SAT + 1; x[2, "SSC-A"] <- SAT; x[3, "FSC-A"] <- 0; x[4, "FSC-A"] <- -5
  f <- write_fcs(x, tempfile(fileext = ".fcs"))
  expect_identical(nrow(file_events(f)), 196L)
  expect_identical(nrow(file_events(f, n = 10)), 10L)
  expect_identical(colnames(file_events(f, cols = c("FSC-A", "SSC-A", "nope"))), c("FSC-A", "SSC-A"))
})

test_that("file_sub caches per file; names that differ only by space vs underscore get their own cache", {
  a <- make_events(300, seed = 1)$x; b <- make_events(300, seed = 2)$x
  d <- make_unmixed_dir(files = list("plate/A 1.fcs" = a, "plate/A_1.fcs" = b)); dir.create(file.path(d, "_gating"))   # load_dir makes it
  sa <- file_sub(d, "plate/A 1.fcs"); sb <- file_sub(d, "plate/A_1.fcs")
  expect_false(identical(sort(sb[, "FSC-A"]), sort(sa[, "FSC-A"])))
  expect_equal(sort(sb[, "FSC-A"]), sort(read_raw(file.path(d, "plate/A_1.fcs"))[, "FSC-A"]), tolerance = 1e-6)
  expect_identical(length(list.files(file.path(d, "_gating/sub"))), 2L)
  expect_identical(file_sub(d, "plate/A 1.fcs"), sa)                    # second call: from the cache
  saveRDS("old", file.path(d, "_gating/sub", paste0(file_key("plate/A 1.fcs"), ".rds")))   # unreadable / older cache: rebuilt
  expect_true(is.matrix(file_sub(d, "plate/A 1.fcs")))
})

test_that("find_unstained: same folder, else a parent folder, else any", {
  s <- data.frame(path = c("/e/p1/U1.fcs", "/e/U0.fcs", "/e/p2/s.fcs", "/e/p1/s.fcs"), unstained = c(TRUE, TRUE, FALSE, FALSE))
  expect_identical(find_unstained("/e/p1/s.fcs", s, "/e"), "/e/p1/U1.fcs")
  expect_identical(find_unstained("/e/p2/s.fcs", s, "/e"), "/e/U0.fcs")
  expect_identical(find_unstained("/e/p3/q/s.fcs", s, "/e"), "/e/U0.fcs")
})

test_that("read_panel: from fcs_control_file.csv; LD is renamed Viability; viability rows without a marker", {
  d <- make_unmixed_dir(files = list("p/s.fcs" = small()), viability_marker = "LD")
  expect_identical(read_panel(d), c(CD3 = "BUV395-A", CD4 = "BV421-A", Viability = "LDBlue-A"))
  write.csv(data.frame(fluorophore = c("BUV395", "BV421", "LDBlue", "AF"), marker = c("CD3", "CD4", NA, ""),
                       is.viability = c(FALSE, FALSE, TRUE, FALSE)), file.path(d, "_AutoSpectral_QC/fcs_control_file.csv"), row.names = FALSE)
  expect_identical(read_panel(d), c(CD3 = "BUV395-A", CD4 = "BV421-A", Viability = "LDBlue-A"))
})

test_that("label_viability: by marker name or by dye; leaves panels with Viability or none alone", {
  expect_identical(names(label_viability(c(CD3 = "BUV395-A", `L/D` = "Zombie NIR-A"))), c("CD3", "Viability"))
  expect_identical(names(label_viability(c(CD3 = "BUV395-A", Dead = "x-A"))), c("CD3", "Viability"))
  expect_identical(names(label_viability(c(CD3 = "BUV395-A", X = "7-AAD-A"))), c("CD3", "Viability"))
  expect_identical(label_viability(c(CD3 = "BUV395-A")), c(CD3 = "BUV395-A"))
  expect_identical(label_viability(character()), character())
})

test_that("fcs_panel (SpectroFlo-unmixed FCS): marker names from $PnS; scatter and unlabelled channels left out", {
  f <- write_fcs(small(), tempfile(fileext = ".fcs"), desc = c(`BUV395-A` = "CD3", `BV421-A` = " CD4 ", `LDBlue-A` = "LIVE DEAD"))
  expect_identical(fcs_panel(f), c(CD3 = "BUV395-A", CD4 = "BV421-A", Viability = "LDBlue-A"))
  g <- write_fcs(small(), tempfile(fileext = ".fcs"))
  expect_error(fcs_panel(g), "No marker names")
  expect_error(fcs_panel(NA), "No sample FCS")
})

test_that("scan_experiment (unmix): Reference Group = controls, Unstained only by name, earlier recordings skipped", {
  ex <- tempfile("exp_"); r <- file.path(ex, "Raw")
  for (f in c("Reference Group/CD3 BUV395 (Cells).fcs", "Plate/A1 Unstained_2026_01_01_10_00_00.fcs", "Plate/A2 US_2026_01_01_10_00_00.fcs",
              "Plate/A3_2026_01_01_10_00_00.fcs", "Plate/A3_2026_01_01_12_00_00.fcs", "Plate/Beads.fcs"))
    write_fcs(small(30), file.path(r, f))
  dir.create(file.path(ex, "Unmixed")); write_fcs(small(30), file.path(ex, "Unmixed/Plate/A3_2026_01_01_12_00_00.fcs"))
  sc <- scan_experiment(ex)
  role <- setNames(sc$role, sc$rel)
  expect_identical(nrow(sc), 6L)                                       # Unmixed/ never scanned
  expect_identical(role[["Reference Group/CD3 BUV395 (Cells).fcs"]], "control")
  expect_identical(role[["Plate/A1 Unstained_2026_01_01_10_00_00.fcs"]], "unstained")
  expect_identical(role[["Plate/A2 US_2026_01_01_10_00_00.fcs"]], "sample")
  expect_identical(role[["Plate/A3_2026_01_01_10_00_00.fcs"]], "earlier recording (skipped)")
  expect_identical(role[["Plate/A3_2026_01_01_12_00_00.fcs"]], "sample")
  expect_identical(role[["Plate/Beads.fcs"]], "sample")                 # unmixing keeps Beads; only gating skips them
  expect_true(all(sc$events == 30L))
  expect_error(scan_experiment(tempfile()), "No .fcs files")
})

test_that("experiment_root steps up from Raw/ or Unmixed/ (or a folder inside them)", {
  ex <- normalizePath(tempfile("exp_"), mustWork = FALSE); dir.create(file.path(ex, "Raw/Plate"), recursive = TRUE); dir.create(file.path(ex, "Unmixed"))
  expect_identical(experiment_root(ex), ex); expect_identical(experiment_root(paste0(ex, "/")), ex)
  expect_identical(experiment_root(file.path(ex, "Raw")), ex); expect_identical(experiment_root(file.path(ex, "Raw/Plate")), ex)
  expect_identical(experiment_root(file.path(ex, "Unmixed")), ex)
  other <- tempfile(); dir.create(other); expect_identical(experiment_root(other), other)
})

test_that("unmixed_twin finds the SpectroFlo Unmixed file for a Raw file", {
  ex <- normalizePath(tempfile("exp_"), mustWork = FALSE)
  rp <- write_fcs(small(20), file.path(ex, "Raw/P (1)+/A1.fcs")); up <- write_fcs(small(20), file.path(ex, "Unmixed/P (1)+/A1.fcs"))
  expect_identical(normalizePath(unmixed_twin(ex, rp)), normalizePath(up))
  expect_true(is.na(unmixed_twin(tempfile(), rp)))
})

test_that("match_unmixed_files pairs SpectroFlo and AutoSpectral files and skips _ folders", {
  sf <- tempfile("sf_"); as <- tempfile("as_")
  for (f in c("P/A1.fcs", "P/A2 Unstained.fcs", "P/A3.fcs")) write_fcs(small(20), file.path(sf, f))
  for (f in c("P/A1 AutoSpectral.fcs", "P/A2 Unstained OLS.fcs", "_AutoSpectral_QC/P/A3 AutoSpectral.fcs")) write_fcs(small(20), file.path(as, f))
  m <- match_unmixed_files(sf, as)
  expect_identical(m$rel, c("P/A1.fcs", "P/A2 Unstained.fcs")); expect_identical(m$unstained, c(FALSE, TRUE)); expect_identical(m$group, c("P", "P"))
})

test_that("saved_af_gates / pick_id / get_pref round trip", {
  out <- tempfile(); dir.create(file.path(out, "_AutoSpectral_QC"), recursive = TRUE)
  expect_identical(saved_af_gates(out), list()); expect_identical(saved_af_gates(""), list())
  g <- list(`/x/U.fcs` = list(x = 1:3, y = 3:1)); saveRDS(g, file.path(out, "_AutoSpectral_QC/af_gates.rds"))
  expect_identical(saved_af_gates(out), g)
  writeLines("junk", file.path(out, "_AutoSpectral_QC/af_gates.rds")); expect_identical(saved_af_gates(out), list())
  expect_identical(pick_id("PE-Cy5.5 (x)"), "xp_PE_Cy5_5__x_")
  unlink(PREFS); expect_no_warning(expect_identical(get_pref("k_test", "none"), "none"))   # no prefs.rds yet: no warning
  expect_no_warning(set_pref("k_test", 42)); expect_identical(get_pref("k_test"), 42); expect_identical(get_pref("nope", "dflt"), "dflt")
})
