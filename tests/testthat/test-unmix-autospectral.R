# Unmixing with AutoSpectral on a synthetic Aurora experiment (64 detectors, known dye abundances), then the Gate tab
# and the Compare tab on its output. Skipped without AutoSpectral (install: see tests/README in the report / workflow).

DYES <- c("BUV395", "BV421", "PE")

make_raw_experiment <- function(n = 4000, seed = 1) {
  set.seed(seed); lib <- library_spectra(); S <- lib[DYES, AURORA_DETECTORS]
  af <- lib["BV510", AURORA_DETECTORS] * .3 + lib["BUV496", AURORA_DETECTORS] * .7; af <- af / max(af)   # a broad "autofluorescence"
  ex <- tempfile("exp_"); truth <- list()
  one <- function(f, stained, seed) {
    set.seed(seed)
    A <- if (stained) cbind(BUV395 = ifelse(runif(n) < .4, rlnorm(n, log(2e4), .3), 0), BV421 = ifelse(runif(n) < .5, rlnorm(n, log(1e4), .3), 0),
                            PE = ifelse(runif(n) < .3, rlnorm(n, log(5e4), .3), 0)) else matrix(0, n, 3, dimnames = list(NULL, DYES))
    afa <- rlnorm(n, log(2000), .2)
    raw <- A %*% S + outer(afa, af) + matrix(rnorm(n * 64, 0, 30), n)
    sc <- cbind(Time = seq_len(n) / 10, `FSC-A` = 10^rnorm(n, 6.1, .05), `SSC-A` = 10^rnorm(n, 5.5, .1))
    sc <- cbind(sc, `FSC-H` = sc[, "FSC-A"] * .8, `SSC-H` = sc[, "SSC-A"] * .8)
    write_fcs(cbind(sc, raw), file.path(ex, "Raw", f)); truth[[f]] <<- A
  }
  one("Plate/A1 Unstained_2026_01_01_10_00_00.fcs", FALSE, seed + 1)
  one("Plate/A2 FULL_2026_01_01_10_05_00.fcs", TRUE, seed + 2)
  one("Plate/A2 FULL_2026_01_01_09_00_00.fcs", TRUE, seed + 3)     # earlier recording of A2: skipped
  list(dir = normalizePath(ex), truth = truth)
}

test_that("library_spectra are peak-normalised and include the test dyes", {
  skip_if_not_installed("AutoSpectral")
  lib <- library_spectra(); expect_true(all(DYES %in% rownames(lib))); expect_equal(unname(apply(lib, 1, max)), rep(1, nrow(lib)))
  expect_identical(colnames(lib), AURORA_DETECTORS)
})

test_that("run_unmix (generic library spectra, OLS + 1 AF) recovers the dye abundances; Gate tab reads the output", {
  skip_if_not_installed("AutoSpectral"); skip_if_not_installed("AutoSpectralRcpp")
  ex <- make_raw_experiment(); out <- file.path(tempdir(), paste0(basename(ex$dir), "_AutoSpectral"))
  sc <- scan_experiment(ex$dir)
  expect_identical(sort(sc$role), c("earlier recording (skipped)", "sample", "unstained"))
  u <- sc$path[sc$role == "unstained"]
  ok <- suppressMessages(run_unmix(ex$dir, out, "library", unstained = u, panel = DYES, method = "OLS"))
  expect_true(all(ok)); expect_length(ok, 2)
  qc <- file.path(out, "_AutoSpectral_QC")
  for (f in c("fluorophore_spectra_used.csv", "af_spectra_used.csv", "files_processed.csv", "run_settings.txt", "af_gates.rds")) expect_true(file.exists(file.path(qc, f)), info = f)
  fp <- read.csv(file.path(qc, "files_processed.csv")); expect_false(any(grepl("09_00_00", fp$rel)))
  outs <- list.files(out, "\\.fcs$", recursive = TRUE); outs <- outs[!grepl("^_", outs)]
  expect_length(outs, 2); expect_true(all(grepl("^Plate/", outs)))                       # same layout as Raw/
  st <- outs[grepl("A2 FULL", outs)]; x <- read_raw(file.path(out, st))
  A <- ex$truth[["Plate/A2 FULL_2026_01_01_10_05_00.fcs"]]
  for (d in DYES) {
    col <- grep(paste0("^", d, "-A$"), colnames(x), value = TRUE); expect_length(col, 1)
    expect_gt(cor(x[, col], A[, d]), .99, label = d)
  }
  kw <- flowCore::keyword(flowCore::read.FCS(file.path(out, st), which.lines = 1, truncate_max_range = FALSE))
  expect_false("$SPILLOVER" %in% names(kw))                                               # raw spillover stripped
  # Tab 2 on the output: listed as samples (earlier recording already gone), panel from $PnS
  s <- list_samples(out); expect_setequal(basename(s$rel), basename(outs)); expect_identical(sum(s$unstained), 1L)
})

test_that("compare_unmixings: same events in both folders, positivity from the unstained", {
  skip_if_not_installed("AutoSpectral"); skip_if_not_installed("ggplot2")
  set.seed(1); n <- 6000; sf <- tempfile("sf_"); as <- tempfile("as_")
  mk <- function(stained) { x <- cbind(`FSC-A` = 10^rnorm(n, 6.1, .05), `SSC-A` = 10^rnorm(n, 5.5, .1), `BV421-A` = rnorm(n, 0, 300), `PE-A` = rnorm(n, 0, 300))
    if (stained) x[1:2000, "BV421-A"] <- x[1:2000, "BV421-A"] + 2e4; x }
  for (f in c("P/U Unstained.fcs", "P/S1.fcs")) { x <- mk(!grepl("Unstained", f)); write_fcs(x, file.path(sf, f))
    y <- x; y[, "PE-A"] <- y[, "PE-A"] * 0.5; write_fcs(y, file.path(as, sub("[.]fcs$", " AutoSpectral.fcs", f))) }
  res <- compare_unmixings(sf, as, n = 5000)
  expect_setequal(res$channels, c("BV421-A", "PE-A"))
  s <- res$summary; expect_equal(s$spread_ratio[s$channel == "PE-A"], .5, tolerance = .05)
  expect_equal(s$r[s$channel == "BV421-A"], 1, tolerance = 1e-6)
  pf <- res$per_file[res$per_file$file == "P/S1.fcs" & res$per_file$channel == "BV421-A", ]
  expect_equal(pf$pos_sf, 100 * 2000 / 6000, tolerance = 2)            # % of the cells sampled
  expect_true(all(file.exists(file.path(res$out_dir, c("summary.csv", "per_file.csv", "comparison.rds")))))
  expect_error(compare_unmixings(sf, tempfile()), "No files matched")
  skip_if_not_installed("ragg")
  figs <- save_comparison_figures(res); expect_true(all(file.exists(figs)))
})
