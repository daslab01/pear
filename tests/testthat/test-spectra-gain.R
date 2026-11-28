# SpectroFlo library XML, dye names, gain-profile fitting / saving / rescaling, spectra conversion.

# one reference-control export (64 detector values)
write_xml_control <- function(dir, id, fluor, marker, v, type = "Customer", url = "C:\\x\\ctrl_20260101_101500.fcs", root = "SpilloverColumn") {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  vals <- paste0("<d:double>", v, "</d:double>", collapse = "")
  txt <- sprintf('<?xml version="1.0"?><%s xmlns:d="urn:x" xmlns:i="http://www.w3.org/2001/XMLSchema-instance">
    <_Createby>tester</_Createby><MaxAreaMagnitude>12345</MaxAreaMagnitude>
    <_RefControlDesc><Label> %s </Label><Fluorochrome>%s</Fluorochrome><_Url>%s</_Url><_SetupControlType>%s</_SetupControlType></_RefControlDesc>
    <_SpilloverVectorArea>%s</_SpilloverVectorArea></%s>', root, marker, fluor, url, type, vals, root)
  writeLines(txt, file.path(dir, paste0(id, ".xml")))
}
peak_at <- function(k, w = 3) { v <- exp(-((seq_along(AURORA_DETECTORS) - k) / w)^2); v / max(v) }

test_that("dye_key normalises dye names and synonyms", {
  expect_identical(unname(dye_key(c("BV785", "BV 786", "SB550", "L/D blue", "AF647", "AF", "PE-Cy5.5", "pe dazzle 594"))),
                   c("BV786", "BV786", "SPARKBLUE550", "LIVEDEADBLUE", "ALEXAFLUOR647", "AF", "PECY55", "PEDAZZLE594"))
})

test_that("read_spectroflo_xml: metadata, 64-detector check, unstained beads and non-control XML dropped", {
  d <- tempfile("xml_")
  write_xml_control(d, "c1", "BV421", "CD4", peak_at(20), url = "C:\\a\\CD4 BV421_20260102_101500.fcs")
  write_xml_control(d, "c2", "BV421", "CD4", peak_at(21), type = "FLBeads", url = "C:\\a\\b_20260301_090000.fcs")
  write_xml_control(d, "c3", "BUV395", "CD3", peak_at(3))
  write_xml_control(d, "u1", "None", "", peak_at(10), type = "UnstainedBeads")
  write_xml_control(d, "bad", "FITC", "X", peak_at(33)[1:48])           # 48 detectors (3-laser): skipped with a warning
  write_xml_control(d, "other", "FITC", "X", peak_at(33), root = "SomethingElse")
  expect_warning(lib <- read_spectroflo_xml(d), "48 detectors")
  expect_identical(sort(rownames(lib$spectra)), c("c1", "c2", "c3"))
  expect_identical(lib$meta["c1", "marker"], "CD4"); expect_identical(lib$meta["c2", "type"], "Beads"); expect_identical(lib$meta["c1", "type"], "Cells")
  expect_identical(lib$meta["c1", "recorded"], "2026-01-02 10:15"); expect_identical(lib$meta["c1", "scaled_to"], "V4-A")
  expect_identical(colnames(lib$spectra), AURORA_DETECTORS)
  # candidates: same marker first, then cells over beads, then most recent
  expect_identical(xml_candidates(lib, "BV421", "CD4"), c("c1", "c2"))
  expect_identical(xml_candidates(lib, "bv-421"), c("c1", "c2"))
  expect_identical(xml_candidates(lib, "PE"), character())
  expect_identical(pick_xml_controls(lib, c("BV421", "BUV395", "PE")), c(BV421 = "c1", BUV395 = "c3", PE = NA_character_))
  expect_match(xml_label(lib, "c1"), "CD4 BV421 \\| Cells \\| 2026-01-02")
  expect_error(read_spectroflo_xml(tempfile()), "No .XML files")
})

test_that("read_spectroflo_xml on a folder with only non-control XML fails with a clear message", {
  d <- tempfile("xml_"); write_xml_control(d, "other", "FITC", "X", peak_at(33), root = "SomethingElse")
  expect_error(read_spectroflo_xml(d), "None of the 1 .XML files .* SpectroFlo reference-control export")
})

test_that("xml_spectra applies the gain profile per detector and peak-normalises", {
  lib <- list(spectra = rbind(a = peak_at(10), b = peak_at(40)), meta = NULL); colnames(lib$spectra) <- AURORA_DETECTORS
  g <- setNames(rep(1, 64), AURORA_DETECTORS); g["UV12-A"] <- 3
  sp <- xml_spectra(lib, c(BV1 = "a", BV2 = "b", none = NA), g)
  expect_identical(rownames(sp), c("BV1", "BV2")); expect_equal(apply(sp, 1, max), c(BV1 = 1, BV2 = 1))
  expect_equal(unname(sp["BV1", "UV12-A"] / sp["BV1", "UV11-A"]), 3 * peak_at(10)[12] / peak_at(10)[11])
  expect_equal(unname(xml_spectra(lib, c(BV1 = "a"))), unname(lib$spectra["a", , drop = FALSE]))
})

test_that("fit_gain_profile recovers per-detector factors (up to scale) and improves cosine", {
  set.seed(1); f <- paste0("D", 1:8)
  xml <- t(sapply(seq(4, 60, length.out = 8), function(k) peak_at(k, 6) + .05)); dimnames(xml) <- list(f, AURORA_DETECTORS)
  true <- setNames(exp(rnorm(64, 0, .5)), AURORA_DETECTORS)
  target <- sweep(xml, 2, true, "*") * runif(8, .5, 2)                   # + a scale per dye
  gp <- fit_gain_profile(target, xml)
  r <- gp$gain / true; expect_lt(sd(log(r)), 1e-8)
  expect_equal(median(gp$gain), median(true / exp(median(log(true)))), tolerance = 1e-6)
  expect_true(all(gp$cosine_after > .9999)); expect_lt(gp$resid_sd, 1e-8); expect_length(gp$missing, 0)
  expect_error(fit_gain_profile(target[1:2, ], xml[1:2, ]), "at least 3")
})

test_that("fit_gain_profile fills detectors no dye reaches from the nearest fitted detector on the same laser", {
  f <- paste0("D", 1:4); xml <- t(sapply(c(5, 8, 11, 14), function(k) peak_at(k, 1.5))); dimnames(xml) <- list(f, AURORA_DETECTORS)
  gp <- fit_gain_profile(xml * 2, xml, min_frac = .02)
  expect_true(length(gp$missing) > 0); expect_false(anyNA(gp$gain))
  expect_true(all(gp$gain[grepl("^R", names(gp$gain))] == 1))          # no red-laser detector fitted -> 1
})

test_that("save_gain_profile / load_gain_profile round trip, rescaled when detector gains changed", {
  gp <- list(gain = setNames(seq(.5, 2, length.out = 64), AURORA_DETECTORS), source = "test", n_cells = 10, resid_sd = 0)
  gains <- setNames(rep(500, 64), AURORA_DETECTORS); f <- file.path(tempfile(), "p.csv")
  save_gain_profile(gp, f, "My setting", gains)
  expect_match(readLines(f, 2)[2], "user setting: My setting")
  expect_equal(load_gain_profile(f), gp$gain)
  expect_equal(load_gain_profile(f, gains), gp$gain)                    # same gains: unchanged
  g2 <- gains; g2["UV1-A"] <- 1000; g2["R8-A"] <- NA
  expect_message(l <- load_gain_profile(f, g2), "1 detector")
  expect_equal(l[["UV1-A"]], 2 * gp$gain[["UV1-A"]]); expect_equal(l[["R8-A"]], gp$gain[["R8-A"]])
  f2 <- file.path(tempfile(), "p.csv"); save_gain_profile(gp, f2); expect_equal(load_gain_profile(f2, g2), gp$gain)   # no gains stored
  expect_null(as_gain(NULL)); expect_null(as_gain("")); expect_identical(as_gain(list(gain = 1:3)), 1:3); expect_equal(as_gain(f, gains), gp$gain)
})

test_that("profile_file_for turns a user-setting name into a safe file name", {
  expect_identical(basename(profile_file_for("Example Lab (NN,PBMC)-Import1")), "Example_Lab_NN_PBMC_-Import1.csv")
})

test_that("no gain profile is bundled (they are instrument- and lab-specific; made with Calibrate)", {
  expect_length(list.files(app_file("gain_profiles"), "\\.csv$"), 0)
})

test_that("spectroflo_unmixing_matrix / spectra_from_unmixing_matrix recover the spectra of a linear unmixing", {
  skip_if_not_installed("AutoSpectral")
  set.seed(1); S <- t(sapply(c(5, 20, 40), function(k) peak_at(k, 4))); dimnames(S) <- list(c("BUV395", "BV421", "PE"), AURORA_DETECTORS)
  n <- 3000; A <- matrix(abs(rnorm(n * 3, 0, 1000)), n); raw <- A %*% S + matrix(rnorm(n * 64, 0, 1), n)
  W <- MASS::ginv(t(S)); unm <- raw %*% t(W)                             # least-squares unmixing
  sc <- cbind(`FSC-A` = runif(n, 1e5, 1e6), `SSC-A` = runif(n, 1e5, 1e6))
  rf <- write_fcs(cbind(sc, `colnames<-`(raw, AURORA_DETECTORS)), tempfile(fileext = ".fcs"))
  uf <- write_fcs(cbind(sc, `colnames<-`(unm, paste0(rownames(S), "-A"))), tempfile(fileext = ".fcs"))
  um <- spectroflo_unmixing_matrix(rf, uf)
  expect_true(all(um$r2 > .99999))
  sp <- spectra_from_unmixing_matrix(um$W)
  cs <- sapply(rownames(S), function(i) sum(sp[i, ] * S[i, ]) / sqrt(sum(sp[i, ]^2) * sum(S[i, ]^2)))
  expect_true(all(cs > .9999))
})

test_that("check_spectra stops on a spectrum unlike the generic library one", {
  skip_if_not_installed("AutoSpectral")
  lib <- library_spectra(); ok <- lib[c("BV421", "PE"), , drop = FALSE]
  expect_true(all(check_spectra(ok) > .999))
  bad <- ok; bad["PE", ] <- rev(bad["PE", ])
  expect_error(check_spectra(bad), "PE")
})
