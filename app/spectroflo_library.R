# SpectroFlo reference-control library -> AutoSpectral spectra.
#
# SpectroFlo exports its library as one XML file per control (Library > Reference Controls > Export).
# Each file stores the control's spectrum over the 64 detectors (_SpilloverVectorArea), its marker label,
# dye, beads/cells, who saved it and the source FCS name.
#
# Those spectra are stored at the detector gains the library was recorded with. When SpectroFlo uses a
# library control in an experiment recorded with another user setting it rescales every detector first.
# Checked on one experiment (Sep 2026, one Aurora user setting): the stored spectra matched the spectra SpectroFlo
# actually unmixed with at cosine 0.54-0.98; after one factor per detector, all 15 matched at >= 0.999.
# So XML spectra go through a per-detector gain profile before unmixing (see fit_gain_profile()).

AURORA_DETECTORS <- paste0(c(paste0("UV", 1:16), paste0("V", 1:16), paste0("B", 1:14),
                             paste0("YG", 1:10), paste0("R", 1:8)), "-A")
SCATTER_TIME <- c("Time", "FSC-A", "FSC-H", "SSC-A", "SSC-H", "SSC-B-A", "SSC-B-H")

# ---- names ---------------------------------------------------------------------------------------------------
# Dye names differ between SpectroFlo, AutoSpectral and people ("L/D blue", "SB550", "BV785").
DYE_SYNONYMS <- c(REALYELLOW586 = "RY586", BV785 = "BV786", SB550 = "SPARKBLUE550", SB436 = "SUPERBRIGHT436",
                  LDBLUE = "LIVEDEADBLUE", LIVEDEADBLUEDYE = "LIVEDEADBLUE", PEDAZ594 = "PEDAZZLE594",
                  PECF594 = "PEDAZZLE594", PERCPCY55 = "PERCPCY55", PACBLUE = "PACIFICBLUE")
dye_key <- function(x) {
  k <- toupper(gsub("[^A-Za-z0-9]", "", x))
  k <- sub("^AF(350|405|488|532|555|594|647|660|700|790)$", "ALEXAFLUOR\\1", k)
  ifelse(k %in% names(DYE_SYNONYMS), DYE_SYNONYMS[k], k)
}

# ---- read the export ----------------------------------------------------------------------------------------
.ln <- function(...) paste0("*[local-name()='", c(...), "']", collapse = "/")
.xtxt <- function(node, path) {
  n <- xml2::xml_find_first(node, path)
  if (inherits(n, "xml_missing") || identical(xml2::xml_attr(n, "nil"), "true")) NA_character_ else xml2::xml_text(n)
}

read_spectroflo_xml <- function(dir) {
  files <- list.files(dir, "\\.xml$", ignore.case = TRUE, full.names = TRUE)
  if (!length(files)) stop("No .XML files in ", dir, ". Export them from SpectroFlo: Library > Reference Controls > Export.")
  one <- function(f) {
    root <- xml2::xml_root(xml2::read_xml(f))
    if (xml2::xml_name(root) != "SpilloverColumn") return(NULL)            # not a reference-control export
    rcd <- xml2::xml_find_first(root, paste0("./", .ln("_RefControlDesc")))
    v <- xml2::xml_double(xml2::xml_find_all(root, paste0("./", .ln("_SpilloverVectorArea"), "/*")))
    if (length(v) != length(AURORA_DETECTORS)) {
      warning(basename(f), ": ", length(v), " detectors, expected 64 (5-laser Aurora); skipped", call. = FALSE)
      return(NULL)
    }
    url <- .xtxt(rcd, paste0("./", .ln("_Url")))
    src <- if (is.na(url)) NA_character_ else sub(".*[\\\\/]", "", url)
    when <- regmatches(src, regexpr("[0-9]{8}_[0-9]{6}(?=\\.fcs$)", src, perl = TRUE))
    type <- .xtxt(rcd, paste0("./", .ln("_SetupControlType")))
    list(meta = data.frame(
           id = sub("\\.xml$", "", basename(f), ignore.case = TRUE),
           marker = trimws(.xtxt(rcd, paste0("./", .ln("Label")))),
           fluorophore = .xtxt(rcd, paste0("./", .ln("Fluorochrome"))),
           type = switch(type, FLBeads = "Beads", Customer = "Cells", UnstainedBeads = "Unstained beads", type),
           recorded = if (length(when)) format(as.POSIXct(when, format = "%Y%m%d_%H%M%S"), "%Y-%m-%d %H:%M") else NA,
           saved_by = .xtxt(root, paste0("./", .ln("_Createby"))),
           brightness = as.numeric(.xtxt(root, paste0("./", .ln("MaxAreaMagnitude")))),
           scaled_to = paste0(AURORA_DETECTORS[which.min(abs(v - 1))]),
           file = basename(f), stringsAsFactors = FALSE),
         v = v)
  }
  x <- Filter(Negate(is.null), lapply(files, one))
  if (!length(x)) stop("None of the ", length(files), " .XML files in ", dir, " is a 64-detector SpectroFlo reference-control export ",
                       "(Library > Reference Controls > Export).")
  meta <- do.call(rbind, lapply(x, `[[`, "meta"))
  sp <- do.call(rbind, lapply(x, `[[`, "v")); dimnames(sp) <- list(meta$id, AURORA_DETECTORS)
  keep <- meta$type != "Unstained beads"
  rownames(meta) <- meta$id
  list(meta = meta[keep, ], spectra = sp[keep, , drop = FALSE], dir = dir)
}

# Library controls for one dye, best guess first: same marker if known, then cells over beads only when
# the dye has a cell control (viability dyes, tandems on cells), then most recently recorded.
xml_candidates <- function(lib, fluor, marker = NA) {
  m <- lib$meta[dye_key(lib$meta$fluorophore) == dye_key(fluor), , drop = FALSE]
  if (!nrow(m)) return(character())
  norm <- function(s) toupper(gsub("[^A-Za-z0-9]", "", ifelse(is.na(s), "", s)))
  a <- norm(m$marker); b <- norm(marker)
  hit <- vapply(a, function(x) {   # 2 = same marker, 1 = one name inside the other ("MET" / "c-MET")
    if (!nzchar(b) || !nzchar(x)) 0 else if (x == b) 2 else if (grepl(x, b, fixed = TRUE) || grepl(b, x, fixed = TRUE)) 1 else 0
  }, 0)
  m$id[order(-hit, -(m$type == "Cells"), -as.numeric(as.POSIXct(m$recorded, format = "%Y-%m-%d %H:%M")))]
}
pick_xml_controls <- function(lib, panel, markers = NULL) {
  if (is.null(markers)) markers <- setNames(rep(NA_character_, length(panel)), panel)
  ids <- vapply(panel, function(f) { c <- xml_candidates(lib, f, markers[[f]]); if (length(c)) c[1] else NA_character_ }, "")
  setNames(ids, panel)
}
xml_label <- function(lib, id) {
  m <- lib$meta[id, ]
  sprintf("%s %s | %s | %s", m$marker, m$fluorophore, m$type, substr(m$recorded, 1, 10))
}

# picks: named vector, names = fluorophore names used for the unmixed channels, values = XML ids.
# gain: named vector over AURORA_DETECTORS (experiment / library), or NULL for none.
xml_spectra <- function(lib, picks, gain = NULL) {
  picks <- picks[!is.na(picks)]
  M <- lib$spectra[unname(picks), , drop = FALSE]
  if (!is.null(gain)) M <- sweep(M, 2, gain[colnames(M)], "*")
  M <- M / apply(M, 1, max)
  rownames(M) <- names(picks)
  M
}

# ---- what SpectroFlo actually did ---------------------------------------------------------------------------
# SpectroFlo's unmixed value for each event is a fixed linear map of its 64 raw detectors. With the Raw and
# Unmixed export of the same file the map W can be solved exactly, and its pseudo-inverse is the set of
# spectra SpectroFlo unmixed with, AF included.
read_fcs_matrix <- function(f) AutoSpectral::readFCS(f)

spectroflo_unmixing_matrix <- function(raw_fcs, unmixed_fcs, n = 2e5, seed = 1) {
  raw <- read_fcs_matrix(raw_fcs); unm <- read_fcs_matrix(unmixed_fcs)
  if (nrow(raw) != nrow(unm) || !isTRUE(all.equal(raw[, "FSC-A"], unm[, "FSC-A"])))
    stop("Raw and Unmixed files do not hold the same events: ", basename(raw_fcs))
  det <- intersect(AURORA_DETECTORS, colnames(raw))
  fl <- setdiff(grep("-A$", colnames(unm), value = TRUE), SCATTER_TIME)
  set.seed(seed); i <- if (nrow(raw) > n) sample(nrow(raw), n) else seq_len(nrow(raw))
  X <- cbind(1, raw[i, det]); Y <- unm[i, fl, drop = FALSE]
  B <- qr.solve(X, Y)
  fit <- X %*% B
  r2 <- 1 - colSums((Y - fit)^2) / colSums(sweep(Y, 2, colMeans(Y))^2)
  W <- t(B[-1, , drop = FALSE]); dimnames(W) <- list(sub("-A$", "", fl), det)
  list(W = W, r2 = r2, intercept = B[1, ], file = basename(raw_fcs))
}
spectra_from_unmixing_matrix <- function(W) {
  M <- t(MASS::ginv(W)); dimnames(M) <- dimnames(W)
  M / apply(M, 1, max)
}

# ---- detector gain profile: library -> experiment ----------------------------------------------------------
# One factor per detector so that  stored XML spectrum x factor  ~  spectrum in the experiment's gains.
# Fitted on log scale over every (dye, detector) cell above `min_frac` of peak in both:
#   log(target) - log(xml) = detector factor + dye scale.
fit_gain_profile <- function(target, xml, min_frac = 0.02) {
  f <- intersect(rownames(target), rownames(xml)); f <- setdiff(f, "AF")
  if (length(f) < 3) stop("Need at least 3 dyes in common to fit a gain profile.")
  det <- intersect(colnames(target), colnames(xml))
  A <- t(target[f, det, drop = FALSE]); A <- sweep(A, 2, apply(A, 2, max), "/")
  B <- t(xml[f, det, drop = FALSE]);    B <- sweep(B, 2, apply(B, 2, max), "/")
  ok <- A > min_frac & B > min_frac
  df <- data.frame(y = log(A[ok]) - log(B[ok]), det = factor(det[row(A)[ok]], levels = det), dye = factor(f[col(A)[ok]]))
  fit <- stats::lm(y ~ 0 + det + dye, data = df)
  co <- stats::coef(fit)
  g <- setNames(rep(NA_real_, length(det)), det)
  dn <- grep("^det", names(co)); g[sub("^det", "", names(co)[dn])] <- co[dn]
  g <- exp(g - stats::median(g, na.rm = TRUE))
  missing <- names(g)[is.na(g)]
  if (length(missing)) {   # detectors no common dye reaches: nearest fitted detector on the same laser
    las <- sub("[0-9]+-A$", "", det)
    for (d in missing) { same <- which(las == las[match(d, det)] & !is.na(g)); g[d] <- if (length(same)) g[same[which.min(abs(same - match(d, det)))]] else 1 }
  }
  cs <- function(a, b) sum(a * b) / sqrt(sum(a^2) * sum(b^2))
  Bc <- sweep(B, 1, g[det], "*")
  list(gain = g, missing = missing, n_cells = sum(ok), resid_sd = stats::sd(stats::resid(fit)),
       cosine_before = vapply(f, function(i) cs(A[, i], B[, i]), 0),
       cosine_after  = vapply(f, function(i) cs(A[, i], Bc[, i]), 0))
}

# Which library control did SpectroFlo use for each dye? Against SpectroFlo's own spectra the right set of controls
# makes the gain fit exact (residual ~0), so try each dye's candidates in turn and keep whatever lowers the residual.
match_controls_to_spectroflo <- function(sf, lib, picks, passes = 3, progress = NULL) {
  fit_sd <- function(p) {
    p <- p[!is.na(p) & names(p) %in% rownames(sf)]
    xml <- lib$spectra[unname(p), , drop = FALSE]; rownames(xml) <- names(p)
    tryCatch(fit_gain_profile(sf, xml)$resid_sd, error = function(e) Inf)
  }
  best <- picks; cur <- fit_sd(best)
  for (k in seq_len(passes)) {
    changed <- FALSE
    for (j in seq_along(best)) {
      d <- names(best)[j]
      if (!is.null(progress) && k == 1) progress(j / length(best), d)
      if (is.na(best[[d]]) || !(d %in% rownames(sf))) next
      cand <- xml_candidates(lib, d)
      if (length(cand) < 2) next
      sds <- vapply(cand, function(c) { p <- best; p[[d]] <- c; fit_sd(p) }, 0)
      if (min(sds) < cur - 1e-6) { best[[d]] <- cand[which.min(sds)]; cur <- min(sds); changed <- TRUE }
    }
    if (!changed) break
  }
  best
}

# Calibrate against SpectroFlo's own unmixing of one experiment (exact for that user setting). With match = TRUE
# the picks are first switched to the library controls SpectroFlo itself used (see picks_used / switched).
calibrate_from_spectroflo <- function(raw_fcs, unmixed_fcs, lib, picks, match = FALSE, progress = NULL) {
  pr <- function(v, d) if (!is.null(progress)) progress(v, d)
  pr(0.05, paste("Reading the Raw and Unmixed versions of", basename(raw_fcs)))
  um <- spectroflo_unmixing_matrix(raw_fcs, unmixed_fcs)
  if (min(um$r2) < 0.9999) warning("SpectroFlo's unmixing is not a fixed linear map here (min R2 ",
                                   signif(min(um$r2), 4), "); the gain profile may be off.", call. = FALSE)
  pr(0.55, "Recovering the spectra SpectroFlo unmixed with")
  sf <- spectra_from_unmixing_matrix(um$W)
  used <- if (match) match_controls_to_spectroflo(sf, lib, picks,
            progress = function(f, d) pr(0.6 + 0.3 * f, paste("Finding the library control SpectroFlo used for", d))) else picks
  pr(0.93, "Fitting the gain profile")
  p <- used[!is.na(used) & names(used) %in% rownames(sf)]
  xml <- lib$spectra[unname(p), , drop = FALSE]; rownames(xml) <- names(p)
  gp <- fit_gain_profile(sf, xml)
  switched <- names(used)[!is.na(used) & !is.na(picks[names(used)]) & used != picks[names(used)]]
  c(gp, list(source = paste("SpectroFlo Raw vs Unmixed:", um$file), r2 = um$r2, spectroflo_spectra = sf,
             picks_used = used, switched = switched))
}

# Approximate fallback with no SpectroFlo export: match the library to AutoSpectral's generic Aurora spectra
# (Cytek reference data). Uses every dye present in both, so it needs no panel.
calibrate_from_generic <- function(lib, generic) {
  k_lib <- dye_key(lib$meta$fluorophore); k_gen <- dye_key(rownames(generic))
  common <- intersect(unique(k_lib), k_gen)
  xml <- do.call(rbind, lapply(common, function(k) {      # most recent library control per dye
    ids <- lib$meta$id[k_lib == k]
    ids <- ids[order(-as.numeric(as.POSIXct(lib$meta[ids, "recorded"], format = "%Y-%m-%d %H:%M")))]
    lib$spectra[ids[1], , drop = FALSE] }))
  rownames(xml) <- common
  gen <- generic[match(common, k_gen), AURORA_DETECTORS, drop = FALSE]; rownames(gen) <- common
  c(fit_gain_profile(gen, xml), list(source = "AutoSpectral generic Aurora spectra (approximate)"))
}

# Detector gains of an FCS file ($PnV), named by detector.
detector_gains <- function(fcs) {
  k <- AutoSpectral::readFCSheader(fcs)[[1]]
  n <- k[grep("^\\$P[0-9]+N$", names(k))]
  v <- suppressWarnings(as.numeric(k[sub("N$", "V", names(n))]))
  g <- setNames(v, trimws(n))
  g[intersect(AURORA_DETECTORS, names(g))]
}

# The profile stores the experiment's detector gains at calibration. Daily QC nudges gains; when a later
# experiment's $PnV differ, the factor is scaled by new/old gain (assumes signal is proportional to gain).
save_gain_profile <- function(gp, file, user_setting = NA, gains = NULL) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  out <- data.frame(detector = names(gp$gain), factor = unname(gp$gain),
                    gain_at_calibration = if (is.null(gains)) NA else unname(gains[names(gp$gain)]))
  atomic_write(file, function(tmp) {
    writeLines(c(paste("# gain profile: SpectroFlo library XML -> experiment detector gains"),
                 paste("# user setting:", user_setting), paste("# source:", gp$source),
                 paste("# made:", format(Sys.time(), "%Y-%m-%d %H:%M")),
                 sprintf("# fit: %d dye x detector cells, residual SD %.3f (log)", gp$n_cells, gp$resid_sd)), tmp)
    suppressWarnings(utils::write.table(out, tmp, sep = ",", row.names = FALSE, append = TRUE))
  })
  invisible(file)
}
load_gain_profile <- function(file, gains = NULL) {
  d <- utils::read.csv(file, comment.char = "#")
  f <- setNames(d$factor, d$detector)
  if (!is.null(gains) && "gain_at_calibration" %in% names(d) && !all(is.na(d$gain_at_calibration))) {
    r <- gains[d$detector] / d$gain_at_calibration
    r[!is.finite(r)] <- 1
    if (any(abs(r - 1) > 1e-6)) {
      message(sprintf("Gain profile: %d detector(s) changed gain since calibration (%.2f-%.2fx); factors scaled to match.",
                      sum(abs(r - 1) > 1e-6), min(r), max(r)))
      f <- f * r
    }
  }
  f
}
saved_gain_profiles <- function() {
  f <- list.files(gain_profile_dir(), "\\.csv$", full.names = TRUE)
  setNames(f, sub("\\.csv$", "", basename(f)))
}
gain_profile_dir <- function() Sys.getenv("DLS_GAIN_PROFILES", file.path(Sys.getenv("DLS_TEMPLATES", "templates"), "..", "gain_profiles"))
profile_file_for <- function(user_setting) file.path(gain_profile_dir(), paste0(gsub("[^A-Za-z0-9_.-]+", "_", user_setting), ".csv"))

user_setting_of <- function(fcs) {
  k <- AutoSpectral::readFCSheader(fcs, keyword = "USERSETTINGNAME")[[1]]
  if (is.null(k) || !length(k)) NA_character_ else unname(trimws(k[[1]]))
}

# Dye names of the panel from SpectroFlo's Unmixed export (parameter names), when no .Expt is around.
panel_from_unmixed <- function(exp_dir) {
  u <- file.path(exp_dir, "Unmixed")
  if (!dir.exists(u)) return(character())
  f <- list.files(u, "\\.fcs$", recursive = TRUE, full.names = TRUE)
  if (!length(f)) return(character())
  k <- AutoSpectral::readFCSheader(f[which.max(file.size(f))])[[1]]
  n <- k[grep("^\\$P[0-9]+N$", names(k))]
  n <- sub("-A$", "", n[grepl("-A$", n)])
  setdiff(n, c(sub("-A$", "", SCATTER_TIME), "AF", "Time"))
}

# Raw file -> its SpectroFlo Unmixed twin (same relative path under Unmixed/).
unmixed_twin <- function(exp_dir, raw_path) {
  um <- file.path(exp_dir, "Unmixed")
  if (!dir.exists(um)) return(NA_character_)
  root <- normalizePath(file.path(exp_dir, "Raw"), mustWork = FALSE)    # plain prefix, so (), + or [] in paths are fine
  p <- normalizePath(raw_path, mustWork = FALSE)
  if (startsWith(p, paste0(root, "/"))) {
    f <- file.path(um, substring(p, nchar(root) + 2))
    if (file.exists(f)) return(f)
  }
  all <- list.files(um, "\\.fcs$", recursive = TRUE, ignore.case = TRUE, full.names = TRUE)   # else same file name anywhere
  hit <- all[basename(all) == basename(raw_path)]
  if (length(hit) == 1) hit else NA_character_
}
