# AutoSpectral (Liston lab) unmixing engine for Cytek Aurora experiment folders.
# Used by app.R; also runnable directly:
#   Rscript unmix_engine.R <experiment_dir> [output_dir]     (generic-spectra mode)
#
# Spectra sources (mode):
#   "controls"       single-stain control FCS files recorded with the experiment (Raw/Reference Group/)
#   "spectroflo_xml" the lab's SpectroFlo reference-control library export (one XML per control),
#                    rescaled to the experiment's detector gains by a gain profile (spectroflo_library.R)
#   "library"        AutoSpectral's generic Aurora spectra (Cytek reference data; no controls needed)

suppressMessages({ library(AutoSpectral) })
if (!exists("read_spectroflo_xml", mode = "function")) {   # also works when run as `Rscript unmix_engine.R`
  here <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  for (p in c(if (length(here)) file.path(dirname(here[1]), "spectroflo_library.R"), "spectroflo_library.R"))
    if (file.exists(p)) { source(p); break }
}

LIB_FILE <- system.file("extdata/Aurora_spectral_reference_library.csv", package = "AutoSpectral")

library_spectra <- function() {
  m <- as.matrix(read.csv(LIB_FILE, row.names = 1, check.names = FALSE))
  m / apply(m, 1, max)
}

# Stop before unmixing if a spectrum doesn't look like its generic library spectrum
# (e.g. a cell control carrying another dye: EX453 CD14 BV650 peaked in the BUV496 detector, cosine 0.37;
#  or SpectroFlo library spectra used without converting them to the experiment's detector gains).
check_spectra <- function(spectra, min_cos = 0.9, hint = "Check those controls, or swap in bead controls for them.") {
  lib <- library_spectra()
  f <- intersect(rownames(spectra), rownames(lib))
  cs <- vapply(f, function(i) { a <- spectra[i, ]; b <- lib[i, colnames(spectra)]
                                sum(a * b) / sqrt(sum(a^2) * sum(b^2)) }, 0)
  bad <- cs[cs < min_cos]
  if (length(bad)) stop("Spectra unlike library (cosine < ", min_cos, "): ",
                        paste(sprintf("%s %.2f", names(bad), bad), collapse = ", "), ". ", hint)
  invisible(cs)
}

# Fluorochrome names from the SpectroFlo .Expt (experiment-level panel).
read_expt_panel <- function(dir) {
  expt <- list.files(dir, "\\.Expt$", full.names = TRUE)
  if (!length(expt)) return(character())
  x <- xml2::read_xml(expt[1])
  nodes <- xml2::xml_find_all(x, ".//*[local-name()='_Fluorochromes']/*/*[local-name()='Name']")
  unique(xml2::xml_text(nodes))
}
# Panel dye names: the .Expt if exported, else the parameter names of SpectroFlo's Unmixed/ export.
experiment_panel <- function(dir) {
  p <- read_expt_panel(dir)
  if (length(p)) p else panel_from_unmixed(dir)
}

# Every FCS file under dir, classified as control / unstained / sample.
# The experiment folder is the one holding Raw/ (and Unmixed/ when exported). If a folder inside Raw/ or Unmixed/
# was picked, step back up to it.
experiment_root <- function(dir) {
  d <- sub("/+$", "", path.expand(dir))
  if (dir.exists(file.path(d, "Raw"))) return(d)
  parts <- strsplit(d, "/", fixed = TRUE)[[1]]
  k <- tail(which(tolower(parts) %in% c("raw", "unmixed")), 1)
  if (length(k) && k > 1) {
    root <- paste(parts[seq_len(k - 1)], collapse = "/")
    if (nzchar(root) && dir.exists(file.path(root, parts[k]))) return(root)
  }
  d
}

scan_experiment <- function(dir) {
  if (dir.exists(file.path(dir, "Raw"))) dir <- file.path(dir, "Raw")   # never pick up SpectroFlo's Unmixed/ export
  if (is_link(dir)) stop("Choose the original experiment folder.")
  files <- experiment_fcs(dir)
  rel <- substring(files, nchar(sub("/+$", "", dir)) + 2L)
  if (!length(rel)) stop("No .fcs files under ", dir)
  base <- basename(rel)
  # ponytail: name heuristics; Aurora exports reference controls to "Raw/Reference Group/"
  ctrl <- grepl("Reference Group|(^|/)(References?|Controls?|Single.?stains?)/|_Controls?\\.fcs$",
                rel, ignore.case = TRUE)
  # unstained only when the name says so: "US" often means unstimulated, a stained well
  unst <- !ctrl & grepl("unstain", base, ignore.case = TRUE)
  again <- !ctrl & earlier_recording(rel)   # a well recorded again later: only the last recording is used
  data.frame(rel = rel, path = file.path(dir, rel),
             role = ifelse(ctrl, "control", ifelse(again, "earlier recording (skipped)", ifelse(unst, "unstained", "sample"))),
             events = vapply(file.path(dir, rel), function(f)
               as.integer(readFCSheader(f, keyword = "$TOT")[[1]]), 1L),
             stringsAsFactors = FALSE, row.names = NULL)
}
# TRUE for a file that is an earlier recording of a well recorded again later: same folder and name, older time
# stamp (SpectroFlo names files <name>_YYYY_MM_DD_HH_MM_SS.fcs and exports only the last one as Unmixed).
# Same function in gate_engine.R (for unmixed output files, which end in " AutoSpectral.fcs").
earlier_recording <- function(rel) {
  stamp <- "_([0-9]{4}(_[0-9]{2}){5})( AutoSpectral)?\\.fcs$"
  has <- grepl(stamp, rel, ignore.case = TRUE)
  key <- ifelse(has, sub(stamp, "", rel, ignore.case = TRUE), rel)
  when <- ifelse(has, sub(paste0(".*", stamp), "\\1", rel, ignore.case = TRUE), "")
  o <- order(key, when, decreasing = TRUE); out <- logical(length(rel)); out[o] <- duplicated(key[o])
  out & has
}

# Control edits belong to this session until a run copies them into its own QC directory.
draft_control_file <- function(controls_dir, out_dir) {
  if (!dir.exists(out_dir) && !dir.create(out_dir, mode = "0700")) stop("Cannot create control table folder.")
  if (is_link(out_dir) || length(list.files(out_dir, all.files = TRUE, no.. = TRUE))) stop("A fresh control table folder is required.")
  asp <- get.autospectral.param("aurora", figures = FALSE)
  create.control.file(controls_dir, asp, output.dir = out_dir)
  output_path(out_dir, "fcs_control_file.csv")
}

reserve_unmix_dir <- function(path) {
  path <- sub("/+$", "", path.expand(path))
  parent <- dirname(path)
  if (!dir.exists(parent) || !nzchar(path) || basename(path) %in% c(".", "..")) stop("Choose an output folder in an existing parent folder.")
  parent <- normalizePath(parent, mustWork = TRUE)
  name <- basename(path)
  chosen <- file.path(parent, name)
  if (is_link(chosen)) stop("Linked output folders are not allowed.")
  if (!file.exists(chosen) && dir.create(chosen, mode = "0700", showWarnings = FALSE))
    return(chosen)
  private_dir(parent, paste0(name, "-run-"))
}

# AF learning reads the whole file; three 2-3M-event unstained files (EX459) exhaust R's 15 GB. Files above
# AF_MAX_EVENTS are cut to a random subsample in memory and handed to get.af.spectra() as a matrix.
AF_MAX_EVENTS <- 5e5
# Autofluorescence is learned from the unstained *cells* only (both methods): debris and off-scale events are left
# out first. On this Aurora debris sits near log10 FSC-A 4.8 and cells at 6.0-6.45; the cut is each file's density
# dip between them, searched in AF_DEBRIS_WIN (the window the Gate tab's debris gate uses), so it follows FSC gain
# changes. A file with too few cells above the cut keeps all its events.
AF_DEBRIS_WIN <- c(5.2, 6.0)
af_cell_cut <- function(fsc) {   # log10 FSC-A between debris and cells
  lf <- log10(pmax(fsc, 1e3)); d <- stats::density(lf, n = 1024, adjust = 0.7)
  i <- d$x >= AF_DEBRIS_WIN[1] & d$x <= AF_DEBRIS_WIN[2]; d$x[i][which.min(d$y[i])]
}
af_cells <- function(x) {   # logical: the cells of raw matrix x (on-scale scatter, FSC-A above the debris dip)
  ok <- x[, "FSC-A"] > 0 & x[, "FSC-A"] < 4194000 & x[, "SSC-A"] < 4194000
  ct <- af_cell_cut(x[ok, "FSC-A"]); keep <- ok & x[, "FSC-A"] >= 10^ct
  structure(if (sum(keep) >= 1000) keep else rep(TRUE, nrow(x)), cut = ct)
}
# A cells gate drawn in tab 1 (step 3) replaces the automatic cut: polygon list(x, y) on log10 FSC-A / log10 SSC-A
# (log10 of max(value, 1000), the Gate tab's scale).
af_gated <- function(x, gate) {
  ok <- x[, "FSC-A"] > 0 & x[, "FSC-A"] < 4194000 & x[, "SSC-A"] < 4194000
  px <- log10(pmax(x[, "FSC-A"], 1e3)); py <- log10(pmax(x[, "SSC-A"], 1e3)); inside <- logical(nrow(x)); j <- length(gate$x)
  for (i in seq_along(gate$x)) {   # ray casting
    xi <- gate$x[i]; yi <- gate$y[i]; xj <- gate$x[j]; yj <- gate$y[j]; j <- i
    inside <- xor(inside, ((yi > py) != (yj > py)) & (px < (xj - xi) * (py - yi) / (yj - yi) + xi))
  }
  ok & inside
}
af_events <- function(f, i, gate = NULL) {
  x <- AutoSpectral::readFCS(f)
  if (!is.null(gate)) {
    k <- af_gated(x, gate)
    if (sum(k) < 1000) stop("The cells gate on ", basename(f), " holds only ", sum(k), " events: too few to learn autofluorescence ",
                            "from (at least 1,000). Redraw it in step 3 (Gate the cells for autofluorescence).")
    message(sprintf("AF: %s: %d of %d events in your cells gate", basename(f), sum(k), nrow(x)))
  } else {
    k <- af_cells(x)
    message(sprintf("AF: %s: %s", basename(f), if (all(k)) "too few cells above the debris cut, so all events used" else
      sprintf("%d of %d events are cells (automatic cut: FSC-A above 10^%.2f); debris left out", sum(k), nrow(x), attr(k, "cut"))))
  }
  x <- x[k, , drop = FALSE]
  if (nrow(x) > AF_MAX_EVENTS) {
    set.seed(i); n <- nrow(x)
    x <- x[sort(sample(n, AF_MAX_EVENTS)), , drop = FALSE]
    message(sprintf("AF: %s subsampled %d -> %d cells", basename(f), n, AF_MAX_EVENTS)); gc(FALSE)
  }
  x
}

# Gain profile for spectroflo_xml mode: a named numeric vector over the 64 detectors, a CSV written by
# save_gain_profile(), or a list from calibrate_*(). NULL = library recorded at the experiment's own gains.
as_gain <- function(gain, gains_now = NULL) {
  if (is.null(gain) || (is.character(gain) && !nzchar(gain))) return(NULL)
  if (is.character(gain)) return(load_gain_profile(gain, gains_now))
  if (is.list(gain)) return(gain$gain)
  gain
}

# unmix.fcs() carries the raw file's $SPILLOVER (64 detectors x 64, identity) into the unmixed file; analysis
# software then offers it as an acquisition matrix for channels that file doesn't have. Rewrite the file without it.
strip_spillover <- function(f) {
  x <- AutoSpectral::readFCS(f, return.keywords = TRUE)
  drop <- c("$SPILLOVER", "SPILL", "$SPILL", "APPLY COMPENSATION")
  if (!any(drop %in% names(x$keywords))) return(invisible())
  AutoSpectral:::writeFCS(x$data, x$keywords[!names(x$keywords) %in% drop], basename(f), dirname(f))
}

# Full run. mode ="controls" (needs controls_dir + control_csv), "spectroflo_xml" (needs xml_dir + xml_picks,
# usually gain) or "library" (needs panel). method = "AutoSpectral" (per-cell AF) or "OLS" (one AF spectrum,
# the median unstained event, fitted like any other dye: the classic SpectroFlo-style unmix).
run_unmix <- function(exp_dir, out_dir, mode = c("library", "controls", "spectroflo_xml"), unstained,
                      panel = NULL, controls_dir = NULL, control_csv = NULL, library_override = NULL,
                      xml_dir = NULL, xml_picks = NULL, gain = NULL, method = c("AutoSpectral", "OLS"), af_gates = NULL) {
  mode <- match.arg(mode); method <- match.arg(method)
  exp_dir <- normalizePath(exp_dir, mustWork = TRUE)
  if (length(af_gates)) names(af_gates) <- normalizePath(names(af_gates), mustWork = FALSE)
  unstained <- normalizePath(unstained, mustWork = TRUE)
  sc <- scan_experiment(exp_dir)
  if (!all(unstained %in% normalizePath(sc$path))) stop("An unstained file is outside the selected experiment.")
  if (!is.null(controls_dir) && nzchar(controls_dir)) controls_dir <- normalizePath(controls_dir, mustWork = TRUE)
  if (!is.null(control_csv)) control_csv <- normalizePath(control_csv, mustWork = TRUE)
  if (!is.null(xml_dir)) xml_dir <- normalizePath(xml_dir, mustWork = TRUE)
  if (!dir.exists(out_dir) && !is_link(out_dir)) dir.create(out_dir, mode = "0700")
  if (is_link(out_dir) || !dir.exists(out_dir) || length(list.files(out_dir, all.files = TRUE, no.. = TRUE)))
    stop("Unmixing requires a fresh output folder.")
  out_dir <- normalizePath(out_dir, mustWork = TRUE)
  pending <- output_path(out_dir, UNMIX_INCOMPLETE)
  if (!file.create(pending)) stop("Cannot mark unmixing as in progress.")
  qc <- output_path(out_dir, "_AutoSpectral_QC", directory = TRUE)
  old <- setwd(qc); on.exit(setwd(old))   # AutoSpectral writes figures to relative dirs
  asp <- get.autospectral.param("aurora", figures = TRUE)

  message("== Spectra (", mode, ")")
  spectra <- switch(mode,
    controls = {
      if (!file.copy(control_csv, "fcs_control_file.csv")) stop("Could not copy the reviewed control table.")
      control_csv <- normalizePath("fcs_control_file.csv")
      get.spectra.automated(controls_dir, control_csv, asp)
    },
    library = {
      lib <- library_spectra()
      miss <- setdiff(panel, rownames(lib))
      if (length(miss)) stop("Not in Aurora library: ", paste(miss, collapse = ", "))
      lib[panel, , drop = FALSE]
    },
    spectroflo_xml = {
      xlib <- read_spectroflo_xml(xml_dir)
      bad <- setdiff(xml_picks[!is.na(xml_picks)], rownames(xlib$spectra))
      if (length(bad)) stop("Not in the XML library: ", paste(bad, collapse = ", "))
      if (anyNA(xml_picks)) message("No library control for: ", paste(names(xml_picks)[is.na(xml_picks)], collapse = ", "),
                                    " (left out; its signal spreads into the others)")
      sc0 <- scan_experiment(exp_dir)
      g <- as_gain(gain, detector_gains(sc0$path[sc0$role != "control"][1]))
      if (is.null(g)) message("No gain profile: XML spectra used at the gains they were stored with.")
      sp <- xml_spectra(xlib, xml_picks, g)
      m <- xlib$meta[unname(xml_picks[!is.na(xml_picks)]), ]
      write_report(data.frame(fluorophore = rownames(sp), marker = m$marker, xml_control = m$id, type = m$type,
                              recorded = m$recorded, file = m$file), "spectra_source_report.csv")
      # marker names for the Gate tab (gate_engine reads fluorophore + marker from this file)
      write.csv(data.frame(fluorophore = rownames(sp), marker = m$marker), "fcs_control_file.csv", row.names = FALSE)
      if (!is.null(g)) write.csv(data.frame(detector = names(g), factor = unname(g)), "gain_profile_used.csv", row.names = FALSE)
      sp
    })
  if (mode == "controls") {   # bead controls with spurious signal in the PE peak detector (EGFR is on PE):
    # ponytail: checks YG1 only; widen to all detectors if another readout channel becomes critical
    ct <- read.csv(control_csv, check.names = FALSE); lib <- library_spectra()
    bd <- intersect(ct$fluorophore[ct$control.type == "beads"], rownames(lib))
    bd <- bd[!grepl("^PE", bd)]
    ex <- spectra[bd, "YG1-A"] - lib[bd, "YG1-A"]
    if (any(ex > 0.015)) message("Bead control PE-detector excess -> library: ",
                                 paste(sprintf("%s +%.3f", bd[ex > 0.015], ex[ex > 0.015]), collapse = ", "))
    library_override <- union(library_override, bd[ex > 0.015])
  }
  if (length(library_override)) {   # controls known to be wrong (e.g. mislabelled tube): use the Aurora library spectrum
    lib <- library_spectra()
    spectra[library_override, ] <- lib[library_override, colnames(spectra)]
    message("Library spectrum used for: ", paste(library_override, collapse = ", "))
  }
  write.csv(spectra, "fluorophore_spectra_used.csv")
  check_spectra(spectra, hint = if (mode == "spectroflo_xml")
    "Library spectra probably still at the library's detector gains: pick or calibrate a gain profile." else
    "Check those controls, swap in bead controls, or tick them under 'Use the Aurora library spectrum' in step 2.")

  message("== Autofluorescence from ", length(unstained), " unstained file(s)")
  saveRDS(if (length(af_gates)) af_gates else list(), "af_gates.rds")   # cells gates drawn in tab 1: kept with the run, offered again next time
  if (length(af_gates)) {
    write_report(do.call(rbind, lapply(names(af_gates), function(f) data.frame(file = basename(f), corner = seq_along(af_gates[[f]]$x),
      log10_FSC_A = af_gates[[f]]$x, log10_SSC_A = af_gates[[f]]$y))), "af_gates.csv")
  }
  if (method == "AutoSpectral") {
    af <- do.call(rbind, lapply(seq_along(unstained), function(i) { f <- unstained[i]
      get.af.spectra(basename(f), asp, spectra, unstained.exprs = af_events(f, i, af_gates[[f]]), plot.dir = "figure_autofluorescence",
                     table.dir = ".", title = basename(f), parallel = FALSE) }))
  } else {                              # one AF spectrum: median unstained cell (af_events: cells only), peak-normalised
    x <- do.call(rbind, lapply(seq_along(unstained), function(i) af_events(unstained[i], i, af_gates[[unstained[i]]])[, colnames(spectra), drop = FALSE]))
    a <- pmax(apply(x, 2, stats::median), 0); af <- matrix(a / max(a), 1, dimnames = list("AF", colnames(spectra)))
    spectra <- rbind(spectra, af)
  }
  write.csv(af, "af_spectra_used.csv")

  todo <- sc[sc$role %in% c("sample", "unstained"), ]
  skip <- sc$rel[sc$role == "earlier recording (skipped)"]
  if (length(skip)) message("Skipped ", length(skip), " earlier recording(s) of wells recorded again later (only the last is used): ",
                            paste(basename(skip), collapse = "; "))
  # Marker names into $PnS (shown beside the channel name in analysis software): AutoSpectral looks dyes up in flow.control$sample/$antigen.
  # Generic-library mode has no markers, so channels keep the dye name.
  fc <- list()
  mk <- if (mode == "controls") control_csv else if (mode == "spectroflo_xml") "fcs_control_file.csv"
  if (!is.null(mk)) {
    m <- read.csv(mk, check.names = FALSE); m <- m[!is.na(m$marker) & nzchar(m$marker), ]
    fc <- list(sample = m$fluorophore, antigen = m$marker)
  }
  message("== Unmixing ", nrow(todo), " files (", method, ")")
  ok <- logical(nrow(todo))
  for (i in seq_len(nrow(todo))) {
    rel_dir <- dirname(todo$rel[i])
    dest <- if (rel_dir == ".") out_dir else output_path(out_dir, rel_dir, directory = TRUE)
    message(sprintf("[%d/%d] %s (%d events)", i, nrow(todo), todo$rel[i], todo$events[i]))
    stage <- private_dir(qc, ".pear-tube-")
    ok[i] <- tryCatch({
      if (method == "AutoSpectral")
        unmix.fcs(todo$path[i], spectra, asp, flow.control = fc, method = "AutoSpectral",
                  af.spectra = af, output.dir = stage, parallel = FALSE, verbose = FALSE)
      else
        unmix.fcs(todo$path[i], spectra, asp, flow.control = fc, method = "OLS",
                  output.dir = stage, parallel = FALSE, verbose = FALSE)
      result <- list.files(stage, "[.]fcs$", ignore.case = TRUE, full.names = TRUE)
      if (length(result) != 1L) stop("Expected exactly one FCS output.")
      strip_spillover(result)
      target <- output_path(dest, basename(result))
      if (file.exists(target) || !file.rename(result, target)) stop("Could not publish unmixed FCS file.")
      TRUE
    }, error = function(e) { message("   FAILED: ", conditionMessage(e)); FALSE },
    finally = unlink(stage, recursive = TRUE))
  }
  write_report(cbind(todo[c("rel", "role", "events")], unmixed = ok), "files_processed.csv")
  writeLines(c(paste("mode:", mode), paste("method:", method), paste("experiment:", exp_dir),
               paste("unstained:", paste(basename(unstained), collapse = "; ")),
               paste("autofluorescence cells:", paste(sprintf("%s %s", basename(unstained),
                     ifelse(unstained %in% names(af_gates), "(your gate, af_gates.csv)", "(automatic cut)")), collapse = "; ")),
               paste("AutoSpectral:", as.character(utils::packageVersion("AutoSpectral"))),
               paste("finished:", format(Sys.time(), "%Y-%m-%d %H:%M"))), "run_settings.txt")
  if (!length(ok) || !all(ok) || !any(todo$role == "sample"))
    stop("Unmixing incomplete: ", sum(ok), "/", length(ok), " files written to ", out_dir, ". See files_processed.csv.")
  if (unlink(pending) != 0L || file.exists(pending)) stop("Could not mark unmixing as complete.")
  message("== Done: ", sum(ok), "/", length(ok), " files written to ", out_dir)
  invisible(ok)
}

if (sys.nframe() == 0L) {   # CLI: generic-spectra mode, panel from .Expt (or Unmixed/), largest unstained for AF
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
  source(file.path(dirname(script), "storage.R"), encoding = "UTF-8")
  a <- commandArgs(TRUE)
  if (!length(a)) stop("usage: Rscript unmix_engine.R <experiment_dir> [output_dir]")
  exp_dir <- normalizePath(a[1])
  out <- reserve_unmix_dir(if (length(a) > 1) a[2] else paste0(exp_dir, "_AutoSpectral"))
  sc <- scan_experiment(exp_dir)
  u <- sc[sc$role == "unstained", ]
  panel <- intersect(experiment_panel(exp_dir), rownames(library_spectra()))
  run_unmix(exp_dir, out, "library", unstained = u$path[which.max(u$events)], panel = panel)
}
