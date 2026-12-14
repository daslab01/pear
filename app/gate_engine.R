# Gating engine for AutoSpectral-unmixed experiments. Used by app.R (tab "2. Gate"); no Shiny in here.
# Flow: cofactors -> debris / singlet / live polygons (drawn on the concatenated sample, auto-suggested, per-file
# overrides) -> gating tree of named rectangle / polygon / quadrant gates on Live -> counts, MFIs, QC.
# All state lives in <unmixed dir>/_gating/state.rds; outputs in <unmixed dir>/_gating/.
HAVE_FLOWCORE <- requireNamespace("flowCore", quietly = TRUE)   # AutoSpectral's own reader is the fallback
if (HAVE_FLOWCORE) suppressMessages(library(flowCore))
SAT <- 4194000                # Aurora scatter ceiling (2^22)
DEBRIS_WIN <- c(5.2, 6.0)     # log10 FSC-A window holding the debris/cell valley on this Aurora (debris ~4.8, cells 6.1-6.45)
COFACTORS <- c(1000, 3000, 5000, 10000)
SCATTER <- c("FSC-A", "FSC-H", "SSC-A", "SSC-H")
MERGE_CAP <- 5e5              # concatenated sample (and one file shown on its own): every event, at most this many

# ---- files from an experiment folder: untrusted (shared folders, other people's experiments) --------------------
# .rds files there are read as plain data only: an environment (active bindings), function, formula or S4 object can run
# code when touched, so readRDS() of a crafted state.rds would run it. Everything the app saves is lists / vectors / data frames.
plain_data <- function(x) {
  if (is.null(x)) return(TRUE)
  t <- typeof(x)
  if (!t %in% c("logical", "integer", "double", "complex", "character", "raw", "list")) return(FALSE)
  a <- attributes(x); if (length(a) && !all(vapply(a, plain_data, TRUE))) return(FALSE)
  if (t == "list") all(vapply(x, plain_data, TRUE)) else TRUE
}
read_rds_data <- function(f) {
  if (getRversion() < "4.4.0") stop("R 4.4 or newer is required to read legacy Pear files.")
  x <- readRDS(f)
  if (!plain_data(x)) stop(basename(f), " holds code or environments, not plain data: not loaded."); x }
# per-file cache / label file name: readable stem + 8 hex of the md5 of rel ("A 1.fcs" and "A_1.fcs" differ)
file_key <- function(rel) vapply(rel, function(r) { f <- tempfile(); on.exit(unlink(f)); writeBin(charToRaw(enc2utf8(r)), f)
  paste0(gsub("[/ ]+", "_", sub("[.]fcs$", "", r)), "_", substr(unname(tools::md5sum(f)), 1, 8)) }, "", USE.NAMES = FALSE)

# ---- experiment ----------------------------------------------------------------------------------------------
read_panel <- function(dir) {   # marker -> channel, from the control file AutoSpectral used, else from the FCS itself
  if (!is_autospectral(dir)) return(fcs_panel(list_samples(dir)$path[1]))
  cf <- read.csv(file.path(dir, "_AutoSpectral_QC/fcs_control_file.csv"))
  cf$marker[is.na(cf$marker)] <- ""
  if (!is.null(cf$is.viability)) cf$marker[cf$marker == "" & cf$is.viability %in% c(TRUE, "TRUE")] <- "Viability"   # viability controls often have no marker
  cf <- cf[cf$fluorophore != "" & cf$marker != "", ]
  ch <- setNames(paste0(cf$fluorophore, "-A"), cf$marker); label_viability(ch[!duplicated(names(ch))])
}
# FALSE = a folder of FCS files unmixed in SpectroFlo (exported from the Aurora), not this app's output
is_autospectral <- function(dir) file.exists(file.path(dir, "_AutoSpectral_QC/fcs_control_file.csv"))
# SpectroFlo-unmixed FCS: $PnN = fluorophore channel, $PnS = marker. Unlabelled channels (scatter, AF-A) are left out.
fcs_panel <- function(f) {
  if (is.na(f)) stop("No sample FCS files found under this folder.")
  if (!HAVE_FLOWCORE) stop("Reading marker names from SpectroFlo FCS files needs flowCore (installed at app start).")
  p <- pData(parameters(read.FCS(f, which.lines = 1, transformation = FALSE, truncate_max_range = FALSE)))
  p <- p[grepl("-A$", p$name) & !p$name %in% SCATTER & !is.na(p$desc) & nzchar(trimws(p$desc)), ]
  if (!nrow(p)) stop("No marker names ($PnS) in ", basename(f), ". Label the channels in SpectroFlo before exporting.")
  ch <- setNames(as.character(p$name), trimws(p$desc)); label_viability(ch[!duplicated(names(ch))])
}
# The gating steps look for a marker called "Viability". Controls from a SpectroFlo library call it e.g. "LD", so
# rename the viability dye's marker (by its marker name or its dye) when nothing is called "Viability" yet.
label_viability <- function(panel) {   # panel: marker -> channel ("<dye>-A")
  if (!length(panel) || "Viability" %in% names(panel)) return(panel)
  m  <- toupper(gsub("[^A-Za-z0-9]", "", names(panel)))
  fl <- toupper(gsub("[^A-Za-z0-9]", "", sub("-A$", "", panel)))
  v <- m %in% c("LD", "LIVEDEAD", "VIABILITY", "VIA", "LIVE", "DEAD", "FVS", "VIABILITYDYE") |
       grepl("LIVEDEAD|ZOMBIE|VIABILITY|VIAKROME|GHOSTDYE|LIVEORDYE|7AAD|DAPI|PROPIDIUM|SYTOX", fl)
  if (any(v)) names(panel)[which(v)[1]] <- "Viability"
  panel
}
# unmixed files to gate. Unstained = "unstain" in the name ("US" often means unstimulated, a stained well). A well
# recorded more than once counts once: only its last recording (earlier_recording).
list_samples <- function(dir) {
  check_unmix_complete(dir)
  f <- experiment_fcs(dir)
  rel <- substring(f, nchar(dir) + 2)   # plain prefix: () or + in paths are fine
  k <- !grepl("_AutoSpectral_QC|_gating|controls_used", rel) & (dirname(f) != dir | !is_autospectral(dir)) &   # SpectroFlo exports are often flat
       !grepl("Beads|Water|cell control", basename(f), ignore.case = TRUE)
  f <- f[k]; rel <- rel[k]; k <- !earlier_recording(rel)
  data.frame(path = f[k], rel = rel[k], unstained = grepl("unstain", basename(f[k]), ignore.case = TRUE), batch = rep(NA_character_, sum(k)))
}

# ---- study: several unmixed experiments (batches) gated as one -----------------------------------------------
# A study folder holds study.csv (columns batch, dir: one row per unmixed experiment folder) and its own _gating/.
# Files are keyed "<batch>/<rel in that batch>", so per-file overrides, caches and outputs work as for one experiment;
# "<batch>/" (trailing slash) stands for the batch's pooled stained files. Gate positions are layered:
# study (st$gates, st$geom) <- batch (st$gate_batch[[b]], st$geom_batch[[b]]) <- file (st$overrides, st$geom_override).
STUDY_FILE <- "study.csv"
is_study <- function(dir) file.exists(output_path(dir, STUDY_FILE))
# Batch folders are stored relative to the study folder when inside it or beside it ("../Run 1_AutoSpectral"), so the
# whole tree can be moved or copied; else absolute. read_study: dir = the folder found (stored path, else a folder of that
# name in or beside the study folder), stored = as written in study.csv.
rel_dir <- function(path, base) {   # NA when path is neither below base nor below base's parent
  p <- strsplit(normalizePath(path, mustWork = FALSE), "/", fixed = TRUE)[[1]]; b <- strsplit(normalizePath(base, mustWork = FALSE), "/", fixed = TRUE)[[1]]
  k <- 0; while (k < min(length(p), length(b)) && p[k + 1] == b[k + 1]) k <- k + 1
  up <- length(b) - k; if (k < 2 || up > 1 || k == length(p)) return(NA_character_)
  paste(c(rep("..", up), p[-seq_len(k)]), collapse = "/") }
find_batch <- function(stored, study) {
  abs <- grepl("^(/|~)", stored); nm <- basename(stored)
  cand <- c(if (abs) path.expand(stored) else file.path(study, stored), file.path(study, nm), file.path(dirname(study), nm))
  k <- which(dir.exists(cand))[1]; if (is.na(k)) cand[1] else sub("/+$", "", normalizePath(cand[k])) }
resolve_study <- function(b, dir) {
  if (!is.data.frame(b) || !all(c("batch", "dir") %in% names(b))) stop("Invalid study batch list.")
  b <- b[c("batch", "dir")]
  if (!is.character(b$batch) || !is.character(b$dir) || anyNA(b) ||
      any(!nzchar(b$batch) | grepl("/", b$batch, fixed = TRUE) | !nzchar(b$dir)) || anyDuplicated(b$batch))
    stop("Study batches must have unique names and valid folder paths.")
  b$stored <- b$dir
  b$dir <- vapply(b$stored, find_batch, "", study = dir, USE.NAMES = FALSE)
  b
}
read_study <- function(dir) resolve_study(read.csv(output_path(dir, STUDY_FILE), colClasses = "character"), dir)
write_study <- function(dir, b) {   # b: batch, dir (found folders); rewritten only when it changes
  d <- data.frame(batch = b$batch, dir = vapply(b$dir, function(x) { r <- rel_dir(x, dir); if (is.na(r)) x else r }, "", USE.NAMES = FALSE))
  f <- output_path(dir, STUDY_FILE); old <- if (file.exists(f)) tryCatch(read.csv(f, colClasses = "character"), error = function(e) NULL)
  if (!identical(old[c("batch", "dir")], d)) atomic_write(f, function(tmp) write.csv(d, tmp, row.names = FALSE)); invisible(d) }
new_study <- function(dir) if (!is_study(dir)) write_study(dir, data.frame(batch = character(), dir = character()))
study_with_batch <- function(b, bdir) {
  bdir <- sub("/+$", "", normalizePath(bdir))
  if (bdir %in% b$dir) stop("That folder is already batch ", b$batch[b$dir == bdir], ".")
  nm <- gsub("[^A-Za-z0-9_.-]+", "_", sub("_AutoSpectral$", "", basename(bdir))); n0 <- nm; k <- 1
  while (nm %in% b$batch) { k <- k + 1; nm <- paste0(n0, "_", k) }
  rbind(b[c("batch", "dir")], data.frame(batch = nm, dir = bdir))
}
add_batch <- function(dir, bdir) {
  b <- study_with_batch(read_study(dir), bdir)
  write_study(dir, b)
  tail(b$batch, 1)
}
study_samples <- function(b) do.call(rbind, lapply(seq_len(nrow(b)), function(i) {
  s <- list_samples(b$dir[i]); if (nrow(s)) { s$rel <- paste0(b$batch[i], "/", s$rel); s$batch <- b$batch[i] }; s }))
is_brel <- function(rel) length(rel) == 1 && endsWith(rel, "/")   # "<batch>/" = a batch's pooled files
batch_of <- function(rel) if (length(rel) && nzchar(rel)) sub("/.*", "", rel)
# where rel's own gates live in st: c(field, key). kind "gates" = debris / singlet / live, "geom" = gating tree
own_slot <- function(rel, kind) if (is_brel(rel)) c(c(gates = "gate_batch", geom = "geom_batch")[[kind]], batch_of(rel)) else
  c(c(gates = "overrides", geom = "geom_override")[[kind]], rel)
# batch b's own gates become the study's (gids: tree gates of the open strategy; steps: debris / singlet / live)
promote_batch <- function(st, b, gids = character(), steps = character()) {
  g <- st$geom_batch[[b]][intersect(gids, names(st$geom_batch[[b]]))]; s <- st$gate_batch[[b]][intersect(steps, names(st$gate_batch[[b]]))]
  st$geom[names(g)] <- g; st$gates[names(s)] <- s
  if (length(g)) st$geom_batch[[b]][names(g)] <- NULL
  if (length(s)) st$gate_batch[[b]][names(s)] <- NULL
  st
}
# an experiment's own state.rds -> the start of a study whose batch b is that experiment: file keys get "b/" in front
prefix_rels <- function(st, b) {
  pf <- function(l) if (length(l)) setNames(l, paste0(b, "/", names(l))) else l
  ps <- function(v) ifelse(nzchar(v), paste0(b, "/", v), v)
  fx <- function(s) { s$geom_override <- pf(s$geom_override)
    if (length(s$layout)) s$layout$sample <- ps(s$layout$sample)
    if (length(s$figs)) s$figs <- lapply(s$figs, function(F) { F$panels <- lapply(F$panels, function(p) { if (!is.null(p$sample)) p$sample <- ps(p$sample)
      p$layers <- lapply(p$layers, function(l) { if (!is.null(l$sample)) l$sample <- ps(l$sample); l }); p }); F }); s }
  st <- fx(st); st$overrides <- pf(st$overrides)   # NULL stays NULL: st$strat would partial-match an empty st$strats
  if (length(st$strats)) st$strats <- lapply(st$strats, function(s) if (length(s)) fx(s) else s)
  st$unstained_raw <- NULL; st   # rebuilt from every batch's unstained files
}
# TRUE for a file that is an earlier recording of a well recorded again later: same folder and name, older time
# stamp (SpectroFlo names files <name>_YYYY_MM_DD_HH_MM_SS.fcs; this app's unmixed copies add " AutoSpectral").
# Same function in unmix_engine.R.
earlier_recording <- function(rel) {
  stamp <- "_([0-9]{4}(_[0-9]{2}){5})( AutoSpectral)?\\.fcs$"
  has <- grepl(stamp, rel, ignore.case = TRUE)
  key <- ifelse(has, sub(stamp, "", rel, ignore.case = TRUE), rel)
  when <- ifelse(has, sub(paste0(".*", stamp), "\\1", rel, ignore.case = TRUE), "")
  o <- order(key, when, decreasing = TRUE); out <- logical(length(rel)); out[o] <- duplicated(key[o])
  out & has
}
read_raw <- function(f) if (HAVE_FLOWCORE) exprs(read.FCS(f, transformation = FALSE, truncate_max_range = FALSE)) else
  AutoSpectral::readFCS(f)
# nearest Unstained: same folder, else parent folders, else any in the experiment
find_unstained <- function(f, s, dir) {
  u <- s$path[s$unstained]; d <- dirname(f)
  repeat { k <- u[dirname(u) == d]; if (length(k)) return(k[1]); if (d == dir || d == dirname(d)) return(u[1]); d <- dirname(d) }
}
# files pooled into the concatenated sample: fully stained only. Unstained and FMO wells differ spectrally / lack a
# marker and would add false populations to it; they are still gated (same gates) and can be shown on their own.
merge_set <- function(s) s[!s$unstained & !grepl("FMO", basename(s$rel), ignore.case = TRUE), ]
# Concatenated sample, tagged with file index: every event with on-scale scatter from every
# file in s. More than `cap` in total: down-sampled to cap, an equal share per file (a file with fewer events than
# its share gives all of them, the rest of its share goes to the others). cols: columns kept (NULL = all).
# attr "files" = rel paths used, "cap" = cap, "total" = events in those files, "stamp" = their sizes and times
# (file_stamp), so a folder unmixed again into the same place is concatenated again.
# cached: a function(i) giving file i's 50k subsample (file_sub), used for a study, so adding a batch reads only its files
merge_sample <- function(s, cap = MERGE_CAP, cols = NULL, progress = function(i, n, f) NULL, cached = NULL) {
  n <- vapply(s$path, fcs_events, 0); if (!is.null(cached)) n <- pmin(n, 5e4); k <- fair_share(n, cap)
  one <- function(i) { if (is.null(cached)) return(file_events(s$path[i], k[i], cols))
    x <- cached(i); if (!is.null(cols)) x <- x[, intersect(cols, colnames(x)), drop = FALSE]; x[sort(sample(nrow(x), min(k[i], nrow(x)))), , drop = FALSE] }
  out <- lapply(seq_len(nrow(s)), function(i) {
    progress(i, nrow(s), s$rel[i])
    x <- one(i)
    cbind(x, .file = rep.int(i, nrow(x)))
  })
  structure(do.call(rbind, out), files = s$rel, cap = cap, total = sum(n), stamp = file_stamp(s$path))
}
file_stamp <- function(f) paste(normalizePath(f, mustWork = FALSE), file.size(f), as.numeric(file.mtime(f)))   # changes when a file is written again
# _gating/merged.rds: the concatenated sample stored as 4-byte floats (the precision of the FCS files), half the size
save_merged <- function(M, f) atomic_write(f, function(tmp) saveRDS(list(v = writeBin(as.vector(M), raw(), size = 4), dim = dim(M), dimnames = dimnames(M),
                                           files = attr(M, "files"), cap = attr(M, "cap"), total = attr(M, "total"), stamp = attr(M, "stamp")), tmp, compress = FALSE))
load_merged <- function(f) {   # NULL if unreadable; a plain matrix from an older version is returned as it is (and rebuilt)
  r <- tryCatch(read_rds_data(f), error = function(e) NULL); if (!is.list(r) || is.null(r$v)) return(r)
  structure(matrix(readBin(r$v, "double", prod(r$dim), size = 4), r$dim[1], r$dim[2], dimnames = r$dimnames),
            files = r$files, cap = r$cap, total = r$total, stamp = r$stamp)
}
# events to take from each file: all of them if the total fits in cap, else equal shares (see merge_sample)
fair_share <- function(n, cap) {
  if (sum(n) <= cap) return(n)
  k <- numeric(length(n)); open <- seq_along(n); left <- cap
  repeat {
    q <- floor(left / length(open)); small <- open[n[open] <= q]
    if (!length(small)) { k[open] <- q; return(k) }
    k[small] <- n[small]; left <- left - sum(n[small]); open <- setdiff(open, small)
  }
}
# events in an FCS file, from $TOT in its TEXT segment (reads the header only); reads the whole file if that fails
fcs_events <- function(f) {
  tot <- function() {
    con <- file(f, "rb"); on.exit(close(con))
    h <- rawToChar(readBin(con, "raw", 58)); b <- as.numeric(substr(h, 11, 18)); e <- as.numeric(substr(h, 19, 26))
    seek(con, b); txt <- rawToChar(readBin(con, "raw", e - b + 1))
    d <- gsub("([][{}()+*.^$|?\\\\])", "\\\\\\1", substr(txt, 1, 1))   # the delimiter, escaped for the regex
    as.numeric(regmatches(txt, regexec(paste0(d, "\\$TOT", d, "\\s*([0-9]+)"), txt, ignore.case = TRUE))[[1]][2])
  }
  n <- tryCatch(tot(), error = function(e) NA_real_)
  if (length(n) == 1 && is.finite(n)) n else nrow(read_raw(f))
}
# every event of one file with on-scale scatter, at most n (random, kept in acquisition order); cols as merge_sample
file_events <- function(f, n = MERGE_CAP, cols = NULL) {
  x <- read_raw(f); if (!is.null(cols)) x <- x[, intersect(cols, colnames(x)), drop = FALSE]
  x <- x[x[, "FSC-A"] < SAT & x[, "SSC-A"] < SAT & x[, "FSC-A"] > 0, , drop = FALSE]
  if (nrow(x) > n) x <- x[sort(sample(nrow(x), n)), , drop = FALSE]
  x
}

# 50k-event subsample of one file, cached in <dir>/_gating/sub/ (review grids, per-file editors)
file_sub <- function(dir, rel, n = 5e4, path = file.path(dir, rel)) {   # path: the FCS file (in a study, inside its batch folder)
  f <- output_path(dir, "_gating/sub", paste0(file_key(rel), ".rds"))   # older caches (name without the hash) are just rebuilt
  if (file.exists(f) && file.mtime(f) >= file.mtime(path)) { x <- tryCatch(read_rds_data(f), error = function(e) NULL); if (is.matrix(x)) return(x) }   # cached unless the file was unmixed again
  x <- read_raw(path); x <- x[x[, "FSC-A"] < SAT & x[, "SSC-A"] < SAT & x[, "FSC-A"] > 0, , drop = FALSE]
  x <- x[sample(nrow(x), min(n, nrow(x))), , drop = FALSE]
  output_path(dir, "_gating/sub", directory = TRUE); atomic_write(f, function(tmp) saveRDS(x, tmp)); x
}

# unstained reference: events right of the debris valley, up to n per unstained file (raw; transformed on use)
unstained_raw <- function(s, n = 20000) {
  u <- s$path[s$unstained]
  setNames(lapply(u, function(f) { x <- read_raw(f); x <- x[x[, "FSC-A"] < SAT & x[, "SSC-A"] < SAT & x[, "FSC-A"] > 0, , drop = FALSE]
    x <- x[in_gate(x, suggest_debris(x), list()), , drop = FALSE]; x[sample(nrow(x), min(n, nrow(x))), , drop = FALSE] }), u)
}

# ---- post-unmixing compensation -----------------------------------------------------------------------------
# AutoSpectral leaves small residual spill. K (panel channels x panel channels, 0 = AutoSpectral as is):
# corrected[, i] = raw[, i] + sum_j raw[, j] * K[j, i], i.e. K[j, i] = fraction of channel j added to channel i.
empty_comp <- function(ch) matrix(0, length(ch), length(ch), dimnames = list(ch, ch))
apply_comp <- function(x, K) { if (is.null(K) || !any(K != 0)) return(x); ch <- rownames(K); x[, ch] <- x[, ch] + x[, ch] %*% K; x }
comp_of <- function(st) if (!isFALSE(st$comp_on)) st$comp   # NULL = correction switched off
write_comp <- function(st, dir) { K <- st$comp; dimnames(K) <- list(names(st$panel)[match(rownames(K), st$panel)], names(st$panel)[match(colnames(K), st$panel)])
  atomic_write(output_path(dir, "_gating/postcomp.csv"), function(tmp) write.csv(K, tmp)) }   # rows = from (spills), columns = into (corrected)
# edited pairs (a pair = both directions between two channels) and the largest |k|; 0 / 0 when nothing is set
comp_summary <- function(K) { if (is.null(K) || !length(K)) return(list(pairs = 0L, max = 0))
  nz <- K != 0 | t(K != 0); list(pairs = sum(nz[upper.tri(nz)]), max = max(abs(K))) }
COMP_STRONG <- 0.05   # |k| above this: a large edit, almost certainly a wrong spectrum rather than residual spill

# ---- transforms ----------------------------------------------------------------------------------------------
tf <- function(v, var, cof) if (var %in% SCATTER) log10(pmax(v, 1e3)) else asinh(v / cof[[var]])
suggest_cofactor <- function(us, ch) {   # 3 x robust SD of the unstained, snapped to the offered grid
  c3 <- pmax(3 * apply(us[, ch, drop = FALSE], 2, mad, na.rm = TRUE), 100); names(c3) <- ch   # cofactors are keyed by channel
  c3[!is.finite(c3)] <- 3000   # no usable unstained events for a channel: a middle cofactor
  vapply(c3, function(v) COFACTORS[which.min(abs(log(COFACTORS / v)))], 0)
}
# ur: unstained events per file, grp: each file's batch. Suggested per batch, then the widest per channel: too small a
# cofactor splits a broad negative into two false populations, too large only squashes dim positives a little.
suggest_widest <- function(ur, grp, ch) do.call(pmax, lapply(split(ur, grp), function(u) suggest_cofactor(do.call(rbind, u), ch)))
# from stained live cells x: their negatives are wider than the unstained's (spillover spreading). Unmixed negatives
# sit around 0, so the events below 0 are their lower half: 3 x the RMS of those, snapped to the grid. NA for a
# channel with fewer than 200 events below 0 (e.g. a marker every cell carries): the unstained suggestion stands.
suggest_cofactor_stained <- function(x, ch) vapply(setNames(ch, ch), function(c) {
  v <- x[, c]; n <- v[is.finite(v) & v < 0]; if (length(n) < 200) return(NA_real_)
  COFACTORS[which.min(abs(log(COFACTORS / max(3 * sqrt(mean(n^2)), 100))))] }, 0)
# suggestion = the wider of the two per channel (a too-small cofactor splits a broad negative into two)
combine_cof <- function(us, stained) { k <- intersect(names(stained)[is.finite(stained)], names(us))
  us[k] <- pmax(us[k], stained[k]); us }

# ---- densities -----------------------------------------------------------------------------------------------
peaks <- function(v, minh = 0.05) {
  d <- density(v, n = 512, adjust = 1.5)
  pk <- which(diff(sign(diff(d$y))) == -2) + 1; list(d = d, pk = pk[d$y[pk] >= minh * max(d$y)])
}
# valley between the negative peak (nearest neg0) and a positive peak >= 1 unit above it: the tallest such peak
# (pick = "tallest"), the first one ("first": CD45, keeps CD45-dim granulocytes), or the brightest one ("last":
# valley just below it, e.g. CD14 monocytes above CD14-dim granulocytes). NA if unimodal (or, for "first", no peak within 1.5 of neg0).
valley <- function(v, neg0 = 0, pick = "tallest") {
  v <- v[is.finite(v)]; if (length(v) > 5e4) v <- sample(v, 5e4); if (length(v) < 50) return(NA)
  p <- peaks(v); px <- p$d$x[p$pk]; if (length(px) < 2) return(NA)
  n <- which.min(abs(px - neg0))
  if (pick == "first" && abs(px[n] - neg0) > 1.5) return(NA)   # CD45 after debris removal: may be no negative population
  up <- which(px >= px[n] + 1); if (!length(up)) return(NA)
  q <- switch(pick, first = up[1], last = up[length(up)], up[which.max(p$d$y[p$pk[up]])])
  lo <- if (pick == "last") max(which(px < px[q] - 1), n) else n   # "last": from the nearest peak >= 1 unit below it
  i <- p$pk[lo]:p$pk[q]; p$d$x[i][which.min(p$d$y[i])]
}
# per-bin modal y over 20 quantile bins of x (sel): returns bin centres and modes, used to draw trend-following gates
bin_modes <- function(y, x, sel) {
  br <- unique(quantile(x[sel], 0:20 / 20)); bin <- cut(x[sel], br, include.lowest = TRUE)
  md <- tapply(y[sel], bin, function(v) if (length(v) > 10) { d <- density(v); d$x[which.max(d$y)] } else median(v))
  b <- data.frame(x = (head(br, -1) + br[-1]) / 2, mode = as.numeric(md))[!is.na(md), ]
  r <- range(x[sel]); r <- r + c(-.05, .05) * diff(r)   # pad to the data extremes so gates built on it don't clip them
  rbind(data.frame(x = r[1], mode = b$mode[1]), b, data.frame(x = r[2], mode = b$mode[nrow(b)]))
}

# ---- polygons ------------------------------------------------------------------------------------------------
# gate = list(x, y = vertices, xvar, yvar); coordinates are in transformed space (log10 scatter, asinh markers)
# ray casting. Only points inside the gate's bounding box are tested, sorted by y, so each edge tests just the points
# level with it: cost grows with the number of points, not points x vertices (a freehand polygon on 500k events).
pip <- function(px, py, g) {
  inside <- logical(length(px)); n <- length(g$x); if (n < 3) return(inside)
  k <- which(px >= min(g$x) & px <= max(g$x) & py >= min(g$y) & py <= max(g$y)); if (!length(k)) return(inside)
  if (n <= 8) {                                                    # few vertices: every point against every edge
    xs <- px[k]; ys <- py[k]; hit <- logical(length(k)); j <- n
    for (i in seq_len(n)) {
      xi <- g$x[i]; yi <- g$y[i]; xj <- g$x[j]; yj <- g$y[j]; j <- i
      hit <- xor(hit, ((yi > ys) != (yj > ys)) & (xs < (xj - xi) * (ys - yi) / (yj - yi) + xi))
    }
    inside[k] <- hit; return(inside)
  }
  k <- k[order(py[k])]; ys <- py[k]; xs <- px[k]; hit <- logical(length(k)); j <- n
  for (i in seq_len(n)) {
    xi <- g$x[i]; yi <- g$y[i]; xj <- g$x[j]; yj <- g$y[j]; j <- i
    if (yi == yj) next                                             # horizontal edge: never crossed
    s <- findInterval(min(yi, yj), ys, left.open = TRUE) + 1; e <- findInterval(max(yi, yj), ys, left.open = TRUE)
    if (e < s) next                                                # points with min(yi, yj) <= y < max(yi, yj): s..e
    r <- s:e; hit[r] <- xor(hit[r], xs[r] < (xj - xi) * (ys[r] - yi) / (yj - yi) + xi)
  }
  inside[k] <- hit; inside
}
in_gate <- function(x, g, cof) pip(tf(x[, g$xvar], g$xvar, cof), tf(x[, g$yvar], g$yvar, cof), g)

suggest_debris <- function(x) {   # FSC-A/SSC-A: everything right of the FSC valley
  lf <- log10(pmax(x[, "FSC-A"], 1e3)); ls <- log10(pmax(x[, "SSC-A"], 1e3))
  d <- density(lf, n = 1024, adjust = 0.7); i <- d$x >= DEBRIS_WIN[1] & d$x <= DEBRIS_WIN[2]; cx <- d$x[i][which.min(d$y[i])]
  list(x = c(cx, 6.65, 6.65, cx), y = c(min(ls), min(ls), 6.65, 6.65), xvar = "FSC-A", yvar = "SSC-A")
}
suggest_singlet <- function(x, keep) {   # FSC-A/FSC-H band: bin mode of log(H/A) +/- 4 SD of the upper (doublet-free) half
  la <- log10(pmax(x[, "FSC-A"], 1e3)); r <- log10(pmax(x[, "FSC-H"], 1e3)) - la
  # Doublets sit ~log10(2) = 0.3 below singlets in log(H/A). The singlet ratio is the highest-ratio density peak holding
  # >= 20% of the tallest; bin modes are taken only from events above it - 0.15, so bins where doublets outnumber
  # singlets (high FSC-A) still follow the singlets.
  d <- density(r[keep], n = 512); pk <- which(diff(sign(diff(d$y))) == -2) + 1; pk <- pk[d$y[pk] >= .2 * max(d$y)]
  sm <- if (length(pk)) d$x[max(pk)] else d$x[which.max(d$y)]; s1 <- keep & r >= sm - .15
  b <- bin_modes(r, la, if (sum(s1) >= 200) s1 else keep); res <- r[keep] - approx(b$x, b$mode, la[keep], rule = 2)$y
  k <- 4 * sqrt(mean(res[res > 0]^2)); lo <- b$mode - k; hi <- b$mode + k
  list(x = c(b$x, rev(b$x)), y = c(b$x + lo, rev(b$x + hi)), xvar = "FSC-A", yvar = "FSC-H")
}
# LIVE/DEAD: vertical cut on LD (drawn against any yvar: CD3 by default, or SSC-A). Live = the tallest LD peak; dead
# cells are brighter. Cut at the first valley right of it, else at its shoulder (5-day cultures: dead cells are a
# shoulder, not a peak), else keep everything (fresh blood: different cell types sit at different LD, none dead).
dead_cut <- function(v) {
  d <- density(v, n = 512, adjust = 1); y <- d$y; ip <- which.max(y); f1 <- c(diff(y), 0)
  ja <- (ip + 1):length(y); if (length(ja) < 3) return(NA)
  # valley search over the whole right side, including an empty gap between well-separated live and dead peaks
  for (k in ja[which(f1[ja - 1] < 0 & f1[ja] >= 0)]) {   # valley, counted only if a real peak (>= 2% of live height, >= 1% of events, >= 1.05x the dip) follows
    up <- k:length(y); top <- max(y[up[cumsum(c(0, diff(y[up])) < 0) == 0]])
    if (top >= .02 * y[ip] && top >= 1.05 * y[k] && mean(v > d$x[k]) >= .01) {   # a peak >= 2% of live holding >= 1% of events; in a flat empty gap, cut midway along the lowest stretch
      g <- (ip + 1):k; lo <- g[y[g] <= min(y[g]) + .01 * y[ip]]; return(d$x[round(mean(range(lo)))])
    }
  }
  j <- ja[y[ja] >= .02 * y[ip]]; if (length(j) < 3) return(NA)   # shoulder search: only where there is density
  j <- j[j > j[which.min(f1[j])]]                     # shoulder: past the steepest descent, the slope flattens again
  sh <- j[which(diff(sign(diff(f1[j]))) == -2) + 1]
  sh <- sh[f1[sh] > .3 * min(f1) & y[sh] >= .05 * y[ip]]
  sh <- sh[vapply(sh, function(k) min(f1[j[j > k]], 0) <= f1[k] + .2 * min(f1), TRUE)]   # ...and steepens again (a Gaussian tail never does)
  if (length(sh)) d$x[sh[1]] else NA
}
suggest_live <- function(x, keep, cof, ldvar, yvar = "SSC-A") {
  ld <- tf(x[keep, ldvar], ldvar, cof); ct <- dead_cut(ld); if (is.na(ct)) ct <- max(ld) + 1
  lo <- min(ld) - 1; list(x = c(lo, ct, ct, lo), y = c(-100, -100, 100, 100), xvar = ldvar, yvar = yvar)
}

# ---- gating tree ----------------------------------------------------------------------------------------------
# st$tree: one row per population, parents before children:
#   population, parent ("Live" or an earlier population), x, y (axes: panel marker or FSC-A / FSC-H / SSC-A / SSC-H),
#   shape (rect | poly | quad), quad (quadrant children: "++", "+-", "-+", "--" = side of x then y), gid (gate id;
#   the four children of one quadrant share it).
# Geometry per gid, in transformed units: rect list(x0, x1, y0, y1) (+-Inf = unbounded), poly list(x, y), quad
# list(cx, cy). st$geom = merged gates (every file); st$geom_override[[file]][[gid]] = that file only.
TREE_COLS <- c("population", "parent", "x", "y", "shape", "quad", "gid")
empty_tree <- function() data.frame(matrix(character(), 0, length(TREE_COLS), dimnames = list(NULL, TREE_COLS)))
axis_val <- function(x, v, st) if (v %in% SCATTER) log10(pmax(x[, v], 1e3)) else asinh(x[, st$panel[[v]]] / st$cof[[st$panel[[v]]]])
layer <- function(r, o) { if (length(o)) r[names(o)] <- o; r }   # gates of a lower level replace those above
geom_for <- function(st, rel = NULL) if (is.null(rel)) st$geom else layer(layer(st$geom, st$geom_batch[[batch_of(rel)]]), st$geom_override[[rel]])
descendants <- function(t, p) { k <- t$population[t$parent %in% p]; if (length(k)) c(k, descendants(t, k)) else character() }
new_gid <- function(t) paste0("g", max(c(0, suppressWarnings(as.integer(sub("^g", "", t$gid)))), na.rm = TRUE) + 1)
# copy populations `pops`, each with everything gated below it, to under `to`: new gates on the same axes, same shape and
# position (the all-files gate; per-file overrides stay with the originals). The source parent's name in a copied name is
# swapped for `to` ("MET+ CD8+" from CD8+ onto CD4+ -> "MET+ CD4+"), else " in <to>" is added; clashes get " 2", " 3"...
copy_gates <- function(st, pops, to) {
  t <- st$tree; pops <- setdiff(intersect(pops, t$population), to); pops <- pops[!pops %in% descendants(t, pops)]
  r <- t[t$population %in% c(pops, descendants(t, pops)), ]   # tree order: parents first
  nm <- r$population; if (to != "Live") for (s in setdiff(t$parent[t$population %in% pops], "Live"))   # whole words only: "CD4T" keeps its T
    nm <- gsub(paste0("(?<!\\S)", gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", s), "(?!\\S)"), to, nm, perl = TRUE)
  nm <- ifelse(nm == r$population, paste(r$population, "in", to), nm)
  for (i in seq_along(nm)) { b <- nm[i]; k <- 1; while (nm[i] %in% c("Live", t$population, nm[seq_len(i - 1)])) { k <- k + 1; nm[i] <- paste(b, k) } }
  ng <- character()   # one new gid per copied gate (a quadrant's children keep sharing one)
  for (gd in unique(r$gid)) { ng[gd] <- new_gid(data.frame(gid = c(t$gid, ng))); st$geom[[ng[[gd]]]] <- st$geom[[gd]] }
  r$parent <- unname(ifelse(r$population %in% pops, to, setNames(nm, r$population)[r$parent])); r$gid <- unname(ng[r$gid])
  for (i in seq_len(nrow(r))) if (!is.null(st$axes[[r$population[i]]])) st$axes[[nm[i]]] <- st$axes[[r$population[i]]]
  r$population <- nm; st$tree <- rbind(t, r); list(st = st, new = nm)
}
in_shape <- function(xv, yv, shape, q, gm) switch(shape,
  rect = xv >= gm$x0 & xv <= gm$x1 & yv >= gm$y0 & yv <= gm$y1,
  poly = pip(xv, yv, gm),
  quad = (xv > gm$cx) == (substr(q, 1, 1) == "+") & (yv > gm$cy) == (substr(q, 2, 2) == "+"))
# a gate with X and Y swapped (for a plot drawn with the axes flipped); its own inverse. Quadrant names: rev_quad
tgeom <- function(shape, gm) switch(shape, rect = list(x0 = gm$y0, x1 = gm$y1, y0 = gm$x0, y1 = gm$x1),
                                    poly = list(x = gm$y, y = gm$x), quad = list(cx = gm$cy, cy = gm$cx))
rev_quad <- function(q) ifelse(nchar(q) == 2, paste0(substr(q, 2, 2), substr(q, 1, 1)), q)
# new cofactor for channel ch: every gate drawn on it is moved so it keeps the same raw-intensity edges
# (u -> asinh(old * sinh(u) / new)). Polygon edges between vertices are straight in the new scale, so a polygon
# changes very slightly; rectangles and quadrants keep exactly the same events.
recof <- function(st, ch, new) {
  old <- st$cof[[ch]]; if (isTRUE(all.equal(old, new))) return(st)
  f <- function(u) asinh(old * sinh(u) / new)
  fx <- function(gm, k) { for (n in intersect(names(gm), list(c("x0", "x1", "x", "cx"), c("y0", "y1", "y", "cy"))[[k]])) gm[[n]] <- f(gm[[n]]); gm }
  t <- st$tree; mk <- names(st$panel)[st$panel == ch]
  for (k in 1:2) for (gid in unique(t$gid[t[[c("x", "y")[k]]] %in% mk])) {
    if (!is.null(st$geom[[gid]])) st$geom[[gid]] <- fx(st$geom[[gid]], k)
    for (r in names(st$geom_override)) if (!is.null(st$geom_override[[r]][[gid]])) st$geom_override[[r]][[gid]] <- fx(st$geom_override[[r]][[gid]], k)
    for (b in names(st$geom_batch)) if (!is.null(st$geom_batch[[b]][[gid]])) st$geom_batch[[b]][[gid]] <- fx(st$geom_batch[[b]][[gid]], k)
  }
  sg <- function(gt) { if (identical(gt$xvar, ch)) gt$x <- f(gt$x); if (identical(gt$yvar, ch)) gt$y <- f(gt$y); gt }   # debris / singlet / live
  st$gates <- lapply(st$gates, function(gt) if (is.list(gt)) sg(gt) else gt)
  for (r in names(st$overrides)) st$overrides[[r]] <- lapply(st$overrides[[r]], function(gt) if (is.list(gt)) sg(gt) else gt)
  for (b in names(st$gate_batch)) st$gate_batch[[b]] <- lapply(st$gate_batch[[b]], function(gt) if (is.list(gt)) sg(gt) else gt)
  st$cof[[ch]] <- new; st
}

# x: raw matrix of Live events -> logical matrix, one column per population
gate_tree <- function(x, t, geom, st) {
  M <- matrix(FALSE, nrow(x), nrow(t), dimnames = list(NULL, t$population)); cache <- list()
  v <- function(a) { if (is.null(cache[[a]])) cache[[a]] <<- axis_val(x, a, st); cache[[a]] }
  for (i in seq_len(nrow(t))) {
    gm <- geom[[t$gid[i]]]; if (is.null(gm)) next
    if (t$parent[i] == "Live") { M[, i] <- in_shape(v(t$x[i]), v(t$y[i]), t$shape[i], t$quad[i], gm); next }
    k <- which(M[, t$parent[i]])                                    # only the parent's events are tested
    if (length(k)) M[k, i] <- in_shape(v(t$x[i])[k], v(t$y[i])[k], t$shape[i], t$quad[i], gm)
  }
  M
}
# quadrant centre at the density valley of each axis (median if unimodal)
suggest_quad <- function(xv, yv) {
  cut <- function(v) { c0 <- valley(v, quantile(v, .05, names = FALSE)); if (is.na(c0)) median(v) else c0 }
  list(cx = cut(xv), cy = cut(yv))
}

# geometry <-> text, for templates and gates_used.csv
geom_str <- function(shape, gm) if (is.null(gm)) "" else switch(shape,   # "": a gate without a position yet
  rect = paste(signif(c(gm$x0, gm$x1, gm$y0, gm$y1), 5), collapse = ";"),
  quad = paste(signif(c(gm$cx, gm$cy), 5), collapse = ";"),
  poly = paste(paste(signif(gm$x, 5), collapse = ","), paste(signif(gm$y, 5), collapse = ","), sep = ";"))
str_geom <- function(shape, s) { if (is.na(s) || !nzchar(s)) return(NULL); p <- strsplit(s, ";")[[1]]; switch(shape,
  rect = as.list(setNames(as.numeric(p), c("x0", "x1", "y0", "y1"))),
  quad = list(cx = as.numeric(p[1]), cy = as.numeric(p[2])),
  poly = list(x = as.numeric(strsplit(p[1], ",")[[1]]), y = as.numeric(strsplit(p[2], ",")[[1]]))) }

# Template CSV (templates/): TREE_COLS + geom (gate positions from the experiment it was saved from; cofactors
# differ between experiments, so check every gate). Old templates (xgate / ygate / method, no positions) still load:
# their rectangles are suggested from density valleys on `x` (merged Live events) by suggest_tree().
write_template <- function(st, f) {
  t <- st$tree; t$geom <- vapply(seq_len(nrow(t)), function(i) geom_str(t$shape[i], st$geom[[t$gid[i]]]), "")
  atomic_write(f, function(tmp) write.csv(t, tmp, row.names = FALSE, na = ""))
}
read_template <- function(f, x, st, us = NULL) {
  t <- read.csv(f, stringsAsFactors = FALSE, colClasses = "character", na.strings = character()); t[is.na(t)] <- ""
  t$x <- axis_case(t$x, st$panel); t$y <- axis_case(t$y, st$panel)
  if ("shape" %in% names(t)) {
    k <- !duplicated(t$gid)
    return(list(tree = t[TREE_COLS], geom = setNames(lapply(which(k), function(i) str_geom(t$shape[i], t$geom[i])), t$gid[k])))
  }
  t$method[t$method == ""] <- "tallest"
  r <- suggest_tree(x, t, st, us); gid <- paste0("g", seq_len(nrow(t)))
  list(tree = data.frame(t[c("population", "parent", "x", "y")], shape = "rect", quad = "", gid = gid),
       geom = setNames(r[t$population], gid))
}
template_axes <- function(f) { t <- read.csv(f, colClasses = "character"); unique(c(t$x, t$y)) }
# template marker -> this panel's spelling, ignoring case (MET vs met); unmatched names pass through unchanged
axis_case <- function(v, panel) { n <- c(names(panel), SCATTER); i <- match(tolower(v), tolower(n)); ifelse(is.na(i), v, n[i]) }
# ---- Pear workspace.json: the analysis as plain text, beside the FCS files ------------------------------------------
# _gating/state.rds is the fast copy; "Pear workspace.json" in the folder itself is the durable one (any JSON reader, for
# decades): the state minus caches, written on every save. Encoding, exact for every value the state holds:
# named list = object; unnamed list = array; a vector = array of its values (Inf, -Inf, NaN, NA in number arrays as
# strings; NA elsewhere null). Anything else is tagged {"~R": type, "~v": values, "~a": attributes}: integers, vectors
# with names / dim, all-NA or empty vectors, data frames ("df": "~v" = the columns, "~n" = rows).
WS_FILE <- "Pear workspace.json"
PEAR_VERSION <- if (nzchar(Sys.getenv("PEAR_VERSION"))) Sys.getenv("PEAR_VERSION") else local({ f <- "../../Info.plist"   # the macOS app: Pear.app/Contents/Info.plist (this folder is Contents/Resources/app)
  x <- if (file.exists(f)) tryCatch(readLines(f, warn = FALSE), error = function(e) character()) else character(); i <- grep("CFBundleShortVersionString", x)
  if (length(i) && any(grepl("<string>Pear</string>", x))) sub(".*<string>(.*)</string>.*", "\\1", x[i[1] + 1]) else "development" })
WS_NUM <- c("Inf", "-Inf", "NaN", "NA")   # how non-finite numbers are written
ws_str <- function(v) { if (!length(v)) return(character()); v <- enc2utf8(as.character(v)); ok <- !is.na(v) & grepl("^[ -~]*$", v, useBytes = TRUE) & !grepl('["\\\\]', v, useBytes = TRUE)
  out <- paste0('"', v, '"'); if (all(ok)) return(out); out[!ok] <- ws_str1(v[!ok]); out }
ws_str1 <- function(v) vapply(v, function(x) {   # JSON strings, ASCII only (\u escapes): any locale reads them back
  if (is.na(x)) return("null"); cp <- utf8ToInt(x); if (anyNA(cp)) cp <- utf8ToInt(iconv(x, "latin1", "UTF-8"))
  big <- cp > 0xFFFF; if (any(big)) { k <- cp[big] - 0x10000; cp <- as.list(cp); cp[big] <- Map(c, 0xD800 + k %/% 1024, 0xDC00 + k %% 1024); cp <- unlist(cp) }
  ch <- ifelse(cp == 34, "\\\"", ifelse(cp == 92, "\\\\", ifelse(cp < 32 | cp > 126, sprintf("\\u%04x", cp), vapply(cp, function(c) intToUtf8(min(c, 126)), ""))))
  paste0('"', paste(ch, collapse = ""), '"') }, "", USE.NAMES = FALSE)
ws_json <- function(x, ind = "") {
  nx <- paste0(ind, "  ")
  obj <- function(k, v) if (!length(k)) "{}" else paste0("{\n", paste0(nx, ws_str(k), ": ", v, collapse = ",\n"), "\n", ind, "}")
  arr <- function(v) if (!length(v)) "[]" else paste0("[\n", paste0(nx, v, collapse = ",\n"), "\n", ind, "]")
  kids <- function(l, i = nx) vapply(l, ws_json, "", i, USE.NAMES = FALSE)
  vals <- function(v) { v <- unclass(v); attributes(v) <- NULL; paste0("[", paste(switch(typeof(v),
    double = { s <- sprintf("%.15g", v); i <- which(is.finite(v)); i <- i[as.numeric(s[i]) != v[i]]; s[i] <- sprintf("%.17g", v[i])
      s[is.na(v)] <- '"NA"'; s[is.nan(v)] <- '"NaN"'; s[v %in% Inf] <- '"Inf"'; s[v %in% -Inf] <- '"-Inf"'; s },
    integer = ifelse(is.na(v), "null", as.character(v)), character = ws_str(v), logical = ifelse(is.na(v), "null", ifelse(v, "true", "false")),
    stop("can't write a value of type ", typeof(v), " to ", WS_FILE)), collapse = ","), "]") }
  tag <- function(type, v, a = NULL) obj(c("~R", "~v", if (length(a)) "~a"), c(ws_str(type), v, if (length(a)) ws_json(a, nx)))
  okn <- function(n) !is.null(n) && !anyNA(n) && all(nzchar(n)) && !anyDuplicated(n) && !any(startsWith(n, "~"))
  if (is.null(x)) return("null")
  a <- attributes(x); n <- names(x); nnx <- paste0(nx, "  ")
  if (is.list(x)) {
    if (is.null(a)) return(arr(kids(x)))
    if (identical(names(a), "names") && okn(n)) return(obj(n, kids(x)))
    if (identical(class(x), "data.frame") && setequal(names(a), c("names", "class", "row.names")) && okn(n)) {
      rn <- attr(x, "row.names"); auto <- identical(rn, seq_len(nrow(x)))
      return(obj(c("~R", "~n", "~v", if (!auto) "~rn"), c(ws_str("df"), nrow(x), ws_json(as.list(x), nx), if (!auto) ws_json(rn, nx)))) }
    return(tag("list", if (length(x)) paste0("[\n", paste0(nnx, kids(x, nnx), collapse = ",\n"), "\n", nx, "]") else "[]", a))
  }
  t <- c(double = "num", integer = "int", character = "chr", logical = "lgl")[typeof(x)]
  if (is.na(t)) stop("can't write a value of type ", typeof(x), " to ", WS_FILE)
  plain <- is.null(a) && length(x) > 0 && switch(t, num = TRUE, int = FALSE, lgl = !all(is.na(x)), chr = !all(x[!is.na(x)] %in% WS_NUM))
  if (plain) vals(x) else tag(t, vals(x), a)
}
ws_value <- function(j) {   # parsed JSON (jsonlite::parse_json) -> R value
  num <- function(e) if (is.null(e)) NA_real_ else if (is.numeric(e)) as.double(e) else
    switch(e, `Inf` = Inf, `-Inf` = -Inf, `NaN` = NaN, `NA` = NA_real_, stop("not a number: ", e))
  as_vec <- function(v, t) switch(t, num = vapply(v, num, 0), int = vapply(v, function(e) if (is.null(e)) NA_integer_ else as.integer(e), 0L),
    chr = vapply(v, function(e) if (is.null(e)) NA_character_ else as.character(e), ""), lgl = vapply(v, function(e) if (is.null(e)) NA else as.logical(e), NA),
    stop("unknown type ", t))
  if (is.null(j)) return(NULL)
  if (!is.list(j)) stop("unexpected value")
  if (!is.null(names(j))) {
    if (!"~R" %in% names(j)) return(lapply(j, ws_value))
    t <- j[["~R"]]; v <- j[["~v"]]
    if (identical(t, "df")) { x <- lapply(v, ws_value); n <- as.integer(j[["~n"]])
      return(structure(x, class = "data.frame", row.names = if (is.null(j[["~rn"]])) .set_row_names(n) else ws_value(j[["~rn"]]))) }
    x <- if (identical(t, "list")) lapply(v, ws_value) else as_vec(v, t)
    if (!is.null(j[["~a"]])) attributes(x) <- lapply(j[["~a"]], ws_value)
    return(x)
  }
  sc <- vapply(j, function(e) is.null(e) || (!is.list(e) && length(e) == 1), TRUE)
  if (!length(j) || !all(sc) || all(vapply(j, is.null, TRUE))) return(lapply(j, ws_value))
  k <- unlist(lapply(j, typeof)); s <- unlist(j[k == "character"])
  as_vec(j, if (any(k %in% c("integer", "double"))) "num" else if (any(k == "logical")) "lgl" else if (all(s %in% WS_NUM)) "num" else "chr")
}
# st minus caches (unstained events), with the batches of a study relative to its folder (write_study)
write_workspace <- function(dir, st, study = NULL) {
  st$unstained_raw <- NULL
  b <- if (length(study)) { d <- data.frame(batch = study$batch, dir = vapply(study$dir, function(x) { r <- rel_dir(x, dir); if (is.na(r)) x else r }, "", USE.NAMES = FALSE)); d }
  hd <- list(format = "Pear workspace", format_version = 2L, pear_version = PEAR_VERSION, saved = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    about = paste("The gating analysis of the FCS files in this folder (panel, cofactors, gates, gating tree, corrections, figures).",
                  "Pear reopens it from here when the folder is copied or moved. Copy the whole folder to share or archive it."))
  txt <- paste0("{\n", paste0("  ", ws_str(names(hd)), ": ", vapply(hd, function(v) if (is.character(v)) ws_str(v) else as.character(v), ""), ",\n", collapse = ""),
                if (!is.null(b)) paste0('  "study_batches": ', ws_json(b, "  "), ",\n"), '  "state": ', ws_json(st, "  "), "\n}\n")
  if (nchar(txt, type = "bytes") > 64 * 1024^2) stop("Workspace exceeds the 64 MiB save limit.")
  f <- output_path(dir, WS_FILE)
  previous <- output_path(dir, "Pear workspace.previous.json")
  current <- if (file.exists(f)) tryCatch(read_workspace(dir), error = identity)
  if (inherits(current, "pear_workspace_version")) stop(current)
  if (!is.null(current) && !inherits(current, "error")) {
    atomic_write(previous, function(tmp) {
      if (!file.copy(f, tmp)) stop("Could not preserve the previous workspace.")
    })
  }
  atomic_write(f, function(tmp) writeBin(charToRaw(enc2utf8(txt)), tmp))
}
read_workspace <- function(dir, name = WS_FILE) {   # -> list(state, study_batches, ...); an error if the file isn't a Pear workspace
  f <- output_path(dir, name)
  bytes <- file.size(f)
  if (is.na(bytes) || bytes < 1 || bytes > 64 * 1024^2) stop("Invalid workspace size: ", name)
  txt <- readChar(f, bytes, useBytes = TRUE); Encoding(txt) <- "UTF-8"
  j <- jsonlite::parse_json(txt)
  if (!identical(j[["format"]], "Pear workspace") || !is.list(j[["state"]])) stop(WS_FILE, " is not a Pear workspace.")
  if (!isTRUE(j[["format_version"]] %in% 1:2))
    stop(errorCondition("This workspace format requires a compatible version of Pear.", class = "pear_workspace_version"))
  w <- list(version = j[["format_version"]], state = ws_value(j[["state"]]), study_batches = ws_value(j[["study_batches"]]), saved = j[["saved"]], pear_version = j[["pear_version"]])
  if (!plain_data(w$state) || !is.list(w$state)) stop(WS_FILE, " does not hold a Pear analysis.")
  w
}
write_workspace_copy <- function(dir, source, st, study = NULL) {
  if (!dir.exists(dir) || is_link(dir) || length(list.files(dir, all.files = TRUE, no.. = TRUE)))
    stop("Choose a new, empty folder for the workspace copy.")
  if (normalizePath(dir) == normalizePath(source)) stop("Choose a different folder for the workspace copy.")
  if (is.null(study)) {
    study <- study_with_batch(data.frame(batch = character(), dir = character()), source)
    st <- prefix_rels(st, study$batch[1])
  }
  with_output_lock(dir, ".pear-workspace.lock", function() {
    if (file.exists(output_path(dir, WS_FILE))) stop("This folder already contains a workspace.")
    write_workspace(dir, st, study)
  })
}
# Version 2 JSON is authoritative. Version 1 folders may have a newer legacy state.rds.
load_state <- function(dir) {
  wf <- output_path(dir, WS_FILE)
  previous <- output_path(dir, "Pear workspace.previous.json")
  read_if_present <- function(path) {
    if (file.exists(path)) tryCatch(read_workspace(dir, basename(path)), error = identity)
  }
  ws <- read_if_present(wf)
  if (inherits(ws, "pear_workspace_version")) stop(ws)
  if (isTRUE(ws$version == 2)) return(list(st = ws$state, batches = ws$study_batches, workspace_version = 2L))
  if (is.null(ws) || inherits(ws, "error")) {
    backup <- read_if_present(previous)
    if (is.list(backup) && !inherits(backup, "error"))
      return(list(st = backup$state, batches = backup$study_batches, workspace_version = backup$version,
                  note = "Recovered the previous workspace save. Check your latest edits before continuing."))
  }
  sf <- output_path(dir, "_gating/state.rds")
  rd <- if (file.exists(sf)) tryCatch(read_rds_data(sf), error = identity)
  if (is.list(rd) && !inherits(rd, "error") &&
      (is.null(ws$state) || !isTRUE(ws$state[["saved"]] > rd[["saved"]])))
    return(list(st = rd, batches = ws$study_batches,
                note = if (inherits(ws, "error")) "Recovered legacy state.rds after the workspace could not be read."))
  if (inherits(ws, "error")) stop(WS_FILE, " could not be read: ", conditionMessage(ws))
  if (!is.null(ws)) return(list(st = ws$state, batches = ws$study_batches))
  if (inherits(rd, "error")) stop(conditionMessage(rd))
  list(st = NULL)
}
# yesterday's state (tree of rectangles keyed by population) -> current model
migrate_state <- function(st) {
  if (is.null(st$tree) || "shape" %in% names(st$tree)) return(st)
  t <- st$tree; gid <- setNames(paste0("g", seq_len(nrow(t))), t$population)
  st$tree <- data.frame(t[c("population", "parent", "x", "y")], shape = "rect", quad = "", gid = unname(gid))
  st$geom <- setNames(st$rects[t$population], gid)
  st$geom_override <- lapply(st$rect_override, function(o) setNames(o, gid[names(o)]))
  st$rects <- st$rect_override <- NULL; st
}
# gating strategies: alternative trees side by side, on the same scatter / live gates, cofactors and corrections. The open
# one's fields sit at the top level of st (everything else reads st$tree ...); the others are kept in st$strats[[name]]
STRAT_KEYS <- c("tree", "geom", "geom_override", "geom_batch", "axes", "layout", "figs", "gs_made")   # layout: old Layout step, kept, not shown
strat_init <- function(st) { if (is.null(st$strat)) { st$strat <- "Strategy 1"; st$strats <- list(`Strategy 1` = list()) }; st }
strat_open <- function(st, to, from = to) {   # open strategy `to`; a new one starts as a copy of `from`, or empty (from = NA)
  st$strats[[st$strat]] <- setNames(lapply(STRAT_KEYS, function(k) st[[k]]), STRAT_KEYS)
  s <- if (is.na(from)) list(tree = empty_tree(), geom = list(), geom_override = list(), geom_batch = list()) else st$strats[[from]]
  for (k in STRAT_KEYS) st[k] <- list(s[[k]])
  st$strats[[to]] <- list(); st$strat <- to; st
}
# outputs of the first strategy in _gating (as before strategies existed), of the others in _gating/<name>
strat_out <- function(dir, st) {
  if (identical(st$strat, names(st$strats)[1])) return(output_path(dir, "_gating", directory = TRUE))
  key <- strategy_file_name(st$strat)
  if (tolower(key) %in% c("labels", "export", "sub") ||
      sum(tolower(strategy_file_name(names(st$strats)[-1])) == tolower(key)) != 1L)
    stop("Rename this strategy to give it a distinct output folder.")
  output_path(dir, "_gating", key, directory = TRUE)
}
strategy_file_name <- function(name) gsub("[^A-Za-z0-9_-]", "_", name)
# Legacy: suggested rectangles from a structure-only tree (xgate / ygate "+", "-", "" and method per row). A "+"/"-"
# side is cut at the density valley of that axis on the parent (negative peak located from the unstained); no
# valley -> unstained 99.5th pct. Populations sharing (parent, axis, method) share the cut, so quadrants line up.
suggest_tree <- function(x, t, st, us = NULL) {
  M <- matrix(FALSE, nrow(x), nrow(t), dimnames = list(NULL, t$population)); cuts <- list(); rects <- list()
  for (i in seq_len(nrow(t))) {
    par <- if (t$parent[i] == "Live") rep(TRUE, nrow(x)) else M[, t$parent[i]]; p <- t$population[i]
    edge <- function(a, sgn) {
      if (sgn == "") return(c(-Inf, Inf))
      key <- paste(t$parent[i], a, t$method[i], sep = "|")
      if (is.null(cuts[[key]])) {
        va <- axis_val(x[par, , drop = FALSE], a, st); ua <- if (!is.null(us) && !(a %in% SCATTER)) axis_val(us, a, st)
        c0 <- if (length(va) >= 50) valley(va, if (!is.null(ua)) median(ua) else quantile(va, .05, names = FALSE), t$method[i]) else NA
        if (is.na(c0)) c0 <- if (!is.null(ua)) quantile(ua, .995, names = FALSE) else if (length(va)) median(va) else 0
        cuts[[key]] <<- c0
      }
      if (sgn == "+") c(cuts[[key]], Inf) else c(-Inf, cuts[[key]])
    }
    ex <- edge(t$x[i], t$xgate[i]); ey <- edge(t$y[i], t$ygate[i])
    r <- rects[[p]] <- list(x0 = ex[1], x1 = ex[2], y0 = ey[1], y1 = ey[2])
    M[, i] <- par & in_shape(axis_val(x, t$x[i], st), axis_val(x, t$y[i], st), "rect", "", r)
  }
  rects
}

# ---- run ------------------------------------------------------------------------------------------------------
gates_for <- function(st, rel) layer(layer(st$gates, st$gate_batch[[batch_of(rel)]]), st$overrides[[rel]])
# step-by-step membership for raw matrix x: debris -> singlet -> live
scatter_steps <- function(x, g, cof) {
  ok <- x[, "FSC-A"] < SAT & x[, "SSC-A"] < SAT & x[, "FSC-A"] > 0
  keep <- function(prev, gt) {   # prev & in gate gt, testing only the events still in (prev)
    k <- which(prev); out <- logical(length(prev))
    if (length(k)) out[k] <- pip(tf(x[k, gt$xvar], gt$xvar, cof), tf(x[k, gt$yvar], gt$yvar, cof), gt)
    out
  }
  cells <- keep(ok, g$debris); sing <- keep(cells, g$singlet)
  live <- if (is.null(g$live)) sing else keep(sing, g$live)
  list(cells = cells, singlets = sing, live = live)
}

run_gating <- function(dir, st, progress = function(i, n, f) NULL, out = file.path(dir, "_gating"), s = list_samples(dir)) {
  base <- output_path(dir, "_gating", directory = TRUE)
  if (!identical(out, file.path(dir, "_gating"))) {
    if (!startsWith(out, paste0(base, "/"))) stop("Gating output must be inside the experiment.")
    out <- output_path(base, substring(out, nchar(base) + 2L), directory = TRUE)
  } else out <- base
  stage <- private_dir(out, ".pear-gating-")
  on.exit(unlink(stage, recursive = TRUE))
  dir.create(file.path(stage, "labels"))
  panel <- st$panel; t <- st$tree; if (is.null(t)) t <- empty_tree()
  counts <- list(); mfi <- list(); used <- list()
  ref <- st$ref_pop; if (!isTRUE(ref %in% t$population)) ref <- NULL   # % of a reference population (e.g. CD45+), its descendants only
  under_ref <- if (!is.null(ref)) c(ref, descendants(t, ref))
  bd <- st$beads; beads <- !is.null(st$gates$beads) && isTRUE(bd$on) && isTRUE(bd$n > 0) && isTRUE(bd$vol > 0)   # counting beads -> cells per µL
  exp_pops <- intersect(st$export_pops, c("live", t$population)); if (!HAVE_FLOWCORE) exp_pops <- character()
  exp_dir <- file.path(stage, "export")
  exported <- 0L
  pop_names <- setNames(gsub("[^A-Za-z0-9+_. -]", "_", exp_pops), exp_pops)
  if (any(tolower(pop_names) %in% c(".", "..")) || anyDuplicated(tolower(pop_names)))
    stop("Exported populations must have distinct, valid folder names.")
  export_files <- gsub("/", "_", s$rel)
  clashes <- duplicated(tolower(export_files)) | duplicated(tolower(export_files), fromLast = TRUE)
  export_files[clashes] <- paste0(file_key(s$rel[clashes]), ".fcs")
  if (anyDuplicated(tolower(export_files))) stop("Exported FCS names collide.")
  for (i in seq_len(nrow(s))) {
    progress(i, nrow(s), s$rel[i])
    ff <- if (length(exp_pops) && !s$unstained[i]) read.FCS(s$path[i], transformation = FALSE, truncate_max_range = FALSE)
    x <- if (!is.null(ff)) exprs(ff) else read_raw(s$path[i]); miss <- panel[!panel %in% colnames(x)]
    if (length(miss)) stop(s$rel[i], " has no channel for ", paste0(names(miss), " (", miss, ")", collapse = ", "),
                           ": every file must hold the whole panel. Unmix it with the same controls, or move it out of the folder.")
    x <- apply_comp(x, comp_of(st)); g <- gates_for(st, s$rel[i]); sc <- scatter_steps(x, g, st$cof)
    pops <- c(list(all = rep(TRUE, nrow(x))), sc); parent <- c(all = "", cells = "all", singlets = "cells", live = "singlets")
    if (!s$unstained[i] && nrow(t)) {
      gm <- geom_for(st, s$rel[i]); M <- gate_tree(x[sc$live, , drop = FALSE], t, gm, st); idx <- which(sc$live)
      for (p in colnames(M)) { v <- logical(nrow(x)); v[idx[M[, p]]] <- TRUE; pops[[p]] <- v }
      parent <- c(parent, setNames(sub("^Live$", "live", t$parent), t$population))
      used[[i]] <- data.frame(file = s$rel[i], t[c("population", "parent", "x", "y", "shape", "quad")],
                              geom = vapply(seq_len(nrow(t)), function(k) geom_str(t$shape[k], gm[[t$gid[k]]]), ""),
                              batch_override = t$gid %in% names(st$geom_batch[[batch_of(s$rel[i])]]),
                              file_override = t$gid %in% names(st$geom_override[[s$rel[i]]]))
    }
    n <- sapply(pops, sum); pc <- ifelse(parent[names(pops)] == "", NA, n[parent[names(pops)]])
    pct <- function(den) { den <- rep_len(den, length(n)); ifelse(is.na(den) | den == 0, NA, round(100 * n / den, 4)) }   # % of a denominator; NA when it is 0
    cn_i <- data.frame(file = s$rel[i], population = names(pops), parent = parent[names(pops)], count = n, parent_count = pc,
                       pct_of_parent = pct(pc), pct_of_live = pct(n[["live"]]), pct_of_total = pct(n[["all"]]))
    if (!is.null(ref)) cn_i[[paste0("pct_of_", ref)]] <- if (ref %in% names(n)) ifelse(names(pops) %in% under_ref, pct(n[[ref]]), NA) else NA
    if (beads) { nb <- sum(in_gate(x, g$beads, st$cof), na.rm = TRUE)   # bead events in this tube
      cn_i$bead_events <- nb; cn_i$cells_per_ul <- if (nb > 0) round(n / nb * bd$n / bd$vol, 4) else NA }
    counts[[i]] <- cn_i
    for (p in if (!is.null(ff)) intersect(exp_pops, names(pops))) {   # stained files only   # gated events as FCS (values as Pear gated them: with any post-unmixing correction)
      k <- which(pops[[p]]); if (!length(k)) next
      d <- file.path(exp_dir, pop_names[[p]]); dir.create(d, recursive = TRUE, showWarnings = FALSE)
      f1 <- ff[k, ]; exprs(f1)[, colnames(x)] <- x[k, , drop = FALSE]
      nm <- export_files[i]
      write.FCS(f1, file.path(d, nm)); exported <- exported + 1L
    }
    mfi[[i]] <- do.call(rbind, lapply(setdiff(names(pops), c("all", "cells", "singlets")), function(p) if (sum(pops[[p]]) >= 20)
      data.frame(file = s$rel[i], population = p, marker = names(panel), median_raw = apply(x[pops[[p]], panel, drop = FALSE], 2, median))))
    saveRDS(lapply(pops[-1], which), file.path(stage, "labels", paste0(file_key(s$rel[i]), ".rds")))
  }
  bt <- function(d) csv_cells(if (!is.null(d) && any(!is.na(s$batch))) cbind(batch = s$batch[match(d$file, s$rel)], d) else d)   # study: batch column first
  cn <- do.call(rbind, lapply(counts, function(d) { for (k in setdiff(unique(unlist(lapply(counts, names))), names(d))) d[[k]] <- NA; d }))
  rownames(cn) <- NULL
  f <- function(n) file.path(stage, n); fw <- freq_wide(cn)
  wide <- function(col, file) { fn <- f(file); write.csv(csv_cells(bt(freq_wide(cn, col)), header = TRUE), fn, row.names = FALSE); fn }
  write.csv(csv_cells(bt(cn), header = TRUE), f("counts.csv"), row.names = FALSE)
  write.csv(csv_cells(bt(fw), header = TRUE), f("frequencies.csv"), row.names = FALSE)   # population names are column headers here
  extra <- c(wide("pct_of_live", "frequencies_of_live.csv"),
             if (!is.null(ref)) wide(paste0("pct_of_", ref), paste0("frequencies_of_", if (tolower(ref) == "live") "reference_live" else gsub("[^A-Za-z0-9+_-]", "_", ref), ".csv")),
             if (beads) wide("cells_per_ul", "cells_per_ul.csv"))
  write.csv(bt(do.call(rbind, mfi)), f("mfi.csv"), row.names = FALSE)
  if (length(used)) write.csv(bt(do.call(rbind, used)), f("gates_used.csv"), row.names = FALSE)
  write.csv(csv_cells(data.frame(marker = names(panel), channel = panel, cofactor = unlist(st$cof[panel]))), f("cofactors.csv"), row.names = FALSE)
  manifest <- "Pear results.txt"
  manifest_path <- output_path(out, manifest)
  previous <- if (file.exists(manifest_path)) readLines(manifest_path, warn = FALSE) else character()
  managed <- c("counts.csv", "frequencies.csv", "frequencies_of_live.csv", "cells_per_ul.csv",
               "mfi.csv", "gates_used.csv", "cofactors.csv", "labels", "export", manifest,
               previous[grepl("^frequencies_of_[A-Za-z0-9+_-]+[.]csv$", previous)])
  reports <- c(f(c("counts.csv", "frequencies.csv")), extra, f("mfi.csv"),
               if (length(used)) f("gates_used.csv"), f("cofactors.csv"), if (exported) exp_dir, f("labels"))
  writeLines(basename(reports), f(manifest))
  with_output_lock(out, ".pear-results.lock", function() publish_outputs(stage, out, managed))
  structure(cn, written = file.path(out, basename(reports)), freq = fw)
}
# counts (long) -> one row per file, one column per population (every one but "all", in first-seen order): column col
freq_wide <- function(cn, col = "pct_of_parent") { p <- unique(cn$population[cn$population != "all"]); fl <- unique(cn$file)   # NA: not gated in that file (unstained)
  data.frame(file = fl, setNames(lapply(p, function(q) { r <- cn[cn$population == q, ]; r[[col]][match(fl, r$file)] }), p),
             check.names = FALSE, stringsAsFactors = FALSE) }

# ---- plots ---------------------------------------------------------------------------------------------------
PSEUDO <- colorRampPalette(c("#0000FF", "#00BFFF", "#00FF7F", "#FFFF00", "#FF8C00", "#FF0000"))
# pseudocolour dot plot: every event a dot coloured by local density, densest drawn last; square plotting region
# arcsinh axis labelled in raw intensity: major ticks -10^3, 0, 10^3 ... 10^6, minor ticks between
# lim = plotted range: labels closer than 7% of it to an already-kept one are blanked (0 first, then big decades)
asinh_ticks <- function(cof, lim) {
  maj <- c(-10^(5:3), 0, 10^(3:6)); mnr <- c(outer(2:9, 10^(2:5))); mnr <- c(-mnr, mnr)
  at <- asinh(maj / cof); lab <- c(paste0("-10^", 5:3), "0", paste0("10^", 3:6)); keep <- logical(length(at))
  for (i in order(maj != 0, -abs(maj))) if (all(abs(at[i] - at[keep]) > .07 * diff(lim))) keep[i] <- TRUE
  lab[!keep] <- ""; list(at = at, lab = lab, minor = asinh(mnr / cof))
}
# logax: TRUE per axis = values are log10 (scatter), labelled 10^k; cof: cofactor per axis = arcsinh axis labelled
# in raw units (NA = plain); si = label linear axes 0 / 500K / 1M. Events are drawn as an image, each dot `dot` screen
# pixels wide, so 500,000 events draw as fast as 5,000. cex: unused (old callers).
# lim = list(x =, y =): fixed plotted ranges; type: "pseudo" (colour = density), "contour" (lines + outlying events)
# or "dot" (every event black); sq = square plotting region; ppi = raster resolution (default: the device's).
dens_plot <- function(xv, yv, xl, yl, main = "", n = MERGE_CAP, logax = c(FALSE, FALSE), cex = .3, si = FALSE, cof = c(NA, NA), dot = 1,
                      lim = list(), type = "pseudo", sq = TRUE, ppi = NULL, ...) {
  op <- par(pty = if (sq) "s" else "m"); on.exit(par(op))
  ok <- is.finite(xv) & is.finite(yv); i <- which(ok); if (length(i) > n) i <- sample(i, n)
  if (length(i) < 10) { plot.new(); title(main); return(invisible()) }
  x <- xv[i]; y <- yv[i]; own <- any(logax) || si || any(!is.na(cof))
  plot(lim$x %||% plot_lim(x), lim$y %||% plot_lim(y), type = "n", xlab = xl, ylab = yl, main = main, axes = !own, ...)
  u <- par("usr"); ppi <- ppi %||% (par("cra")[2] / par("cin")[2]); d <- max(1, round(dot * ppi / 72))   # device pixels per dot
  nx <- max(1, round(par("pin")[1] * ppi / d)); ny <- max(1, round(par("pin")[2] * ppi / d))
  ct <- if (type == "contour") contour_overlay(x, y, u)
  idx <- if (is.null(ct)) dens_index(x, y, u, nx, ny) else dens_index(x[ct$out], y[ct$out], u, nx, ny)
  col <- if (type == "pseudo") PSEUDO(100)[idx] else ifelse(is.na(idx), NA, "black")
  rasterImage(as.raster(matrix(col, ny, nx)), u[1], u[3], u[2], u[4], interpolate = FALSE)
  if (!is.null(ct)) lines(ct$x, ct$y, lwd = .6)
  if (own) for (k in 1:2) draw_axis(k, logax[k], cof[k], si)
  box()
}
draw_axis <- function(k, logax = FALSE, cof = NA, si = FALSE) {   # axis k (1 = x, 2 = y) of dens_plot / hist_plot
  lab <- function(v) ifelse(abs(v) >= 1e6, paste0(v / 1e6, "M"), ifelse(abs(v) >= 1e3, paste0(v / 1e3, "K"), v))
  if (logax) axis(k, 3:7, parse(text = paste0("10^", 3:7)))
  else if (!is.na(cof)) { t <- asinh_ticks(cof, par("usr")[2 * k - 1:0]); axis(k, t$at, parse(text = ifelse(t$lab == "", "''", t$lab)))
                          axis(k, t$minor, FALSE, tcl = -.2) }
  else if (si) { a <- axTicks(k); axis(k, a, lab(a)) } else axis(k)
}
# histogram of v (plotted units) over lim as a smooth curve: y = % of its highest point (norm "mode") or events per
# 1/n of the range ("count"). Events outside lim are left out.
hist_curve <- function(v, lim, norm = "mode", n = 256) {
  v <- v[is.finite(v) & v >= lim[1] & v <= lim[2]]; if (length(v) < 2) return(list(x = numeric(), y = numeric()))
  d <- stats::density(v, bw = diff(lim) / 120, from = lim[1], to = lim[2], n = n)
  list(x = d$x, y = if (norm == "mode") 100 * d$y / max(d$y) else d$y * length(v) * diff(lim) / n)
}
# axis range for a plot: all events, or with many events the 0.01-99.99th percentiles, so a few extreme events don't
# squash everything else (they are piled on the plot edge)
plot_lim <- function(v) { v <- v[is.finite(v)]; if (length(v) > 2e4) quantile(v, c(1e-4, 1 - 1e-4), names = FALSE) else range(v) }
# local 2-D density of each event as a rank in (0, 1]. With many events the density grid spans the 0.05-99.95th
# percentiles (events outside count as sparse), so outliers don't coarsen it.
dens_rank <- function(x, y, grid = 256) {
  r <- function(v) if (length(v) > 1e4) quantile(v, c(5e-4, 1 - 5e-4), names = FALSE) else range(v)
  rx <- r(x); ry <- r(y); bw <- pmax(c(diff(rx), diff(ry)) / (grid * 150 / 256), 1e-3)
  z <- KernSmooth::bkde2D(cbind(x, y), bandwidth = bw, gridsize = c(grid, grid), range.x = list(rx + c(-1.5, 1.5) * bw[1], ry + c(-1.5, 1.5) * bw[2]))
  dz <- z$fhat[cbind(findInterval(x, z$x1, all.inside = TRUE), findInterval(y, z$x2, all.inside = TRUE))]
  rank(dz, ties.method = "first") / length(dz)
}
# contour plot: lines at the densities that 5, 10, 20 ... 90% of the events fall
# below, drawn over the box lim = c(x0, x1, y0, y1); out = the events below the lowest line (shown as dots)
contour_overlay <- function(x, y, lim, probs = c(.05, seq(.1, .9, .1)), grid = 200) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]; out <- rep(TRUE, length(ok))
  if (length(x) < 50) return(list(x = numeric(), y = numeric(), out = out))
  bw <- c(diff(lim[1:2]), diff(lim[3:4])) / 70
  z <- KernSmooth::bkde2D(cbind(x, y), bandwidth = bw, gridsize = c(grid, grid), range.x = list(lim[1:2], lim[3:4]))
  dz <- z$fhat[cbind(findInterval(x, z$x1, all.inside = TRUE), findInterval(y, z$x2, all.inside = TRUE))]
  lv <- unique(quantile(dz, probs, names = FALSE)); cl <- contourLines(z$x1, z$x2, z$fhat, levels = lv)
  out[ok] <- dz < lv[1]
  list(x = unlist(lapply(cl, function(l) c(l$x, NA))), y = unlist(lapply(cl, function(l) c(l$y, NA))), out = out)
}
# pseudocolour image of events (x, y): the box lim = c(x0, x1, y0, y1) cut into nx x ny cells (one cell =
# one dot), each holding the colour (index 1-100 into PSEUDO(100); NA = empty) of its densest event, density ranked
# over all events (blue sparse, red dense). Row 1 = top. Events outside the box go on its edge cells.
dens_index <- function(x, y, lim, nx, ny) {
  m <- matrix(NA_integer_, ny, nx); ok <- is.finite(x) & is.finite(y); if (sum(ok) < 2) return(m)
  x <- x[ok]; y <- y[ok]; ci <- as.integer(ceiling(dens_rank(x, y) * 99) + 1)
  cx <- pmin(pmax(floor((x - lim[1]) / (lim[2] - lim[1]) * nx), 0), nx - 1)
  cy <- pmin(pmax(floor((lim[4] - y) / (lim[4] - lim[3]) * ny), 0), ny - 1)
  o <- order(ci); m[cy[o] + 1 + cx[o] * ny] <- ci[o]   # densest assigned last, so each cell keeps its densest event
  m
}
# colour-index matrix (dens_index) -> PNG file bytes, one pixel per entry, empty entries transparent
index_png <- function(idx, pal = PSEUDO(100)) {
  if (requireNamespace("png", quietly = TRUE)) {
    rgb <- grDevices::col2rgb(pal) / 255; k <- which(!is.na(idx)); a <- array(0, c(dim(idx), 4))
    for (ch in 1:4) { v <- numeric(length(idx)); v[k] <- if (ch < 4) rgb[ch, idx[k]] else 1; a[, , ch] <- v }
    return(png::writePNG(a))
  }
  f <- tempfile(fileext = ".png"); old <- grDevices::dev.cur()   # no png package: draw it on a bitmap device instead
  if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png(f, width = ncol(idx), height = nrow(idx), background = "transparent")
  else grDevices::png(f, width = ncol(idx), height = nrow(idx), bg = "transparent")
  op <- par(mar = rep(0, 4)); plot.new(); plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
  rasterImage(as.raster(matrix(pal[idx], nrow(idx))), 0, 0, 1, 1, interpolate = FALSE); par(op)
  grDevices::dev.off(); if (old > 1) grDevices::dev.set(old)
  on.exit(unlink(f)); readBin(f, "raw", file.size(f))
}
draw_rect <- function(r, col = "black", lwd = 2) {   # rectangle gate, unbounded sides clipped to the plot
  u <- par("usr"); rect(max(r$x0, u[1]), max(r$y0, u[3]), min(r$x1, u[2]), min(r$y1, u[4]), border = col, lwd = lwd)
}
draw_gate <- function(g, col = "black") if (length(g$x) >= 2) polygon(g$x, g$y, border = col, lwd = 2)
draw_geom <- function(shape, gm, col = "black") switch(shape, rect = draw_rect(gm, col), poly = draw_gate(gm, col),
                                                        quad = abline(v = gm$cx, h = gm$cy, col = col, lwd = 2))
# where to print a gate's label: inside the gate, clamped to the plotted range u = c(x0, x1, y0, y1)
label_xy <- function(shape, gm, q, u) {
  cl <- function(v, a, b) min(max(v, a), b); dx <- .04 * (u[2] - u[1]); dy <- .04 * (u[4] - u[3])
  switch(shape,
    rect = c(cl(gm$x0, u[1], u[2]) + dx, cl(gm$y1, u[3], u[4]) - dy),
    poly = c(mean(gm$x), mean(gm$y)),
    quad = c(if (substr(q, 1, 1) == "+") u[2] - 3 * dx else u[1] + 3 * dx, if (substr(q, 2, 2) == "+") u[4] - dy else u[3] + dy))
}
# gating-tree gates `rows` (st$tree rows of one plot) with "name %" labels on the current plot; xv, yv = the events
# plotted, ovr = gids drawn magenta (file overrides). Used by Review all files and the Figures tab.
BATCH_COL <- "#E07000"   # gates moved for one batch (study); file overrides are magenta
draw_tree_rows <- function(rows, gm, xv, yv, ovr = character(), cex = .7, bovr = character()) {
  u <- par("usr"); taken <- list(); cl <- function(v, a, b) min(max(v, a), b)
  for (k in seq_len(nrow(rows))) {
    g1 <- gm[[rows$gid[k]]]; if (is.null(g1)) next; sh <- rows$shape[k]; q <- rows$quad[k]
    draw_geom(sh, g1, if (rows$gid[k] %in% ovr) "magenta" else if (rows$gid[k] %in% bovr) BATCH_COL else "black")
    lab <- sprintf("%s %.1f%%", rows$population[k], 100 * mean(in_shape(xv, yv, sh, q, g1)))
    taken <- c(taken, list(switch(sh,   # quadrant: its own corner of the plot; others inside the gate, near its top-left
      quad = gate_label(lab, cex = cex, taken = taken, corner = substring(q, 1:2, 1:2) == "+"),
      rect = gate_label(lab, function(x, y) in_shape(x, y, "rect", "", g1), cl(g1$x0, u[1], u[2]), cl(g1$y1, u[3], u[4]), cex, taken, centre = FALSE),
      gate_label(lab, function(x, y) pip(x, y, g1), mean(g1$x), mean(g1$y), cex, taken))))
  }
}
# a gate label kept wholly inside the plotted area (its width / height measured at the size drawn). The box's top-left
# corner is picked on a grid over the plot: whole box inside the gate (inside(x, y) -> logical) and clear of labels
# already placed (taken: boxes c(x0, x1, y0, y1)), nearest the gate's top-left; a gate narrower than the label: the box
# starts in it; if none fits, centred on (fx, fy) and
# clamped to the plot. corner = c(right, top): a quadrant's label in that corner of the plot. -> the box drawn
gate_label <- function(lab, inside = NULL, fx = NA, fy = NA, cex = .7, taken = list(), corner = NULL, centre = TRUE) {   # centre FALSE: (fx, fy) = top-left
  u <- par("usr"); w <- strwidth(lab, cex = cex, font = 2); h <- 1.4 * strheight(lab, cex = cex, font = 2)
  px <- .02 * (u[2] - u[1]); py <- .02 * (u[4] - u[3])
  lo <- u[1] + px; hi <- max(lo, u[2] - px - w); bo <- min(u[3] + py + h, u[4] - py); to <- u[4] - py   # where the top-left corner may go
  free <- function(x, y) vapply(seq_along(x), function(i) all(vapply(taken, function(b) x[i] + w <= b[1] || x[i] >= b[2] || y[i] <= b[3] || y[i] - h >= b[4], TRUE)), TRUE)
  if (!is.null(corner)) { x <- if (corner[1]) hi else lo; y <- if (corner[2]) to else bo }
  else {
    gx <- expand.grid(x = seq(lo, hi, length.out = 30), y = seq(to, bo, length.out = 30))
    lft <- inside(gx$x, gx$y) & inside(gx$x, gx$y - h); lft[is.na(lft)] <- FALSE   # left edge in the gate
    ok <- lft & inside(gx$x + w, gx$y) & inside(gx$x + w, gx$y - h); ok[is.na(ok)] <- FALSE
    if (any(ok)) ok[ok] <- free(gx$x[ok], gx$y[ok])
    if (!any(ok) && any(lft)) { ok <- lft; ok[ok] <- free(gx$x[ok], gx$y[ok]) }   # gate narrower than the label: starts in it, runs on in the plot
    if (any(ok)) { s <- (gx$y - bo) / max(to - bo, 1e-9) - (gx$x - lo) / max(hi - lo, 1e-9); k <- which(ok)[which.max(s[ok])]; x <- gx$x[k]; y <- gx$y[k] }
    else if (centre) { x <- min(max(fx - w / 2, lo), hi); y <- min(max(fy + h / 2, bo), to) }
    else { x <- min(max(fx, lo), hi); y <- min(max(fy, bo), to) }
  }
  text(x, y - h / 2, lab, adj = c(0, .5), cex = cex, font = 2)
  c(x, x + w, y - h, y)
}
# N x N unmixing check. v = events x markers (arcsinh), lab = diagonal labels, cs = n x n spectral cosine similarity.
# Lower triangle: marker j (x) vs marker i (y), dotted zero lines. Upper: cs[i, j], red >= .9 (expect spread there).
nxn_plot <- function(v, lab, cs, K = NULL) {   # K: pairs with a post-unmixing correction get a magenta frame
  n <- ncol(v); par(mfrow = c(n, n), mar = rep(.15, 4), cex = 1)   # cex: mfrow shrinks text to 0.66, which ragg (Shiny) draws blank
  for (i in 1:n) for (j in 1:n) {
    if (i > j) { r <- dens_rank(v[, j], v[, i], 64); o <- order(r)
      plot(v[o, j], v[o, i], pch = 16, cex = .2, col = PSEUDO(100)[ceiling(r[o] * 99) + 1], axes = FALSE, xlab = "", ylab = "")
      abline(v = 0, h = 0, col = "grey50", lty = 3)
      if (!is.null(K) && (K[i, j] != 0 || K[j, i] != 0)) box(col = "magenta", lwd = 3) else box(col = "grey70")
    } else { plot.new()
      if (i == j) text(.5, .5, lab[i], font = 2, cex = .85)
      else if (is.finite(cs[i, j])) { rect(0, 0, 1, 1, border = NA, col = if (cs[i, j] >= .9) "#f6b0b0" else if (cs[i, j] >= .75) "#fde3bd" else "#eef2f6")
                                      text(.5, .5, sprintf("%.2f", cs[i, j]), cex = .9) }
    }
  }
}
# Viability check (Live step, Singlets = live + dead): each marker (x) vs viability ld (y), ncol panels per row.
# v = events x markers (arcsinh), ld = viability (arcsinh), lab = panel titles, K = post-unmixing correction or NULL.
ld_strip <- function(v, ld, lab, ldch, K = NULL, ncol = 6) {
  n <- ncol(v); par(mfrow = c(ceiling(n / ncol), ncol), mar = c(.15, .15, 1.2, .15), cex = 1)
  for (j in 1:n) { r <- dens_rank(v[, j], ld, 64); o <- order(r)
    plot(v[o, j], ld[o], pch = 16, cex = .2, col = PSEUDO(100)[ceiling(r[o] * 99) + 1], axes = FALSE, xlab = "", ylab = "")
    title(lab[j], cex.main = .8, line = .2); abline(v = 0, h = 0, col = "grey50", lty = 3)
    ch <- colnames(v)[j]
    if (!is.null(K) && (K[ch, ldch] != 0 || K[ldch, ch] != 0)) box(col = "magenta", lwd = 3) else box(col = "grey70")
  }
}
# Spread predicted from the spectra alone. S = fluorophores x detectors.
# spread_matrix: AutoSpectral's hotspot matrix, sqrt|inverse of the cosine-similarity matrix| (Burton, AutoSpectral::
# calculate.hotspot.matrix): a large value = a pair whose unmixing amplifies each other's noise, i.e. spread.
# complexity_index: condition number of the peak-normalised spectra, as SpectroFlo reports it; higher = harder to unmix.
spectra_norm <- function(S) { S <- as.matrix(S); S / apply(abs(S), 1, max) }
cosine_of <- function(S) { n <- sqrt(rowSums(S^2)); tcrossprod(S) / tcrossprod(n) }
spread_matrix <- function(S) { H <- sqrt(abs(MASS::ginv(cosine_of(as.matrix(S))))); dimnames(H) <- list(rownames(S), rownames(S)); H }
complexity_index <- function(S) kappa(t(spectra_norm(S)), exact = TRUE)
read_spectra <- function(dir) { f <- file.path(dir, "_AutoSpectral_QC/fluorophore_spectra_used.csv")
  if (file.exists(f)) as.matrix(read.csv(f, row.names = 1, check.names = FALSE)) }
# every pair of the channels ch (named by marker), most at risk first: highest spread (either direction), then
# similarity. Spread is computed on the whole panel S (it depends on every dye), then the pairs of ch are kept.
# -> data.frame(a, b = channels, similarity, spread); NULL without spectra
risky_pairs <- function(S, ch) {
  if (is.null(S)) return(NULL); f <- sub("-A$", "", ch); ok <- f %in% rownames(S); if (sum(ok) < 2) return(NULL)
  ch <- ch[ok]; k <- match(f[ok], rownames(S)); H <- spread_matrix(S)[k, k, drop = FALSE]; cs <- cosine_of(as.matrix(S))[k, k, drop = FALSE]
  ij <- which(upper.tri(H), arr.ind = TRUE)
  p <- data.frame(a = unname(ch[ij[, 1]]), b = unname(ch[ij[, 2]]), similarity = cs[ij], spread = pmax(H[ij], t(H)[ij]))
  p <- p[order(-p$spread, -p$similarity), , drop = FALSE]; rownames(p) <- NULL; p }
# the pairs most at risk, one panel each (Live events): v = events x channels (arcsinh), labels by channel
pair_grid <- function(v, pairs, lab, K = NULL, ncol = 5) {
  n <- nrow(pairs); par(mfrow = c(ceiling(n / ncol), ncol), mar = c(1.2, 1.2, 2.6, .3), mgp = c(.2, 0, 0), cex = 1)
  for (k in seq_len(n)) { a <- pairs$a[k]; b <- pairs$b[k]; r <- dens_rank(v[, a], v[, b], 128); o <- order(r)
    plot(v[o, a], v[o, b], pch = 16, cex = .25, col = PSEUDO(100)[ceiling(r[o] * 99) + 1], axes = FALSE, xlab = lab[[a]], ylab = lab[[b]], cex.lab = .75)
    title(sprintf("%s vs %s\nspread %.1f · similarity %.2f", lab[[a]], lab[[b]], pairs$spread[k], pairs$similarity[k]), cex.main = .72, line = .3)
    abline(v = 0, h = 0, col = "grey50", lty = 3)
    if (!is.null(K) && (K[a, b] != 0 || K[b, a] != 0)) box(col = "magenta", lwd = 3) else box(col = "grey70")
  }
}
# Unmix QC: spread_matrix.csv (+ the complexity index) beside the spectra; -> list(H, ci, pairs) or NULL without spectra
spread_qc <- function(dir, write = TRUE) { S <- read_spectra(dir); if (is.null(S) || nrow(S) < 2) return(NULL)
  H <- spread_matrix(S); ci <- complexity_index(S)
  if (write) try(atomic_write(output_path(dir, "_AutoSpectral_QC/spread_matrix.csv"), function(tmp) write.csv(round(H, 3), tmp)), silent = TRUE)   # read-only folder: shown, not written
  ch <- setNames(paste0(rownames(S), "-A"), rownames(S)); list(H = H, ci = ci, pairs = risky_pairs(S, ch)) }
spread_plot <- function(H, ci) {   # heat map of the off-diagonal spread, white -> red; numbers in the cells
  n <- nrow(H); D <- H; diag(D) <- NA; top <- max(3, quantile(D, .99, na.rm = TRUE)); cols <- colorRampPalette(c("#ffffff", "#fde3bd", "#f08060", "#b00000"))(100)
  par(mar = c(7, 7, 3, 1), cex = 1); image(1:n, 1:n, t(pmin(D, top))[, n:1, drop = FALSE], col = cols, zlim = c(0, top), axes = FALSE, xlab = "", ylab = "",
    main = sprintf("Spread predicted from the spectra · complexity index %.1f", ci), cex.main = .9)
  axis(1, 1:n, rownames(H), las = 2, cex.axis = .6, tick = FALSE); axis(2, 1:n, rev(rownames(H)), las = 1, cex.axis = .6, tick = FALSE)
  if (n <= 45) text(rep(1:n, n), rep(n:1, each = n), ifelse(is.na(t(D)), "", sprintf("%.1f", t(D))), cex = if (n > 25) .45 else .8,
                    col = ifelse(!is.na(t(D)) & t(D) > .55 * top, "white", "black"))
  box(col = "grey70") }
spectra_cosine <- function(dir, ch) {   # NA for a channel whose fluorophore is not in fluorophore_spectra_used.csv
  f <- file.path(dir, "_AutoSpectral_QC/fluorophore_spectra_used.csv"); n <- length(ch)
  if (!file.exists(f)) return(matrix(NA, n, n))
  S <- as.matrix(read.csv(f, row.names = 1, check.names = FALSE)); S <- S[match(sub("-A$", "", ch), rownames(S)), , drop = FALSE]
  tcrossprod(S) / tcrossprod(sqrt(rowSums(S^2)))
}

# ---- headless self-check: Rscript gate_engine.R --------------------------------------------------------------
if (sys.nframe() == 0) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
  source(file.path(dirname(script), "storage.R"), encoding = "UTF-8")
  sq <- list(x = c(0, 1, 1, 0), y = c(0, 0, 1, 1))
  stopifnot(identical(pip(c(.5, 1.5, .5), c(.5, .5, -1), sq), c(TRUE, FALSE, FALSE)))
  set.seed(1); v <- c(rnorm(5000, 0, .5), rnorm(5000, 4, .5)); vl <- valley(v); stopifnot(vl > 1, vl < 3)
  v3 <- c(rnorm(5000, 0, .4), rnorm(5000, 2.5, .4), rnorm(2000, 6, .4))   # neg, dim (tall), bright
  stopifnot(valley(v3) < 2, valley(v3, pick = "first") < 2, valley(v3, pick = "last") > 3.5)
  stopifnot(is.na(valley(rnorm(5000))))
  stopifnot(abs(dead_cut(c(rnorm(8000, 2, .4), rnorm(1500, 3.4, .4))) - 3.1) < .35, is.na(dead_cut(rnorm(5000))))
  st <- list(panel = c(CD3 = "c3", CD4 = "c4"), cof = list(c3 = 1, c4 = 1))
  x <- cbind(c3 = sinh(c(rnorm(500, 0, .4), rnorm(500, 4, .4))), c4 = sinh(c(rnorm(750, 0, .4), rnorm(250, 4, .4))))
  t <- data.frame(population = c("T", "CD4T", "DN"), parent = c("Live", "T", "Live"), x = c("CD3", "CD4", "CD3"), y = c("CD4", "CD3", "CD4"),
                  shape = c("rect", "poly", "quad"), quad = c("", "", "--"), gid = c("g1", "g2", "g3"))
  gm <- list(g1 = list(x0 = 2, x1 = Inf, y0 = -Inf, y1 = Inf), g2 = list(x = c(2, 9, 9, 2), y = c(-9, -9, 9, 9)), g3 = suggest_quad(axis_val(x, "CD3", st), axis_val(x, "CD4", st)))
  M <- gate_tree(x, t, gm, st)
  stopifnot(abs(sum(M[, "T"]) - 500) < 10, abs(sum(M[, "CD4T"]) - 250) < 10, abs(sum(M[, "DN"]) - 500) < 10, identical(descendants(t, "T"), "CD4T"))
  for (i in 1:3) stopifnot(all.equal(str_geom(t$shape[i], geom_str(t$shape[i], gm[[i]])), gm[[i]], tolerance = 1e-4))
  old <- list(tree = data.frame(population = "T", parent = "Live", x = "CD3", y = "CD4", xgate = "+", ygate = "", method = "tallest"),
              rects = list(T = list(x0 = 2, x1 = Inf, y0 = -Inf, y1 = Inf)), rect_override = list(f1 = list(T = list(x0 = 1, x1 = Inf, y0 = -Inf, y1 = Inf))))
  m <- migrate_state(old); stopifnot(m$tree$gid == "g1", m$geom$g1$x0 == 2, m$geom_override$f1$g1$x0 == 1, new_gid(m$tree) == "g2")
  K <- empty_comp(c("c3", "c4")); x2 <- x; x2[, "c4"] <- x[, "c4"] + .1 * x[, "c3"]   # 10% CD3 spill into CD4, removed by K
  K["c3", "c4"] <- -.1; stopifnot(all.equal(apply_comp(x2, K), x), identical(apply_comp(x2, NULL), x2), identical(comp_summary(K), list(pairs = 1L, max = .1)))
  fw <- freq_wide(data.frame(file = c("a", "a", "b"), population = c("all", "T", "T"), pct_of_parent = c(NA, 40, 50)))
  stopifnot(identical(names(fw), c("file", "T")), identical(fw$T, c(40, 50)), identical(csv_q(c("=x", "-1", "-x")), c("'=x", "-1", "'-x")))
  stopifnot(identical(fair_share(c(10, 20), 100), c(10, 20)), identical(fair_share(c(6e4, 2e5, 1.5e5, 2.5e5, 1.2e5), 5e5), c(6e4, 1.1e5, 1.1e5, 1.1e5, 1.1e5)))
  star <- list(x = c(0, 4, 1, 2, 3), y = c(0, 2, 3, -1, 3))   # self-intersecting: even-odd rule
  stopifnot(identical(pip(c(2, 2, 1.2, 9), c(1.5, 2.7, .9, 1), star), c(FALSE, FALSE, TRUE, FALSE)))
  rr <- c("P/w/wells_A4 CD3 FULL_2026_10_16_20_34_45 AutoSpectral.fcs", "P/w/wells_A4 CD3 FULL_2026_10_16_20_58_38 AutoSpectral.fcs",
          "P/w/wells_A5 CD3 RTK-1_2026_10_16_20_50_23 AutoSpectral.fcs", "P/x/wells_A4 CD3 FULL_2026_10_16_19_00_00 AutoSpectral.fcs", "P/Tube_001.fcs")
  stopifnot(identical(earlier_recording(rr), c(TRUE, FALSE, FALSE, FALSE, FALSE)))
  di <- dens_index(c(rnorm(5000), 3), c(rnorm(5000), 3), c(-4, 4, -4, 4), 40, 30)
  stopifnot(identical(dim(di), c(30L, 40L)), all(di[!is.na(di)] %in% 1:100), sum(!is.na(di)) > 300)
  s1 <- strat_init(list(tree = "A", geom = list(g1 = 1), layout = "L"))
  s2 <- strat_open(s1, "B", s1$strat); s3 <- strat_open(s2, "C", NA)
  stopifnot(identical(s2$tree, "A"), identical(s2$layout, "L"), nrow(s3$tree) == 0, is.null(s3$layout), identical(names(s3$strats), c("Strategy 1", "B", "C")))
  s4 <- strat_open(s3, "Strategy 1"); stopifnot(identical(s4$tree, "A"), identical(s4$geom, list(g1 = 1)), length(s4$strats$`Strategy 1`) == 0, nrow(s4$strats$C$tree) == 0)
  td <- tempfile(); dir.create(file.path(td, "_gating"), recursive = TRUE)
  stopifnot(basename(strat_out(td, s4)) == "_gating", basename(strat_out(td, strat_open(s4, "C"))) == "C")
  tc <- data.frame(population = c("CD8+", "MET+ CD8+", "hi", "CD4+", "Q1", "Q2"), parent = c("Live", "CD8+", "MET+ CD8+", "Live", "CD8+", "CD8+"),
                   x = "CD3", y = "CD4", shape = c("rect", "rect", "poly", "rect", "quad", "quad"), quad = c("", "", "", "", "++", "--"), gid = c("g1", "g2", "g3", "g4", "g5", "g5"))
  sc <- list(tree = tc, geom = list(g1 = 1, g2 = 2, g3 = 3, g4 = 4, g5 = 5), axes = list(`MET+ CD8+` = c("CD3", "CD4")))
  cg <- copy_gates(sc, c("MET+ CD8+", "hi", "Q1", "Q2"), "CD4+"); t2 <- cg$st$tree   # "hi" comes along with its parent, not twice
  stopifnot(identical(cg$new, c("MET+ CD4+", "hi in CD4+", "Q1 in CD4+", "Q2 in CD4+")), nrow(t2) == 10,
            identical(t2$parent[7:10], c("CD4+", "MET+ CD4+", "CD4+", "CD4+")), identical(t2$gid[7:10], c("g6", "g7", "g8", "g8")),
            identical(cg$st$geom$g7, 3), identical(cg$st$axes$`MET+ CD4+`, c("CD3", "CD4")))
  stopifnot(identical(copy_gates(cg$st, "MET+ CD8+", "CD4+")$new[1:2], c("MET+ CD4+ 2", "hi in CD4+ 2")))
  # study: layered gates (study <- batch <- file) and batch keys
  sb <- list(geom = list(g1 = "S", g2 = "S"), geom_batch = list(B1 = list(g1 = "B")), geom_override = list(`B1/f.fcs` = list(g2 = "F")),
             gates = list(debris = "S", live = "S"), gate_batch = list(B1 = list(live = "B")), overrides = list(`B1/f.fcs` = list(debris = "F")))
  stopifnot(identical(geom_for(sb, "B1/f.fcs"), list(g1 = "B", g2 = "F")), identical(geom_for(sb, "B1/"), list(g1 = "B", g2 = "S")),
            identical(geom_for(sb, "B2/f.fcs"), sb$geom), identical(geom_for(sb), sb$geom),
            identical(gates_for(sb, "B1/f.fcs"), list(debris = "F", live = "B")), identical(gates_for(sb, "B2/"), sb$gates),
            identical(gates_for(list(gates = list(a = 1)), "sub/f.fcs"), list(a = 1)),   # one experiment, file in a subfolder
            is_brel("B1/"), !is_brel("B1/f.fcs"), identical(batch_of("B1/x/f.fcs"), "B1"))
  pb <- promote_batch(sb, "B1", "g1", c("live", "debris"))
  stopifnot(identical(pb$geom$g1, "B"), !length(pb$geom_batch$B1), identical(pb$gates$live, "B"), identical(pb$gates$debris, "S"),
            !length(pb$gate_batch$B1), identical(promote_batch(sb, "B9", "g1", "live"), sb))
  us1 <- cbind(c1 = rnorm(2000, 0, 300), c2 = rnorm(2000, 0, 300)); us2 <- cbind(c1 = rnorm(2000, 0, 3000), c2 = rnorm(2000, 0, 300))
  stopifnot(identical(suggest_widest(list(a = us1, b = us2), c("B1", "B2"), c("c1", "c2")), c(c1 = 10000, c2 = 1000)))
  sd <- tempfile(); dir.create(sd); new_study(sd); e1 <- file.path(sd, "Run 1_AutoSpectral"); e2 <- file.path(sd, "x", "Run 1_AutoSpectral")
  dir.create(e1); dir.create(e2, recursive = TRUE)
  stopifnot(add_batch(sd, e1) == "Run_1", add_batch(sd, e2) == "Run_1_2", nrow(read_study(sd)) == 2, inherits(try(add_batch(sd, e1), silent = TRUE), "try-error"))
  stopifnot(is.null(prefix_rels(list(tree = 1), "B")$strat), identical(own_slot("B1/", "geom"), c("geom_batch", "B1")),
            identical(own_slot("B1/f.fcs", "gates"), c("overrides", "B1/f.fcs")))
  so <- list(); k <- own_slot("B1/", "gates"); so[[k[1]]][[k[2]]][["live"]] <- list(x = 1); stopifnot(identical(so$gate_batch$B1$live, list(x = 1)))
  pr <- prefix_rels(list(overrides = list(a.fcs = 1), geom_override = list(a.fcs = 2), layout = data.frame(sample = c("", "a.fcs")),
                         strats = list(S = list(geom_override = list(b.fcs = 3)))), "B1")
  stopifnot(names(pr$overrides) == "B1/a.fcs", names(pr$geom_override) == "B1/a.fcs", identical(pr$layout$sample, c("", "B1/a.fcs")),
            names(pr$strats$S$geom_override) == "B1/b.fcs")
  rb <- recof(list(cof = list(c3 = 1), panel = c(CD3 = "c3"), tree = data.frame(gid = "g1", x = "CD3", y = "SSC-A"),
                   geom = list(g1 = list(x0 = 1, x1 = Inf, y0 = 0, y1 = 1)), geom_batch = list(B = list(g1 = list(x0 = 2, x1 = Inf, y0 = 0, y1 = 1)))), "c3", 2)
  stopifnot(all.equal(rb$geom_batch$B$g1$x0, asinh(sinh(2) / 2)))
  cat("gate_engine self-check OK\n")
}
