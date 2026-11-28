# Synthetic unmixed FCS data with known ground truth.
# Channels: scatter (FSC-A/H, SSC-A/H) + three unmixed dyes: CD3 on BUV395-A, CD4 on BV421-A, viability on LDBlue-A.
# Classes per event: debris (low FSC), doublet (FSC-A doubled, FSC-H unchanged), dead (LDBlue bright), and the live
# singlets split into A = CD3+CD4+, B = CD3+CD4-, C = CD3-CD4-.

PANEL <- c(CD3 = "BUV395-A", CD4 = "BV421-A", Viability = "LDBlue-A")
COF1 <- list(`BUV395-A` = 1000, `BV421-A` = 1000, `LDBlue-A` = 1000)

pos_val <- function(n) sinh(rnorm(n, 5, .25)) * 1000      # asinh(v / 1000) ~ 5
neg_val <- function(n, sd = 300) rnorm(n, 0, sd)

# n events; p = proportions of debris, doublet, dead (of the non-debris singlets) and A / B / C of live singlets
make_events <- function(n = 4000, seed = 1, debris = .10, doublet = .05, dead = .10, pops = c(A = .3, B = .2, C = .5),
                        cell_log_fsc = 6.15, cell_sd = .04) {
  set.seed(seed)
  cls <- sample(c("debris", "doublet", "cell"), n, TRUE, prob = c(debris, doublet, 1 - debris - doublet))
  is_dead <- cls == "cell" & runif(n) < dead
  pop <- sample(names(pops), n, TRUE, prob = pops)
  lfa <- ifelse(cls == "debris", rnorm(n, 4.8, .1), rnorm(n, cell_log_fsc, cell_sd))
  fa <- 10^lfa; fh <- fa * 0.8 * 10^rnorm(n, 0, .01)
  fa[cls == "doublet"] <- 2 * fa[cls == "doublet"]                 # doublet: twice the area, same height
  sa <- 10^ifelse(cls == "debris", rnorm(n, 4.5, .15), rnorm(n, 5.5, .1)); sh <- sa * .8
  cd3 <- ifelse(pop %in% c("A", "B"), pos_val(n), neg_val(n))
  cd4 <- ifelse(pop == "A", pos_val(n), neg_val(n))
  ld  <- ifelse(is_dead, pos_val(n), neg_val(n))
  x <- cbind(`FSC-A` = fa, `FSC-H` = fh, `SSC-A` = sa, `SSC-H` = sh, `BUV395-A` = cd3, `BV421-A` = cd4, `LDBlue-A` = ld)
  truth <- data.frame(cls = cls, dead = is_dead, pop = pop, stringsAsFactors = FALSE)
  truth$cells <- cls != "debris"; truth$singlets <- cls == "cell"; truth$live <- truth$singlets & !is_dead
  truth$T <- truth$live & pop %in% c("A", "B"); truth$CD4T <- truth$live & pop == "A"; truth$DN <- truth$live & pop == "C"
  list(x = x, truth = truth)
}

# write a matrix as FCS (desc = $PnS marker names, optional); returns the path
write_fcs <- function(x, path, desc = NULL) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  storage.mode(x) <- "double"
  ff <- flowCore::flowFrame(x)
  p <- flowCore::parameters(ff); d <- rep(NA_character_, nrow(p)); k <- match(names(desc), p$name); d[k[!is.na(k)]] <- desc[!is.na(k)]
  p$desc <- d; flowCore::parameters(ff) <- p
  kw <- flowCore::keyword(ff); kw <- kw[!grepl("^\\$P[0-9]+S$", names(kw))]
  for (i in which(!is.na(d))) kw[[sprintf("$P%dS", i)]] <- d[i]
  flowCore::keyword(ff) <- kw
  suppressWarnings(flowCore::write.FCS(ff, path))
  path
}

# an output folder of this app: _AutoSpectral_QC/fcs_control_file.csv + unmixed FCS files in a plate subfolder
make_unmixed_dir <- function(dir = tempfile("unmixed_"), files = list(), viability_marker = "Viability") {
  dir.create(file.path(dir, "_AutoSpectral_QC"), recursive = TRUE, showWarnings = FALSE)
  write.csv(data.frame(fluorophore = sub("-A$", "", unname(PANEL)), marker = c("CD3", "CD4", viability_marker)),
            file.path(dir, "_AutoSpectral_QC/fcs_control_file.csv"), row.names = FALSE)
  for (nm in names(files)) write_fcs(files[[nm]], file.path(dir, nm))
  normalizePath(dir)
}

# hand-drawn gates that separate the synthetic classes exactly (transformed units: log10 scatter, asinh markers)
truth_gates <- function() list(
  debris  = list(x = c(5.5, 6.65, 6.65, 5.5), y = c(3, 3, 6.65, 6.65), xvar = "FSC-A", yvar = "SSC-A"),
  singlet = list(x = c(5.5, 6.8, 6.8, 5.5), y = c(5.5 - .25, 6.8 - .25, 6.8 + .1, 5.5 + .1), xvar = "FSC-A", yvar = "FSC-H"),
  live    = list(x = c(-10, 2.5, 2.5, -10), y = c(0, 0, 8, 8), xvar = "LDBlue-A", yvar = "SSC-A"))
truth_tree <- function() data.frame(population = c("T", "CD4T", "DN"), parent = c("Live", "T", "Live"),
                                    x = c("CD3", "CD3", "CD3"), y = c("CD4", "CD4", "CD4"),
                                    shape = c("rect", "rect", "quad"), quad = c("", "", "--"), gid = c("g1", "g2", "g3"),
                                    stringsAsFactors = FALSE)
truth_geom <- function() list(g1 = list(x0 = 2.5, x1 = Inf, y0 = -Inf, y1 = Inf),
                              g2 = list(x0 = -Inf, x1 = Inf, y0 = 2.5, y1 = Inf),
                              g3 = list(cx = 2.5, cy = 2.5))
truth_state <- function() list(panel = PANEL, cof = COF1, gates = truth_gates(), tree = truth_tree(), geom = truth_geom(),
                               geom_override = list(), overrides = list(), comp = empty_comp(unname(PANEL)))

read_counts <- function(out) read.csv(file.path(out, "counts.csv"), stringsAsFactors = FALSE, check.names = FALSE)
count_of <- function(cn, file, pop) cn$count[cn$file == file & cn$population == pop]

# minimal hand-written FCS 3.1 (float32, little endian): can hold 0 events and NaN, which flowCore's writer refuses
write_fcs_min <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  np <- ncol(x); kv <- c(`$BYTEORD` = "1,2,3,4", `$DATATYPE` = "F", `$MODE` = "L", `$NEXTDATA` = "0", `$PAR` = np, `$TOT` = nrow(x))
  for (i in seq_len(np)) kv[c(sprintf("$P%dN", i), sprintf("$P%dB", i), sprintf("$P%dE", i), sprintf("$P%dR", i))] <- c(colnames(x)[i], "32", "0,0", "4194304")
  data <- writeBin(as.vector(t(x)), raw(), size = 4, endian = "little")
  build <- function(b, e) paste0("|", paste(paste0(names(kv2(b, e)), "|", kv2(b, e)), collapse = "|"), "|")
  kv2 <- function(b, e) c(kv, `$BEGINDATA` = b, `$ENDDATA` = e, `$BEGINANALYSIS` = 0, `$ENDANALYSIS` = 0, `$BEGINSTEXT` = 0, `$ENDSTEXT` = 0)
  b <- 0; for (it in 1:3) { txt <- build(sprintf("%08d", b), sprintf("%08d", b + max(length(data), 1) - 1)); b <- 58 + nchar(txt, "bytes") }
  hdr <- sprintf("FCS3.1    %8d%8d%8d%8d%8d%8d", 58, 58 + nchar(txt, "bytes") - 1, b, if (length(data)) b + length(data) - 1 else 0, 0, 0)
  con <- file(path, "wb"); on.exit(close(con)); writeBin(charToRaw(hdr), con); writeBin(charToRaw(txt), con); writeBin(data, con)
  path
}
