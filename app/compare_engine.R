# SpectroFlo vs AutoSpectral, cell by cell. Used by app.R (More > Compare with SpectroFlo); no Shiny in here.
#
# SpectroFlo exports Raw/ and Unmixed/ for the same acquisitions and this app unmixes Raw/. Every version keeps the
# events in acquisition order, so each cell can be compared with itself: same FSC-A, same row.
# Positivity uses each method's own threshold (99.5th percentile of the unstained), so a channel where one method
# leaves more spread or offset in the negatives shows up as extra "positives" in tubes that lack that stain.

CMP_SAT <- 4194000            # Aurora scatter ceiling
CMP_COF <- 1000               # arcsinh cofactor for plots and correlations
CMP_CELLS_LOG10 <- 5.6        # FSC-A cut for cells (debris ~4.8, cells 6.1-6.45 on this Aurora)
CMP_Q <- 0.995                # positive = above this quantile of the unstained, per method
CMP_MIN_CELLS <- 5000         # tubes with fewer cells (water, blanks) are left out of the summary
CMP_NON_MARKER <- c("Time", "FSC-A", "FSC-H", "SSC-A", "SSC-H", "SSC-B-A", "SSC-B-H", "AF Index")
CMP_COLS <- c(SpectroFlo = "#2a78d6", AutoSpectral = "#eb6834")
CMP_METHOD_RE <- " (AutoSpectral|OLS|WLS|Poisson|FastPoisson)(\\.fcs)$"

match_unmixed_files <- function(sf_dir, as_dir) {
  sf <- list.files(sf_dir, "\\.fcs$", recursive = TRUE, ignore.case = TRUE)
  as <- list.files(as_dir, "\\.fcs$", recursive = TRUE, ignore.case = TRUE)
  as <- as[!grepl("(^|/)_", as)]                                   # skip _AutoSpectral_QC, _gating, _comparison
  key <- sub(CMP_METHOD_RE, "\\2", as, ignore.case = TRUE)
  m <- match(sf, key)
  ok <- !is.na(m)
  data.frame(rel = sf[ok], sf = file.path(sf_dir, sf[ok]), as = file.path(as_dir, as[m[ok]]),
             group = basename(dirname(sf[ok])), unstained = grepl("unstain", basename(sf[ok]), ignore.case = TRUE),
             stringsAsFactors = FALSE)
}

# "CD3 BUV395" style labels from the spectra source the run wrote (XML or controls mode).
marker_labels <- function(as_dir, channels) {
  lab <- setNames(sub("-A$", "", channels), channels)
  f <- file.path(as_dir, "_AutoSpectral_QC", c("spectra_source.csv", "fcs_control_file.csv"))
  f <- f[file.exists(f)]
  if (length(f)) {
    d <- utils::read.csv(f[1], check.names = FALSE)
    d <- d[!is.na(d$marker) & nzchar(d$marker) & !is.na(d$fluorophore), ]
    k <- paste0(d$fluorophore, "-A"); hit <- intersect(k, channels)
    lab[hit] <- paste(d$marker[match(hit, k)], sub("-A$", "", hit))
  }
  lab
}

# Both versions of one acquisition, restricted to the same random cells.
read_pair <- function(sf, as, n = 2e4, seed = 1) {
  a <- AutoSpectral::readFCS(sf); b <- AutoSpectral::readFCS(as)
  if (nrow(a) != nrow(b) || !isTRUE(all.equal(a[, "FSC-A"], b[, "FSC-A"])))
    stop("Not the same events in both versions: ", basename(sf))
  ch <- intersect(setdiff(colnames(a), CMP_NON_MARKER), colnames(b))
  cells <- which(a[, "FSC-A"] >= 10^CMP_CELLS_LOG10 & a[, "FSC-A"] < CMP_SAT & a[, "SSC-A"] < CMP_SAT)
  set.seed(seed); i <- if (length(cells) > n) sort(sample(cells, n)) else cells
  list(sf = a[i, ch, drop = FALSE], as = b[i, ch, drop = FALSE], n_events = nrow(a), n_cells = length(cells),
       af_index = if ("AF Index" %in% colnames(b)) b[i, "AF Index"] else NULL)
}

rsd <- function(x) stats::mad(x)   # robust SD: 1.4826 x median absolute deviation

compare_unmixings <- function(sf_dir, as_dir, n = 2e4, out_dir = file.path(as_dir, "_comparison"), progress = NULL) {
  check_unmix_complete(as_dir)

  pr <- match_unmixed_files(sf_dir, as_dir)
  if (!nrow(pr)) stop("No files matched between ", sf_dir, " and ", as_dir)
  if (!any(pr$unstained)) stop("The unstained file must be in both folders: it sets each method's positivity threshold.")
  dat <- lapply(seq_len(nrow(pr)), function(i) {
    if (is.function(progress)) progress(i, nrow(pr), pr$rel[i])
    read_pair(pr$sf[i], pr$as[i], n, seed = i) })
  names(dat) <- pr$rel
  ch <- Reduce(intersect, lapply(dat, function(d) colnames(d$sf)))
  u <- dat[[which(pr$unstained)[1]]]
  q <- function(m) apply(m[, ch, drop = FALSE], 2, stats::quantile, CMP_Q)
  thr <- list(SpectroFlo = q(u$sf), AutoSpectral = q(u$as))
  neg <- list(SpectroFlo = list(med = apply(u$sf[, ch], 2, stats::median), rsd = apply(u$sf[, ch], 2, rsd)),
              AutoSpectral = list(med = apply(u$as[, ch], 2, stats::median), rsd = apply(u$as[, ch], 2, rsd)))
  per_file <- do.call(rbind, lapply(seq_along(dat), function(k) {
    d <- dat[[k]]
    do.call(rbind, lapply(ch, function(c) {
      x <- d$sf[, c]; y <- d$as[, c]
      px <- x > thr$SpectroFlo[c]; py <- y > thr$AutoSpectral[c]
      data.frame(file = pr$rel[k], group = pr$group[k], unstained = pr$unstained[k], channel = c,
                 cells = d$n_cells, r = stats::cor(asinh(x / CMP_COF), asinh(y / CMP_COF)),
                 pos_sf = 100 * mean(px), pos_as = 100 * mean(py), agree = 100 * mean(px == py),
                 med_pos_sf = if (sum(px) >= 20) stats::median(x[px]) else NA_real_,
                 med_pos_as = if (sum(py) >= 20) stats::median(y[py]) else NA_real_,
                 # same cells, positive by SpectroFlo: how bright AutoSpectral makes them, relative to SpectroFlo
                 bright_ratio = if (sum(px) >= 20) stats::median(y[px]) / stats::median(x[px]) else NA_real_,
                 r_pos = if (sum(px | py) >= 50) stats::cor(asinh(x[px | py] / CMP_COF), asinh(y[px | py] / CMP_COF)) else NA_real_,
                 stringsAsFactors = FALSE)
    }))
  }))
  per_file$si_sf <- (per_file$med_pos_sf - neg$SpectroFlo$med[per_file$channel]) / (2 * neg$SpectroFlo$rsd[per_file$channel])
  per_file$si_as <- (per_file$med_pos_as - neg$AutoSpectral$med[per_file$channel]) / (2 * neg$AutoSpectral$rsd[per_file$channel])
  lab <- marker_labels(as_dir, ch)
  st <- per_file[!per_file$unstained & per_file$cells >= CMP_MIN_CELLS, ]   # stained tubes (skips water / blanks)
  summ <- do.call(rbind, lapply(ch, function(c) {
    s <- st[st$channel == c, ]
    data.frame(marker = unname(lab[c]), channel = c, r = stats::median(s$r), r_pos = stats::median(s$r_pos, na.rm = TRUE),
               bright_ratio = stats::median(s$bright_ratio, na.rm = TRUE),
               unstained_median_sf = neg$SpectroFlo$med[[c]], unstained_median_as = neg$AutoSpectral$med[[c]],
               unstained_rsd_sf = neg$SpectroFlo$rsd[[c]], unstained_rsd_as = neg$AutoSpectral$rsd[[c]],
               pos_sf = stats::median(s$pos_sf), pos_as = stats::median(s$pos_as), agree = stats::median(s$agree),
               si_sf = stats::median(s$si_sf, na.rm = TRUE), si_as = stats::median(s$si_as, na.rm = TRUE),
               stringsAsFactors = FALSE)
  }))
  summ$spread_ratio <- summ$unstained_rsd_as / summ$unstained_rsd_sf
  if (identical(out_dir, file.path(as_dir, "_comparison"))) out_dir <- output_path(as_dir, "_comparison", directory = TRUE)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  write_report(per_file, output_path(out_dir, "per_file.csv"))
  write_report(summ, output_path(out_dir, "summary.csv"))
  res <- list(pairs = pr, data = dat, channels = ch, labels = lab, thr = thr, neg = neg,
              per_file = per_file, summary = summ, out_dir = out_dir, sf_dir = sf_dir, as_dir = as_dir)
  atomic_write(output_path(out_dir, "comparison.rds"), function(tmp) saveRDS(res, tmp))
  res
}

# ---- figures --------------------------------------------------------------------------------------------------
.asinh_breaks <- function() {
  v <- c(-1e4, -1e3, 0, 1e3, 1e4, 1e5, 1e6)
  list(at = asinh(v / CMP_COF), labels = c("-10k", "-1k", "0", "1k", "10k", "100k", "1M"),
       lim = asinh(c(-3e4, 4e6) / CMP_COF))
}
.theme_cmp <- function(base = 11) {
  ggplot2::theme_minimal(base_size = base) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_line(colour = "#e1e0d9", linewidth = 0.3),
                   strip.text = ggplot2::element_text(face = "bold", colour = "#0b0b0b"),
                   axis.text = ggplot2::element_text(colour = "#52514e"),
                   plot.background = ggplot2::element_rect(fill = "#fcfcfb", colour = NA),
                   legend.position = "top")
}

# Every channel: SpectroFlo value (x) against AutoSpectral value (y) for the same cells of one file.
plot_cell_by_cell <- function(res, file = NULL, channels = res$channels) {
  if (is.null(file)) file <- res$pairs$rel[which.max(vapply(res$data, function(d) d$n_cells, 0) * !res$pairs$unstained)]
  d <- res$data[[file]]
  df <- do.call(rbind, lapply(channels, function(c)
    data.frame(panel = res$labels[[c]], x = asinh(d$sf[, c] / CMP_COF), y = asinh(d$as[, c] / CMP_COF))))
  df$panel <- factor(df$panel, levels = unname(res$labels[channels]))
  b <- .asinh_breaks()
  ggplot2::ggplot(df, ggplot2::aes(x, y)) +
    ggplot2::geom_hex(bins = 70) +
    ggplot2::scale_fill_gradient(low = "#cde2fb", high = "#0d366b", trans = "log10", name = "cells") +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "#e34948", linewidth = 0.4) +
    ggplot2::facet_wrap(~panel, ncol = 4) +
    ggplot2::scale_x_continuous(breaks = b$at, labels = b$labels) +
    ggplot2::scale_y_continuous(breaks = b$at, labels = b$labels) +
    ggplot2::coord_cartesian(xlim = b$lim, ylim = b$lim) +
    ggplot2::labs(x = "SpectroFlo (Unmixed export)", y = "AutoSpectral (this app, from Raw)",
                  title = basename(file), subtitle = "Same cells in both; red line = identical value") +
    .theme_cmp(10)
}

# Spread of the unstained in each channel: robust SD, both methods (lower = less leftover autofluorescence/noise).
plot_unstained_spread <- function(res) {
  s <- res$summary
  df <- rbind(data.frame(marker = s$marker, method = "SpectroFlo", rsd = s$unstained_rsd_sf),
              data.frame(marker = s$marker, method = "AutoSpectral", rsd = s$unstained_rsd_as))
  df$marker <- factor(df$marker, levels = rev(s$marker))
  ggplot2::ggplot(df, ggplot2::aes(rsd, marker, fill = method)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.75), width = 0.7) +
    ggplot2::scale_fill_manual(values = CMP_COLS, name = NULL) +
    ggplot2::scale_x_continuous(labels = function(v) format(v, big.mark = ",", scientific = FALSE)) +
    ggplot2::labs(x = "Robust SD of the unstained cells (unmixed units)", y = NULL,
                  title = "Spread of the negative", subtitle = "Unstained tube, same cells in both methods") +
    .theme_cmp(11)
}

# % above each method's own unstained threshold, per file, for chosen channels (e.g. RTK channels in FMO tubes).
plot_positivity <- function(res, channels = res$channels, files = res$pairs$rel[!res$pairs$unstained]) {
  p <- res$per_file[res$per_file$channel %in% channels & res$per_file$file %in% files & res$per_file$cells >= CMP_MIN_CELLS, ]
  df <- rbind(data.frame(p[c("file", "group", "channel")], method = "SpectroFlo", pos = p$pos_sf),
              data.frame(p[c("file", "group", "channel")], method = "AutoSpectral", pos = p$pos_as))
  two_line <- function(x) sub(" ", "\n", x)                       # "CD4 Spark Blue 550" -> marker over dye
  df$marker <- factor(two_line(res$labels[df$channel]), levels = two_line(unname(res$labels[channels])))
  df$method <- factor(df$method, levels = names(CMP_COLS))
  dodge <- 0.6
  ggplot2::ggplot(df, ggplot2::aes(group, pos, colour = method)) +
    ggplot2::geom_hline(yintercept = 100 * (1 - CMP_Q), colour = "#898781", linewidth = 0.3) +
    ggplot2::geom_point(size = 2.2, position = ggplot2::position_jitterdodge(jitter.width = 0.12, jitter.height = 0,
                                                                            dodge.width = dodge, seed = 1)) +
    ggplot2::stat_summary(ggplot2::aes(group = method), fun = stats::median, geom = "crossbar", width = 0.45,
                          colour = "#0b0b0b", linewidth = 0.25, position = ggplot2::position_dodge(width = dodge)) +
    ggplot2::facet_wrap(~marker, ncol = positivity_cols(length(channels)), scales = "free_y") +
    ggplot2::scale_colour_manual(values = CMP_COLS, name = NULL) +
    ggplot2::expand_limits(y = 0) +
    ggplot2::labs(x = NULL, y = "% cells above the unstained 99.5th percentile",
                  title = "Positive cells per tube (one dot per tube; bar = median)",
                  subtitle = "Grey line = 0.5%, the rate expected with no stain. In a tube that lacks a marker's antibody, every positive is a false positive.") +
    .theme_cmp(10) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
}
positivity_cols <- function(n) min(8, max(1, n))
positivity_rows <- function(n) ceiling(max(1, n) / positivity_cols(n))

# One channel, chosen files: distribution in both methods.
plot_histograms <- function(res, channel, files = res$pairs$rel) {
  df <- do.call(rbind, lapply(files, function(f) { d <- res$data[[f]]
    rbind(data.frame(file = basename(f), method = "SpectroFlo", v = asinh(d$sf[, channel] / CMP_COF)),
          data.frame(file = basename(f), method = "AutoSpectral", v = asinh(d$as[, channel] / CMP_COF))) }))
  b <- .asinh_breaks()
  ggplot2::ggplot(df, ggplot2::aes(v, colour = method)) +
    ggplot2::geom_density(linewidth = 0.6, adjust = 0.6) +
    ggplot2::facet_wrap(~file, ncol = 1, scales = "free_y") +
    ggplot2::scale_colour_manual(values = CMP_COLS, name = NULL) +
    ggplot2::scale_x_continuous(breaks = b$at, labels = b$labels) +
    ggplot2::coord_cartesian(xlim = b$lim) +
    ggplot2::labs(x = res$labels[[channel]], y = NULL, title = res$labels[[channel]]) +
    .theme_cmp(10) + ggplot2::theme(axis.text.y = ggplot2::element_blank())
}

# AutoSpectral's own side-by-side biplots (compare.unmixed.data) for one file and chosen channel pairs.
plot_biplots_autospectral <- function(res, file, channels, out_dir = res$out_dir, title = "biplots") {
  d <- res$data[[file]]
  strip <- function(m) { colnames(m) <- sub("-A$", "", colnames(m)); m }
  asp <- AutoSpectral::get.autospectral.param("aurora", figures = FALSE)
  f <- output_path(out_dir, paste0(title, ".jpg"))
  stage <- private_dir(out_dir, ".pear-comparison-")
  on.exit(unlink(stage, recursive = TRUE))
  AutoSpectral::compare.unmixed.data(list(SpectroFlo = strip(d$sf), AutoSpectral = strip(d$as)),
                                     channels = sub("-A$", "", channels), asp = asp, save = TRUE,
                                     title = title, output.dir = stage)
  atomic_write(f, function(tmp) {
    if (!file.copy(file.path(stage, basename(f)), tmp)) stop("Could not save the comparison image.")
  })
}

save_comparison_figures <- function(res, out_dir = res$out_dir, fmo_channels = NULL) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out <- c(
    cell_by_cell = output_path(out_dir, "cell_by_cell.png"),
    unstained_spread = output_path(out_dir, "unstained_spread.png"),
    positivity = output_path(out_dir, "positivity.png"))
  save_plot <- function(path, ...) atomic_write(path, function(tmp) ggplot2::ggsave(tmp, ...))
  save_plot(out[["cell_by_cell"]], plot_cell_by_cell(res), width = 11, height = 11, dpi = 150, bg = "#fcfcfb", device = ragg::agg_png)
  save_plot(out[["unstained_spread"]], plot_unstained_spread(res), width = 8, height = 7, dpi = 150, bg = "#fcfcfb", device = ragg::agg_png)
  ch <- if (is.null(fmo_channels)) res$channels else fmo_channels
  save_plot(out[["positivity"]], plot_positivity(res, ch), width = 1.6 * positivity_cols(length(ch)) + 1.2,
                  height = 3.2 * positivity_rows(length(ch)) + 1.4, dpi = 150, bg = "#fcfcfb", device = ragg::agg_png)
  out
}
