# Generates stained-glass pear icon variants (SVG + PNG) and a contact sheet.
# Run from this folder:  Rscript make_variants.R
suppressMessages(library(magick))
PEAR <- "M512 300 C 455 300 430 345 428 400 C 426 455 400 490 365 535 C 315 600 300 660 318 722 C 345 815 430 858 512 858 C 594 858 679 815 706 722 C 724 660 709 600 659 535 C 624 490 598 455 596 400 C 594 345 569 300 512 300 Z"

# Spectrum roughly following the Aurora lasers: UV, violet, blue, yellow-green, red
SPEC <- c("#5B2C9E","#3D4FD1","#1E88E5","#00ACC1","#2EB872","#9CCC3C","#F2D32B","#F7A21B","#EF5B2A","#D7263D","#A5124A")
PAST <- c("#B9A7E8","#9FB4F2","#8FD0F0","#93E0D4","#A8E6A1","#D8EE9A","#FFE89A","#FFC98F","#FFAA9A","#F59AB5","#D8A6E0")

defs <- function(bg_top, bg_bot) sprintf('<defs>
  <linearGradient id="bg" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="%s"/><stop offset="1" stop-color="%s"/></linearGradient>
  <clipPath id="pc"><path d="%s"/></clipPath>
  <radialGradient id="shine" cx="0.35" cy="0.45" r="0.7"><stop offset="0" stop-color="#fff" stop-opacity="0.35"/><stop offset="0.6" stop-color="#fff" stop-opacity="0"/></radialGradient>
  <filter id="sh" x="-20%%" y="-20%%" width="140%%" height="140%%"><feDropShadow dx="0" dy="16" stdDeviation="20" flood-color="#3a3320" flood-opacity="0.25"/></filter>
</defs>', bg_top, bg_bot, PEAR)

frame <- function(body, bg = c("#FBF8EF","#EEE9D8"), lead = "#2B2A33", stem = TRUE) {
  paste0('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1024 1024" width="1024" height="1024">',
    defs(bg[1], bg[2]),
    '<rect x="100" y="100" width="824" height="824" rx="185" fill="url(#bg)" stroke="#D9D2BC" stroke-width="3"/>',
    '<g filter="url(#sh)"><path d="', PEAR, '" fill="', lead, '"/></g>',
    '<g clip-path="url(#pc)">', body, '<rect x="0" y="0" width="1024" height="1024" fill="url(#shine)"/></g>',
    '<path d="', PEAR, '" fill="none" stroke="', lead, '" stroke-width="16" stroke-linejoin="round"/>',
    if (stem) paste0('<path d="M510 312 C 512 270 520 238 540 205" fill="none" stroke="#6B4423" stroke-width="22" stroke-linecap="round"/>',
      '<path d="M532 238 C 575 190 650 182 700 205 C 668 255 600 280 532 238 Z" fill="#4E9A35" stroke="', lead, '" stroke-width="6"/>',
      '<path d="M540 236 C 590 225 640 212 690 207" fill="none" stroke="', lead, '" stroke-width="5" stroke-linecap="round"/>'),
    '</svg>')
}
poly <- function(x, y, fill, lead, lw) sprintf('<polygon points="%s" fill="%s" stroke="%s" stroke-width="%s" stroke-linejoin="round"/>',
  paste(sprintf("%.1f,%.1f", x, y), collapse = " "), fill, lead, lw)

# A: irregular stained-glass mosaic, colour runs through the spectrum top-left -> bottom-right
mosaic <- function(pal, lead, seed = 3, n = 7, lw = 10) {
  set.seed(seed); xs <- seq(300, 724, length.out = n + 1); ys <- seq(290, 870, length.out = n + 2)
  gx <- outer(rep(1, length(ys)), xs); gy <- outer(ys, rep(1, length(xs)))
  jx <- gx + matrix(runif(length(gx), -22, 22), nrow(gx)); jy <- gy + matrix(runif(length(gy), -22, 22), nrow(gy))
  out <- character()
  for (i in seq_len(nrow(gx) - 1)) for (j in seq_len(ncol(gx) - 1)) {
    x <- c(jx[i, j], jx[i, j + 1], jx[i + 1, j + 1], jx[i + 1, j]); y <- c(jy[i, j], jy[i, j + 1], jy[i + 1, j + 1], jy[i + 1, j])
    t <- (i / nrow(gx) * 0.65 + j / ncol(gx) * 0.35); k <- pmin(length(pal), pmax(1, round(t * (length(pal) - 1) + 1 + sample(-1:1, 1))))
    if (runif(1) < .5) { # split some quads into two triangles of neighbouring colours
      out <- c(out, poly(x[c(1, 2, 3)], y[c(1, 2, 3)], pal[k], lead, lw), poly(x[c(1, 3, 4)], y[c(1, 3, 4)], pal[min(length(pal), k + 1)], lead, lw))
    } else out <- c(out, poly(x, y, pal[k], lead, lw))
  }
  paste(out, collapse = "")
}
# B: vertical spectral bands, like detector channels across the lasers
bands <- function(pal, lead, lw = 8) {
  xs <- seq(300, 724, length.out = length(pal) + 1)
  paste(vapply(seq_along(pal), function(i) poly(c(xs[i], xs[i + 1], xs[i + 1] + 30, xs[i] + 30), c(280, 280, 880, 880), pal[i], lead, lw), ""), collapse = "")
}
# C: rose-window wedges radiating from the core of the pear
rose <- function(pal, lead, lw = 9) {
  cx <- 512; cy <- 680; n <- length(pal) * 2; out <- character()
  for (r in list(c(0, 110), c(110, 260), c(260, 600))) for (i in seq_len(n)) {
    a <- (i - 1) / n * 2 * pi + r[1] / 400; b <- i / n * 2 * pi + r[1] / 400
    x <- cx + c(r[1] * cos(a), r[2] * cos(a), r[2] * cos(b), r[1] * cos(b)); y <- cy + c(r[1] * sin(a), r[2] * sin(a), r[2] * sin(b), r[1] * sin(b))
    k <- ((i - 1 + (r[1] > 0) * 3 + (r[1] > 200) * 2) %% length(pal)) + 1
    out <- c(out, poly(x, y, pal[k], lead, lw))
  }
  paste(out, collapse = "")
}
# D: a single emission spectrum drawn as glass: green pear with a bright spectral curve band of glass panes
curve_glass <- function(lead, lw = 9) {
  base <- mosaic(c("#7FB043","#93C24C","#A9CF57","#BEDB66","#8DBA48","#A2C953"), lead, seed = 8, n = 6, lw = lw)
  xs <- seq(300, 724, length.out = length(SPEC) + 1)
  pk <- function(x) 840 - 330 * exp(-((x - 500) / 110)^2) - 90 * exp(-((x - 640) / 60)^2)   # emission spectrum, filled below
  rib <- vapply(seq_along(SPEC), function(i) { x <- seq(xs[i], xs[i + 1], length.out = 6); poly(c(x, rev(x)), c(pk(x), rep(900, 6)), SPEC[i], lead, lw) }, "")
  paste(c(base, rib), collapse = "")
}

v <- list(
  A_mosaic_spectrum  = frame(mosaic(SPEC, "#2B2A33")),
  B_mosaic_pastel    = frame(mosaic(PAST, "#4A4652", seed = 5), lead = "#4A4652"),
  C_spectral_bands   = frame(bands(SPEC, "#2B2A33")),
  D_rose_window      = frame(rose(SPEC, "#2B2A33")),
  E_green_with_spectrum = frame(curve_glass("#2B2A33")),
  F_mosaic_on_sky    = frame(mosaic(SPEC, "#2B2A33", seed = 11, n = 9, lw = 8), bg = c("#EEF4FB","#DCE6F2"))
)
imgs <- list()
for (nm in names(v)) {
  writeLines(v[[nm]], paste0(nm, ".svg"))
  im <- image_resize(image_read(paste0(nm, ".svg"), density = 96), "1024x1024!")
  image_write(im, paste0(nm, ".png"), format = "png"); imgs[[nm]] <- im
}
lab <- lapply(names(imgs), function(nm) image_annotate(image_border(image_resize(imgs[[nm]], "380x380"), "white", "10x10"),
  sub("_", "  ", nm), size = 20, gravity = "south", color = "#333333"))
row1 <- image_append(do.call(c, lab[1:3])); row2 <- image_append(do.call(c, lab[4:6]))
sheet <- image_background(image_append(c(row1, row2), stack = TRUE), "white")
small <- image_append(do.call(c, lapply(imgs, function(i) image_border(image_resize(i, "64x64"), "white", "8x8"))))
image_write(image_flatten(sheet), "variants_sheet.png", format = "png"); image_write(image_flatten(image_background(small, "white")), "variants_small_sizes.png", format = "png")
