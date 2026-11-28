# Gate geometry: point-in-polygon, rectangles / quadrants, swapped axes, text round trips.

# brute-force even-odd ray casting: every point against every edge (reference for pip's sorted fast path)
pip_ref <- function(px, py, g) {
  n <- length(g$x); inside <- logical(length(px)); if (n < 3) return(inside); j <- n
  for (i in seq_len(n)) {
    xi <- g$x[i]; yi <- g$y[i]; xj <- g$x[j]; yj <- g$y[j]; j <- i
    inside <- xor(inside, ((yi > py) != (yj > py)) & (px < (xj - xi) * (py - yi) / (yj - yi) + xi))
  }
  inside & !is.na(inside)
}

test_that("pip: unit square, outside points, bounding box", {
  sq <- list(x = c(0, 1, 1, 0), y = c(0, 0, 1, 1))
  expect_identical(pip(c(.5, 1.5, .5, -.1), c(.5, .5, -1, .5), sq), c(TRUE, FALSE, FALSE, FALSE))
  expect_identical(pip(numeric(), numeric(), sq), logical())
})

test_that("pip: fewer than 3 vertices or zero-area polygons hold nothing", {
  expect_false(any(pip(c(0, .5, 1), c(0, .5, 1), list(x = c(0, 1), y = c(0, 1)))))
  expect_false(any(pip(.5, .5, list(x = numeric(), y = numeric()))))
  line3 <- list(x = c(0, .5, 1), y = c(0, .5, 1))                 # collinear: zero area
  expect_false(any(pip(c(.25, .5, .75), c(.25, .5, .75), line3)))
  pt <- list(x = rep(2, 4), y = rep(3, 4))                         # all vertices on one point
  expect_false(any(pip(2, 3, pt)))
  flat <- list(x = c(0, 1, 1, 0), y = c(1, 1, 1, 1))               # horizontal sliver
  expect_false(any(pip(c(.5, .5), c(1, 1.0001), flat)))
})

test_that("pip: fast path (> 8 vertices) agrees with brute-force ray casting", {
  set.seed(42)
  for (k in 1:30) {
    n <- sample(9:40, 1); a <- sort(runif(n, 0, 2 * pi)); r <- runif(n, .3, 1)
    g <- list(x = r * cos(a), y = r * sin(a))
    if (k %% 3 == 0) g <- list(x = runif(n, -1, 1), y = runif(n, -1, 1))   # self-intersecting
    px <- runif(3000, -1.2, 1.2); py <- runif(3000, -1.2, 1.2)
    px[1:200] <- rep(g$x, length.out = 200); py[1:200] <- rep(g$y, length.out = 200)   # exactly on vertices
    py[201:300] <- g$y[1]                                                              # level with a vertex
    expect_identical(pip(px, py, g), pip_ref(px, py, g), info = paste("polygon", k))
  }
})

test_that("pip: few-vertex path agrees with brute force, incl. ties in y", {
  set.seed(7)
  for (k in 1:30) {
    n <- sample(3:8, 1); g <- list(x = round(runif(n, -1, 1), 1), y = round(runif(n, -1, 1), 1))
    px <- round(runif(2000, -1.2, 1.2), 1); py <- round(runif(2000, -1.2, 1.2), 1)
    expect_identical(pip(px, py, g), pip_ref(px, py, g), info = paste("polygon", k))
  }
})

test_that("pip ignores NA / NaN / Inf event coordinates (never inside a finite polygon)", {
  sq <- list(x = c(0, 1, 1, 0), y = c(0, 0, 1, 1))
  expect_identical(pip(c(NA, NaN, Inf, -Inf, .5), c(.5, .5, .5, .5, NA), sq), rep(FALSE, 5))
})

test_that("af_gated (unmix_engine) and pip (gate_engine) agree on the same polygon", {
  set.seed(3); n <- 5000
  x <- cbind(`FSC-A` = 10^runif(n, 3, 6.8), `SSC-A` = 10^runif(n, 3, 6.8))
  gate <- list(x = c(5.3, 6.6, 6.6, 6.0, 5.3), y = c(3.2, 3.2, 6.5, 6.6, 5.0))
  ok <- x[, "FSC-A"] > 0 & x[, "FSC-A"] < 4194000 & x[, "SSC-A"] < 4194000
  expect_identical(af_gated(x, gate), ok & pip(log10(pmax(x[, "FSC-A"], 1e3)), log10(pmax(x[, "SSC-A"], 1e3)), gate))
})

test_that("in_shape: rectangles with unbounded edges and quadrants", {
  xv <- c(-Inf, -5, 0, 2.5, 5, Inf, NA); yv <- c(0, 0, 0, 0, 0, 0, 0)
  r <- list(x0 = 2.5, x1 = Inf, y0 = -Inf, y1 = Inf)               # edge at plot border = unbounded
  expect_identical(in_shape(xv, yv, "rect", "", r), c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, NA))
  q <- list(cx = 1, cy = 1); xq <- c(2, 2, 0, 0, 1); yq <- c(2, 0, 2, 0, 1)
  expect_identical(in_shape(xq, yq, "quad", "++", q), c(TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_identical(in_shape(xq, yq, "quad", "+-", q), c(FALSE, TRUE, FALSE, FALSE, FALSE))
  expect_identical(in_shape(xq, yq, "quad", "-+", q), c(FALSE, FALSE, TRUE, FALSE, FALSE))
  expect_identical(in_shape(xq, yq, "quad", "--", q), c(FALSE, FALSE, FALSE, TRUE, TRUE))   # on the centre: "--"
  # the four quadrants partition every finite event exactly once
  set.seed(1); a <- rnorm(1000); b <- rnorm(1000)
  tot <- Reduce(`+`, lapply(c("++", "+-", "-+", "--"), function(k) in_shape(a, b, "quad", k, list(cx = 0, cy = 0))))
  expect_true(all(tot == 1))
})

test_that("tgeom swaps axes and is its own inverse; rev_quad swaps quadrant names", {
  r <- list(x0 = 1, x1 = 2, y0 = 3, y1 = 4); p <- list(x = 1:3, y = 4:6); q <- list(cx = 1, cy = 2)
  expect_identical(tgeom("rect", tgeom("rect", r)), r)
  expect_identical(tgeom("poly", p), list(x = 4:6, y = 1:3))
  expect_identical(tgeom("quad", q), list(cx = 2, cy = 1))
  expect_identical(rev_quad(c("+-", "-+", "++", "")), c("-+", "+-", "++", ""))
  set.seed(2); a <- rnorm(500); b <- rnorm(500)
  expect_identical(in_shape(a, b, "rect", "", r), in_shape(b, a, "rect", "", tgeom("rect", r)))
  expect_identical(in_shape(a, b, "quad", "+-", q), in_shape(b, a, "quad", rev_quad("+-"), tgeom("quad", q)))
})

test_that("geom_str / str_geom round-trip (incl. unbounded rectangle edges)", {
  gs <- list(rect = list(x0 = -Inf, x1 = 2.123456, y0 = 0, y1 = Inf), quad = list(cx = 1.5, cy = -0.25),
             poly = list(x = c(1, 2, 3.33333), y = c(-1, 0, 1)))
  for (s in names(gs)) expect_equal(str_geom(s, geom_str(s, gs[[s]])), gs[[s]], tolerance = 1e-4, info = s)   # 5 significant digits
  expect_identical(geom_str("rect", gs$rect), "-Inf;2.1235;0;Inf")
})

test_that("label_xy keeps labels inside the plotted range for unbounded rectangles", {
  u <- c(0, 10, 0, 10)
  p <- label_xy("rect", list(x0 = -Inf, x1 = Inf, y0 = -Inf, y1 = Inf), "", u)
  expect_true(all(is.finite(p)) && p[1] >= 0 && p[1] <= 10 && p[2] >= 0 && p[2] <= 10)
})

test_that("drawing gates with infinite edges does not error", {
  f <- tempfile(fileext = ".pdf"); pdf(f); on.exit({ dev.off(); unlink(f) })
  plot(0:10, 0:10, type = "n")
  expect_silent(draw_geom("rect", list(x0 = 2, x1 = Inf, y0 = -Inf, y1 = Inf)))
  expect_silent(draw_geom("quad", list(cx = 5, cy = 5)))
  expect_silent(draw_geom("poly", list(x = c(1, 2, 3), y = c(1, 3, 1))))
  rows <- data.frame(population = "P", shape = "rect", quad = "", gid = "g1")
  expect_silent(draw_tree_rows(rows, list(g1 = list(x0 = 2, x1 = Inf, y0 = -Inf, y1 = Inf)), runif(100, 0, 10), runif(100, 0, 10)))
})
