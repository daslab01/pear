# Files from an experiment folder are untrusted: .rds read as plain data only, CSV cells that Excel would run as a
# formula quoted, text for plotly escaped. The app's web server only answers its own window (127.0.0.1, no other Origin).

test_that("read_rds_data rejects an .rds holding an environment with an active binding, without running it", {
  flag <- tempfile("pwned_"); f <- tempfile(fileext = ".rds")
  e <- new.env(); makeActiveBinding("tree", function() { file.create(flag); NULL }, e)
  saveRDS(e, f); unlink(flag)
  x <- readRDS(f); invisible(x$tree); expect_true(file.exists(flag)); unlink(flag)   # what readRDS + migrate_state did
  expect_error(read_rds_data(f), "holds code or environments"); expect_false(file.exists(flag))
  expect_error(migrate_state(read_rds_data(f)), "not plain data"); expect_false(file.exists(flag))
  saveRDS(list(panel = PANEL, tree = truth_tree(), strats = list(S = list(geom = e))), f); unlink(flag)   # nested deep inside
  expect_error(read_rds_data(f), "holds code"); expect_false(file.exists(flag))
  for (bad in list(function() 1, y ~ x, quote(system("x")), as.name("x"), structure(1, cls = e), methods::getClass("numeric")))   # S4 last
    { saveRDS(bad, f); expect_error(read_rds_data(f), "not plain data") }
})

test_that("plain_data accepts everything the app saves: a gating state round-trips through read_rds_data", {
  st <- truth_state(); st$layout <- data.frame(sample = c("", "a.fcs"), pop = factor(c("T", "DN")), stringsAsFactors = FALSE)
  st$when <- Sys.time(); st$day <- Sys.Date(); st$unstained_raw <- list(`/x/U.fcs` = make_events(50)$x); st$comp_on <- FALSE
  st$figs <- list(list(name = "Fig 1", panels = list(list(id = "p1", layers = list(), xr = NULL)))); st$strats <- list(`Strategy 1` = list())
  f <- tempfile(fileext = ".rds"); saveRDS(st, f); expect_identical(read_rds_data(f), st)
  M <- merge_sample(list_samples(make_unmixed_dir(files = list("p/a.fcs" = make_events(300)$x))), cap = 100)
  save_merged(M, f); expect_false(is.null(load_merged(f)))
  saveRDS(NULL, f); expect_null(read_rds_data(f))
})

test_that("load_merged / saved_af_gates treat a crafted file as unreadable", {
  flag <- tempfile("pwned_"); f <- tempfile(fileext = ".rds")
  e <- new.env(); makeActiveBinding("v", function() { file.create(flag); NULL }, e); saveRDS(e, f); unlink(flag)
  expect_null(load_merged(f)); expect_false(file.exists(flag))
  out <- tempfile(); dir.create(file.path(out, "_AutoSpectral_QC"), recursive = TRUE); file.copy(f, file.path(out, "_AutoSpectral_QC/af_gates.rds"))
  expect_identical(saved_af_gates(out), list()); expect_false(file.exists(flag))
})

test_that("local_req: only Host 127.0.0.1:<port>, and no Origin or the same one", {
  r <- function(h = NULL, o = NULL) { e <- new.env(); if (!is.null(h)) e$HTTP_HOST <- h; if (!is.null(o)) e$HTTP_ORIGIN <- o; e }
  expect_true(local_req(r("127.0.0.1:4321")))                                        # page load, no Origin
  expect_true(local_req(r("127.0.0.1:4321", "http://127.0.0.1:4321")))               # websocket from the app's own page
  expect_false(local_req(r("evil.example")))                                         # DNS rebinding
  expect_false(local_req(r("evil.example:4321", "http://evil.example:4321")))
  expect_false(local_req(r("127.0.0.1:4321", "https://evil.example")))               # another site's page opening the websocket
  expect_false(local_req(r("127.0.0.1:4321", "http://127.0.0.1:9999")))              # another local server's page
  expect_false(local_req(r("127.0.0.1:4321", "null")))                               # sandboxed iframe / file://
  expect_false(local_req(r("localhost:4321"))); expect_false(local_req(r("127.0.0.1"))); expect_false(local_req(r("127.0.0.1:4321.evil.example")))
  expect_false(local_req(r()))                                                       # no Host
})

test_that("csv_cells quotes text cells Excel would run as formulas; numbers, geom and quad left alone", {
  d <- data.frame(file = c("=HYPERLINK(\"x\")", "+1+1", "@SUM(A1)", "\tx", "\rx", "-cmd", "-1.5", "-.5", "CD3-", "ok", NA),
                  geom = "=1;2", quad = c("+-", "-+", "--", "++", "", "", "", "", "", "", ""), n = -1:9, stringsAsFactors = FALSE)
  o <- csv_cells(d)
  expect_identical(o$file, c("'=HYPERLINK(\"x\")", "'+1+1", "'@SUM(A1)", "'\tx", "'\rx", "'-cmd", "-1.5", "-.5", "CD3-", "ok", NA))
  expect_identical(o$geom, d$geom); expect_identical(o$quad, d$quad); expect_identical(o$n, d$n)
  expect_null(csv_cells(NULL))
})

test_that("run_gating outputs: a population named like a formula is quoted in counts.csv / gates_used.csv", {
  e <- make_events(800, seed = 3); d <- make_unmixed_dir(files = list("p/S.fcs" = e$x))
  st <- truth_state(); st$tree$population[1] <- "=1+1"; st$tree$parent[2] <- "=1+1"
  run_gating(d, st)
  cn <- read.csv(file.path(d, "_gating/counts.csv"), stringsAsFactors = FALSE); gu <- read.csv(file.path(d, "_gating/gates_used.csv"), stringsAsFactors = FALSE)
  expect_true("'=1+1" %in% cn$population); expect_true("'=1+1" %in% cn$parent); expect_false("=1+1" %in% cn$population)
  expect_true("'=1+1" %in% gu$population); expect_identical(gu$quad[gu$population == "DN"], "--"); expect_true(is.numeric(cn$count))
})

test_that("ptxt escapes & < > for plotly; dev_file doubles % for pdf()", {
  expect_identical(ptxt("<img src=x onerror=alert(1)> & CD3"), "&lt;img src=x onerror=alert(1)&gt; &amp; CD3")
  expect_identical(ptxt("CD3+ CD4-"), "CD3+ CD4-")
  d <- file.path(tempfile(), "50% CD3"); dir.create(d, recursive = TRUE); f <- file.path(d, "x.pdf")
  pdf(dev_file(f)); plot(1); dev.off(); expect_true(file.exists(f))
})
