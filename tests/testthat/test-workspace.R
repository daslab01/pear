# Pear workspace.json: the analysis as plain text in the folder itself. Exact round trip of the state, rebuilt when
# state.rds is lost or broken, and the folder (or a study with its batches) still loads after being copied elsewhere.

test_that("ws_json / ws_value round-trip every kind of value the state holds exactly", {
  rt <- function(x) ws_value(jsonlite::parse_json(ws_json(x)))
  xs <- list(1, c(a = 1), Inf, -Inf, c(1, Inf, -Inf, NA, NaN), NA_real_, NA, NA_character_, character(), numeric(), list(),
             setNames(list(), character()), 1:3, c(1L, NA), list(a = NULL, b = list(NULL)), list(NULL, NULL),
             matrix(c(0, -.1, 1 / 3, 0), 2, dimnames = list(c("a", "b"), c("a", "b"))), empty_comp(c("x", "y")),
             data.frame(a = c("x", NA), b = c(1.5, Inf), stringsAsFactors = FALSE), empty_tree(), data.frame(a = 1:3)[2:3, , drop = FALSE],
             factor(c("u", "v")), "Inf", c("NA", "x"), c("Inf", NA), TRUE, c(TRUE, NA), list(`~x` = 1), list(a = 1, 2), list(a = 1, a = 2),
             pi * 1e-300, 0.1 + 0.2, 1e22, .Machine$double.xmax, -.Machine$double.xmin, "é µ ⁺ \"q\" \n \\ /   \U0001F350",
             truth_geom(), truth_gates(), truth_tree(), PANEL, COF1, as.numeric(Sys.time()))
  for (i in seq_along(xs)) expect_identical(rt(xs[[i]]), xs[[i]], info = paste(i, ws_json(xs[[i]])))
  expect_match(ws_json(truth_geom()), '"x1": ["Inf"]', fixed = TRUE)                    # readable: gate edges as plain numbers / Inf
  expect_false(grepl("[^\x01-\x7e]", ws_json("é ⁺")))                                     # ASCII only: \u escapes
})

ws_dir <- function(root) {
  e1 <- make_events(3000, seed = 41); e2 <- make_events(3000, seed = 42); u <- make_events(2000, seed = 43, pops = c(A = 0, B = 0, C = 1))
  make_unmixed_dir(file.path(root, "Exp 1_AutoSpectral"), files = list("p/S1.fcs" = e1$x, "p/S2.fcs" = e2$x, "p/U Unstained.fcs" = u$x))
}
gate_and_run <- function(d, edit = TRUE) {   # -> list(state as saved, counts)
  out <- NULL
  testServer(gate_server, {
    session$setInputs(g_dir = d, g_load = 1); stopifnot(!is.null(g$st))
    if (edit) { st <- g$st; st$tree <- truth_tree(); st$geom <- truth_geom(); st$gates <- truth_gates()
      st$overrides <- list(`p/S2.fcs` = list(debris = truth_gates()$debris)); st$geom_override <- list(`p/S2.fcs` = list(g3 = list(cx = 2.4, cy = 2.6)))
      st$comp[1, 2] <- -.01; g$st <- st; session$setInputs(main_tab = FIG_TAB); save_st() }   # Figures visit: gating-strategy figure
    session$setInputs(g_run = 1)
    out <<- list(st = g$st, counts = read_counts(file.path(d, "_gating")), msg = g$msg)
  })
  out
}
strip <- function(st) { st$unstained_raw <- NULL; st$saved <- NULL; st }

test_that("every save writes Pear workspace.json; it holds the state (minus caches), no paths of this machine", {
  d <- ws_dir(tempfile("ws_")); r <- gate_and_run(d)
  wf <- file.path(d, WS_FILE); expect_true(file.exists(wf))
  rds <- readRDS(file.path(d, "_gating/state.rds")); w <- read_workspace(d)
  expect_identical(w$state, { rds$unstained_raw <- NULL; rds })                         # exact, Inf gate edges included
  expect_true(is.numeric(rds$saved)); expect_length(w$state$figs, 1); expect_identical(w$state$comp[1, 2], -.01)
  txt <- readLines(wf, warn = FALSE)
  expect_false(any(grepl(dirname(d), txt, fixed = TRUE))); expect_false(any(grepl(path.expand("~"), txt, fixed = TRUE)))
  expect_identical(jsonlite::fromJSON(wf)$format, "Pear workspace")                        # any JSON reader opens it
})

test_that("a missing, corrupt or rejected state.rds is rebuilt from Pear workspace.json; a newer JSON wins", {
  d <- ws_dir(tempfile("ws_")); r0 <- gate_and_run(d); sf <- file.path(d, "_gating/state.rds")
  unlink(sf); r1 <- gate_and_run(d, edit = FALSE)
  expect_identical(strip(r1$st), strip(r0$st)); expect_identical(r1$counts, r0$counts); expect_true(file.exists(sf))   # saved again
  writeBin(as.raw(1:50), sf); r2 <- gate_and_run(d, edit = FALSE); expect_identical(r2$counts, r0$counts)
  saveRDS(list(tree = function() 1), sf); r3 <- gate_and_run(d, edit = FALSE); expect_identical(strip(r3$st), strip(r0$st))
  # JSON newer than state.rds (e.g. a colleague's workspace.json copied in): JSON used
  st <- readRDS(sf); st$saved <- st$saved - 100; st$tree <- st$tree[1, ]; saveRDS(st, sf)
  expect_identical(load_state(d)$st$tree, truth_tree()); expect_null(load_state(d)$note)
  # both broken: an error, not a silent fresh start
  writeLines("{ not json", file.path(d, WS_FILE)); writeBin(as.raw(1:50), sf); expect_error(load_state(d))
  unlink(sf); expect_error(load_state(d), "could not be read")
})

test_that("the folder copied to another place still loads with identical gates and counts", {
  d <- ws_dir(tempfile("ws_")); r0 <- gate_and_run(d)
  to <- tempfile("moved_"); dir.create(to); file.copy(d, to, recursive = TRUE); d2 <- normalizePath(file.path(to, basename(d)))
  unlink(file.path(d2, "_gating/state.rds")); unlink(d, recursive = TRUE)                  # the original is gone; JSON only
  r1 <- gate_and_run(d2, edit = FALSE)
  expect_identical(strip(r1$st), strip(r0$st)); expect_identical(r1$counts, r0$counts)
  expect_identical(count_of(r1$counts, "p/S1.fcs", "CD4T"), count_of(r0$counts, "p/S1.fcs", "CD4T"))
})

test_that("study: batches stored relative to the study folder; the moved tree loads; a lost batch is named", {
  root <- tempfile("study_"); dir.create(root)
  e <- make_events(1500, seed = 44); u <- make_events(1500, seed = 45, pops = c(A = 0, B = 0, C = 1))
  b1 <- make_unmixed_dir(file.path(root, "B1_AutoSpectral"), files = list("p/S.fcs" = e$x, "p/U Unstained.fcs" = u$x))
  b2 <- make_unmixed_dir(file.path(root, "study", "B2_AutoSpectral"), files = list("p/S.fcs" = e$x))
  sd <- file.path(root, "study"); new_study(sd); add_batch(sd, b1); add_batch(sd, b2)
  expect_identical(read.csv(file.path(sd, STUDY_FILE))$dir, c("../B1_AutoSpectral", "B2_AutoSpectral"))
  expect_identical(read_study(sd)$dir, c(b1, b2))
  r0 <- gate_and_run(sd); expect_match(r0$msg, "Study of 2 batches")
  w <- read_workspace(sd); expect_identical(w$study_batches$dir, c("../B1_AutoSpectral", "B2_AutoSpectral"))
  # the whole tree moved; study.csv lost too: made again from the workspace
  to <- tempfile("moved_"); dir.create(to); file.copy(root, to, recursive = TRUE); unlink(root, recursive = TRUE)
  sd2 <- normalizePath(file.path(to, basename(root), "study")); unlink(file.path(sd2, STUDY_FILE))
  r1 <- gate_and_run(sd2, edit = FALSE)
  expect_identical(strip(r1$st), strip(r0$st)); expect_identical(r1$counts, r0$counts)
  # an old study.csv with absolute paths that no longer exist: found by name beside the study, then stored relative
  write.csv(data.frame(batch = c("B1", "B2"), dir = c("/nowhere/B1_AutoSpectral", "/nowhere/B2_AutoSpectral")), file.path(sd2, STUDY_FILE), row.names = FALSE)
  r2 <- gate_and_run(sd2, edit = FALSE); expect_identical(r2$counts, r0$counts)
  expect_identical(read.csv(file.path(sd2, STUDY_FILE))$dir, c("../B1_AutoSpectral", "B2_AutoSpectral"))
  # a batch that can't be found: nothing loaded (the notification names B1 and its stored path)
  unlink(file.path(dirname(sd2), "B1_AutoSpectral"), recursive = TRUE)
  expect_identical(read_study(sd2)$stored[1], "../B1_AutoSpectral"); expect_false(dir.exists(read_study(sd2)$dir[1]))
  testServer(gate_server, { session$setInputs(g_dir = sd2, g_load = 1); expect_null(g$st) })
  expect_true(is.na(rel_dir("/a/b/c", "/x/y"))); expect_identical(rel_dir(tempdir(), tempdir()), NA_character_)
})

test_that("drop_dir: a dropped folder as is, a dropped file -> its folder, junk -> NULL", {
  d <- normalizePath(tempfile("drop_"), mustWork = FALSE); dir.create(d); f <- file.path(d, "a b.fcs"); writeLines("x", f)
  expect_identical(drop_dir(d), d); expect_identical(drop_dir(paste0(d, "/")), d); expect_identical(drop_dir(f), d)
  expect_null(drop_dir(c(d, d))); expect_null(drop_dir(1)); expect_null(drop_dir("")); expect_null(drop_dir("a\nb")); expect_null(drop_dir(NA_character_))
  expect_identical(drop_dir("/no/such/folder"), "/no/such/folder")                          # typed-in as is; Load reports it
})
