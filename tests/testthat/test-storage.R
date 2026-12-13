test_that("workspace path validation permits normal destinations and disallows linked directories", {
  root <- tempfile("workspace-"); dir.create(root)
  cache <- output_path(root, "_gating/sub", directory = TRUE)
  expect_identical(output_path(root, "_gating/sub/merged.rds"), file.path(cache, "merged.rds"))
  expect_error(output_path(root, "../different"), "Invalid output path")
  other <- tempfile("another-workspace-"); dir.create(other)
  expect_true(file.symlink(other, file.path(root, "shortcut")))
  expect_error(output_path(root, "shortcut", "file.json"), "Linked output")
})

test_that("an interrupted save preserves the previous contents and cleans its temporary directory", {
  root <- tempfile("workspace-"); dir.create(root)
  f <- output_path(root, "workspace.json")
  atomic_write(f, function(tmp) writeLines("first", tmp))
  expect_error(atomic_write(f, function(tmp) {
    writeLines("partial", tmp)
    stop("interrupted")
  }), "interrupted")
  expect_identical(readLines(f), "first")
  expect_identical(list.files(root, all.files = TRUE, no.. = TRUE), "workspace.json")
  atomic_write(f, function(tmp) writeLines("second", tmp))
  expect_identical(readLines(f), "second")
})

test_that("a gating run interrupted after the first tube retains the last completed outputs", {
  x <- make_events(600)$x
  d <- make_unmixed_dir(files = list("p/A.fcs" = x, "p/B.fcs" = x))
  st <- truth_state(); st$export_pops <- "live"
  run_gating(d, st)
  out <- file.path(d, "_gating")
  before <- list.files(out, recursive = TRUE, all.files = TRUE, full.names = TRUE)
  hashes <- tools::md5sum(before)
  expect_error(run_gating(d, st, progress = function(i, n, f) if (i == 2) stop("interrupted")), "interrupted")
  expect_identical(list.files(out, recursive = TRUE, all.files = TRUE, full.names = TRUE), before)
  expect_identical(tools::md5sum(before), hashes)
})

test_that("Unmix reserves a fresh run folder and incomplete folders stay out of Gate", {
  root <- tempfile("unmix-"); dir.create(root)
  first <- reserve_unmix_dir(file.path(root, "output"))
  second <- reserve_unmix_dir(file.path(root, "output"))
  expect_false(identical(first, second))
  file.create(file.path(second, UNMIX_INCOMPLETE))
  expect_error(list_samples(second), "Unmixing did not complete")
  expect_equal(nrow(list_samples(first)), 0)
})

test_that("spreadsheet reports quote formula-like text and keep number-like labels", {
  root <- tempfile("reports-"); dir.create(root)
  f <- output_path(root, "qc.csv")
  write_report(data.frame(label = c("+sample", "-1+2", "-1.5", "plain"), n = 1:4), f)
  csv <- read.csv(f)
  expect_identical(csv$label, c("'+sample", "'-1+2", "-1.5", "plain"))
  expect_identical(csv$n, 1:4)
})
