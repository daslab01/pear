# Test runner for the Pear Shiny app (not an R package, so testthat::test_dir instead of test_check).
#   Rscript tests/testthat.R                      from the repository root
#   PEAR_TEST_LIB=/path/to/lib Rscript tests/testthat.R    extra library first on .libPaths() (e.g. AutoSpectral)
# Tests that need AutoSpectral / AutoSpectralRcpp are skipped when those packages are not installed.
# PEAR_SLOW=1 also runs the AutoSpectral unmixing and full-app smoke tests that take longer.
extra <- Sys.getenv("PEAR_TEST_LIB"); if (nzchar(extra)) .libPaths(c(extra, .libPaths()))
library(testthat)
here <- local({ a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else normalizePath("tests") })
res <- test_dir(file.path(here, "testthat"), reporter = Sys.getenv("PEAR_REPORTER", "progress"), stop_on_failure = FALSE)
df <- as.data.frame(res)
cat(sprintf("\nTotal: %d expectations | passed %d | failed %d | skipped %d | warnings %d | errors %d\n",
            sum(df$nb), sum(df$passed), sum(df$failed), sum(df$skipped), sum(df$warning), sum(df$error)))
if (sum(df$failed) > 0 || any(df$error)) quit(status = 1)
