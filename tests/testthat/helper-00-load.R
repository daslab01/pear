# Loads the app's engine files into the test environment without starting Shiny.
# The app sources its files with relative paths from app/, so every file is sourced with chdir = TRUE.
# unmix_engine.R calls library(AutoSpectral) at the top: when AutoSpectral is not installed, only its function
# definitions are evaluated and AutoSpectral::readFCSheader is replaced by a flowCore-based stand-in, so the
# pure helpers (scan_experiment, af_cells, earlier_recording, ...) can still be tested.

APP_DIR <- normalizePath(file.path(getwd(), "..", "..", "app"), mustWork = FALSE)
if (!dir.exists(APP_DIR)) APP_DIR <- normalizePath(file.path(testthat::test_path(), "..", "..", "app"), mustWork = TRUE)
HAVE_AUTOSPECTRAL <- requireNamespace("AutoSpectral", quietly = TRUE)

suppressPackageStartupMessages({ library(shiny); library(flowCore) })
# Rscript started without LANG runs in the C locale, where non-ASCII file names cannot be handled at all
if (!l10n_info()$`UTF-8`) invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))

# never write prefs / templates / gain profiles into the source tree while testing
TEST_HOME <- file.path(tempdir(), "aspect_test_home")
for (d in file.path(TEST_HOME, c("templates", "plugins", "gain_profiles"))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(DLS_TEMPLATES = file.path(TEST_HOME, "templates"), DLS_PLUGINS = file.path(TEST_HOME, "plugins"),
           DLS_GAIN_PROFILES = file.path(TEST_HOME, "gain_profiles"))

app_file <- function(f) file.path(APP_DIR, f)

# evaluate the top-level expressions of a file, optionally keeping only assignments to `only` and skipping `skip`
source_selected <- function(f, env, only = NULL, skip = function(e) FALSE) {
  old <- setwd(APP_DIR); on.exit(setwd(old))
  for (e in parse(f, keep.source = FALSE)) {
    if (skip(e)) next
    is_assign <- is.call(e) && as.character(e[[1]]) %in% c("<-", "=")
    if (!is.null(only) && !(is_assign && as.character(e[[2]]) %in% only)) next
    eval(e, env)
  }
}
is_library_call <- function(e) is.call(e) && (identical(e[[1]], as.name("suppressMessages")) ||
                                                identical(e[[1]], as.name("library")))
is_main_block <- function(e) is.call(e) && identical(e[[1]], as.name("if")) && grepl("sys.nframe", deparse(e[[2]])[1])

.env <- environment()
local({
  old <- setwd(APP_DIR); on.exit(setwd(old))
  sys.source("storage.R", envir = .env, keep.source = FALSE)
  sys.source("spectroflo_library.R", envir = .env, keep.source = FALSE)
  if (HAVE_AUTOSPECTRAL) {
    sys.source("unmix_engine.R", envir = .env, keep.source = FALSE)
  } else {
    source_selected(app_file("unmix_engine.R"), .env, skip = function(e) is_library_call(e) || is_main_block(e))
    # stand-in for AutoSpectral::readFCSheader (list of keyword vectors, one per file)
    assign("readFCSheader", function(f, keyword = NULL) {
      h <- flowCore::read.FCSheader(f)[[1]]; if (!is.null(keyword)) h <- h[keyword]; list(h) }, envir = .env)
  }
  sys.source("gate_engine.R", envir = .env, keep.source = FALSE)
  sys.source("compare_engine.R", envir = .env, keep.source = FALSE)
  sys.source("gate_ui.R", envir = .env, keep.source = FALSE)
  sys.source("figures.R", envir = .env, keep.source = FALSE)
  sys.source("af_gate_ui.R", envir = .env, keep.source = FALSE)
  # small pure helpers defined in app.R (the rest of app.R builds the UI and needs AutoSpectral)
  source_selected(app_file("app.R"), .env, only = c("choose_folder", "PREFS", "read_prefs", "get_pref", "set_pref", "local_req", "pick_id",
                                                    "saved_af_gates", "run_stage", "SPECTRA_SOURCES", "GAIN_MODES"))
})
