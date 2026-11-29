# Static checks and a real start of the app: every file parses, gate_engine.R's own self-check passes, and the
# full app serves HTTP 200 on 127.0.0.1 without errors in its log (needs AutoSpectral: app.R sources unmix_engine.R).

test_that("every R file of the app and the launcher parses", {
  fs <- c(list.files(APP_DIR, "\\.R$", full.names = TRUE), normalizePath(file.path(APP_DIR, "..", "macos", "launch.R")))
  for (f in fs) expect_no_error(parse(f, keep.source = FALSE, encoding = "UTF-8"), message = basename(f))
})

test_that("gate_engine.R headless self-check (Rscript gate_engine.R) passes", {
  rs <- file.path(R.home("bin"), "Rscript")
  out <- suppressWarnings(system2(rs, c("--vanilla", shQuote(app_file("gate_engine.R"))), stdout = TRUE, stderr = TRUE,
                                  env = paste0("R_LIBS=", shQuote(paste(.libPaths(), collapse = ":")))))   # quoted: a library path may hold a space
  expect_true(any(grepl("gate_engine self-check OK", out)), info = paste(out, collapse = "\n"))
})

test_that("the Shiny app starts and serves HTTP 200 with no errors logged", {
  skip_if_not_installed("AutoSpectral"); skip_if_not_installed("callr")
  port <- httpuv::randomPort(); log <- tempfile(fileext = ".log")
  p <- callr::r_bg(function(app, port) shiny::runApp(app, port = port, host = "127.0.0.1", launch.browser = FALSE),
                   list(app = APP_DIR, port = port), stdout = log, stderr = "2>&1",
                   env = c(callr::rcmd_safe_env(), R_LIBS = paste(.libPaths(), collapse = ":"), LANG = "en_US.UTF-8",
                           DLS_TEMPLATES = Sys.getenv("DLS_TEMPLATES"), DLS_PLUGINS = Sys.getenv("DLS_PLUGINS"),
                           DLS_GAIN_PROFILES = Sys.getenv("DLS_GAIN_PROFILES")))
  on.exit(p$kill(), add = TRUE)
  url <- sprintf("http://127.0.0.1:%d/", port); status <- NA; body <- ""
  for (i in 1:120) {
    if (!p$is_alive()) break
    r <- if (requireNamespace("curl", quietly = TRUE)) tryCatch(curl::curl_fetch_memory(url), error = function(e) NULL) else
      tryCatch({ con <- url(url); txt <- tryCatch(readLines(con, warn = FALSE), finally = close(con))
                 list(status_code = 200, content = charToRaw(paste(txt, collapse = "\n"))) }, error = function(e) NULL)
    if (!is.null(r)) { status <- r$status_code; body <- rawToChar(r$content); break }
    Sys.sleep(.5)
  }
  lines <- if (file.exists(log)) readLines(log, warn = FALSE) else character()
  expect_equal(status, 200, info = paste(lines, collapse = "\n"))
  expect_match(body, "Pear"); expect_match(body, "2. Gate", fixed = TRUE); expect_match(body, "Figures")
  expect_false(any(grepl("^Error|Execution halted|plugin .* failed", lines)), info = paste(lines, collapse = "\n"))
})
