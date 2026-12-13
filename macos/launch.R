# Started by the macOS app:  Rscript launch.R <app_dir> <support_dir>
# Installs anything missing into <support_dir>/library (never touches the system R library), then serves the app.
# The Swift wrapper watches stdout for "Listening on http://..." and opens that URL in its window.
if (getRversion() < "4.4.0") stop("This app needs R 4.4.0 or newer (older R can run code hidden in .rds files, CVE-2024-27322). Install the current R from cran.r-project.org.")
# Pear's files are UTF-8 (×, …, —): make sure R reads and shows them so, whatever locale the Mac passes in
if (!isTRUE(l10n_info()[["UTF-8"]])) invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
a <- commandArgs(TRUE); app_dir <- a[1]; home <- a[2]
lib <- file.path(home, "library")
for (d in c(lib, file.path(home, c("templates", "plugins", "gain_profiles")))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
Sys.setenv(R_LIBS_USER = lib, DLS_TEMPLATES = file.path(home, "templates"), DLS_PLUGINS = file.path(home, "plugins"),
           DLS_GAIN_PROFILES = file.path(home, "gain_profiles"))
options(repos = c(CRAN = "https://cloud.r-project.org"), install.packages.compile.from.source = "never")

# Bundled templates are copied once; the user's edited copies are never overwritten.
t <- list.files(file.path(app_dir, "templates"), full.names = TRUE)
invisible(file.copy(t, file.path(home, "templates"), overwrite = FALSE))
# Same for detector-gain profiles (SpectroFlo library XML -> a user setting's gains), see spectroflo_library.R.
g <- list.files(file.path(app_dir, "gain_profiles"), full.names = TRUE)
invisible(file.copy(g, file.path(home, "gain_profiles"), overwrite = FALSE))

have <- function(p) requireNamespace(p, quietly = TRUE)
cran <- c("shiny", "DT", "plotly", "callr", "xml2", "KernSmooth", "filelock", "remotes", "BiocManager")
miss <- cran[!vapply(cran, have, TRUE)]
if (length(miss)) { message("Installing from CRAN: ", paste(miss, collapse = ", ")); install.packages(miss, lib = lib) }
if (!have("flowCore")) { message("Installing flowCore (Bioconductor)"); BiocManager::install("flowCore", lib = lib, update = FALSE, ask = FALSE) }
# Pinned to the commits validated on the lab Mac, so every machine unmixes identically. Bump deliberately.
gh <- c(AutoSpectral = "DrCytometer/AutoSpectral@43e1329989db18a997536ad67d2e7c221005237a",
        AutoSpectralRcpp = "DrCytometer/AutoSpectralRcpp@9c239619808b7ff1ba0b4dc5dba6175fa29c40ec")
# Their dependencies first, from CRAN binaries: dependencies = TRUE fails on a fresh Mac ("Unknown remote type: bioc",
# AutoSpectral lists Remotes: bioc::FlowSOM; FlowSOM is only Suggested, AutoSpectralRcpp does its SOM). Imports + LinkingTo
# of both at the pinned commits; keep in step with AUTOSPECTRAL_IMPORTS in .github/workflows/tests.yml.
gh_deps <- c("MASS", "ggplot2", "scattermore", "tripack", "xml2", "lifecycle", "parallelly", "RhpcBLASctl", "ragg", "FNN",
             "cowplot", "viridisLite", "hexbin", "isoband", "Rcpp", "RcppArmadillo")
if (!all(vapply(names(gh), have, TRUE))) { miss <- gh_deps[!vapply(gh_deps, have, TRUE)]
  if (length(miss)) { message("Installing from CRAN: ", paste(miss, collapse = ", ")); install.packages(miss, lib = lib) } }
for (p in names(gh)) if (!have(p)) {
  message("Installing ", p, " from GitHub (compiles C++; needs the Xcode Command Line Tools: xcode-select --install)")
  remotes::install_github(gh[[p]], lib = lib, upgrade = "never", dependencies = FALSE)
}
still <- c(cran, "flowCore", names(gh)); still <- still[!vapply(still, have, TRUE)]
if (length(still)) stop("Could not install: ", paste(still, collapse = ", "), ". See the log above.")

message("Starting app")
shiny::runApp(app_dir, port = httpuv::randomPort(), launch.browser = FALSE, host = "127.0.0.1")
