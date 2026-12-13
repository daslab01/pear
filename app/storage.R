# The root is a selected folder. Every path below it must be local to that folder.
is_link <- function(path) {
  link <- Sys.readlink(path)
  !is.na(link) & nzchar(link)
}

output_path <- function(root, ..., directory = FALSE) {
  if (!dir.exists(root) || is_link(root)) stop("Unsafe or missing output folder: ", root)
  parts <- strsplit(paste(c(...), collapse = "/"), "/", fixed = TRUE)[[1]]
  if (any(!nzchar(parts) | parts %in% c(".", ".."))) stop("Invalid output path.")
  path <- root
  for (i in seq_along(parts)) {
    path <- file.path(path, parts[i])
    if (is_link(path)) stop("Linked output paths are not allowed: ", path)
    if (i < length(parts) || directory) {
      if (!dir.exists(path) && (!directory || !dir.create(path, mode = "0700", showWarnings = FALSE))) {
        if (directory || file.exists(path)) stop("Cannot use output folder: ", path)
      }
    } else if (dir.exists(path)) stop("Expected an output file: ", path)
  }
  path
}

private_dir <- function(parent, prefix) {
  path <- tempfile(prefix, tmpdir = parent)
  if (!dir.create(path, mode = "0700")) stop("Cannot create save staging folder in ", parent)
  path
}

atomic_write <- function(path, write) {
  parent <- dirname(path)
  path <- output_path(parent, basename(path))
  stage <- private_dir(parent, ".pear-save-")
  on.exit(unlink(stage, recursive = TRUE))
  tmp <- file.path(stage, basename(path))
  write(tmp)
  if (is_link(path) || !file.rename(tmp, path)) stop("Could not save ", path)
  invisible(path)
}

# Apply to reports for spreadsheets. Internal control tables and workspace data keep their original values.
csv_q <- function(v) {
  dangerous <- grepl("^[=+@\\t\\r\\n＝＋－＠]", v, perl = TRUE) |
    (startsWith(v, "-") & !grepl("^-(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?$", v, perl = TRUE))
  v[which(dangerous)] <- paste0("'", v[which(dangerous)])
  v
}

csv_cells <- function(d, skip = c("geom", "quad"), header = FALSE) {
  if (is.null(d)) return(d)
  for (k in setdiff(names(d)[vapply(d, is.character, TRUE)], skip)) d[[k]] <- csv_q(d[[k]])
  if (header) names(d) <- csv_q(names(d))
  d
}

write_report <- function(d, path) {
  atomic_write(path, function(tmp) write.csv(csv_cells(d, skip = character(), header = TRUE), tmp, row.names = FALSE))
}

# Publish a complete set of managed outputs. Keep the old generation until all analysis writes succeed.
publish_outputs <- function(stage, out, managed) {
  next_files <- list.files(stage, all.files = TRUE, no.. = TRUE)
  names <- unique(c(managed, next_files))
  dest <- file.path(out, names)
  if (any(is_link(dest))) stop("Linked output paths are not allowed.")
  backup <- private_dir(out, ".pear-results-backup-")
  previous <- names[file.exists(dest)]
  moved <- installed <- character()
  committed <- FALSE
  on.exit({
    if (!committed) {
      for (x in installed) file.rename(file.path(out, x), file.path(stage, x))
      restored <- vapply(moved, function(x) file.rename(file.path(backup, x), file.path(out, x)), TRUE)
      if (!all(restored)) warning("Previous results could not be restored from ", backup)
    }
    if (committed || all(restored)) unlink(backup, recursive = TRUE)
  })
  for (x in previous) {
    if (!file.rename(file.path(out, x), file.path(backup, x))) stop("Could not preserve previous output: ", x)
    moved <- c(moved, x)
  }
  for (x in next_files) {
    if (!file.rename(file.path(stage, x), file.path(out, x))) stop("Could not publish output: ", x)
    installed <- c(installed, x)
  }
  committed <- TRUE
  invisible(file.path(out, next_files))
}

UNMIX_INCOMPLETE <- ".pear-unmix-incomplete"

check_unmix_complete <- function(dir) {
  if (file.exists(file.path(dir, UNMIX_INCOMPLETE)) || is_link(file.path(dir, UNMIX_INCOMPLETE)))
    stop("Unmixing did not complete in ", dir, ". See its run log and start a new run.")
}

with_output_lock <- function(root, name, action) {
  lock <- filelock::lock(output_path(root, name), timeout = 0)
  if (is.null(lock)) stop("This folder is being saved by another Pear session.")
  on.exit(filelock::unlock(lock))
  action()
}

workspace_revision <- function(dir) {
  path <- output_path(dir, "Pear workspace.json")
  if (file.exists(path)) unname(tools::md5sum(path)) else NULL
}

experiment_fcs <- function(dir) {
  entries <- list.files(dir, full.names = TRUE, all.files = TRUE, no.. = TRUE)
  entries <- entries[!is_link(entries)]
  folders <- entries[dir.exists(entries)]
  folders <- folders[!basename(folders) %in% c("_gating", "_AutoSpectral_QC", "_comparison")]
  folders <- folders[!file.exists(file.path(folders, UNMIX_INCOMPLETE))]
  files <- entries[!dir.exists(entries) & grepl("[.]fcs$", entries, ignore.case = TRUE)]
  sort(c(files, unlist(lapply(folders, experiment_fcs), use.names = FALSE)))
}
