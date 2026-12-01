#!/usr/bin/env Rscript
# Default: offline version check. Network access and installation require --install.
args <- commandArgs(TRUE)
if (any(!args %in% c("--install", "--help") & !startsWith(args, "--library=")))
  stop("Options: --install, --library=PATH, --help")
if ("--help" %in% args) {
  cat(paste(c("Rscript supplement/install_dependencies.R             # offline check only",
    "Rscript supplement/install_dependencies.R --install   # install recorded versions",
    "Optional --library=PATH puts packages in that R library.",
    "Installation uses CRAN source archives, not an automatic update to latest versions.",
    "Source builds require C/C++ and Fortran compilers: Rtools matching R on Windows;",
    "Xcode Command Line Tools and compatible GNU Fortran on macOS; R development",
    "headers, make, C/C++ and Fortran compilers on Linux (e.g. r-base-dev/gfortran).",
    "The five direct versions come from DEPENDENCY_VERSIONS.csv. pcaPP's mvtnorm",
    "dependency is pinned to 1.3-3, recorded in the validated R 4.5.1 session.",
    "R 4.4.3 was used for the original Linux runs; the local regression used R 4.5.1.",
    "This restores package versions, not a complete operating-system/BLAS image."), collapse = "\n"), "\n")
  quit(status = 0L)
}
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
root <- dirname(dirname(normalizePath(sub("^--file=", "", file_arg[1L]), mustWork = TRUE)))
pins <- read.csv(file.path(root, "supplement", "DEPENDENCY_VERSIONS.csv"), stringsAsFactors = FALSE)
stopifnot(identical(names(pins), c("package", "version")), !anyDuplicated(pins$package))
pins <- rbind(data.frame(package = "mvtnorm", version = "1.3-3"), pins)
# CRAN uses hyphens in these tarball names; R's packageVersion normalizes them.
pins$source_version <- pins$version
pins$source_version[pins$package == "pcaPP"] <- "2.0-5"
library_arg <- args[startsWith(args, "--library=")]
if (length(library_arg) > 1L) stop("Supply --library only once")
library_path <- if (length(library_arg)) sub("^--library=", "", library_arg) else .libPaths()[1L]
if ("--install" %in% args) dir.create(library_path, recursive = TRUE, showWarnings = FALSE)
if (dir.exists(library_path)) .libPaths(c(normalizePath(library_path), .libPaths()))
installed_version <- function(package) {
  tryCatch(as.character(utils::packageVersion(package)), error = function(e) NA_character_)
}
same_version <- function(a, b) !is.na(a) && utils::compareVersion(a, b) == 0L
status <- function() {
  z <- pins
  z$installed <- vapply(z$package, installed_version, character(1))
  z$matches <- mapply(same_version, z$installed, z$version)
  z
}
before <- status()
print(before[c("package", "version", "installed", "matches")], row.names = FALSE)
cat("R:", R.version.string, "\n")
if (!"--install" %in% args) {
  cat("Offline check: no downloads or installations were attempted.\n")
  if (!all(before$matches)) stop("Recorded versions are missing or differ; use --install after reading --help.")
  quit(status = 0L)
}
if (!dir.exists(library_path) || file.access(library_path, 2L) != 0L)
  stop("R library is not writable; choose --library=PATH and add it to R_LIBS_USER for later runs.")
cat("Explicit --install: restoring mismatched versions to", library_path, "\n",
    "Source builds require the platform tools listed by --help.\n")
options(timeout = max(300, getOption("timeout")))
for (i in which(!before$matches)) {
  package <- pins$package[i]
  version <- pins$source_version[i]
  filename <- paste0(package, "_", version, ".tar.gz")
  urls <- c(paste0("https://cran.r-project.org/src/contrib/Archive/", package, "/", filename),
            paste0("https://cran.r-project.org/src/contrib/", filename))
  archive <- tempfile(pattern = paste0(package, "_"), fileext = ".tar.gz")
  downloaded <- FALSE
  for (url in urls) {
    cat("Downloading", package, version, "from CRAN\n")
    code <- tryCatch(suppressWarnings(utils::download.file(url, archive, mode = "wb", quiet = TRUE)),
                     error = function(e) 1L)
    if (identical(code, 0L)) { downloaded <- TRUE; break }
  }
  if (!downloaded) stop("Could not download the recorded source archive: ", filename)
  inspect <- tempfile("description_")
  dir.create(inspect)
  description <- paste0(package, "/DESCRIPTION")
  utils::untar(archive, files = description, exdir = inspect)
  metadata <- read.dcf(file.path(inspect, description))
  if (!identical(unname(metadata[1L, "Package"]), package) ||
      !same_version(unname(metadata[1L, "Version"]), pins$version[i]))
    stop("Downloaded package identity/version differs from the recorded requirement")
  utils::install.packages(archive, repos = NULL, type = "source", lib = library_path)
  if (!same_version(installed_version(package), pins$version[i]))
    stop("Installation did not restore ", package, "; inspect compiler messages above.")
}
after <- status()
print(after[c("package", "version", "installed", "matches")], row.names = FALSE)
if (!all(after$matches)) stop("Some recorded package versions could not be restored")
cat("PASS: all six recorded direct/transitive package versions are available.\n")
