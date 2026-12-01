#!/usr/bin/env Rscript
# One experiment entry; all numerical functions are in common.R.
.paper_entry_path <- local({
  paths <- lapply(sys.frames(), function(frame) frame$ofile)
  paths <- unlist(Filter(Negate(is.null), paths), use.names = FALSE)
  if (length(paths)) candidate <- tail(paths, 1L) else {
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (!length(file_arg)) stop("Run or source this saved experiment script.")
    candidate <- sub("^--file=", "", file_arg[1L])
  }
  normalizePath(candidate, winslash = "/", mustWork = TRUE)
})
source(file.path(dirname(.paper_entry_path), "common.R"), encoding = "UTF-8")
paper_main("covariance", args = commandArgs(TRUE))
