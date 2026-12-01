#!/usr/bin/env Rscript
# Base R only. Verify package files without fitting or downloading anything.
arg <- grep('^--file=', commandArgs(FALSE),value=TRUE)
root <- if(length(arg)) dirname(dirname(normalizePath(sub('^--file=','',arg[1L]),mustWork=TRUE))) else getwd()
manifest <- read.csv(file.path(root,'supplement','FILE_MANIFEST.csv'),stringsAsFactors=FALSE,
                     check.names=FALSE,encoding='UTF-8')
# Preserve UTF-8 filenames even when the Windows process starts in the C locale.
# The CSV's first header may carry its UTF-8 BOM; its schema is fixed by this package.
names(manifest)[1L] <- 'file'
paths <- file.path(root,manifest$file)
missing <- !file.exists(paths)
if(any(missing)) stop('Missing files: ',paste(manifest$file[missing],collapse=', '))
actual <- unname(tools::md5sum(paths))
bad <- is.na(actual) | actual != manifest$md5
if(any(bad)) stop('Changed files: ',paste(manifest$file[bad],collapse=', '))
cat('PASS:',nrow(manifest),'files match the sealed package.\n')
cat('This verifies file integrity; it does not rerun statistical experiments.\n')
