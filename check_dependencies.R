#!/usr/bin/env Rscript
arg <- grep('^--file=',commandArgs(FALSE),value=TRUE)
root <- if(length(arg)) dirname(normalizePath(sub('^--file=','',arg[1L]),mustWork=TRUE)) else getwd()
required <- read.csv(file.path(root,'DEPENDENCY_VERSIONS.csv'),stringsAsFactors=FALSE)
required$installed <- vapply(required$package,function(p) {
  if(requireNamespace(p,quietly=TRUE)) as.character(packageVersion(p)) else 'MISSING'
},'')
required$matches_original <- required$version==required$installed
print(required,row.names=FALSE)
cat('Original server: R 4.4.3, Linux, OpenBLAS.\n')
cat('Current:',R.version.string,'; ',R.version$platform,'\n')
cat('RhpcBLASctl is optional and limits BLAS threads. No packages were installed.\n')
if(any(required$installed=='MISSING')) stop('Install missing packages before fitting.')
if(!all(required$matches_original)) cat('Versions differ: use the recorded versions when comparing exact numerical reproducibility.\n')
