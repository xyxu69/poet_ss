#!/usr/bin/env Rscript
# One public entry; one shared numerical implementation; one dataset per repetition.
file_arg <- grep('^--file=',commandArgs(FALSE),value=TRUE)
root <- dirname(normalizePath(sub('^--file=','',file_arg[1L]),winslash='/',mustWork=TRUE))
args <- commandArgs(TRUE)
if (!length(args) || '--help' %in% args) {
  cat(paste(c('Unified R implementation of the manuscript experiments.',
    'Rscript run.R --task=scatter --check',
    'Rscript run.R --task=covariance --plan --workers=4',
    'Rscript run.R --task=precision --run --workers=8',
    'Rscript run.R --task=factors --run --workers=8',
    'Rscript run.R --task=empirical --run --mode=portfolio',
    'Tasks: scatter, covariance, precision, factors, empirical.',
    'Exactly one action: --check, --plan, --run, --aggregate-only.',
    'Optional: --out=DIR --workers=N --scenarios=normal,t4,t2.2,mixture --rep-ids=1,2',
    'Empirical only: --mode=portfolio|audit-data|summary --months=YYYY-MM-01,... --settings=GR,1,2,3',
    'Precision runs all six methods, plus S1/S2. S2 reuses the fitted main SS precision matrix.',
    'Default matrix repetitions=100/scenario; factors=1000/scenario/dimension.',
    'Empty arguments/help/check never start a formal experiment.'),collapse='\n'),'\n')
  quit(status=0)
}
value_keys <- c('task','out','workers','scenarios','rep-ids','mode','months','settings')
flags <- c('--check','--plan','--run','--aggregate-only')
valid <- args %in% flags | vapply(args,function(a)any(startsWith(a,paste0('--',value_keys,'='))),TRUE)
if (!all(valid)) stop('Unknown option: ',paste(args[!valid],collapse=' '))
opt <- function(key,default=NULL) {
  values <- grep(paste0('^--',key,'='),args,value=TRUE)
  if (length(values)>1L) stop('Repeated --',key)
  if (length(values)) sub(paste0('^--',key,'='),'',values) else default
}
actions <- intersect(args,flags)
if (length(actions)!=1L) stop('Choose exactly one action: --check, --plan, --run, --aggregate-only')
task <- opt('task')
if (length(task)!=1L || !task %in% c('scatter','covariance','precision','factors','empirical')) stop('Choose --task; use --help for choices')
RNGkind('Mersenne-Twister','Inversion','Rejection')
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',BLIS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
if (requireNamespace('RhpcBLASctl',quietly=TRUE)) RhpcBLASctl::blas_set_num_threads(1L)
source(file.path(root,'load.R'),encoding='UTF-8')
config_path <- file.path(root,'configs',paste0(task,'.json'))
cfg <- read_config(config_path)
cfg$implementation_hash <- implementation_fingerprint()
required <- c('jsonlite','digest','pcaPP',if (task=='precision')c('glasso','glassoFast'))
missing <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if (length(missing)) stop('Install required packages: ',paste(missing,collapse=', '))
expected_methods <- switch(task,scatter=c('TME','IPSN','FLW','SAMPLE','RegTME'),
  covariance=c('TME','IPSN','FLW','SAMPLE'),precision=c('SS','TME','IPSN','FLW','SAMPLE','RegTME'),NULL)
if (!is.null(expected_methods) && !setequal(cfg$methods,expected_methods)) stop('Profile does not contain every required paper method')
if ('--check' %in% args) {
  for (p in list.files(file.path(root,'R'),pattern='[.]R$',full.names=TRUE)) parse(p,encoding='UTF-8')
  shown_methods <- if (task=='factors') c('ER','GR') else if (task=='empirical')
    c(portfolio_defaults(cfg)$methods,'EW') else cfg$methods
  cat('PASS: shared core loads; profile/dependencies validated.\nTask:',task,
      '\nMethods:',paste(shown_methods,collapse=', '),'\nNo models were fitted.\n')
  quit(status=0)
}
out <- opt('out',file.path(root,'outputs',task))
if (!grepl('^(/|[A-Za-z]:[/\\\\]|\\\\\\\\)',out)) out <- file.path(root,out)
out <- normalizePath(out,winslash='/',mustWork=FALSE)
protected <- file.path(root,c('R','configs','data','reference','provenance','tests','validation'))
if (identical(out,root) || any(vapply(protected,function(p)out==p || startsWith(out,paste0(p,'/')),TRUE)))
  stop('Choose an output directory outside source, data, and archived reference folders')
if (task=='empirical') {
  if ('--aggregate-only' %in% args) stop('Use --run --mode=summary for empirical tables')
  if ('--plan' %in% args) {
    cat('Plan: 228 months, four factor settings (unless restricted), six estimators + EW. No fits started.\n')
    quit(status=0)
  }
  csv <- function(x) if (is.null(x)) NULL else trimws(strsplit(x,',',fixed=TRUE)[[1L]])
  months <- csv(opt('months')); if (!is.null(months)) months <- as.Date(months)
  run_empirical(cfg,out,mode=opt('mode','portfolio'),months=months,settings=csv(opt('settings')))
} else {
  if (any(vapply(c('mode','months','settings'),function(k)!is.null(opt(k)),TRUE))) stop('mode/months/settings apply only to empirical')
  source(file.path(root,'run_parallel.R'),encoding='UTF-8')
  experiments <- if (task=='precision') 'precision,hybrid' else task
  driver_args <- c(paste0('--root=',root),paste0('--config=',config_path),
    paste0('--experiments=',experiments),paste0('--out=',out),
    paste0('--workers=',opt('workers','1')),
    paste0('--scenarios=',opt('scenarios','normal,t4,t2.2,mixture')))
  if (!is.null(opt('rep-ids'))) driver_args <- c(driver_args,paste0('--rep-ids=',opt('rep-ids')))
  if ('--plan' %in% args) driver_args <- c(driver_args,'--dry-run')
  if ('--aggregate-only' %in% args) driver_args <- c(driver_args,'--aggregate-only')
  slurm_driver_main(driver_args)
}
