# Run from replication root:

# run_shared_robustness('all')
run_shared_robustness <- function(mode='check', args=character(0)) {
  sys.source('R/robustness/shared_helpers.R', envir=environment())
  allowed <- c('check','panels','vecc','vecp','dfm','tables','all')
  if (length(mode)!=1L || !mode %in% allowed)
    stop('Unknown mode ',paste(mode,collapse=', '),'. Expected ',paste(allowed,collapse=', '))
  rob_check()
  # Return to the caller, never close an interactive R session.
  if (mode=='check') return(invisible(TRUE))
  all_scripts <- c(panels='01_build_shared_panels.R',
                   vecc='02_run_vecc.R',vecp='03_run_vecp.R',
                   dfm='04_run_dfm.R',tables='05_compare.R')
  todo <- if (mode=='all') names(all_scripts) else mode
  exe <- file.path(R.home('bin'),if (.Platform$OS.type=='windows') 'Rscript.exe' else 'Rscript')
  for (stage in todo) {
    script <- file.path('scripts/05_robustness',all_scripts[[stage]])
    cat('\n=== ',toupper(stage),' ===\n',sep='')
    cmd_args <- c(script, args)
    status <- system2(exe, args=shQuote(cmd_args),stdout='',stderr='')
    if (!is.null(status) && status!=0L)
      stop('Robustness stage ',stage,' failed (exit=',status,'). Subsequent stages NOT run.')
  }
  cat('\nRobustness stages completed. Baseline results were not touched.\n')
  invisible(TRUE)
}

# Preserve the existing command-line interface, without running anything
# automatically when this file is loaded through source().
if (sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  mode <- if (length(args)) args[1L] else 'check'
  run_shared_robustness(mode, if (length(args)>1L) args[-1L] else character(0))
}
