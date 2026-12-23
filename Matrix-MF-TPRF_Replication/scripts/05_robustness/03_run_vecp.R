# Run from replication root: Rscript scripts/05_robustness/03_run_vecp.R [DE|FR|...]
# In RStudio: source('scripts/05_robustness/03_run_vecp.R')
# Parallelize across countries, keeping the original per-country estimator.
local({
  run <- function() {
    sys.source('R/robustness/shared_helpers.R', envir=environment())
    sys.source('R/common/computational_cost.R', envir=environment())
    rob_check()
    args <- commandArgs(trailingOnly=TRUE)
    cc <- if (length(args) && args[1] %in% rob_countries) args[1] else rob_countries
    pending <- character(0)
    for (country in cc) {
      dest <- rob_output('vecp',paste0(country,'.rds'))
      if (file.exists(dest)) {
        cat('Skipping existing robustness result: ',dest,'\n',sep='')
      } else {
        pending <- c(pending,country)
      }
    }
    if (!length(pending)) return(invisible(NULL))

    n_workers <- max(1L, min(computational_workers(),
                             parallelly::availableCores(), length(pending)))
    cat('Robustness VECP: ',length(pending),' pending countries; ',
        n_workers,' worker(s).\n',sep='')
    previous_plan <- future::plan()
    on.exit(future::plan(previous_plan), add=TRUE)
    if (n_workers > 1L) {
      future::plan(future::multisession, workers=n_workers)
    } else {
      future::plan(future::sequential)
    }

    # Each worker loads its own helpers and original model functions.
    # Do not export the interactive workspace or the Matrix panel cache.
    worker <- function(country, root) {
      setwd(root)
      sys.source(file.path(root,'R/robustness/shared_helpers.R'),
                 envir=environment())
      rob_run_vector_country(country, 'vecp')
      invisible(NULL)
    }
    environment(worker) <- globalenv()
    future.apply::future_lapply(pending, worker, root=rob_root(),
                                future.globals=FALSE, future.seed=TRUE)
    invisible(NULL)
  }
  run()
})
