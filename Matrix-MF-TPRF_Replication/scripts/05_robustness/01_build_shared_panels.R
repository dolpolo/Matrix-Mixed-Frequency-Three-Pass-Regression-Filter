# Run from replication root: Rscript scripts/04_robustness/01_build_shared_panels.R
source('R/robustness/shared_helpers.R')
rob_check()
ctx <- rob_matrix_context()
force <- '--rebuild' %in% commandArgs(trailingOnly=TRUE)
dates <- rob_panel_dates(ctx$baseline)
for (i in seq_along(dates)) {
  cat(sprintf('[%d/%d] Matrix-completed panel %s\n',i,length(dates),dates[i]))
  rob_create_panel(dates[i],ctx,force=force)
}
cat('Post-COVID hyperparameter calibration at July 2021 (post-imputation rank)\n')
rob_create_panel(ctx$params$covid_end,ctx,force=force,post_calibration=TRUE)
cat('DONE: Matrix-shared panels stored in ',rob_output('panels'),'\n',sep='')
