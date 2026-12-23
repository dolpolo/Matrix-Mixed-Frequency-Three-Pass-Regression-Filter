# Run from replication root: Rscript scripts/04_robustness/02_run_vecc.R [DE|FR|...]
source('R/robustness/shared_helpers.R')
rob_check()
args <- commandArgs(trailingOnly=TRUE)
cc <- if (length(args) && args[1] %in% rob_countries) args[1] else rob_countries
for (country in cc) {
  dest <- rob_output('vecc',paste0(country,'.rds'))
  if (file.exists(dest)) {cat('Skipping existing robustness result: ',dest,'\n');next}
  rob_run_vector_country(country,'vecc')
}
