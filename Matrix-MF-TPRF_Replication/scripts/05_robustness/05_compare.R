# Compare ONLY existing model nowcast RDS. Never re-estimate anything.
source('R/robustness/shared_helpers.R')
rob_check()
base <- rob_matrix_rt()$obj
country_names <- rob_countries
matrix <- base$pseudo_rt_all
need <- c('country','date','nowcast','month_in_quarter')
if (!all(need %in% names(matrix)))
  stop('Unexpected Matrix RT nowcast schema: ',paste(names(matrix),collapse=', '))
matrix <- data.frame(country=as.character(matrix$country),
                     date=as.Date(matrix$date),vintage=as.character(matrix$month_in_quarter),
                     matrix=as.numeric(matrix$nowcast),stringsAsFactors=FALSE)
Y <- as.matrix(base$Y_q_all)
dates_q <- as.Date(base$dates_q)
qkey <- function(d) paste0(format(as.Date(d),'%Y'),'Q',
                           (as.integer(format(as.Date(d),'%m'))-1L)%/%3L+1L)
# Match the baseline evaluation: the GDP reference quarter, not the
# monthly forecast date, determines the evaluation window and regime.
p <- base$params
if (anyDuplicated(qkey(dates_q))) stop('Duplicate GDP reference quarters.')
matrix$target_date <- dates_q[match(qkey(matrix$date),qkey(dates_q))]
matrix <- matrix[!is.na(matrix$target_date) &
                   matrix$target_date >= as.Date(p$start_eval) &
                   matrix$target_date <= as.Date(p$end_eval), , drop=FALSE]
matrix$period <- ifelse(matrix$target_date < as.Date(p$covid_start),'Pre-COVID',
                        ifelse(matrix$target_date <= as.Date(p$covid_end),'COVID','Post-COVID'))
allforecasts <- list(); idx <- 0L
for (mode in c('vecc','vecp','dfm')) for (cc in country_names) {
  path <- rob_output(mode,paste0(cc,'.rds'))
  if (!file.exists(path)) {warning('Missing robustness result ',path);next}
  b <- readRDS(path)
  if (!identical(b$country,cc) || !identical(b$mode,mode))
    stop('Incorrect model/country RDS ',path)
  f <- b$forecasts
  f$date <- as.Date(f$date)
  f$country <- as.character(f$country)
  f$vintage <- as.character(f$vintage)
  names(f)[names(f)=='nowcast'] <- 'shared'
  cmp <- merge(matrix,f[c('country','date','vintage','shared')],
               by=c('country','date','vintage'),all=FALSE,sort=TRUE)
  true <- as.numeric(Y[,cc])
  cmp$true <- true[match(qkey(cmp$date),qkey(dates_q))]
  cmp$mode <- mode
  cmp$se_matrix <- (cmp$true-cmp$matrix)^2
  cmp$se_shared <- (cmp$true-cmp$shared)^2
  idx <- idx+1L;allforecasts[[idx]]<-cmp
}
if (!length(allforecasts))
  stop('No shared robustness results. Run vecc, vecp, dfm scripts first.')
forecasts <- do.call(rbind,allforecasts)
forecasts <- forecasts[is.finite(forecasts$true) &
                         is.finite(forecasts$matrix) & is.finite(forecasts$shared),]
if (!nrow(forecasts)) stop('No evaluable true GDP observations.')
metrics <- function(f) {
  a <- sqrt(mean(f$se_matrix)); b <- sqrt(mean(f$se_shared))
  data.frame(n=nrow(f),rmsfe_matrix=a,rmsfe_shared=b,
             ratio_matrix_shared=a/b,shared_better=a/b>1)
}
keys <- unique(forecasts[,c('mode','country','period','vintage')])
keys <- keys[order(keys$mode,keys$country,keys$period,keys$vintage),]
rows <- lapply(seq_len(nrow(keys)),function(i) {
  k <- keys[i,]
  f <- forecasts[forecasts$mode==k$mode & forecasts$country==k$country &
                   forecasts$period==k$period & forecasts$vintage==k$vintage,]
  cbind(k,metrics(f))
})
out <- do.call(rbind,rows)
folder <- rob_output('tables');dir.create(folder,recursive=TRUE,showWarnings=FALSE)
write.csv(forecasts,file.path(folder,'forecast_pairs.csv'),row.names=FALSE)
write.csv(out,file.path(folder,'rmsfe_by_country_vintage.csv'),row.names=FALSE)
cat('\n== RMSFE: Matrix / benchmark with same Matrix-completed panel ==\n')
print(out[,c('mode','country','period','vintage','n','ratio_matrix_shared')],row.names=FALSE)
out$matrix_better <- out$rmsfe_matrix < out$rmsfe_shared
win <- aggregate(matrix_better~mode+period,data=out,FUN=function(x) c(wins=sum(x),n=length(x)))
win2 <- data.frame(mode=win$mode,period=win$period,
                   matrix_wins=win$matrix_better[,'wins'],n=win$matrix_better[,'n'])
win2$win_pct <- round(100*win2$matrix_wins/win2$n,1)
write.csv(win2,file.path(folder,'win_shares.csv'),row.names=FALSE)
cat('\n== Matrix wins vs common-panel benchmarks (country x vintage cells) ==\n')
print(win2,row.names=FALSE)
cat('\nOutputs: ',folder,'\n',sep='')

# ============================================================================
# Paper-ready robustness table: common evaluation sample across all four models.
# Retain the original pairwise CSV outputs above; no model is re-estimated.
# ============================================================================
local({
  source('config/settings.R', local=TRUE)
  cfg <- replication_config
  u <- new.env(parent=globalenv())
  sys.source('R/matrix/matrix.mf.tprf.utils.R', envir=u)
  if (!requireNamespace('sandwich', quietly=TRUE)) stop('Install sandwich first.')
  modes <- c('vecp','vecc','dfm')
  countries <- rob_countries
  periods <- c('Pre-COVID','COVID','Post-COVID')
  vintages <- c('M1','M2','M3')
  keys <- c('country','date','vintage','period')
  f <- forecasts # Already restricted by GDP reference-quarter dates above.
  if (anyDuplicated(f[c('mode',keys)]))
    stop('Duplicate model/country/date/vintage keys in robustness results.')
  pieces <- lapply(modes, function(m) {
    z <- f[f$mode==m,c(keys,'se_matrix','se_shared'),drop=FALSE]
    names(z)[names(z)=='se_matrix'] <- paste0('se_matrix_',m)
    names(z)[names(z)=='se_shared'] <- paste0('se_',m)
    z
  })
  common <- Reduce(function(a,b) merge(a,b,by=keys,all=FALSE,sort=FALSE),pieces)
  common <- common[order(common$country,common$date,common$vintage),,drop=FALSE]
  if (!nrow(common)) stop('No matched forecasts across all four models.')
  if (!isTRUE(all.equal(common$se_matrix_vecp,common$se_matrix_vecc)) ||
      !isTRUE(all.equal(common$se_matrix_vecp,common$se_matrix_dfm)))
    stop('Matrix forecast errors differ across benchmark comparisons.')
  if (any(vapply(pieces,nrow,integer(1)) != nrow(common)))
    warning('Paper table uses the intersection of all four models; pairwise CSV samples may differ.')
  groups <- expand.grid(country=countries,period=periods,vintage=vintages,
                        stringsAsFactors=FALSE)
  results <- lapply(seq_len(nrow(groups)), function(i) {
    g <- groups[i,,drop=FALSE]
    z <- common[common$country==g$country & common$period==g$period &
                  common$vintage==g$vintage,,drop=FALSE]
    if (!nrow(z)) stop('Incomplete robustness table: ',g$country,' / ',g$period,' / ',g$vintage)
    a <- sqrt(mean(z$se_matrix_vecp))
    g$n <- nrow(z)
    g$rmsfe_matrix <- a
    for (m in modes) {
      b <- sqrt(mean(z[[paste0('se_',m)]]))
      g[[paste0('rmsfe_',m)]] <- b
      g[[paste0('ratio_',m)]] <- if (b>0) a/b else NA_real_
      d <- z$se_matrix_vecp-z[[paste0('se_',m)]]
      # Same one-sided Newey--West DM procedure as the baseline table.
      # Degenerate loss differentials have no reportable HAC test.
      p <- if (length(d)>=4L && is.finite(stats::sd(d)) && stats::sd(d)>0) {
        u$dm_test_hac(d,alternative='less')$p_value
      } else NA_real_
      g[[paste0('p_',m)]] <- p
    }
    g
  })
  paper <- do.call(rbind,results)
  write.csv(paper[,setdiff(names(paper),paste0('rmsfe_',modes)),drop=FALSE],
            file.path(folder,'paper_table_common_sample.csv'),row.names=FALSE)
  # Verify against the very same saved Matrix summary used in Table 2.
  baseline_path <- u$find_result_file(path='results/empirical/matrix',
                                      model='matrix_scalar',stage='summary',Size='fixed50',sel='fixed')
  baseline <- readRDS(baseline_path)
  if (!identical(as.character(baseline$proxy_mode),'scalar'))
    stop('Expected scalar Matrix baseline summary.')
  # Reconstruct the baseline's actual evaluable dates, using its own inputs.
  suppressPackageStartupMessages(library(dplyr))
  ev <- u$build_eval_df(baseline$df_rt_all, baseline$df_yq_eval_all)
  ev <- ev[as.character(ev$country) %in% countries & is.finite(ev$se) &
             !is.na(ev$period), , drop=FALSE]
  ev$country <- as.character(ev$country)
  ev$vintage <- as.character(ev$type)
  ev$period <- ifelse(as.character(ev$period)=='COVID period','COVID',
                      as.character(ev$period))
  bt <- baseline$tab_rt_all
  check <- do.call(rbind,lapply(seq_len(nrow(paper)),function(i) {
    g <- paper[i,,drop=FALSE]
    j <- as.character(bt$country)==g$country &
      as.character(bt$period)==ifelse(g$period=='COVID','COVID period',g$period)
    if (sum(j)!=1L) stop('Missing or duplicated Matrix baseline table cell.')
    b <- as.numeric(bt[[g$vintage]][j])
    z <- ev[ev$country==g$country & ev$period==g$period &
              ev$vintage==g$vintage,,drop=FALSE]
    w <- common[common$country==g$country & common$period==g$period &
                  common$vintage==g$vintage,,drop=FALSE]
    missing_dates <- setdiff(as.character(z$date),as.character(w$date))
    extra_dates <- setdiff(as.character(w$date),as.character(z$date))
    data.frame(country=g$country,period=g$period,vintage=g$vintage,
               n_baseline=nrow(z),n_common=nrow(w),rmsfe_baseline=b,
               rmsfe_common=g$rmsfe_matrix,difference=g$rmsfe_matrix-b,
               same_rmsfe=isTRUE(all.equal(b,g$rmsfe_matrix,tolerance=1e-10)),
               missing_dates=paste(missing_dates,collapse=';'),
               extra_dates=paste(extra_dates,collapse=';'),stringsAsFactors=FALSE)
  }))
  write.csv(check,file.path(folder,'matrix_baseline_check.csv'),row.names=FALSE)
  bad <- !check$same_rmsfe | nzchar(check$missing_dates) |
    nzchar(check$extra_dates) | check$n_baseline!=check$n_common
  if (any(bad)) {
    warning(sum(bad),' Matrix cells differ from the baseline sample or RMSFE. ',
            'See matrix_baseline_check.csv. The table retains common-sample values; ',
            'do not substitute baseline numbers without checking the forecast dates.')
  } else {
    message('All ',nrow(check),' Matrix RMSFE cells and evaluation dates match Table 2.')
  }
  # Use the EXACT renderer of Table 2, rather than a separate imitation.
  # Adapt only its input schema: common-sample RMSFEs, robustness HP, DM p-values.
  period_for_renderer <- function(x) ifelse(x=='COVID','COVID period',x)
  to_wide <- function(value, prefix='') {
    ans <- expand.grid(country=countries,period=periods,stringsAsFactors=FALSE)
    for (v in vintages) {
      z <- paper[paper$vintage==v,c('country','period',value),drop=FALSE]
      ix <- match(paste(ans$country,ans$period),paste(z$country,z$period))
      if (anyNA(ix)) stop('Missing table cell: ',value,' / ',v)
      ans[[paste0(prefix,v)]] <- z[[value]][ix]
    }
    ans$period <- period_for_renderer(ans$period)
    ans
  }
  # The raw results include the actual pre/post parameters selected in robustness.
  # Do NOT use the baseline VEC-P/VEC-C/DFM parameters.
  hp_table <- function(mode, regime) {
    fields <- if (mode=='dfm') c('p','r','q') else c('Lproxy','L_midas','p_AR','r')
    do.call(rbind,lapply(countries,function(cc) {
      path <- rob_output(mode,paste0(cc,'.rds'))
      b <- readRDS(path)
      hp <- b$raw[[paste0('hyper_',regime)]]
      ok <- vapply(fields,function(k) {
        x <- hp[[k]]
        is.numeric(x) && length(x)==1L && is.finite(x)
      },logical(1))
      if (!all(ok)) stop('Missing robustness hyperparameters: ',mode,' / ',cc,
                         ' / ',regime,': ',paste(fields[!ok],collapse=', '))
      if (mode=='dfm' && hp$q!=0) stop('Expected q0 DFM: ',cc,' / ',regime)
      as.data.frame(c(list(country=cc),hp[fields]),stringsAsFactors=FALSE)
    }))
  }
  # The renderer computes RMSFE ratios itself. Treat zero denominators as NA,
  # exactly as the previous robustness table did (no infinite ratios).
  benchmark_summary <- function(mode) {
    rt <- to_wide(paste0('rmsfe_',mode))
    for (v in vintages) rt[[v]][rt[[v]]==0] <- NA_real_
    list(tab_rt_all=rt,
         hyper_rt_pre_all=hp_table(mode,'pre'),
         hyper_rt_post_all=hp_table(mode,'post'),
         idio_spec=if (mode=='dfm') 'q0' else NULL)
  }
  for (regime in c('pre','post')) {
    hp <- base$hyper[[regime]]
    if (is.null(hp) || length(hp$r_targeted)!=2L ||
        !all(vapply(c('Lproxy','L_midas','p_AR'),function(k) {
          is.numeric(hp[[k]]) && length(hp[[k]])==1L && is.finite(hp[[k]])
        },logical(1))) || !all(is.finite(hp$r_targeted)))
      stop('Missing Matrix hyperparameters: ',regime)
  }
  tex <- u$build_final_large_style_latex(
    summary_matrix=list(tab_rt_all=to_wide('rmsfe_matrix'),hyper=base$hyper),
    summary_vector=benchmark_summary('vecc'),
    summary_vectensor=benchmark_summary('vecp'),
    summary_dfm=benchmark_summary('dfm'),
    params=cfg,
    dm_vecp_wide=to_wide('p_vecp','p_VecP_'),
    dm_vecc_wide=to_wide('p_vecc','p_VecC_'),
    dm_dfm_wide=to_wide('p_dfm','p_DFM_'),
    Size='fixed50',sel='fixed')
  lines <- strsplit(tex,'\n',fixed=TRUE)[[1L]]
  # Keep the original 23-column layout, font sizes, stars and HP rows.
  # Change only the identifiers and textual annotations of the table.
  lines[startsWith(lines,'\\begin{table}')] <- '\\begin{table}[!bt]'
  lines[startsWith(lines,'\\caption{')] <-
    '\\caption{Robustness: country-level nowcast performance using a common Matrix-completed information set}'
  lines[startsWith(lines,'\\label{')] <- '\\label{tab:robustness_shared50}'
  i <- which(startsWith(lines,'\\multicolumn{1}{>{\\cellcolor{topgray}}'))
  if (length(i)!=1L) stop('Unexpected original table header.')
  header <- strsplit(lines[i],' & ',fixed=TRUE)[[1L]]
  header[1L] <- '\\multicolumn{1}{>{\\cellcolor{white}}c@{\\hspace{0.16cm}}}{\\textbf{}}'
  lines[i] <- paste(header,collapse=' & ')
  i <- which(startsWith(lines,'\\parbox{0.96\\textwidth}{\\footnotesize '))
  if (length(i)!=1L) stop('Unexpected original table note.')
  prefix <- '\\parbox{0.96\\textwidth}{\\footnotesize '
  lines[i] <- paste0(prefix,
                     'All models use the same Matrix-completed predictor panel, retaining their original model-specific predictor scope and forecasting specifications. ',
                     'RMSFEs are evaluated over the common available forecast dates of all four models within each country, period and vintage; the evaluation window and periods are assigned by the GDP reference-quarter date, as in the main table. ',
                     substring(lines[i],nchar(prefix)+1L))
  paper_dir <- 'results/paper/appendix/tables'
  dir.create(paper_dir,recursive=TRUE,showWarnings=FALSE)
  name <- 'table_robustness_shared50.tex'
  writeLines(lines,file.path(folder,name))
  writeLines(lines,file.path(paper_dir,name))
  cat('\nPaper-ready LaTeX table: ',file.path(paper_dir,name),'\n',sep='')
})
