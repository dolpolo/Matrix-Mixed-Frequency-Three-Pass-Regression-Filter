# Additional, isolated 50-indicator robustness module. No baseline files are edited.
# Run commands from the original replication root.

rob_root <- function() {
  required <- c('R/matrix/matrix.mf.tprf.now.R',
                'R/vector/mf.tprf.now.R', 'R/dfm/dfm.now.R',
                'data/information_set/selected_variables_50.csv')
  if (!all(file.exists(required)))
    stop('Run Rscript from the ORIGINAL Matrix-MF-TPRF_Replication root.')
  normalizePath(getwd(), winslash = '/', mustWork = TRUE)
}

rob_output <- function(...) file.path(rob_root(), 'results', 'robustness', 'shared50', ...)
rob_countries <- c('DE','FR','IT','ES','NL','BE','AT','PT')

rob_packages <- function() {
  # Match the namespaces attached by the ORIGINAL empirical scripts.
  pkgs <- c('MASS','vars','glmnet','plsdof','sandwich','lmtest','car',
            'abind','tseries','fBasics','dplyr','tidyr','readxl',
            'lubridate','zoo')
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
  if (length(missing)) stop('Missing R packages: ', paste(missing, collapse=', '),
                            '. Run the ORIGINAL install_dependencies.R first.')
  for (pkg in pkgs) suppressPackageStartupMessages(
    library(pkg, character.only=TRUE))
}


# Read the exact params <- list(...) expression from an original script, without
# sourcing that script (which would inadvertently run its entire baseline).
rob_baseline_params <- function(script) {
  nodes <- parse(script)
  for (node in nodes) {
    if (is.call(node) && identical(as.character(node[[1L]]), '<-') &&
        identical(as.character(node[[2L]]), 'params') &&
        is.call(node[[3L]]) && identical(as.character(node[[3L]][[1L]]), 'list')) {
      return(eval(node[[3L]], envir=baseenv()))
    }
  }
  stop('Cannot find params <- list(...) in ', script)
}

rob_source_files <- function(folder, filenames) {
  env <- new.env(parent=globalenv())
  for (fname in filenames) sys.source(file.path('R',folder,fname), envir=env)
  env
}

rob_matrix_env <- function() {
  rob_packages()
  rob_source_files('matrix', c('matrix.mf.tprf.utils.R',
                               'matrix.mf.tprf.prep.R', 'matrix.mf.tprf.imp.R',
                               'matrix.mf.tprf.fs.R', 'matrix.mf.tprf.R', 'matrix.mf.tprf.now.R'))
}
rob_vector_env <- function() {
  rob_packages()
  rob_source_files('vector', c('mf.tprf.utils.R', 'mf.tprf.prep.R',
                               'mf.tprf.imp.R','mf.tprf.fs.R','mf.tprf.R','mf.tprf.now.R'))
}
rob_dfm_env <- function() {
  rob_packages()
  rob_source_files('dfm', c('dfm.utils.R','dfm.prep.R','dfm.fs.R',
                            'dfm.kalman.R','dfm.init.R','dfm.em.R','dfm.now.R'))
}

rob_matrix_rt <- function() {
  directory <- file.path(rob_root(), 'results/empirical/matrix')
  if (!dir.exists(directory)) stop('Missing original Matrix results: ', directory)
  files <- list.files(directory, pattern='^rt_matrix_scalar_Size-fixed50_sel-fixed.*\\.rds$',
                      full.names=TRUE)
  if (length(files) != 1L)
    stop('Need exactly one original Matrix scalar RT RDS in ', directory,
         '. Found: ', length(files), '. Run original Matrix first.')
  obj <- readRDS(files)
  if (!identical(obj$Size, 'fixed50') || !identical(obj$proxy_mode, 'scalar') ||
      is.null(obj$hyper$pre$r_impute) || is.null(obj$hyper$post$r_impute) ||
      !all(c('DE','FR','IT','ES','NL','BE','AT','PT') %in% colnames(obj$Y_q_all)))
    stop('Original Matrix RDS is incompatible or lacks regime imputation ranks.')
  list(obj=obj, path=files, fingerprint=unname(tools::md5sum(files)))
}

rob_matrix_context <- function() {
  m <- rob_matrix_env()
  orig <- rob_matrix_rt()
  params <- rob_baseline_params('scripts/01_empirical/01_matrix.R')
  if (!identical(params$sel_method,'fixed')) stop('Expected fixed variable selection.')
  if (!identical(as.Date(orig$obj$dates_m[1]), as.Date(params$start_est)))
    stop('Baseline Matrix dates do not align with the script.')
  cr <- c(rob_countries, params$target_cc)
  selections <- list(pre=params$start_eval %m-% months(1), post=params$covid_end)
  regs <- lapply(names(selections), function(name) {
    selection_end <- selections[[name]]
    prep <- m$prepare_all_countries(countries=cr, params=params,
                                    path_raw=file.path(rob_root(),'data/raw'),
                                    path_adj=file.path(rob_root(),'data/transformed'),
                                    covid_mask_m=params$covid_mask_m, covid_mask_q=params$covid_mask_q,
                                    selection_end=selection_end)
    tens <- m$build_tensor(prep=prep, params=params, var_scope='union')
    reg <- m$make_regime_data(tensor_obj=tens, label=name,
                              selection_end=selection_end, params=params)
    if (!identical(as.integer(c(reg$N_m,reg$N_q)),c(35L,15L)) ||
        !identical(as.character(dimnames(reg$X_full)[[2]]),rob_countries))
      stop('Unexpected Matrix panel dimensions or country order for regime ',name)
    reg
  })
  names(regs) <- names(selections)
  list(matrix=m, baseline=orig$obj, fingerprint=orig$fingerprint,
       baseline_file=orig$path, params=params, regimes=regs)
}

rob_panel_file <- function(date, post_calibration=FALSE) {
  suffix <- if (isTRUE(post_calibration)) '_postcal' else ''
  file.path(rob_output('panels'), paste0(format(as.Date(date),'%Y%m'),suffix,'.rds'))
}
rob_get_panel <- function(date, fingerprint=NULL, post_calibration=FALSE) {
  filename <- rob_panel_file(date,post_calibration=post_calibration)
  if (!file.exists(filename)) stop('Missing Matrix-imputed panel for ', as.character(date),
                                   '. First run: Rscript scripts/04_robustness/01_build_shared_panels.R')
  obj <- readRDS(filename)
  if (!identical(obj$design, 'matrix_completed_vintage_50') ||
      !identical(as.Date(obj$date),as.Date(date)) ||
      !identical(isTRUE(obj$post_calibration),isTRUE(post_calibration)) ||
      !identical(dim(obj$X_imputed)[2:3],c(8L,50L)) ||
      anyNA(obj$X_imputed) || any(!is.finite(obj$X_imputed)))
    stop('Invalid panel or remaining missing values in ', filename)
  if (!is.null(fingerprint) && !identical(obj$fingerprint,fingerprint))
    stop('Panel cache originates from another Matrix baseline: ', filename)
  obj
}

rob_create_panel <- function(date, context, force=FALSE, post_calibration=FALSE) {
  params <- context$params
  date <- as.Date(date)
  dest <- rob_panel_file(date,post_calibration=post_calibration)
  if (file.exists(dest) && !force) {
    obj <- try(rob_get_panel(date,context$fingerprint,
                             post_calibration=post_calibration),silent=TRUE)
    if (!inherits(obj,'try-error')) return(invisible(dest))
    stop('Stale or incompatible panel at ',dest,
         '. Delete only this robustness cache or rerun with --rebuild.')
  }
  regime <- if (post_calibration ||
                date >= (params$covid_end %m+% months(1))) 'post' else 'pre'
  if (post_calibration && date != params$covid_end)
    stop('Post-calibration variant is reserved for the July 2021 vintage.')
  reg <- context$regimes[[regime]]
  hyper <- context$baseline$hyper[[regime]]
  idx <- match(date,as.Date(context$baseline$dates_m))
  if (is.na(idx)) stop('Date not found in baseline: ',date)
  rt <- context$matrix$build_realtime_dataset_fixed_rank(
    current_t=idx, X_full=reg$X_full,
    Y_q_all_full=context$baseline$Y_q_all,
    dates_m=as.Date(context$baseline$dates_m),
    dates_q=as.Date(context$baseline$dates_q),
    Unb=reg$Unb, agg=reg$agg, N_m=reg$N_m, N_q=reg$N_q,
    r_impute=hyper$r_impute)
  if (is.null(rt)) stop('Matrix imputation returned NULL for ',date)
  if (!identical(dim(rt$X_imputed)[2:3],c(8L,50L)) ||
      anyNA(rt$X_imputed) || any(!is.finite(rt$X_imputed)))
    stop('Cen-Lam produced missing/nonfinite values at ',date,
         '; do not silently substitute zeros.')
  record <- list(design='matrix_completed_vintage_50',date=date,
                 post_calibration=isTRUE(post_calibration),
                 regime=regime, fingerprint=context$fingerprint,
                 r_impute=hyper$r_impute,
                 n_m=reg$N_m,n_q=reg$N_q, T_q_use=rt$T_q_use,
                 X_imputed=rt$X_imputed, X_lf=rt$X_lf,
                 Y_cut=rt$Y_cut,
                 country_names=dimnames(rt$X_imputed)[[2]],
                 indicator_names=dimnames(rt$X_imputed)[[3]],
                 diagnostics=list(observed=sum(rt$W_cut==1L),missing=sum(rt$W_cut==0L)))
  dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
  tmp <- paste0(dest,'.writing')
  saveRDS(record,tmp,compress='xz')
  if (!file.rename(tmp,dest)) stop('Could not commit panel ',dest)
  invisible(dest)
}

rob_panel_dates <- function(matrix_obj) {
  dates <- as.Date(matrix_obj$dates_m)
  c(dates[max(which(dates < matrix_obj$params$start_eval))],
    dates[which(dates == matrix_obj$params$covid_end)],
    dates[dates >= matrix_obj$params$start_eval & dates <= matrix_obj$params$end_eval]) |>
    unique() |> sort()
}

# Convert a shared matrix snapshot to the original vector model input matrices.
# Matrix columns are monthly first, then quarterly; pooled conversion preserves
# the original monthly-country-major, quarterly-country-major ordering.
rob_vector_panel <- function(panel, country, mode) {
  mode <- match.arg(mode,c('vecc','vecp'))
  if (!country %in% rob_countries) stop('Unknown target country ',country)
  if (mode=='vecc') {
    i <- match(country,panel$country_names)
    hf <- matrix(panel$X_imputed[,i,],nrow=dim(panel$X_imputed)[1L])
    lf <- matrix(panel$X_lf[,i,],nrow=dim(panel$X_lf)[1L])
    nm <- paste0(country,'_',panel$indicator_names)
  } else {
    # Full 8 x 50 matrix in the same vectorization convention as the baseline.
    vnames <- c(unlist(lapply(rob_countries, function(cc) paste0(cc,'_',panel$indicator_names[1:panel$n_m]))),
                unlist(lapply(rob_countries, function(cc) paste0(cc,'_',panel$indicator_names[(panel$n_m+1):50]))))
    hf <- matrix(NA_real_,nrow=dim(panel$X_imputed)[1L],ncol=400L)
    lf <- matrix(NA_real_,nrow=dim(panel$X_lf)[1L],ncol=400L)
    j <- 1L
    for (slice in list(seq_len(panel$n_m),seq.int(panel$n_m+1L,50L))) {
      for (cc in rob_countries) for (k in slice) {
        ci <- match(cc,panel$country_names)
        hf[,j] <- panel$X_imputed[,ci,k]
        lf[,j] <- panel$X_lf[,ci,k]
        j <- j+1L
      }
    }
    nm <- vnames
  }
  colnames(hf) <- colnames(lf) <- nm
  if (anyNA(hf) || anyNA(lf) || any(!is.finite(hf)) || any(!is.finite(lf)))
    stop('Nonfinite vector predictors after shared imputation')
  
  # The country-level GDP target must remain OBSERVED, not matrix-imputed.
  # The original vector code filters missing GDP observations (see
  # mf.tprf.all_cc_results.R: which(!is.na(y[, 1]))).  The shared Matrix
  # Y_cut may nevertheless include unreleased quarters at the end, e.g.
  # GDP_BE/GDP_PT for 2025Q4.  Keep the information available to predict,
  # but do not feed a missing target into MF_TPRF()/build_autoproxy_3prf().
  y <- as.numeric(panel$Y_cut[,country])
  if (length(y) != nrow(lf))
    stop('Shared GDP and quarterly predictor alignment mismatch for ',country)
  
  observed <- which(is.finite(y))
  if (length(observed) < 24L)
    stop('Insufficient observed quarterly GDP for ',country,
         ' at ',as.character(panel$date))
  last_observed <- max(observed)
  
  # Internal gaps require explicit calendar-aware handling.  Do not
  # silently delete quarters, shift targets, or replace GDP with predictions.
  if (any(!is.finite(y[seq_len(last_observed)])))
    stop('Internal missing quarterly GDP for ',country,
         ' at ',as.character(panel$date),
         '; cannot align targets by simply truncating the tail.')
  
  if (last_observed < length(y)) {
    message('Shared ',mode,' ',country,' vintage ',as.character(panel$date),
            ': excluding ',length(y)-last_observed,
            ' trailing unavailable GDP quarter(s) from estimation.')
  }
  list(X_hf=hf, X_lf=lf[seq_len(last_observed),,drop=FALSE],
       y_q=y[seq_len(last_observed)], T_q=last_observed, r=1L)
}

rob_vector_regime <- function(country, mode, period, matrix_baseline) {
  dates_m <- as.Date(matrix_baseline$dates_m)
  dates_q <- as.Date(matrix_baseline$dates_q)
  N <- if (mode=='vecc') 50L else 400L
  X_full <- matrix(NA_real_,nrow=length(dates_m),ncol=N)
  attr(X_full,'rob_country') <- country
  attr(X_full,'rob_mode') <- mode
  attr(X_full,'rob_regime') <- period
  # Template deliberately contains no actual predictors. The adapter below
  # supplies the completed panel directly; the baseline is not modified.
  list(X_full=X_full,y_q=as.numeric(matrix_baseline$Y_q_all[,country]),
       dates_m=dates_m,dates_q=dates_q,
       N_m=if (mode=='vecc') 35L else 280L,
       N_q=if (mode=='vecc') 15L else 120L,N=N,
       agg_m=matrix(rep(1L,if (mode=='vecc') 35L else 280L),nrow=1L),
       agg_q=matrix(rep(1L,if (mode=='vecc') 15L else 120L),nrow=1L),
       Freq=c(rep('M',if (mode=='vecc')35L else 280L),
              rep('Q',if (mode=='vecc')15L else 120L)),
       Unb=rep(0L,N),label=paste0('matrix_shared_',period),
       selection_end=if (period=='pre') as.Date('2016-12-01') else as.Date('2021-07-01'))
}

rob_install_vector_adapter <- function(v) {
  # Shadow ONLY the data-preparation entry point in a new R environment.
  # All tuning and MF_TPRF estimation functions remain original.
  v$build_XP_agg_up_to <- function(X_full,y_q,dates,dates_q,Freq,Unb,
                                   current_t,agg_m,agg_q,Kmax=10,r_impute=NULL) {
    cc <- attr(X_full,'rob_country'); mode <- attr(X_full,'rob_mode')
    if (is.null(cc)||is.null(mode)) stop('Missing shared robustness metadata.')
    is_postcal <- identical(attr(X_full,'rob_regime'),'post') &&
      as.Date(dates[current_t])==as.Date('2021-07-01')
    p <- rob_get_panel(dates[current_t],post_calibration=is_postcal)
    rob_vector_panel(p,cc,mode)
  }
  invisible(v)
}

rob_run_vector_country <- function(country,mode) {
  mode <- match.arg(mode,c('vecc','vecp'))
  base <- rob_matrix_rt()$obj
  v <- rob_vector_env()
  rob_install_vector_adapter(v)
  script <- if (mode=='vecc') '03_vector_country.R' else '04_vector_pooled.R'
  params <- rob_baseline_params(file.path('scripts/01_empirical',script))
  if (mode=='vecp') params$target_cc <- 'EA'
  pre <- rob_vector_regime(country,mode,'pre',base)
  post <- rob_vector_regime(country,mode,'post',base)
  # The exact original pseudo-real-time tuning rules are retained, except
  # that input construction is now via the common Matrix-completed snapshot.
  message('Running shared-panel ',mode,' for ',country)
  res <- v$pseudo_realtime_MF_TPRF_XP(
    params=params,regime_data_pre=pre,regime_data_post=post,
    do_post_covid_recalibration=TRUE,
    post_start_date=params$covid_end %m+% months(1),
    verbose=FALSE)
  out <- data.frame(date=as.Date(c(names(res$M1),names(res$M2),names(res$M3))),
                    country=country,
                    vintage=c(rep('M1',length(res$M1)),rep('M2',length(res$M2)),rep('M3',length(res$M3))),
                    nowcast=as.numeric(c(res$M1,res$M2,res$M3)))
  out <- out[order(out$date),,drop=FALSE]
  filename <- rob_output(mode,paste0(country,'.rds'))
  dir.create(dirname(filename),recursive=TRUE,showWarnings=FALSE)
  saveRDS(list(mode=mode,country=country,params=params,raw=res,forecasts=out),filename)
  cat(sprintf('%s %s: saved %s (%d forecasts)\n',mode,country,filename,nrow(out)))
  invisible(out)
}

# DFM: keep original quarterly measurement calendar and GDP observation mask.
# GDP is NEVER replaced by the matrix completion; EM/Kalman stay untouched.
rob_dfm_regime <- function(original_country, matrix_reg, country, period, params, dates_m, dates_q) {
  ci <- match(country,dimnames(matrix_reg$X_full)[[2]])
  if (is.na(ci)) stop('Country not in Matrix regime: ',country)
  vars <- dimnames(matrix_reg$X_full)[[3]]
  if (length(vars)!=50L || matrix_reg$N_m!=35L || matrix_reg$N_q!=15L)
    stop('Expected 35M+15Q Matrix predictors.')
  d <- as.Date(original_country$Dates)
  if (!identical(d,as.Date(dates_m)))
    stop('DFM/MATRIX monthly date grids do not agree: ',country)
  orig_gdp <- original_country$target_col
  if (length(orig_gdp)!=1L || is.na(orig_gdp)) stop('Missing GDP column: ',country)
  gdp_name <- original_country$Series[orig_gdp]
  if (tolower(gdp_name)!=tolower(paste0('GDP_',country)))
    stop('Unexpected GDP name for ',country,': ',gdp_name)
  j_q <- orig_gdp - original_country$nM
  if (j_q<1L || j_q>length(original_country$unb_q)) stop('GDP metadata mismatch')
  allnames <- c(paste0(vars,'_',country),gdp_name)
  X <- matrix(NA_real_,nrow=length(d),ncol=51L,
              dimnames=list(as.character(d),allnames))
  X[,51L] <- original_country$Data[,orig_gdp]
  attr(X,'rob_country') <- country
  attr(X,'rob_regime') <- period
  unb_all <- c(as.integer(matrix_reg$Unb[ci,]),as.integer(original_country$unb_q[j_q]))
  agg_all <- c(as.integer(matrix_reg$agg[ci,]),as.integer(original_country$agg_q[j_q]))
  if (anyNA(unb_all) || anyNA(agg_all)) stop('Missing DFM metadata for ',country)
  list(X_full=X,dates_m=d,dates_q=as.Date(dates_q),series=allnames,
       gdp_col=51L,target_name=gdp_name,N_m=35L,N_q=16L,
       Freq=c(rep('M',35L),rep('Q',16L)),
       Unb=unb_all,
       agg=agg_all,
       label=paste0('matrix_shared_',period),
       selection_end=if (period=='pre') params$start_eval %m-% months(1) else params$covid_end)
}

rob_install_dfm_adapter <- function(d) {
  # The same unbalancedness() entry point is called during tuning and real-time.
  # We override it INSIDE THE ISOLATED DFM ENVIRONMENT only.
  native_unbalancedness <- d$unbalancedness
  d$unbalancedness <- function(X_full,dates,Freq,Unb,current_t) {
    cc <- attr(X_full,'rob_country')
    if (is.null(cc)) stop('Missing DFM country metadata.')
    X_cut <- native_unbalancedness(X_full,dates,Freq,Unb,current_t)
    # DFM's original real-time code activates its post-COVID regime in July,
    # whereas Matrix switches in August. Keep the Matrix vintage panel in
    # July for nowcasting; use the distinct post-rank cache ONLY for the DFM
    # post-COVID calibration call.
    in_calibration <- any(vapply(sys.calls(), function(call) {
      is.call(call) && is.symbol(call[[1L]]) &&
        identical(call[[1L]], as.name('select_regime_hyperparameters_dfm'))
    }, logical(1)))
    is_postcal <- in_calibration && identical(attr(X_full,'rob_regime'),'post') &&
      as.Date(dates[current_t])==as.Date('2021-07-01')
    p <- rob_get_panel(dates[current_t],post_calibration=is_postcal)
    i <- match(cc,p$country_names)
    if (is.na(i)) stop('Country absent from shared Matrix cache: ',cc)
    if (ncol(X_cut)!=51L || nrow(X_cut)!=dim(p$X_imputed)[1L])
      stop('DFM 51 series / vintage alignment mismatch for ',cc)
    for (j in seq_len(50L)) {
      varname <- sub(paste0('_',cc,'$'),'',colnames(X_cut)[j])
      k <- match(varname,p$indicator_names)
      if (is.na(k)) stop('Unknown Matrix predictor: ',varname)
      value <- as.numeric(p$X_imputed[,i,k])
      if (Freq[j]=='Q') {
        # DFM uses a genuinely quarterly measurement equation: do not convert
        # the two non-quarter-end months into artificial quarterly releases.
        is_q_end <- format(as.Date(dates[seq_len(current_t)]),'%m') %in%
          c('03','06','09','12')
        value[!is_q_end] <- NA_real_
      }
      X_cut[,j] <- value
    }
    # Column 51 (GDP target) is preserved exactly as masked by the native
    # unbalancedness() function, NOT completed from Matrix.
    if (anyNA(X_cut[,seq_len(35L),drop=FALSE]))
      stop('Unexpected NA in completed monthly predictors for ',cc)
    X_cut
  }
  invisible(d)
}

rob_run_dfm_country <- function(country) {
  rob_packages()
  m_base <- rob_matrix_rt()$obj
  d <- rob_dfm_env()
  params <- rob_baseline_params('scripts/01_empirical/05_dfm.R')
  if (!identical(params$idio_spec,'q0'))
    stop('This robustness implementation expects baseline DFM idio_spec=q0.')
  rob_install_dfm_adapter(d)
  selection_end_pre <- params$start_eval %m-% months(1)
  selection_end_post <- params$covid_end
  prep_pre <- d$prepare_all_countries(countries=country,params=params,
                                      path_raw=file.path(rob_root(),'data/raw'),
                                      path_adj=file.path(rob_root(),'data/transformed'),
                                      covid_mask_m=params$covid_mask_m,covid_mask_q=params$covid_mask_q,
                                      selection_end=selection_end_pre)
  prep_post <- d$prepare_all_countries(countries=country,params=params,
                                       path_raw=file.path(rob_root(),'data/raw'),
                                       path_adj=file.path(rob_root(),'data/transformed'),
                                       covid_mask_m=params$covid_mask_m,covid_mask_q=params$covid_mask_q,
                                       selection_end=selection_end_post)
  ctx <- rob_matrix_context()
  pre <- rob_dfm_regime(prep_pre$data[[country]],ctx$regimes$pre,
                        country,'pre',params,m_base$dates_m,m_base$dates_q)
  post <- rob_dfm_regime(prep_post$data[[country]],ctx$regimes$post,
                         country,'post',params,m_base$dates_m,m_base$dates_q)
  q0 <- list(r=NULL,p=NULL,q=0L)
  res <- d$pseudo_realtime_DFM_EM_reestimate(
    regime_data_pre=pre,regime_data_post=post,params=params,
    do_post_covid_recalibration=TRUE,
    user_hyper_pre=q0,user_hyper_post=q0,
    max_iter_em=params$max_iter,tol_em=params$tol,
    pmax=params$pmax,qmax=params$qmax,min_est_T=24,
    verbose=FALSE)
  out <- data.frame(date=as.Date(c(names(res$M1_orig),names(res$M2_orig),names(res$M3_orig))),
                    country=country,
                    vintage=c(rep('M1',length(res$M1_orig)),rep('M2',length(res$M2_orig)),
                              rep('M3',length(res$M3_orig))),
                    nowcast=as.numeric(c(res$M1_orig,res$M2_orig,res$M3_orig)))
  out <- out[order(out$date),,drop=FALSE]
  filename <- rob_output('dfm',paste0(country,'.rds'))
  dir.create(dirname(filename),recursive=TRUE,showWarnings=FALSE)
  saveRDS(list(mode='dfm',country=country,params=params,raw=res,forecasts=out,
               quarterly_policy='Quarter-end measurement only; GDP target unfilled'), filename)
  cat(sprintf('DFM %s: saved %s (%d forecasts)\n',country,filename,nrow(out)))
  invisible(out)
}

rob_check <- function() {
  root <- rob_root()
  matrix_obj <- rob_matrix_rt()
  params <- rob_baseline_params('scripts/01_empirical/01_matrix.R')
  p <- matrix_obj$obj
  cat('\nCommon Matrix-imputed 8x50 robustness\n')
  cat('Replication root: ', root, '\n',sep='')
  cat('Source Matrix RDS: ', matrix_obj$path, '\n',sep='')
  cat('Matrix fingerprint: ',matrix_obj$fingerprint,'\n',sep='')
  cat('Original selection: ',params$sel_method,'\n',sep='')
  cat('Imputation ranks pre: ',paste(p$hyper$pre$r_impute,collapse='x'),'\n',sep='')
  cat('Imputation ranks post: ',paste(p$hyper$post$r_impute,collapse='x'),'\n',sep='')
  cat('Vintage dates: ',length(rob_panel_dates(p)),' incl. 2 calibration vintages\n',sep='')
  cat('Existing shared vintage panels: ',sum(file.exists(vapply(rob_panel_dates(p),rob_panel_file,character(1)))), '\n',sep='')
  cat('Special post-calibration July 2021 panel: ',
      file.exists(rob_panel_file(p$params$covid_end,post_calibration=TRUE)), '\n',sep='')
  invisible(TRUE)
}
