# Matrix MF-TPRF | Country-specific U-MIDAS inference (two LaTeX tables)
# Two samples: pre-COVID (last vintage before March 2020) and full sample.
# Copy into scripts/03_outputs/12_midas_coefficients.R and source from root.
# Reuses the full-sample fit and the pre-COVID vintage panel (creates just
# that panel when absent). No rolling nowcasts or hyperparameter recalibration.
# Historical fits use pseudo-real-time availability, not historical data revisions.
# M1/M2/M3 are nested static in-sample regressions, not vintage nowcasts.
# All tests use plug-in Newey-West HAC; inference with imputation is approximate.
# Outputs: results/paper/main/tables/table_midas_coefficients.tex (full sample)
#          results/paper/appendix/tables/table_midas_coefficients_pre_covid.tex (pre-COVID).
# No diagnostic tables, CSVs, RDS outputs or plots are generated.
# Existing robustness panels and unrelated results are not overwritten or deleted.
# If the February 2020 panel is missing, the usual helper caches just that panel.

local({
  if (!file.exists("config/settings.R") ||
      !file.exists("R/robustness/shared_helpers.R") ||
      !file.exists("R/matrix/matrix.mf.tprf.R")) {
    stop("Run from the EU replication root with the shared robustness module.")
  }
  
  countries <- c("DE","FR","IT","ES","NL","BE","AT","PT")
  months <- c("M1","M2","M3")
  result_dir <- "results/empirical/matrix"
  paper_dir <- "results/paper/main/tables"
  appendix_dir <- "results/paper/appendix/tables"
  lag_nw <- getOption("matrix.midas.diagnostics.lag",
                      getOption("matrix.midas.nw_lag",4L))
  if (length(lag_nw)!=1L || !is.numeric(lag_nw) || !is.finite(lag_nw) ||
      lag_nw<0 || lag_nw!=floor(lag_nw)) stop("HAC lag must be a nonnegative integer.")
  lag_nw <- as.integer(lag_nw)
  same <- function(a,b) isTRUE(all.equal(as.numeric(a),as.numeric(b),
                                         tolerance=1e-10,check.attributes=FALSE))
  quarter_id <- function(d) 4L*as.integer(format(d,"%Y"))+
    (as.integer(format(d,"%m"))-1L)%/%3L
  quarter_label <- function(d)
    paste0(format(d,"%Y"),"Q",(as.integer(format(d,"%m"))-1L)%/%3L+1L)
  
  # 1. Recover the two factor fits. The first is estimated using only
  # information available at the last pre-COVID vintage; NEVER truncate
  # full-sample factors to create the pre-COVID factor.
  henv <- new.env(parent=globalenv())
  sys.source("R/robustness/shared_helpers.R",envir=henv)
  rt <- henv$rob_matrix_rt()
  base <- rt$obj
  h <- base$hyper$pre
  covid_start <- as.Date(base$params$covid_start)
  if (length(covid_start)!=1L || is.na(covid_start) ||
      covid_start!=as.Date("2020-03-01"))
    stop("Unexpected baseline COVID start. Expected March 2020.")
  date_m <- as.Date(base$dates_m)
  eligible <- which(date_m<covid_start)
  if (!length(eligible)) stop("No vintage before COVID.")
  pre_date <- max(date_m[eligible])
  if (pre_date!=as.Date("2020-02-01"))
    stop("Expected the February 2020 pre-COVID vintage; found ",pre_date)
  
  if (!identical(as.integer(h$p_AR),0L) ||
      !identical(as.integer(h$L_midas),1L))
    stop("The original pre-COVID regime is not the static specification.")
  
  panel_file <- henv$rob_panel_file(pre_date,post_calibration=FALSE)
  if (!file.exists(panel_file)) {
    message("Creating only the missing February 2020 shared matrix panel.")
    ctx <- henv$rob_matrix_context()
    henv$rob_create_panel(pre_date,ctx,post_calibration=FALSE)
  }
  panel <- henv$rob_get_panel(pre_date,rt$fingerprint,post_calibration=FALSE)
  if (!identical(as.character(panel$regime),"pre") ||
      !identical(as.integer(panel$r_impute),as.integer(h$r_impute)))
    stop("The pre-COVID shared panel does not match the pre regime.")
  y_pre <- as.matrix(panel$Y_cut)
  q_pre <- as.Date(base$dates_q)[seq_len(nrow(y_pre))]
  if (anyNA(q_pre) || !all(c("EA",countries)%in%colnames(y_pre)) ||
      any(q_pre>=pre_date) || quarter_label(max(q_pre))!="2019Q4" ||
      !identical(as.integer(panel$T_q_use),as.integer(nrow(y_pre))) ||
      !same(y_pre,as.matrix(base$Y_q_all)[seq_len(nrow(y_pre)),colnames(y_pre),drop=FALSE]))
    stop("Pre-COVID targets are not correctly aligned or end before/after 2019Q4.")
  if (dim(panel$X_imputed)[1L] != match(pre_date,date_m) ||
      dim(panel$X_lf)[1L]!=nrow(y_pre))
    stop("Pre-COVID predictor panel extends beyond the requested vintage or has wrong quarterly dimensions.")
  
  m_env <- henv$rob_matrix_env()
  message("Estimating pre-COVID factor at ",pre_date,
          " | GDP through ",quarter_label(max(q_pre)),
          " | ",nrow(y_pre)," quarters.")
  pre_fit <- m_env$Tensor_MF_TPRF(
    X_lf=panel$X_lf,X_hf=panel$X_imputed,Y_q_all=y_pre,
    proxy_name="EA",proxy_mode="scalar",forecast_mode="both",
    Lproxy=h$Lproxy,L_midas=h$L_midas,p_AR=h$p_AR,rmax=h$r_targeted,
    standardize_proxy=TRUE,orthonormalize_each_iter=TRUE,
    orthonormalize_final_Z=TRUE,ils_maxit=100L,ils_tol=1e-8
  )
  
  default_full <- file.path(result_dir,"fit_matrix_scalar_Size-fixed50_sel-fixed.rds")
  full_path <- getOption("matrix.midas.fit_path",default_full)
  if (identical(full_path,default_full) && !file.exists(full_path)) {
    candidates <- list.files(result_dir,
                             pattern="^fit_matrix_scalar_Size-fixed50_sel-fixed.*\\.rds$",full.names=TRUE)
    if (length(candidates)!=1L) stop("Need exactly one baseline full-sample fit.")
    full_path <- candidates[1L]
  }
  if (!file.exists(full_path)) stop("Missing saved full-sample fit: ",full_path)
  full <- readRDS(full_path)
  if (!identical(as.character(full$proxy_mode),"scalar") ||
      !identical(as.character(full$Size),"fixed50") ||
      !identical(as.character(full$sel),"fixed")) stop("Wrong full-sample fit.")
  fits <- list(
    pre=list(fit=pre_fit,y=y_pre,dates=q_pre,vintage=pre_date,source=panel_file),
    full=list(fit=full$fit,y=as.matrix(full$target$y_q_all),
              dates=as.Date(full$dates_q),vintage=max(as.Date(full$dates_m)),source=full_path)
  )
  if (quarter_label(max(fits$full$dates))!="2025Q4")
    stop("Expected full-sample GDP through 2025Q4; check the baseline file.")
  
  # 2. Verify factor rank, original designs, shared orientation and calendars.
  factor_blocks <- function(a) {
    f <- a$fit
    if (!identical(as.character(f$proxy_name),"EA") ||
        !identical(as.integer(f$r_selected),c(1L,1L)) ||
        !identical(as.integer(f$meta$p_AR),0L) ||
        !identical(as.integer(f$meta$L_midas),1L) ||
        !identical(as.integer(dim(f$R)),c(8L,1L)) ||
        !identical(as.integer(dim(f$C)),c(50L,1L)) ||
        !all(countries%in%names(f$by_country)))
      stop("Unexpected matrix fit; this script requires the static rank-(1,1) specification.")
    n <- nrow(a$y)
    if (n!=length(a$dates) || anyNA(a$dates) ||
        any(diff(quarter_id(a$dates))!=1L) ||
        !all(countries%in%colnames(a$y))) stop("Invalid target calendar.")
    if (!is.null(f$factors$dates_q)) {
      dq <- as.Date(f$factors$dates_q)
      if (!identical(as.character(dq),as.character(a$dates)))
        stop("Factor dates do not agree with the GDP calendar.")
    }
    F <- sapply(c("F1","F2","F3"),function(nm) {
      z <- as.matrix(f$factors[[nm]])
      if (!identical(dim(z),c(n,1L)) || any(!is.finite(z))) stop("Invalid ",nm)
      as.numeric(z)
    })
    colnames(F) <- months
    hf <- f$factors$F_hf
    if (!identical(as.integer(dim(hf))[-1L],c(1L,1L)) ||
        dim(hf)[1L]<3L*n ||
        !same(F,matrix(as.numeric(hf[seq_len(3L*n),1L,1L]),ncol=3,byrow=TRUE)))
      stop("The three blocks are not the original monthly factor in common coordinates.")
    F
  }
  F_raw <- lapply(fits,factor_blocks)
  common <- intersect(as.character(fits$pre$dates),as.character(fits$full$dates))
  ix <- match(common,as.character(fits$pre$dates))
  iy <- match(common,as.character(fits$full$dates))
  overlap_cor <- cor(rowMeans(F_raw$pre[ix,,drop=FALSE]),
                     rowMeans(F_raw$full[iy,,drop=FALSE]))
  if (!is.finite(overlap_cor)) stop("Cannot compare factor orientations.")
  if (abs(overlap_cor)<0.1) warning("Weak cross-window factor alignment; interpret signs cautiously.")
  # Retain exact full-sample orientation. If necessary, reverse ALL three
  # pre-COVID blocks simultaneously, never signs separately by month.
  signs <- c(pre=if (overlap_cor<0) -1 else 1,full=1)
  F <- lapply(names(fits),function(w) F_raw[[w]]*signs[[w]])
  names(F) <- names(fits)
  message("Overlap correlation: ",round(overlap_cor,4),
          " | reporting pre-COVID sign: ",signs[["pre"]])
  
  # 3. Generic HAC and Wald calculations, with actual quarterly lag distance.
  matrix_info <- function(A) {
    A <- (A+t(A))/2
    ev <- eigen(A,symmetric=TRUE,only.values=TRUE)$values
    tol <- max(abs(ev))*max(dim(A))*.Machine$double.eps
    list(eigenvalues=ev,rank=sum(abs(ev)>tol),
         rcond=tryCatch(rcond(A),error=function(e) 0),
         condition=if (all(ev>tol)) max(ev)/min(ev) else Inf,
         pd=all(ev>tol))
  }
  wald <- function(b,V,R) {
    v <- as.matrix(R%*%V%*%t(R))
    if (any(!is.finite(v)) || any(!is.finite(b)))
      return(c(stat=NA_real_,p=NA_real_))
    vi <- matrix_info(v)
    if (!vi$pd || vi$rcond<1e-12)
      return(c(stat=NA_real_,p=NA_real_))
    z <- as.numeric(R%*%b)
    stat <- as.numeric(crossprod(z,solve(v,z)))
    if (!is.finite(stat) || stat < -1e-10)
      return(c(stat=NA_real_,p=NA_real_))
    stat <- max(stat,0)
    c(stat=stat,p=stats::pchisq(stat,df=nrow(R),lower.tail=FALSE))
  }
  infer <- function(y,z,keep,nm) {
    df <- data.frame(y=y,as.data.frame(z))
    fit <- stats::lm(y~.,data=df,na.action=stats::na.fail)
    X <- stats::model.matrix(fit)
    b <- stats::coef(fit)
    n <- length(y); k <- ncol(X)
    if (n<=k || lag_nw>=n) stop("Too few observations for ",nm," / HAC lag.")
    u <- stats::residuals(fit)
    Q <- crossprod(X)/n
    xi <- matrix_info(crossprod(X))
    V <- Om <- matrix(NA_real_,k,k,dimnames=list(names(b),names(b)))
    se <- zs <- ps <- rep(NA_real_,k)
    status <- "OK"
    grid <- seq.int(min(keep),max(keep))
    if (fit$rank!=k || any(!is.finite(b)) || !xi$pd || xi$rcond<1e-12) {
      status <- "Design rank deficient or numerically singular"
    } else {
      S <- matrix(0,length(grid),k)
      S[match(keep,grid),] <- X*as.numeric(u)
      Om <- crossprod(S)/n
      if (lag_nw>0L) for (ell in seq_len(lag_nw)) {
        j <- seq_len(nrow(S)-ell)
        G <- crossprod(S[j+ell,,drop=FALSE],S[j,,drop=FALSE])/n
        Om <- Om+(1-ell/(lag_nw+1))*(G+t(G))
      }
      Qi <- solve(Q)
      # Covariance of beta_hat: scale the asymptotic covariance by 1/n once.
      V <- Qi%*%Om%*%Qi/n
      V <- (V+t(V))/2
      dimnames(V) <- list(names(b),names(b))
      if (any(!is.finite(V))) stop("Nonfinite HAC covariance in ",nm)
      if (length(grid)==n && requireNamespace("sandwich",quietly=TRUE)) {
        ref <- sandwich::NeweyWest(fit,lag=lag_nw,prewhite=FALSE,adjust=FALSE)
        if (!same(V,ref)) stop("HAC package cross-check failed in ",nm)
      }
      ok <- diag(V)>0
      se[ok] <- sqrt(diag(V)[ok])
      zs[ok] <- b[ok]/se[ok]
      ps[ok] <- 2*stats::pnorm(abs(zs[ok]),lower.tail=FALSE)
    }
    joint_R <- cbind(0,diag(k-1L))
    joint <- wald(b,V,joint_R)
    if (status=="OK" && !is.finite(joint[["p"]]))
      status <- "Restriction covariance singular; joint test omitted"
    if (status!="OK") warning(nm,": ",status)
    slope <- as.numeric(b[-1L])
    Vs <- V[-1L,-1L,drop=FALSE]
    est_sum <- se_sum <- z_sum <- p_sum <- w_equal <- p_equal <- NA_real_
    if (all(is.finite(slope))) est_sum <- sum(slope)
    if (all(is.finite(Vs))) {
      v_sum <- sum(Vs)
      if (is.finite(v_sum) && v_sum>0) {
        se_sum <- sqrt(v_sum); z_sum <- est_sum/se_sum
        p_sum <- 2*stats::pnorm(abs(z_sum),lower.tail=FALSE)
      }
      if (k==4L) {
        eq <- wald(b,V,rbind(c(0,1,-1,0),c(0,0,1,-1)))
        w_equal <- eq[["stat"]]; p_equal <- eq[["p"]]
      }
    }
    # Incremental test is the newest month conditional on all earlier ones
    # (M2 or M3). For M1 it is identical to the single-slope joint test.
    list(fit=fit, coefficients=as.numeric(b), se=se, p=ps,
         n=n, adj_r_squared=summary(fit)$adj.r.squared,
         p_joint=joint[["p"]], p_increment=ps[k],
         beta_sum=est_sum, se_sum=se_sum, p_sum=p_sum, p_equal=p_equal,
         fitted=stats::fitted(fit))
  }
  
  # 4. Nested regressions. Use identical GDP observations within country/window.
  # M1 uses F1; M2 uses F1/F2; M3 uses F1/F2/F3. Each is re-estimated.
  # M3 must reproduce the original Pass 3 OLS, up to a common factor sign.
  res <- list()
  for (w in names(fits)) {
    a <- fits[[w]]
    res[[w]] <- list()
    for (cc in countries) {
      y0 <- as.numeric(a$y[,cc])
      if (any(is.infinite(y0))) stop("Infinite GDP for ",cc)
      keep <- which(is.finite(y0))
      if (length(keep)<=4L) stop("Insufficient GDP observations for ",cc)
      x <- F[[w]][keep,,drop=FALSE]; y <- y0[keep]
      reg0 <- a$fit$by_country[[cc]]$fit3
      if (!inherits(reg0,"lm") || is.null(reg0$model) ||
          !identical(as.integer(a$fit$by_country[[cc]]$start_tau),1L) ||
          !is.null(reg0$weights) || !is.null(reg0$offset) ||
          !identical(dim(stats::model.matrix(reg0)),c(length(keep),4L)) ||
          !same(stats::model.matrix(reg0),cbind(1,F_raw[[w]][keep,,drop=FALSE])) ||
          !same(stats::model.response(reg0$model),y))
        stop("Original M3 regression and factors disagree: ",w," ",cc)
      models <- list()
      for (m in seq_len(3L)) {
        id <- paste0("M",m)
        ans <- infer(y,x[,seq_len(m),drop=FALSE],keep,paste(w,cc,id))
        if (m==3L) {
          b_expected <- as.numeric(stats::coef(reg0))*c(1,rep(signs[[w]],3L))
          if (!same(stats::coef(ans$fit),b_expected) ||
              !same(stats::fitted(reg0),ans$fitted))
            stop("Re-estimated M3 differs from the original stored fit: ",w," ",cc)
        }
        models[[id]] <- ans
      }
      res[[w]][[cc]] <- models
    }
  }
  
  # 5. Two standalone paper-ready tables: full sample (main) and pre-COVID (appendix).
  # Estimates and standard errors are from M3; stars are based on two-sided
  # asymptotic normal tests. The three sequential tests refer to the
  # separately estimated M1/M2/M3 regressions, as specified by their labels.
  # The reported joint significance tests use M2 and M3. The sum test is conveyed
  # by stars on the estimated sum (its SE includes all covariances).
  fmt <- function(x,k=3L) ifelse(is.finite(x),sprintf(paste0("%.",k,"f"),x),"--")
  pfmt <- function(x) ifelse(!is.finite(x), "--",
                             sprintf("%.3f", x))
  stars <- function(p) ifelse(!is.finite(p),"",ifelse(p<.01,"***",
                                                      ifelse(p<.05,"**",ifelse(p<.10,"*",""))))
  # Equal-width fields to the left and right of the number keep the
  # estimate centred below the country label, regardless of its stars.
  star_box <- function(s) paste0("\\makebox[1.35em][l]{\\textsuperscript{",s,"}}")
  est_cell <- function(x,p) paste0("\\makebox[1.35em]{}",fmt(x,4L),star_box(stars(p)))
  se_cell <- function(x) paste0("\\makebox[1.35em]{}",
                                ifelse(is.finite(x),paste0("(",fmt(x,4L),")"),"--"),
                                "\\makebox[1.35em]{}")
  row_end <- " \\\\"
  row <- function(label,cells) paste0(paste(c(label,cells),collapse=" & "),row_end)
  collect <- function(w,m,fun) vapply(countries,function(cc) fun(res[[w]][[cc]][[m]]),numeric(1))
  sample_rows <- function(w) {
    rr <- character(0)
    for (j in seq_len(3L)) {
      k <- j+1L # intercept is first, not displayed
      est <- collect(w,"M3",function(a) a$coefficients[k])
      se <- collect(w,"M3",function(a) a$se[k])
      p <- collect(w,"M3",function(a) a$p[k])
      rr <- c(rr,row(paste0("$\\widehat{\\beta}_i^{(",j,")}$"),est_cell(est,p)),
              row("",se_cell(se)))
    }
    su <- collect(w,"M3",function(a) a$beta_sum)
    ss <- collect(w,"M3",function(a) a$se_sum)
    sp <- collect(w,"M3",function(a) a$p_sum)
    rr <- c(rr,row("$\\widehat{\\beta}_i^{(1)}+\\widehat{\\beta}_i^{(2)}+\\widehat{\\beta}_i^{(3)}$",est_cell(su,sp)),
            row("",se_cell(ss)),"\\addlinespace[2pt]",
            paste0("\\multicolumn{9}{l}{\\textit{Incremental tests ($p$-values)}}",row_end))
    c(rr,
      row("M1: $H_0:\\ \\beta_i^{(1)}=0$",
          pfmt(collect(w,"M1",function(a) a$p_increment))),
      row("M2: $H_0:\\ \\beta_i^{(2)}=0$",
          pfmt(collect(w,"M2",function(a) a$p_increment))),
      row("M3: $H_0:\\ \\beta_i^{(3)}=0$",
          pfmt(collect(w,"M3",function(a) a$p_increment))),
      "\\addlinespace[2pt]",
      paste0("\\multicolumn{9}{l}{\\textit{Joint tests ($p$-values)}}",row_end),
      row("M2: $H_0:\\ \\beta_i^{(1)}=\\beta_i^{(2)}=0$",
          pfmt(collect(w,"M2",function(a) a$p_joint))),
      row("M3: $H_0:\\ \\beta_i^{(1)}=\\beta_i^{(2)}=\\beta_i^{(3)}=0$",
          pfmt(collect(w,"M3",function(a) a$p_joint))),
      "\\addlinespace[2pt]",
      row("Adjusted $R^2$",fmt(collect(w,"M3",function(a) a$adj_r_squared))),
      row("Observations",as.character(collect(w,"M3",function(a) a$n))))
  }
  notes <- paste0(
    "\\emph{Notes:} M1--M3 denote regressions sequentially including the first one, ",
    "two and three monthly factor values, respectively. Reported coefficients and adjusted $R^2$ ",
    "refer to M3. HAC standard errors (Newey--West, ",lag_nw," quarterly lags), based on ",
    "Theorem~\\ref{thm:matrix_pass3}, are in parentheses. ",
    "$^{*}$, $^{**}$ and $^{***}$ denote significance at 10\\%, 5\\% and 1\\%, ",
    "respectively. Inference for imputed panels is approximate.")
  make_table <- function(w) {
    a <- fits[[w]]
    sample_name <- if (w=="pre") "Pre-COVID" else "Full sample"
    label <- if (w=="pre") "tab:midas_coefficients_pre_covid" else "tab:midas_coefficients"
    caption <- paste0("Country-specific U--MIDAS coefficient estimates and tests: ",
                      sample_name," (",quarter_label(min(a$dates)),"--",
                      quarter_label(max(a$dates)),")")
    sample_notes <- if (w=="pre") paste0(notes," The pre-COVID fit uses the February 2020 vintage.") else notes
    c("\\begin{table}[!htbp]","\\centering",
      paste0("\\caption{",caption,"}"),paste0("\\label{",label,"}"),"\\scriptsize",
      "\\setlength{\\tabcolsep}{3pt}","\\renewcommand{\\arraystretch}{0.96}",
      "\\resizebox{\\textwidth}{!}{%","\\begin{tabular}{lcccccccc}",
      "\\toprule",row("",countries),"\\midrule",sample_rows(w),"\\bottomrule",
      "\\end{tabular}%","}","\\par\\smallskip",
      "\\begin{minipage}{0.96\\linewidth}\\footnotesize",sample_notes,
      "\\end{minipage}","\\end{table}")
  }
  dir.create(paper_dir,recursive=TRUE,showWarnings=FALSE)
  dir.create(appendix_dir,recursive=TRUE,showWarnings=FALSE)
  full_table_path <- file.path(paper_dir,"table_midas_coefficients.tex")
  pre_table_path <- file.path(appendix_dir,"table_midas_coefficients_pre_covid.tex")
  full_tex <- make_table("full")
  pre_tex <- make_table("pre")
  writeLines(full_tex,full_table_path)
  writeLines(pre_tex,pre_table_path)
  message("\nSaved full-sample table: ",full_table_path,
          "\nSaved pre-COVID table: ",pre_table_path)
  invisible(c(full=full_table_path,pre=pre_table_path))
})
