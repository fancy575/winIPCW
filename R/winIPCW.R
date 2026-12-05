# Public interface retained from winIPCW 0.0.1; revised joint likelihood.
#' Restricted Win Statistics with Conditional Tie Weighting
#'
#' @description Estimate restricted win probabilities and net benefit, win ratio, and win odds under common external right censoring and semi-competing risks.
#'
#' @param formula Right-censored survival formula with baseline covariates.
#' @param data Long-format data with one endpoint-0 follow-up row per subject and additional observed first-event rows.
#' @param id Character string naming the participant ID column.
#' @param trt Character string naming the treatment column, coded 0 for control
#'   and 1 for treatment.
#' @param endpoint Character string naming the endpoint type column. Code 0
#'   identifies common follow-up; nonzero codes identify observed first events.
#' @param tau Positive numeric vector of restriction times.
#' @param method \code{"ipcw"} and/or \code{"ctw"}. Legacy names \code{"m-ipcw"} and \code{"ct"} are deprecated aliases.
#' @param estimand One or more of \code{"NB"}, \code{"WR"}, and \code{"WO"}.
#' @param priority Ordered endpoint codes, death first. If omitted, increasing numeric nonzero endpoint codes.
#' @param censor Cox proportional hazards, Kaplan-Meier, or marginal Nelson-Aalen censoring estimator.
#' @param margin One or more of Weibull PH (\code{"weibull"}), exponential PH (\code{"exponential"}), log-normal AFT (\code{"lognormal"}), piecewise exponential PH (\code{"piecewise"}), or semiparametric spline sieve PH (\code{"semiparametric"}). The alias \code{"cox"} selects the joint spline sieve with a warning; it does not fit separate Cox event models.
#' @param copula One or more of \code{"gumbel"}, \code{"clayton"}, \code{"frank"}, \code{"joe"}, \code{"plackett"}, and \code{"independence"}. Plackett is available only for two components.
#' @param eps Optional positive lower bound on fitted censoring survival. Default NULL does not truncate weights.
#' @param conf.level Confidence level for pointwise Wald intervals.
#' @param fit_tau Fixed nuisance-fitting horizon, at least max(tau). Defaults to max(tau).
#' @param cuts Prespecified interior breakpoints for piecewise exponential margins, in the original time units.
#' @param inference Whether to compute nuisance-adjusted covariance and Wald intervals. If FALSE, intervals and standard errors are NA.
#' @param control List of control options passed to the bounded joint-likelihood optimizer.
#' @param sieve_df Number of linear-spline log baseline hazard coefficients per event margin (at least two). The default is max(3, 1 + ceiling(min(n0,n1)^(1/5))). Knots are equally spaced from zero to fit_tau, including both endpoints.
#' @param deriv_step Relative central-difference step for derivatives of the pair mean.
#'
#' @details
#' Death is the first component and terminates observation of all nonfatal components. Event rows must have status 1 and record first events before the end of common follow-up and (for nonfatal events) strictly before death. The follow-up row's status is ignored. The method assumes continuous event times and uses strict event comparisons. Baseline covariates must be complete and constant within participant.
#'
#' IPCW requires all higher-priority ties to be verified. CTW uses conditional probabilities of higher-priority ties from one joint parametric or semiparametric sieve survival copula model per arm, fitted by the observed-data likelihood of the revised manuscript. Separate Cox fits are not used as final event margins. All margins have distinct parameters. For Q greater than two, prefix copulas are induced by the full joint copula. Frank and Clayton are implemented over positive dependence; Gumbel and Joe over interior theta greater than one. Plackett permits positive association parameters below and above one. Use the independence option explicitly for independent event times.
#'
#' The semiparametric option approximates an unspecified baseline hazard with a linear-spline log-hazard sieve. All spline coefficients, regression coefficients and the copula parameter are fitted jointly by the same observed-data likelihood. The sieve dimension can increase with sample size; this is not the exact unrestricted NPMLE or the death-margin Cox/Breslow pseudo-likelihood. The likelihood-based sandwich accounts for the fitted sieve coefficients, conditional on the chosen sieve; it does not account for approximation bias or dimension selection. Compare reasonable sieve dimensions and inspect optimization boundaries.
#'
#' Nuisance models are fitted once at fit_tau. The covariance combines participant projections and the influence functions of all fitted nuisance models. Standard errors are on the natural scale for NB and the log scale for WR and WO. Regular inference is unreliable at a model boundary or under inadequate positivity. No model is silently replaced by independence. CTW is not necessarily more efficient in every finite sample.
#'
#' The default computational backend is compiled C++. Set
#' \code{options(winIPCW.backend = "R")} to use the R reference implementation
#' for numerical comparisons, or \code{options(winIPCW.backend = "cpp")} to
#' restore the default.
#'
#' @return An object of class \code{winIPCW} with result table, component-specific probabilities, fitted nuisance models, covariance and influence-function details, and analysis specification.
#'   The named elements are \describe{
#'     \item{\code{call}}{The matched function call.}
#'     \item{\code{table}}{Unrounded win-statistic estimates and inference results.}
#'     \item{\code{components}}{Component-specific win and loss probabilities.}
#'     \item{\code{fits}}{Arm-specific censoring and joint event model fits.}
#'     \item{\code{detail}}{Pairwise means, covariance and influence-function results by horizon and model.}
#'     \item{\code{ids}}{Participant IDs by arm, control first.}
#'     \item{\code{covariate_transforms}}{Centering and scaling used within each arm.}
#'     \item{\code{spec}}{Analysis specification, including restriction times, endpoint order and working models.}
#'   }
#'
#' @seealso \code{\link{results}}, \code{\link{windat}}
#'
#' @examples
#' # Fast IPCW example; the full CTW tutorial is included in inst/tutorial.
#' data("windat", package = "winIPCW")
#' fit <- winIPCW(survival::Surv(time,status) ~ Z1 + Z2 + Z3,
#'   windat, "id", "A", "event_type", tau=6.77,
#'   method="ipcw", priority=c(1,2))
#' results(fit)
#' \dontrun{
#' # Joint semiparametric CTW and IPCW at two restriction times.
#' fit <- winIPCW(survival::Surv(time, status) ~ Z1 + Z2 + Z3,
#'   windat, "id", "A", "event_type", tau = c(6.77, 17.86),
#'   method = c("ipcw", "ctw"), priority = c(1, 2),
#'   margin = "semiparametric", sieve_df = 5, copula = "gumbel")
#' summary(fit)
#' relative_standard_error(fit)
#' relative_efficiency(fit)
#' }
#' @useDynLib winIPCW, .registration = TRUE, .fixes = "C_"
#' @importFrom utils tail
#' @export
winIPCW <- function(formula,data,id,trt,endpoint,tau,
                    method=c("ipcw","ctw"),estimand=c("NB","WR","WO"),
                    priority=NULL,censor=c("cox","km","nelson-aalen"),
                    margin="weibull",copula="gumbel",eps=NULL,conf.level=0.95,
                    fit_tau=NULL,cuts=NULL,inference=TRUE,
                    control=list(),deriv_step=1e-4,sieve_df=NULL) {
  if(is.null(method)) method <- c("ipcw","ctw")
  method <- tolower(as.character(method)); estimand <- toupper(estimand)
  legacy <- method %in% c("m-ipcw","ct")
  if(any(legacy)) { warning("Use method = 'ctw'; the legacy method name is deprecated.",call.=FALSE); method[legacy] <- "ctw" }
  method <- unique(method); estimand <- unique(estimand)
  if(!length(method) || any(!method %in% c("ipcw","ctw"))) stop("method must be ipcw or ctw.")
  if(!length(estimand) || any(!estimand %in% c("NB","WR","WO"))) stop("Unknown estimand.")
  censor <- match.arg(censor); margin <- unique(tolower(margin)); copula <- unique(tolower(copula))
  margin[margin %in% c("log-normal","lognormal-aft")] <- "lognormal"
  margin[margin %in% c("piecewise-exponential","piecewise-ph")] <- "piecewise"
  if("cox" %in% margin && "ctw" %in% method)
    warning("Event margin='cox' now denotes a jointly fitted semiparametric PH spline sieve; it is not a separate Cox/Breslow event fit. Prefer margin='semiparametric'.",call.=FALSE)
  margin[margin %in% c("cox","sieve","sieve-ph","semi-parametric")] <- "semiparametric"
  margin <- unique(margin)
  copula[copula %in% c("gumbel-hougaard","gumbel_hougaard")] <- "gumbel"
  copula <- unique(copula)
  tau <- sort(unique(as.numeric(tau)))
  if(!length(tau) || any(!is.finite(tau)|tau<=0)) stop("tau must contain positive finite times.")
  if(is.null(fit_tau)) fit_tau <- max(tau)
  if(length(fit_tau)!=1L || !is.finite(fit_tau) || fit_tau<max(tau)) stop("fit_tau must be at least max(tau).")
  if(!is.null(eps) && (length(eps)!=1L || !is.finite(eps) || eps<=0 || eps>=1)) stop("eps must be NULL or between zero and one.")
  if(!is.null(eps)) warning("Weight truncation changes the estimating equation if active; eps=NULL uses the manuscript estimator.",call.=FALSE)
  if(length(conf.level)!=1L || !is.finite(conf.level) || conf.level<=0 || conf.level>=1) stop("Invalid confidence level.")
  if(length(deriv_step)!=1L || !is.finite(deriv_step) || deriv_step<=0) stop("deriv_step must be positive.")
  if(!is.logical(inference) || length(inference)!=1L || is.na(inference)) stop("inference must be TRUE or FALSE.")
  pack <- .pack_data(formula,data,id,trt,endpoint,priority); Q <- length(pack$priority)
  if("ctw" %in% method && Q>1L) {
    if(!length(margin) || any(!margin %in% c("weibull","exponential","lognormal","piecewise","semiparametric"))) stop("Unsupported event margin.")
    if(!length(copula) || any(!copula %in% c("gumbel","clayton","frank","joe","plackett","independence"))) stop("Unsupported copula.")
    if(Q>2L && "plackett" %in% copula) stop("Plackett is bivariate; for Q>2 use an Archimedean copula or explicit independence.")
    if("piecewise" %in% margin && (is.null(cuts) || !length(cuts))) stop("Supply fixed piecewise hazard cut points in the original time units.")
    if("piecewise" %in% margin && (any(!is.finite(cuts)) || any(cuts<=0 | cuts>=fit_tau) || is.unsorted(cuts,strictly=TRUE))) stop("cuts must increase strictly between 0 and fit_tau.")
  }
  arms <- lapply(0:1,function(a).arm_data(pack,a,fit_tau))
  if(!is.null(sieve_df) && (length(sieve_df)!=1L || !is.numeric(sieve_df) ||
      !is.finite(sieve_df) || sieve_df<2 || sieve_df!=floor(sieve_df) || sieve_df>.Machine$integer.max))
    stop("sieve_df must be an integer of at least 2.")
  sieve_knots <- NULL
  if("ctw" %in% method && Q>1L && "semiparametric" %in% margin) {
    # Deterministic dimension increasing slowly with the smaller arm size.
    # Use the same equally spaced knots in both arms and at all tau.
    if(is.null(sieve_df)) sieve_df <- max(3L,1L+ceiling(min(vapply(arms,function(a)length(a$id),integer(1)))^(1/5)))
    sieve_df <- as.integer(sieve_df)
    sieve_knots <- seq(0,fit_tau,length.out=sieve_df)
  }

  cf <- lapply(arms,.fit_censor,method=censor,inference=inference)
  fits <- list(censor=cf,joint=list()); specifications <- list()
  if("ipcw" %in% method) specifications[["ipcw"]] <- list(method="ipcw",margin="none",copula="none",event=list(NULL,NULL))
  if("ctw" %in% method) {
    if(Q==1L) specifications[["ctw"]] <- list(method="ctw",margin="none",copula="none",event=list(NULL,NULL)) else {
      for(m in margin) for(c in copula) {
        key <- paste("ctw",m,c,sep="_")
        model_cuts <- switch(m,piecewise=cuts,semiparametric=sieve_knots[-c(1L,sieve_df)],numeric())
        ef <- lapply(arms,.fit_joint,margin=m,family=c,cuts=model_cuts,control=control,inference=inference)
        fits$joint[[key]] <- ef; specifications[[key]] <- list(method="ctw",margin=m,copula=c,event=ef)
      }
    }
  }
  rows <- comps <- detail <- list()
  for(tt in tau) {
    obs <- lapply(arms,.restrict,tau=tt)
    for(key in names(specifications)) {
      s <- specifications[[key]]
      o <- .fit_pairs(obs,cf,s$event,s$method,eps,inference,deriv_step)
      if (inference && length(s$event) && any(vapply(s$event,function(f)!is.null(f) && isTRUE(f$boundary),logical(1))))
        warning("The joint-model boundary flag applies to the intervals at tau=",tt,".",call.=FALSE)
      rows[[length(rows)+1L]] <- .rows_from_est(o,tt,s,estimand,conf.level)
      comps[[length(comps)+1L]] <- data.frame(tau=tt,method=s$method,margin=s$margin,copula=s$copula,
        component=pack$priority,pi_t=o$component[,1],pi_c=o$component[,2])
      detail[[paste(tt,key,sep="_")]] <- o
    }
  }
  tab <- .add_relative_se(do.call(rbind,rows)); rownames(tab) <- NULL
  comp <- do.call(rbind,comps); rownames(comp) <- NULL
  out <- list(call=match.call(),table=tab,components=comp,fits=fits,detail=detail,
    ids=lapply(arms,`[[`,"id"),covariate_transforms=lapply(arms,function(a)list(center=a$center,scale=a$scale)),
    spec=list(tau=tau,fit_tau=fit_tau,method=method,estimand=estimand,priority=pack$priority,censor=censor,
              margin=margin,copula=copula,cuts=cuts,sieve_df=sieve_df,sieve_knots=sieve_knots,
              eps=eps,conf.level=conf.level,inference=inference,
              n_control=length(arms[[1]]$id),n_treated=length(arms[[2]]$id)))
  class(out) <- "winIPCW"; out
}
.rows_from_est <- function(o,tau,s,estimand,conf.level) {
  p <- o$pi[1]; l <- o$pi[2]; nb <- p-l; V <- o$covariance
  critical <- stats::qnorm((1+conf.level)/2)
  do.call(rbind,lapply(estimand,function(e) {
    g <- switch(e,NB=c(1,-1),WR=if(p>0&&l>0)c(1/p,-1/l)else c(NA,NA),WO=if(abs(nb)<1)2*c(1,-1)/(1-nb^2)else c(NA,NA))
    est <- switch(e,NB=nb,WR=if(l>0)p/l else if(p>0)Inf else NA_real_,WO=if(abs(nb)<1)(1+nb)/(1-nb)else NA_real_)
    if(e=="WO" && abs(nb)>=1) warning("Win odds is undefined for the unprojected estimate; inspect positivity.",call.=FALSE)
    se <- if(anyNA(g)||anyNA(V)) NA_real_ else sqrt(max(0,drop(crossprod(g,V%*%g))))
    ci <- if(e=="NB") est+c(-1,1)*critical*se else if(is.finite(est)&&est>0)exp(log(est)+c(-1,1)*critical*se)else c(NA_real_,NA_real_)
    data.frame(tau=tau,method=s$method,copula=s$copula,margin=s$margin,estimand=e,
      estimate=est,se=se,lower=ci[1],upper=ci[2],pi_t=p,pi_c=l,pi_u=1-p-l,
      se_scale=if(e=="NB")"natural"else"log",stringsAsFactors=FALSE)
  }))
}
#' Extract and Summarize Restricted Win Statistics
#'
#' @description Extract numeric estimates, component probabilities, relative standard errors and relative efficiency, or display a compact formatted summary by restriction time.
#'
#' @param x A fitted winIPCW object or, for the summary print method, its summary.
#' @param object A fitted winIPCW object.
#' @param digits Number of decimal places in the formatted summary. Does not round the numeric result table.
#' @param ... Additional arguments to the data-frame print method for the print
#'   methods; otherwise unused.
#'
#' @details
#' For each CTW model and estimand, RSE is the estimated CTW standard error divided by the IPCW standard error at the same restriction time and on the same inference scale. RE is the estimated IPCW variance divided by the CTW variance, or 1/RSE squared. The percentage reduction in standard error is 100 times (1-RSE), and may be negative. IPCW is the reference. Ratios are unavailable for CTW-only fits, disabled inference or zero/nonfinite standard errors. The ratios are plug-in precision comparisons, not confidence intervals for an efficiency parameter. Standard errors use the natural scale for NB and log scale for WR and WO. Confidence intervals for WR and WO are back-transformed and displayed on the original scale.
#'
#' @return
#' \code{results()} and \code{tidy.winIPCW()} return a data frame with unrounded
#' numeric values, including restriction time, method, working event model,
#' estimand, estimate, standard error, confidence limits, win, loss and tie
#' probabilities, standard error scale, \code{rse}, \code{RE}, and
#' \code{se_reduction}.
#'
#' \code{component_results()} returns a data frame with restriction time,
#' method, margin, copula, component code, and probabilities \code{pi_t}
#' and \code{pi_c} for each component.
#'
#' \code{relative_efficiency()} returns matched IPCW and CTW standard errors,
#' RE, RSE, and percentage reduction in SE for each CTW model, horizon and
#' estimand. \code{relative_standard_error()} returns the same comparisons
#' without the RE column. With only one method fitted, these comparison tables
#' have zero rows.
#'
#' \code{summary()} returns an object of class \code{summary.winIPCW} with the
#' numeric results, efficiency comparisons, specification and display precision.
#' Its print method combines confidence limits in a single parenthesized column
#' and labels the model specification when needed. Print methods return the input
#' invisibly.
#'
#' @seealso \code{\link{winIPCW}}
#'
#' @examples
#' # Fit a fast IPCW-only example.
#' fit <- winIPCW(survival::Surv(time, status) ~ Z1 + Z2 + Z3,
#'   ctw_example(2), "id", "A", "event_type", tau = 6.77,
#'   method = "ipcw", priority = c(1, 2))
#' summary(fit)
#' results(fit)
#' component_results(fit)
#' # Comparative precision is available when both methods are fitted.
#' \dontrun{
#' fit_both <- winIPCW(
#'   survival::Surv(time, status) ~ Z1 + Z2 + Z3,
#'   ctw_example(2), "id", "A", "event_type", tau = 17.86,
#'   method = c("ipcw", "ctw"), priority = c(1, 2))
#' relative_standard_error(fit_both)
#' relative_efficiency(fit_both)
#' }
#'
#' @export
results <- function(x,...) UseMethod("results")
#' @method results winIPCW
#' @export
#' @rdname results
results.winIPCW <- function(x,...) x$table
#' @export tidy.winIPCW
#' @rdname results
tidy.winIPCW <- function(x,...) x$table
#' @export
#' @rdname results
component_results <- function(x) x$components
# All ratios use the same tau, estimand and SE scale. A zero or missing
# reference SE makes the ratio undefined, rather than infinite or misleading.
.add_relative_se <- function(t) {
  t$rse <- t$RE <- t$se_reduction <- rep(NA_real_,nrow(t))
  ip <- which(t$method=="ipcw" & is.finite(t$se) & t$se>0)
  ct <- which(t$method=="ctw")
  t$rse[ip] <- t$RE[ip] <- 1
  t$se_reduction[ip] <- 0
  if(!length(ct) || !length(ip)) return(t)
  keys <- function(d) paste(d$tau,d$estimand,d$se_scale,sep="|")
  ref <- ip[match(keys(t[ct,,drop=FALSE]),keys(t[ip,,drop=FALSE]))]
  ok <- !is.na(ref) & is.finite(t$se[ct]) & t$se[ct]>0
  i <- ct[ok]; j <- ref[ok]
  t$rse[i] <- t$se[i]/t$se[j]
  t$RE[i] <- (t$se[j]/t$se[i])^2
  t$se_reduction[i] <- 100*(1-t$rse[i])
  t
}
#' @export
#' @rdname results
relative_efficiency <- function(x) {
  t <- .add_relative_se(results(x)); i <- t[t$method=="ipcw",c("tau","estimand","se_scale","se")]
  c <- t[t$method=="ctw",c("tau","estimand","se_scale","margin","copula","se","rse","RE","se_reduction")]
  names(i)[4] <- "se_ipcw"; names(c)[6] <- "se_ctw"
  r <- merge(c,i,by=c("tau","estimand","se_scale"),sort=FALSE)
  r[,c("tau","estimand","margin","copula","se_ctw","se_ipcw","RE","rse","se_reduction","se_scale"),drop=FALSE]
}
#' @export
#' @rdname results
relative_standard_error <- function(x) {
  r <- relative_efficiency(x)
  r[,c("tau","estimand","margin","copula","se_ipcw","se_ctw","rse","se_reduction","se_scale"),drop=FALSE]
}
#' @method summary winIPCW
#' @export
#' @rdname results
summary.winIPCW <- function(object,digits=3,...) structure(list(table=.add_relative_se(results(object)),
  efficiency=relative_efficiency(object),spec=object$spec,digits=digits),class="summary.winIPCW")
#' @method print winIPCW
#' @export
#' @rdname results
print.winIPCW <- function(x,digits=3,...) {
  print(summary(x),digits=digits,...); invisible(x)
}
.margin_label <- function(x) {
  lab <- c(none="--",weibull="Weibull PH",exponential="Exponential PH",
    lognormal="Log-normal AFT",piecewise="Piecewise PH",semiparametric="Spline PH")
  ans <- unname(lab[x]); ans[is.na(ans)] <- x[is.na(ans)]; ans
}
.copula_label <- function(x) {
  lab <- c(none="--",gumbel="Gumbel",clayton="Clayton",frank="Frank",joe="Joe",
    plackett="Plackett",independence="Independence")
  ans <- unname(lab[x]); ans[is.na(ans)] <- x[is.na(ans)]; ans
}
.format_fixed <- function(x,digits) {
  ans <- rep("--",length(x)); j <- is.finite(x)
  # Avoid displaying negative zero in a rounded confidence bound.
  y <- round(x[j],digits); y[y==0] <- 0
  ans[j] <- formatC(y,format="f",digits=digits)
  ans[is.infinite(x) & x>0] <- "Inf"; ans[is.infinite(x) & x<0] <- "-Inf"; ans
}
#' @method print summary.winIPCW
#' @export
#' @rdname results
print.summary.winIPCW <- function(x,digits=if(is.null(x$digits)) 3 else x$digits,...) {
  if(length(digits)!=1L || !is.numeric(digits) || !is.finite(digits) || digits<0 || digits>10 || digits!=floor(digits))
    stop("digits must be an integer between 0 and 10.")
  s <- x$spec; t <- x$table
  ff <- function(y) .format_fixed(y,digits)
  ci_name <- paste0(format(100*s$conf.level,trim=TRUE,scientific=FALSE),"% CI")
  cat("\nRestricted win statistics\n")
  cat("-------------------------\n")
  if(!is.null(s$n_control) && !is.null(s$n_treated))
    cat("Participants: ",s$n_control," control, ",s$n_treated," treated\n",sep="")
  cat("Priority: ",paste(s$priority,collapse=" > "),"  |  Censoring: ",
      switch(s$censor,cox="Cox PH",km="Kaplan-Meier",`nelson-aalen`="Nelson-Aalen",s$censor),"\n",sep="")
  cat("Nuisance fitting horizon: ",format(s$fit_tau,trim=TRUE),"\n",sep="")
  models <- unique(t[t$method=="ctw",c("margin","copula"),drop=FALSE]); models <- models[models$margin!="none",,drop=FALSE]
  if(nrow(models)==1L) cat("CTW event model: ",.margin_label(models$margin)," / ",.copula_label(models$copula),"\n",sep="")
  if(!is.null(s$sieve_knots)) cat("Semiparametric PH sieve: ",s$sieve_df," log-hazard coefficients per margin (conditional-on-sieve inference)\n",sep="")
  for(tt in unique(t$tau)) {
    z <- t[t$tau==tt,,drop=FALSE]
    # Within each estimand, show IPCW then its CTW alternatives.
    z <- z[order(match(z$estimand,s$estimand),match(z$method,c("ipcw","ctw")),seq_len(nrow(z))),,drop=FALSE]
    ci <- rep("--",nrow(z)); ok <- !is.na(z$lower)&!is.na(z$upper)
    ci[ok] <- paste0("(",ff(z$lower[ok]),", ",ff(z$upper[ok]),")")
    v <- data.frame(Estimand=z$estimand,Method=toupper(z$method),stringsAsFactors=FALSE,check.names=FALSE)
    if(nrow(models)>1L) {
      v$Margin <- .margin_label(z$margin); v$Copula <- .copula_label(z$copula)
    }
    v$Estimate <- ff(z$estimate); v$SE <- ff(z$se); v[[ci_name]] <- ci
    if(all(c("ipcw","ctw") %in% unique(z$method))) { v$RSE <- ff(z$rse); v$RE <- ff(z$RE) }
    cat("\nRestriction time: ",format(tt,trim=TRUE,scientific=FALSE),"\n",sep="")
    args <- list(...)
    args[c("row.names","right","quote")] <- list(FALSE,TRUE,FALSE)
    do.call(print,c(list(v),args))
  }
  cat("\nSE: natural scale for NB; log scale for WR and WO. Intervals are pointwise.\n")
  if(all(c("ipcw","ctw") %in% unique(t$method)))
    cat("RSE = SE(CTW) / SE(IPCW); RE = 1 / RSE^2. IPCW is the reference.\n")
  if(!isTRUE(s$inference)) cat("Inference was not requested; SE and CI are unavailable.\n")
  if(!is.null(s$sieve_knots)) cat("Sieve SEs do not account for baseline approximation bias or selection of sieve dimension.\n")
  invisible(x)
}
#' Load a Simulated Semi-Competing Risks Example
#'
#' @description Load the fixed two- or three-component simulated trial used by
#'   the package examples and tutorial. No real patient data are included.
#' @param components Number of prioritized components, either 2 or 3.
#' @details Both examples contain 400 treated and 400 control participants and
#'   use the same data layout as \code{\link{windat}}. Component 1 is death;
#'   component 2 is first hospitalization; component 3, when requested, is a
#'   moderate nonfatal event. Each participant has exactly one follow-up row
#'   (endpoint code 0) and rows for observed first events. Nonfatal events are
#'   observed only before death and common follow-up ends. The fixed seed and
#'   data-generating parameters are documented in the source project under
#'   \code{validation/generate_example.py}.
#' @return A long-format data frame with columns \code{id}, \code{A},
#'   \code{Z1}, \code{Z2}, \code{Z3}, \code{event_type}, \code{time},
#'   and \code{status}. Times are in months.
#' @seealso \code{\link{windat}}, \code{\link{winIPCW}}
#' @examples
#' head(ctw_example(2))
#' table(ctw_example(3)$event_type)
#' @export
ctw_example <- function(components=2L) {
  if(length(components)!=1L || !components %in% 2:3) stop("components must be 2 or 3.")
  utils::read.csv(system.file("extdata",paste0("ctw_example_q",components,".csv"),package="winIPCW"))
}
