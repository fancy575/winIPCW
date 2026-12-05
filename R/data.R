# Observation scheme: endpoint 0 is the common follow-up time;
# priority[1] is death. Observed nonfatal events must precede death.
.pack_data <- function(formula,data,id,trt,endpoint,priority) {
  if (!inherits(formula,"formula")) stop("formula must be a survival formula.")
  if (!all(c(id,trt,endpoint) %in% names(data))) stop("Missing id, trt or endpoint column.")
  if (anyNA(data[c(id,trt,endpoint)])) stop("Missing participant identifiers, arms or endpoint types.")
  ep <- as.character(data[[endpoint]]); sid <- as.character(data[[id]])
  follow <- which(ep=="0")
  if (!length(follow) || anyDuplicated(sid[follow]) || !all(sid %in% sid[follow]))
    stop("Exactly one endpoint-0 follow-up row is required per participant.")
  mf <- stats::model.frame(formula,data=data,na.action=stats::na.fail)
  y <- stats::model.response(mf)
  if (!inherits(y,"Surv") || !identical(attr(y,"type"),"right") || ncol(y)!=2L)
    stop("Use a right-censored survival formula Surv(time,status) ~ covariates.")
  tt <- as.numeric(y[,1]); st <- as.numeric(y[,2]);
  if (any(!is.finite(tt) | tt<=0) || any(!st %in% c(0,1))) stop("Times must be positive and finite, status binary.")
  if(any(ep!="0" & st!=1)) stop("Nonzero endpoint rows must record observed first events (status=1). Use the common follow-up row for censoring.")
  ep_values <- unique(ep[ep!="0"])
  if (is.null(priority)) {
    if (anyNA(suppressWarnings(as.numeric(ep_values)))) stop("Specify priority explicitly for nonnumeric endpoint codes.")
    priority <- sort(as.numeric(ep_values))
  }
  priority <- as.character(priority); Q <- length(priority)
  if (!Q || anyDuplicated(priority) || "0" %in% priority) stop("priority must contain distinct nonzero codes, death first.")
  if(length(setdiff(ep_values,priority))) warning("Event components outside priority are ignored; priority[1] must be death.",call.=FALSE)
  arm <- as.character(data[[trt]][follow]); group <- match(sid,sid[follow])
  if (!all(arm %in% c("0","1")) || any(as.character(data[[trt]]) != arm[group]))
    stop("Treatment must be consistently coded 0 or 1 within participant.")
  if (any(table(factor(arm,levels=c("0","1")))<2L)) stop("At least two participants per arm are required.")
  Zall <- stats::model.matrix(stats::delete.response(stats::terms(mf)),mf)
  Zall <- Zall[,colnames(Zall)!="(Intercept)",drop=FALSE]
  Z <- Zall[follow,,drop=FALSE]
  if (ncol(Z) && any(Zall != Z[group,,drop=FALSE])) stop("Baseline covariates must be constant within participant.")
  if (any(!is.finite(Z))) stop("Covariates must be finite.")
  n <- length(follow); Cobs <- tt[follow]; Tobs <- matrix(Inf,n,Q,dimnames=list(NULL,priority))
  for (q in seq_len(Q)) {
    j <- which(ep==priority[q] & st==1)
    if (anyDuplicated(group[j])) stop("Repeated observed events in component ",priority[q],". Supply first-event records only.")
    if (any(tt[j]>Cobs[group[j]])) stop("Event after common follow-up: reconcile observation times before analysis.")
    Tobs[group[j],q] <- tt[j]
  }
  X <- pmin(Cobs,Tobs[,1]); death <- is.finite(Tobs[,1]);
  if(any(vapply(seq_len(Q),function(q)anyDuplicated(Tobs[is.finite(Tobs[,q]),q])>0L,logical(1))))
    warning("Exact event-time ties detected; strict inequalities are used and the continuous-time theory does not cover non-negligible ties.",call.=FALSE)
  if (Q>1L && any(Tobs[,-1,drop=FALSE] >= Tobs[,1] & is.finite(Tobs[,-1,drop=FALSE])))
    stop("Nonfatal events at or after death are not valid under the semi-competing risks observation scheme.")
  list(id=sid[follow],arm=as.integer(arm),X=X,death=death,Tobs=Tobs,Z=Z,priority=priority)
}
.arm_data <- function(pack, a, fit_tau) {
  i <- which(pack$arm==a); z <- pack$Z[i,,drop=FALSE]
  center <- if(ncol(z)) colMeans(z) else numeric()
  scale <- if(ncol(z)) apply(z,2,stats::sd) else numeric()
  if (any(!is.finite(scale)|scale<=0)) stop("Constant covariate within arm ",a,"; remove it from the formula.")
  if(ncol(z)) z <- sweep(sweep(z,2,center,"-"),2,scale,"/")
  if(ncol(z) && qr(z)$rank<ncol(z)) stop("Linearly dependent covariates within arm ",a,".")
  list(id=pack$id[i], Z=z, center=center, scale=scale,
       X=pack$X[i], death=pack$death[i], Tobs=pack$Tobs[i,,drop=FALSE], fit_tau=fit_tau)
}
.restrict <- function(a,tau) {
  n <- length(a$X); Q <- ncol(a$Tobs)
  X <- pmin(a$X,tau)
  Y <- pmin(a$Tobs, X); dim(Y) <- c(n,Q)
  d <- 1L*(a$Tobs<=X & is.finite(a$Tobs))
  list(Y=Y,d=d,u=X,Z=a$Z,n=n,Q=Q,tau=tau)
}
