# Parametric and semiparametric sieve PH margins, on time / fit_tau.
# All final margin parameters are fitted jointly; univariate fits initialize only.
.margin_size <- function(family,p,cuts) switch(family,weibull=2L+p,exponential=1L+p,lognormal=2L+p,piecewise=length(cuts)+1L+p,
    semiparametric=length(cuts)+2L+p)
# Linear spline for the log baseline hazard on [0,1]. Positive hazard,
# exact integrated hazard on each interval, including at both endpoints.
.sieve_eval <- function(t, knots, log_hazard) {
  if (any(!is.finite(t) | t<0 | t>1+1e-12) ||
      length(knots)<2L || length(log_hazard)!=length(knots) ||
      any(!is.finite(c(knots,log_hazard))) ||
      knots[1L]!=0 || tail(knots,1L)!=1 || any(diff(knots)<=0))
    stop("Invalid log-hazard spline evaluation times, knots or coefficients.")
  t <- pmin(t,1); n <- length(t); K <- length(knots)
  width <- diff(knots); h <- numeric(n)
  interval <- findInterval(t,knots,rightmost.closed=TRUE,all.inside=TRUE)
  w <- (t-knots[interval])/width[interval]
  loghaz <- (1-w)*log_hazard[interval]+w*log_hazard[interval+1L]
  for(j in seq_len(K-1L)) {
    u <- pmin(pmax((t-knots[j])/width[j],0),1)
    z <- u*(log_hazard[j+1L]-log_hazard[j])
    small <- abs(z)<1e-5; v <- numeric(n)
    v[small] <- 1+z[small]/2+z[small]^2/6+z[small]^3/24
    v[!small] <- expm1(z[!small])/z[!small]
    h <- h+width[j]*u*exp(log_hazard[j])*v
  }
  list(h=h,loghaz=loghaz)
}
.margin_eval_R <- function(par,t,Z,family,cuts,time_scale) {
  n <- nrow(Z); p <- ncol(Z); t <- rep_len(t,n)/time_scale
  if (any(t<=0 | !is.finite(t))) stop("Invalid time for event-margin evaluation.")
  k <- length(par)-p
  eta <- if(p) drop(Z%*%par[k+seq_len(p)]) else rep(0,n)
  if (family %in% c("weibull","exponential")) {
    rho <- if(family=="weibull") exp(par[2]) else 1
    lh <- par[1]+rho*log(t)+eta
    h <- exp(lh); lf <- log(rho)+lh-log(t)-h-log(time_scale)
  } else if (family=="lognormal") {
    sd <- exp(par[2]); z <- (log(t)-par[1]-eta)/sd
    h <- -stats::pnorm(z,lower.tail=FALSE,log.p=TRUE)
    # Preserve positive log cumulative hazard in the extreme left tail.
    h[h==0] <- .Machine$double.xmin
    lf <- stats::dnorm(z,log=TRUE)-log(sd)-log(t)-log(time_scale)
  } else if (family=="piecewise") {
    b <- c(0,cuts/time_scale,Inf); lam <- exp(par[seq_len(k)])
    e <- vapply(seq_len(k),function(j) pmax(pmin(t,b[j+1L])-b[j],0),numeric(n))
    e <- matrix(e,n,k); h <- drop(e%*%lam)*exp(eta)
    interval <- 1L+vapply(t,function(x) sum(x>cuts/time_scale),integer(1))
    lf <- log(lam[interval])+eta-h-log(time_scale)
  } else if (family=="semiparametric") {
    baseline <- .sieve_eval(t,c(0,cuts/time_scale,1),par[seq_len(k)])
    h <- baseline$h*exp(eta)
    lf <- baseline$loghaz+eta-h-log(time_scale)
  } else stop("Unknown margin family.")
  list(h=h,lf=lf)
}
.margin_bounds <- function(family,p,cuts) {
  k <- .margin_size(family,0L,cuts)
  lo <- switch(family,weibull=c(-16,-3),exponential=-16,lognormal=c(-15,-4),piecewise=rep(-16,k),semiparametric=rep(-16,k))
  hi <- switch(family,weibull=c(12,3),exponential=12,lognormal=c(15,4),piecewise=rep(12,k),semiparametric=rep(12,k))
  list(lo=c(lo,rep(-12,p)),hi=c(hi,rep(12,p)))
}
.margin_start <- function(Y,d,Z,family,cuts,scale) {
  p <- ncol(Z); t <- Y/scale; rate <- (sum(d)+0.5)/(sum(t)+0.5)
  b <- switch(family,weibull=c(log(rate),0),exponential=log(rate),
    lognormal=c(stats::median(log(t)),0),piecewise=rep(log(rate),length(cuts)+1L),
    semiparametric=rep(log(rate),length(cuts)+2L))
  start <- c(b,rep(0,p)); bounds <- .margin_bounds(family,p,cuts)
  obj <- function(x) {
    m <- .margin_eval(x,Y,Z,family,cuts,scale)
    v <- ifelse(d==1,m$lf,-m$h)
    if(any(!is.finite(v))) return(1e50)
    -sum(v)
  }
  start <- pmin(pmax(start,bounds$lo+1e-4),bounds$hi-1e-4)
  o <- try(stats::optim(start,obj,method="L-BFGS-B",lower=bounds$lo,upper=bounds$hi,control=list(maxit=250)),silent=TRUE)
  if (inherits(o,"try-error") || !is.finite(o$value)) start else o$par
}
.theta_value <- function(eta,family) switch(family,independence=NA_real_,gumbel=1+exp(eta),joe=1+exp(eta),clayton=exp(eta),frank=exp(eta),plackett=exp(eta))
.event_h <- function(fit,q,t,Z) .margin_eval(fit$par[fit$index[[q]]],t,Z,fit$margin,fit$cuts,fit$time_scale)$h
.event_loglik_R <- function(par,obs,fit) {
  n <- obs$n; Q <- obs$Q
  h <- lf <- matrix(0,n,Q)
  for(q in seq_len(Q)) {
    m <- .margin_eval(par[fit$index[[q]]],obs$Y[,q],obs$Z,fit$margin,fit$cuts,fit$time_scale)
    h[,q] <- m$h; lf[,q] <- m$lf
  }
  theta <- if(fit$family=="independence") NA_real_ else .theta_value(tail(par,1),fit$family)
  .log_copula(h,obs$d,fit$family,theta)+rowSums(ifelse(obs$d==1,lf,0))
}
.num_gradient <- function(f,x,step=1e-4) {
  # Output has rows indexed by the elements of f(x), columns by parameters.
  v <- f(x); ans <- matrix(NA_real_,length(v),length(x))
  for(j in seq_along(x)) {
    s <- step*max(1,abs(x[j])); a <- b <- x; a[j] <- a[j]+s; b[j] <- b[j]-s
    ans[,j] <- (f(a)-f(b))/(2*s)
  }
  if(any(!is.finite(ans))) stop("Nonfinite numerical derivative; inspect nuisance model fit.")
  ans
}
.invert_info <- function(I,what) {
  I <- (I+t(I))/2
  if (any(!is.finite(I))) stop(what,": nonfinite information.")
  e <- eigen(I,symmetric=TRUE,only.values=TRUE)$values
  if(min(e)<=max(e)*1e-9 || min(e)<=0) stop(what,": information is singular or not positive definite. Use a simpler model or more informative data; no variance is reported.")
  solve(I)
}
.fit_joint <- function(a,margin,family,cuts,control,inference=TRUE) {
  obs <- .restrict(a,a$fit_tau); Q <- obs$Q; p <- ncol(obs$Z); n <- obs$n
  if (family=="plackett" && Q!=2L) stop("Plackett is bivariate; use Gumbel, Clayton, Frank or Joe for longer hierarchies.")
  if (any(colSums(obs$d)==0L)) stop("Each joint-model component needs observed events within the fitting horizon.")
  k <- .margin_size(margin,p,cuts); index <- lapply(seq_len(Q),function(q) (q-1L)*k+seq_len(k))
  fit <- list(index=index,margin=margin,family=family,cuts=cuts,time_scale=a$fit_tau)
  if(margin=="semiparametric") {
    fit$sieve_df <- length(cuts)+2L
    fit$baseline_knots <- c(0,cuts,a$fit_tau)
    if(any(colSums(obs$d)<fit$sieve_df+p))
      warning("Few observed events relative to the spline coefficients and covariates; consider a smaller sieve_df.",call.=FALSE)
  }
  b <- .margin_bounds(margin,p,cuts)
  start <- unlist(lapply(seq_len(Q),function(q) .margin_start(obs$Y[,q],obs$d[,q],obs$Z,margin,cuts,a$fit_tau)),use.names=FALSE)
  lo <- rep(b$lo,Q); hi <- rep(b$hi,Q)
  if(family!="independence") {
    lo <- c(lo,if(family=="plackett") log(.025) else log(.005)); hi <- c(hi,log(if(family %in% c("frank","plackett")) 40 else 15))
  }
  obj <- function(x) {
    ll <- tryCatch(.event_loglik(x,obs,fit),error=function(e) rep(NA_real_,n))
    if(any(!is.finite(ll))) return(1e50)
    -sum(ll)
  }
  starts <- if(family=="independence") list(start) else lapply(switch(family,gumbel=c(.25,1),joe=c(.25,1),clayton=c(.5,2),frank=c(1,4),plackett=c(1.5,4)),function(v)c(start,log(v)))
  ctrl <- utils::modifyList(list(maxit=500,factr=1e7,pgtol=1e-5,ndeps=rep(1e-4,length(lo))),control)
  opts <- lapply(starts,function(s) try(stats::optim(s,obj,method="L-BFGS-B",lower=lo,upper=hi,control=ctrl),silent=TRUE))
  ok <- vapply(opts,function(o)!inherits(o,"try-error") && o$convergence==0L && is.finite(o$value) && o$value<1e49,logical(1))
  if(!any(ok)) stop("Joint likelihood optimization failed for ",margin," / ",family,". No independence fallback is used.")
  opts <- opts[ok]; o <- opts[[which.min(vapply(opts,function(o)o$value,numeric(1)))]]
  fit$par <- o$par; fit$theta <- if(family=="independence") NA_real_ else .theta_value(tail(o$par,1),family)
  fit$logLik <- -o$value; fit$convergence <- o$convergence; fit$boundary <- any(o$par-lo<1e-4 | hi-o$par<1e-4)
  if(fit$boundary) warning("Joint fit at an optimization boundary; regular Wald inference may be unreliable. Inspect fit$fits.",call.=FALSE)
  if(inference) {
    score <- if (.native_enabled()) .Call(C_ctw_event_score, o$par, obs, fit, 1e-4) else
      .num_gradient(function(x).event_loglik(x,obs,fit),o$par)
    I <- stats::optimHess(o$par,obj,control=list(ndeps=rep(1e-4,length(o$par))))/n
    fit$information <- I; fit$score <- score; fit$score_mean <- colMeans(score)
    fit$IF <- sweep(score,2,colMeans(score),"-")%*%.invert_info(I,"Joint event model")
  }
  fit
}
.tie_weight <- function(fit,q,t,u,tau,Z,event) {
  n <- length(u); ans <- rep(1,n)
  j <- which(u<tau)
  if(!length(j)) return(ans)
  z <- Z[j,,drop=FALSE]; t <- rep_len(t,n)[j]
  den <- num <- matrix(0,length(j),q)
  for(r in seq_len(q-1L)) {
    den[,r] <- .event_h(fit,r,u[j],z); num[,r] <- .event_h(fit,r,tau,z)
  }
  den[,q] <- num[,q] <- .event_h(fit,q,t,z)
  d <- matrix(0,length(j),q); d[,q] <- as.integer(event)
  theta <- if(fit$family=="independence") NA_real_ else .theta_value(tail(fit$par,1),fit$family)
  lw <- .log_copula(num,d,fit$family,theta)-.log_copula(den,d,fit$family,theta)
  if(any(!is.finite(lw)) || any(lw>1e-7)) stop("Invalid conditional tie probability in joint model.")
  ans[j] <- exp(pmin(lw,0)); ans
}
