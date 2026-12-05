# Left-limit censoring survival and its participant-level influence function.
# Death and administrative termination are not censoring events.
.fit_censor <- function(a, method, inference=TRUE) {
  n <- length(a$X); Z <- a$Z; p <- ncol(Z)
  X <- pmin(a$X,a$fit_tau)
  d <- as.integer(!a$death & a$X<a$fit_tau)
  grid <- sort(unique(X[d==1L])); k <- length(grid)
  if (!any(X>=a$fit_tau)) stop("No observed follow-up through fit_tau in one arm; censoring support is inadequate.")
  beta <- if(method=="cox") rep(0,p) else numeric()
  if(method=="cox" && p && k) {
    f <- survival::coxph(survival::Surv(X,d)~Z,ties="breslow",singular.ok=FALSE,
                         control=survival::coxph.control(iter.max=100))
    beta <- as.numeric(stats::coef(f))
    if(length(beta)!=p || any(!is.finite(beta))) stop("Cox censoring fit failed.")
  }
  risk <- if(length(beta)) exp(drop(Z%*%beta)) else rep(1,n)
  if(any(!is.finite(risk))) stop("Nonfinite fitted censoring hazard.")
  if(!k) return(list(method=method,grid=grid,H=0,risk=risk,beta=beta,Z=Z,
    betaIF=matrix(0,n,length(beta)),jumpIF=matrix(0,n,0L),n=n))
  if (.native_enabled()) {
    # The reverse risk-set sweep, martingale increments and score/information
    # accumulation run in C++. Matrix solves and products use R's BLAS/LAPACK.
    zz <- if(length(beta)) Z else matrix(0,n,0L)
    v <- .Call(C_ctw_censor_fit,X,d,grid,risk,zz,method=="km",inference)
    betaIF <- matrix(0,n,length(beta))
    jumpIF <- if(inference) v$jumpIF else NULL
    if(length(beta) && inference) {
      betaIF <- sweep(v$U,2,colMeans(v$U),"-")%*%.invert_info(v$information,"Cox censoring model")
      jumpIF <- jumpIF-sweep(betaIF%*%v$meanZ,2,v$jump,"*")
    }
    return(list(method=method,grid=grid,H=v$H,risk=risk,beta=beta,Z=Z,
      betaIF=betaIF,jumpIF=jumpIF,n=n))
  }
  Y <- outer(X,grid,`>=`); N <- outer(X,grid,`==`)*d
  S0 <- colSums(Y*risk); dn <- colSums(N); jump <- dn/S0
  M <- N-sweep(Y*risk,2,jump,"*")
  if(method=="km") {
    if(any(jump>=1)) stop("Kaplan-Meier censoring survival reaches zero.")
    H <- c(0,cumsum(-log1p(-jump)))
    jumpIF <- if(inference) sweep(M,2,n/(S0*(1-jump)),"*") else NULL
    betaIF <- matrix(0,n,0L)
  } else {
    H <- c(0,cumsum(jump)); betaIF <- matrix(0,n,length(beta))
    jumpIF <- if(inference) sweep(M,2,n/S0,"*") else NULL
    if(length(beta) && inference) {
      meanZ <- sweep(crossprod(Z,Y*risk),2,S0,"/") # p x k
      U <- Z*rowSums(M)-M%*%t(meanZ)
      I <- matrix(0,p,p)
      for(j in seq_len(k)) {
        centered <- sweep(Z,2,meanZ[,j],"-")
        I <- I + crossprod(centered,centered*(Y[,j]*risk))*jump[j]/n
      }
      betaIF <- sweep(U,2,colMeans(U),"-")%*%.invert_info(I,"Cox censoring model")
      jumpIF <- jumpIF-sweep(betaIF%*%meanZ,2,jump,"*")
    }
  }
  list(method=method,grid=grid,H=H,risk=risk,beta=beta,Z=Z,betaIF=betaIF,jumpIF=jumpIF,n=n)
}
.censor_index <- function(f,t) {
  findInterval(t,f$grid)-as.integer(t %in% f$grid)
}
.censor_weight <- function(f,t,eps=NULL) {
  idx <- .censor_index(f,t); H <- f$H[idx+1L]
  logw <- H*f$risk
  limit <- if(is.null(eps)) Inf else -log(eps)
  active <- logw<limit | is.infinite(limit)
  w <- exp(pmin(logw,limit))
  if(any(!is.finite(w))) stop("Censoring weights are not finite. Check positivity.")
  list(w=w,idx=idx,H=H,active=active)
}
# Derivatives of the pair mean w.r.t. cumulative censoring hazard at each
# evaluation time and the Cox coefficient. Stored by arm and outcome coordinate.
.new_censor_grad <- function(f) list(H=matrix(0,length(f$grid)+1L,2L),beta=matrix(0,length(f$beta),2L))
.add_censor_grad <- function(g,f,w,v,other,coord) {
  z <- v*w$active*f$risk*other/f$n
  g$H[w$idx+1L,coord] <- g$H[w$idx+1L,coord]+sum(z)
  if(length(f$beta)) g$beta[,coord] <- g$beta[,coord]+w$H*drop(crossprod(f$Z,z))
  g
}
.censor_correction <- function(f,g) {
  ans <- matrix(0,f$n,2L)
  if(length(f$grid)) {
    # A jump at grid[k] affects only evaluations strictly after grid[k].
    gh <- apply(g$H[-1L,,drop=FALSE],2,function(x)rev(cumsum(rev(x))))
    ans <- ans + f$jumpIF%*%matrix(gh,length(f$grid),2L)
  }
  if(length(f$beta)) ans <- ans+f$betaIF%*%g$beta
  ans
}
