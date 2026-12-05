# Log-scale mixed copula partials for the observed-data likelihood.
# h = -log(S), d = indicator of differentiation with respect to each S.
# A single Q-dimensional copula is fitted; prefix evaluation gives its marginal.
.log1mexp <- function(x) { # x <= 0
  ans <- x
  k <- x < -log(2)
  ans[k] <- log1p(-exp(x[k]))
  ans[!k] <- log(-expm1(x[!k]))
  ans
}
.logsum <- function(x) {
  x <- as.matrix(x)
  m <- apply(x, 1L, max)
  ans <- m
  ok <- is.finite(m)
  ans[ok] <- m[ok] + log(rowSums(exp(x[ok,,drop=FALSE] - m[ok])))
  ans
}
.gumbel_coef <- function(m, a) {
  c <- 1
  if (m == 0L) return(c)
  for (j in seq_len(m)) {
    k <- 0:(j-1L)
    z <- numeric(j+1L)
    z[seq_len(j)] <- z[seq_len(j)] + (j-1L-k*a)*c
    z[seq_len(j)+1L] <- z[seq_len(j)+1L] + a*c
    c <- z
  }
  c
}
.eulerian <- function(r) {
  a <- 1
  if (r < 2L) return(a)
  for (j in 2:r) {
    z <- numeric(j)
    for (k in 0:(j-1L)) {
      if (k < length(a)) z[k+1L] <- z[k+1L] + (k+1)*a[k+1L]
      if (k > 0) z[k+1L] <- z[k+1L] + (j-k)*a[k]
    }
    a <- z
  }
  a
}
.stirling <- function(m) {
  a <- 1
  if (m == 0L) return(a)
  for (j in seq_len(m)) {
    z <- numeric(j+1L)
    z[seq_len(j)] <- (0:(j-1L))*a
    z[seq_len(j)+1L] <- z[seq_len(j)+1L] + a
    a <- z
  }
  a
}
.log_copula_R <- function(h, d, family, theta) {
  h <- as.matrix(h); d <- as.matrix(d)
  n <- nrow(h); Q <- ncol(h)
  if (!identical(dim(h),dim(d))) stop("Copula argument dimensions differ.")
  if (any(!is.finite(h)) || any(h <= 0)) stop("Survival arguments must be interior for likelihood evaluation.")
  if (family == "independence" || Q == 1L) return(-rowSums(h*(1-d)))
  m <- rowSums(d)
  if (family == "plackett") {
    if (Q != 2L) stop("Plackett is implemented only for Q=2.")
    u <- exp(-h[,1]); v <- exp(-h[,2]); p <- theta; k <- p-1
    B <- 1+k*(u+v); D <- B*B-4*p*k*u*v; root <- sqrt(D)
    lc <- log(2*p)-h[,1]-h[,2]-log(B+root)
    # Rationalize the first partial to avoid cancellation for rare events.
    partial <- function(other, ho, z) {
      out <- log((1-z/root)/2)
      j <- z>=0
      out[j] <- log(2*p)-ho[j]+.log1mexp(-ho[j])-log(root[j])-log(root[j]+z[j])
      out
    }
    a <- partial(v,h[,2],B-2*p*v)
    b <- partial(u,h[,1],B-2*p*u)
    den <- log(p)+log1p(k*(u+v-2*u*v))-1.5*log(D)
    lc[d[,1]==1 & d[,2]==0] <- a[d[,1]==1 & d[,2]==0]
    lc[d[,1]==0 & d[,2]==1] <- b[d[,1]==0 & d[,2]==1]
    lc[m==2] <- den[m==2]
    return(lc)
  }
  if (family == "gumbel") {
    a <- 1/theta; lb <- .logsum(theta*log(h)); b <- exp(a*lb)
    lp <- log(theta)+(theta-1)*log(h)+h
    logpsi <- -b
    for (j in unique(m[m>0])) {
      idx <- which(m==j); k <- 0:j; cc <- .gumbel_coef(j,a); ok <- cc>0
      logpsi[idx] <- -b[idx]+.logsum(outer(lb[idx],k[ok]*a-j)+matrix(log(cc[ok]),length(idx),sum(ok),byrow=TRUE))
    }
  } else if (family == "clayton") {
    lsum <- .logsum(theta*h); lb <- lsum+log1p(-(Q-1)*exp(-lsum))
    a <- 1/theta; lp <- log(theta)+(theta+1)*h
    logpsi <- -(a+m)*lb+lgamma(a+m)-lgamma(a)
  } else if (family == "frank") {
    # Positive-dependence Frank generator, valid in all dimensions.
    x <- exp(-h); lA <- .log1mexp(-theta); lv <- .log1mexp(-theta*x)
    tiny <- log(theta)-h < -35
    lv[tiny] <- (log(theta)-h)[tiny]
    lz <- rowSums(lv)-(Q-1)*lA
    l1z <- .log1mexp(lz)
    logpsi <- log(-l1z)-log(theta)
    jsmall <- lz < -35; logpsi[jsmall] <- lz[jsmall]-log(theta)
    lp <- log(theta)-theta*x-lv
    for (j in unique(m[m>0])) {
      idx <- which(m==j); cc <- .eulerian(j-1L); k <- seq_along(cc)-1L
      logpsi[idx] <- lz[idx]+.logsum(outer(lz[idx],k)+matrix(log(cc),length(idx),length(cc),byrow=TRUE))-j*l1z[idx]-log(theta)
    }
  } else if (family == "joe") {
    a <- 1/theta; lx <- .log1mexp(-h)
    lv <- .log1mexp(theta*lx)
    # For extremely small survival x, 1-(1-x)^theta ~ theta*x.
    tiny <- h>35; lv[tiny] <- (log(theta)-h)[tiny]
    lz <- rowSums(lv); l1z <- .log1mexp(lz)
    logpsi <- .log1mexp(a*l1z)
    jsmall <- lz < -35; logpsi[jsmall] <- log(a)+lz[jsmall]
    lp <- log(theta)+(theta-1)*lx-lv
    for (j in unique(m[m>0])) {
      idx <- which(m==j); k <- seq_len(j); cc <- .stirling(j)[-1L]
      prodcoef <- vapply(k,function(kk) log(a)+if(kk==1L) 0 else sum(log(seq_len(kk-1L)-a)),numeric(1))
      ok <- cc>0 & is.finite(prodcoef)
      logpsi[idx] <- .logsum(outer(lz[idx],k[ok])+outer(l1z[idx],a-k[ok])+matrix(log(cc[ok])+prodcoef[ok],length(idx),sum(ok),byrow=TRUE))
    }
  } else stop("Unsupported copula: ", family)
  logpsi + rowSums(ifelse(d==1,lp,0))
}
