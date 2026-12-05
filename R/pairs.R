# Equations (4), (7), (8), (10): factorization by observed resolving event
# time. At each time, every eligible winner is paired with every eligible
# loser. Row and column means are exact without allocating all pair matrices.
.pair_groups <- function(obs, method) {
  groups <- list(); Q <- obs[[1]]$Q
  for(q in seq_len(Q)) {
    eligible <- lapply(obs,function(o) {
      if(q==1L) return(rep(TRUE,o$n))
      g <- rowSums(o$d[,seq_len(q-1L),drop=FALSE])==0L
      if(method=="ipcw") g <- g & o$u>=o$tau
      g
    })
    for(coord in 1:2) {
      # Arm list is control, treatment; column 1 = treatment win.
      wa <- if(coord==1L) 2L else 1L; la <- 3L-wa
      w <- obs[[wa]]; l <- obs[[la]]
      losing <- which(eligible[[la]] & l$d[,q]==1L & l$Y[,q]<l$tau)
      for(t in sort(unique(l$Y[losing,q]))) {
        iw <- which(eligible[[wa]] & w$Y[,q]>t)
        il <- losing[l$Y[losing,q]==t]
        if(length(iw) && length(il)) groups[[length(groups)+1L]] <- list(q=q,t=t,wa=wa,la=la,iw=iw,il=il,coord=coord,
          time=if(q>1L && method=="ipcw") w$tau else t)
      }
    }
  }
  groups
}
.prepare_groups <- function(groups, censor, eps) {
  # Cache weights and factor index sets, reused in the event-model derivatives.
  lapply(groups,function(g) {
    g$cw <- .censor_weight(censor[[g$wa]],g$time,eps)
    g$cl <- .censor_weight(censor[[g$la]],g$time,eps)
    g
  })
}
.group_factor <- function(o,fit,g,idx,cw,event,method) {
  v <- cw$w[idx]
  if(method=="ctw" && g$q>1L)
    v <- v*.tie_weight(fit,g$q,g$t,o$u[idx],o$tau,o$Z[idx,,drop=FALSE],event)
  v
}
.pair_eval <- function(obs,censor,event,method,groups,projections=TRUE,censor_grad=FALSE) {
  Q <- obs[[1]]$Q; n <- vapply(obs,`[[`,integer(1),"n")
  comp <- matrix(0,Q,2L)
  pr <- lapply(n,function(nn)matrix(0,nn,2L))
  cg <- lapply(censor,.new_censor_grad)
  for(g in groups) {
    wa <- g$wa; la <- g$la; k <- g$coord
    vw <- .group_factor(obs[[wa]],event[[wa]],g,g$iw,g$cw,FALSE,method)
    vl <- .group_factor(obs[[la]],event[[la]],g,g$il,g$cl,TRUE,method)
    mw <- sum(vw)/n[wa]; ml <- sum(vl)/n[la]
    comp[g$q,k] <- comp[g$q,k]+mw*ml
    if(projections) {
      pr[[wa]][g$iw,k] <- pr[[wa]][g$iw,k]+vw*ml
      pr[[la]][g$il,k] <- pr[[la]][g$il,k]+vl*mw
    }
    if(censor_grad) {
      fw <- numeric(n[wa]); fl <- numeric(n[la]); fw[g$iw] <- vw; fl[g$il] <- vl
      cg[[wa]] <- .add_censor_grad(cg[[wa]],censor[[wa]],g$cw,fw,ml,k)
      cg[[la]] <- .add_censor_grad(cg[[la]],censor[[la]],g$cl,fl,mw,k)
    }
  }
  pi <- colSums(comp)
  xi <- lapply(pr,function(x)sweep(x,2,pi,"-"))
  list(pi=pi,component=comp,xi=xi,censor_grad=cg)
}
.fit_pairs_R <- function(obs,censor,event,method,eps,inference,deriv_step) {
  groups <- .prepare_groups(.pair_groups(obs,method),censor,eps)
  out <- .pair_eval(obs,censor,event,method,groups,TRUE,inference)
  V <- matrix(NA_real_,2L,2L); psi <- NULL
  if(inference) {
    psi <- out$xi; rG <- rE <- lapply(obs,function(o)matrix(0,o$n,2L))
    for(a in 1:2) {
      rG[[a]] <- .censor_correction(censor[[a]],out$censor_grad[[a]])
      if(method=="ctw" && obs[[a]]$Q>1L) {
        # Differentiate the full two-sample pair mean, not the row involving
        # the participant whose nuisance influence function is being applied.
        grad <- .num_gradient(function(p) {
          f <- event; f[[a]]$par <- p
          .pair_eval(obs,censor,f,method,groups,FALSE,FALSE)$pi
        },event[[a]]$par,deriv_step)
        rE[[a]] <- event[[a]]$IF%*%t(grad)
      }
      psi[[a]] <- psi[[a]]+rG[[a]]+rE[[a]]
    }
    V <- Reduce(`+`,lapply(psi,function(x)crossprod(x)/nrow(x)^2))
    out$correction <- list(censor=rG,event=rE)
  }
  out$covariance <- V; out$influence <- psi; out
}
