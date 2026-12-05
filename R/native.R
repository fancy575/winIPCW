# The C++ backend is the default. Use options(winIPCW.backend = "R") only
# for validation/debugging; the reference path is the version 0.1.2 code.
.native_enabled <- function() {
  b <- getOption("winIPCW.backend", "cpp")
  if (!identical(b,"cpp") && !identical(b,"R")) stop("winIPCW.backend must be 'cpp' or 'R'.")
  identical(b,"cpp")
}
.margin_eval <- function(par,t,Z,family,cuts,time_scale) {
  if(!.native_enabled()) return(.margin_eval_R(par,t,Z,family,cuts,time_scale))
  .Call(C_ctw_margin,par,t,Z,family,cuts,time_scale)
}
.log_copula <- function(h,d,family,theta) {
  if(!.native_enabled()) return(.log_copula_R(h,d,family,theta))
  .Call(C_ctw_log_copula,as.matrix(h),as.matrix(d),family,theta)
}
.event_loglik <- function(par,obs,fit) {
  if(!.native_enabled()) return(.event_loglik_R(par,obs,fit))
  .Call(C_ctw_event_loglik,par,obs,fit)
}
.fit_pairs <- function(obs,censor,event,method,eps,inference,deriv_step) {
  if(!.native_enabled()) return(.fit_pairs_R(obs,censor,event,method,eps,inference,deriv_step))
  # Factorized pair evaluation, participant projections and all pair-mean
  # derivatives in one call. No dense n1-by-n0 pair matrix is constructed.
  out <- .Call(C_ctw_pairs,obs,censor,event,method,if(is.null(eps)) 0 else eps,inference,deriv_step)
  V <- matrix(NA_real_,2L,2L); psi <- NULL
  if(inference) {
    psi <- out$xi; rG <- rE <- lapply(obs,function(o)matrix(0,o$n,2L))
    for(a in 1:2) {
      rG[[a]] <- .censor_correction(censor[[a]],out$censor_grad[[a]])
      if(method=="ctw" && obs[[a]]$Q>1L)
        rE[[a]] <- event[[a]]$IF%*%t(out$event_grad[[a]])
      psi[[a]] <- psi[[a]]+rG[[a]]+rE[[a]]
    }
    V <- Reduce(`+`,lapply(psi,function(x)crossprod(x)/nrow(x)^2))
    out$correction <- list(censor=rG,event=rE)
  }
  # Keep the original returned list structure.
  out$event_grad <- NULL
  out$covariance <- V; out$influence <- psi; out
}
