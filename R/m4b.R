# Deterministic validation and dispatch helpers. No fit is launched here.
.m4b_scalar <- function(x) is.numeric(x) && is.null(dim(x)) && length(x)==1L && is.finite(x)
.m4b_int <- function(x,lo=1) .m4b_scalar(x) && x==floor(x) && x>=lo && x<=.Machine$integer.max
.m4b_vector <- function(x) is.numeric(x) && is.null(dim(x)) && length(x)>0L && all(is.finite(x))
.m4b_route <- function(y,W,p,h,ws,collapsed) {
  if (!(identical(ws,TRUE) || identical(ws,FALSE)) || !identical(collapsed,FALSE))
    stop("M4B route flags")
  if (!.m4b_int(p) || !.m4b_int(h)) stop("M4B block dimensions")
  r <- as.double(h) - as.integer(ws)
  d <- as.double(p)*(r+1)
  if (r<1 || d+1>.Machine$integer.max || d*d>.Machine$integer.max ||
      8*r*r+16*d+1024>.Machine$integer.max) stop("M4B dimension overflow")
  if (!is.matrix(W) || !is.numeric(W) || ncol(W)!=d+1 || nrow(W)<d ||
      any(!is.finite(W)) || !.m4b_vector(y) || length(y)!=nrow(W) ||
      any(W[,1L]!=1)) stop("M4B design")
  if (ws) "WS_legacy" else "GD_C4"
}
.m4b_replay <- function(y,W,p,h,pars,omega,incoming,outgoing,pi,zgrid,innovations,variance,method) {
  if (!.m4b_int(method) || method!=3L) stop("M4B method")
  if (.m4b_route(y,W,p,h,FALSE,FALSE)!="GD_C4") stop("M4B route")
  keys <- c("lambda0","lambda1","a_sigma","b_sigma","a_theta","b_theta","a_gamma","b_gamma")
  if (!is.list(pars) || anyDuplicated(names(pars)) || !all(keys %in% names(pars)) ||
      !all(vapply(pars[keys],function(x) .m4b_scalar(x) && x>0,logical(1))) ||
      pars$lambda0<=pars$lambda1) stop("M4B prior")
  for (s in list(omega,incoming,outgoing)) {
    if (!.m4b_vector(s) || length(s)!=p || any(s<=0) || any(!is.finite(1/s)))
      stop("M4B scales")
  }
  if (!.m4b_scalar(pi) || pi<=0 || pi>=1) stop("M4B pi")
  if (!.m4b_vector(zgrid)) stop("M4B grid")
  if (!.m4b_scalar(variance) || variance<=0) stop("M4B variance")
  if (!.m4b_vector(innovations) || length(innovations)!=ncol(W)) stop("M4B innovations")
  m4b_fixed_native(y,W,as.integer(p),as.integer(h),pars,omega,incoming,outgoing,
                    pi,zgrid,innovations,variance,3L)
}
