.ssgl_inputs <- function(X, coords, y = NULL) {
  if (!is.matrix(X) || !is.numeric(X) || any(!is.finite(X)) || ncol(X) < 1L || nrow(X) < 1L)
    stop("X must be a finite numeric matrix with at least one column")
  if (!is.matrix(coords) || !is.numeric(coords) || ncol(coords) != 2L ||
      nrow(coords) != nrow(X) || any(!is.finite(coords)))
    stop("coords must be a finite two-column numeric matrix aligned with X")
  if (!is.null(y) && (!is.numeric(y) || length(y) != nrow(X) ||
                     any(!is.finite(y)) || stats::var(y) <= 0))
    stop("y must be finite, nonconstant and aligned with X")
  nm <- colnames(X)
  if (!is.null(nm) && (length(nm)!=ncol(X) || anyNA(nm) ||
      any(!nzchar(trimws(nm))) || anyDuplicated(nm)))
    stop("Predictor names must be unique, nonempty and nonmissing")
  invisible(TRUE)
}

# These original helpers retain the training centering and scale-preserving SVD.
make_ssgl_basis <- function(coords, K = 6L, tolerance = 1e-10) {
  .ssgl_inputs(matrix(1, nrow(coords), 1), coords)
  if (length(K) != 1L || !is.finite(K) || K < 4 || K != as.integer(K))
    stop("K must be an integer at least four")
  if (length(tolerance)!=1L || !is.finite(tolerance) || tolerance<=0 || tolerance>=1)
    stop("Basis rank tolerance must lie strictly between zero and one")
  metadata <- fit_centered_basis_metadata_fullrank(coords, as.integer(K), tolerance, "svd")
  .ssgl_validate_basis_metadata(metadata)
  structure(list(metadata = metadata,
                 B = apply_centered_basis_metadata_fullrank(coords, metadata), K = K),
            class = "ssgl_basis")
}

apply_ssgl_basis <- function(coords, basis) {
  if (inherits(basis, "ssgl_basis")) basis <- basis$metadata
  .ssgl_inputs(matrix(1, nrow(coords), 1), coords)
  .ssgl_validate_basis_metadata(basis)
  apply_centered_basis_metadata_fullrank(coords, basis)
}

.ssgl_theta_draws <- function(object) {
  if (!is.null(object$theta_draws)) return(object$theta_draws)
  if (is.null(object$coefficient_draws)) stop("Theta draws are unavailable")
  if (object$method == "GD") object$coefficient_draws[1 + seq_len(object$p), , drop = FALSE]
  else object$coefficient_draws[1 + seq(1, object$p * object$h, by = object$h), , drop = FALSE]
}

.ssgl_parameters <- function(object) {
  xi <- object$coefficient_mean
  if (length(xi) != 1 + if (object$method == "GD") object$p + object$p*object$h else object$p*object$h)
    stop("Coefficient dimension inconsistent with method and block size")
  theta <- if (object$method == "GD") xi[1 + seq_len(object$p)] else xi[1 + seq(1, object$p*object$h, by=object$h)]
  alpha <- matrix(0, object$h - (object$method == "WS"), object$p)
  for (j in seq_len(object$p)) {
    idx <- 1 + (if (object$method == "GD") object$p else 0) + (j-1)*object$h + seq_len(object$h)
    alpha[, j] <- if (object$method == "WS") xi[idx[-1]] else xi[idx]
  }
  list(beta0 = xi[1], theta = theta, alpha = alpha)
}

posterior_components <- function(object, coords) {
  if (!inherits(object, "ssgl_fit")) stop("An ssgl_fit object is required")
  a <- .ssgl_parameters(object)
  u <- apply_ssgl_basis(coords, object$basis) %*% a$alpha
  colnames(u) <- object$predictor_names
  list(beta0=a$beta0, theta=stats::setNames(a$theta,object$predictor_names),
       u=u, beta=sweep(u,2,a$theta,"+"), centering="original training locations")
}

predict.ssgl_fit <- function(object, new_X, new_coords, ...) {
  .ssgl_inputs(new_X,new_coords)
  if (ncol(new_X) != object$p) stop("Predictor column count mismatch")
  expected <- object$predictor_names
  if (length(expected)!=object$p || anyNA(expected) || any(!nzchar(trimws(expected))) || anyDuplicated(expected))
    stop("Stored predictor names are invalid")
  positional <- identical(object$predictor_name_mode,"positional")
  if ((!positional && is.null(colnames(new_X))) ||
      (!is.null(colnames(new_X)) && !identical(colnames(new_X),expected)))
    stop("Predictor names/order must match named training design; removing names is not a fallback")
  a <- posterior_components(object,new_coords)
  as.vector(a$beta0 + rowSums(new_X*a$beta))
}

posterior_intervals <- function(object, quantity=c("theta","beta0"), probs=c(.025,.975)) {
  quantity <- match.arg(quantity)
  if (!is.numeric(probs) || length(probs)!=2L || any(!is.finite(probs)) ||
      any(probs<=0 | probs>=1) || probs[1]>=probs[2]) stop("Two ordered interior probabilities are required")
  draws <- if (quantity=="theta") .ssgl_theta_draws(object) else matrix(object$beta0_draws,nrow=1)
  if (ncol(draws)<2 || any(!is.finite(draws))) stop("Actual finite retained draws are required")
  q <- t(apply(draws,1,stats::quantile,probs=probs,names=FALSE,type=7))
  data.frame(parameter=if(quantity=="theta")object$predictor_names else "beta0",
             mean=rowMeans(draws),SD=apply(draws,1,stats::sd),lower=q[,1],upper=q[,2],
             retained_draws=ncol(draws),row.names=NULL)
}

allocation_summary <- function(object) {
  data.frame(predictor=object$predictor_names, RB_PIP=object$RB_PIP,raw_PIP=object$raw_PIP,
             target=if(object$method=="GD")"spatial_deviation" else "whole_surface")
}

surface_intervals <- function(object, coords, predictor, quantity=c("beta","u"),
                              probs=c(.025,.975)) {
  quantity <- match.arg(quantity)
  if(length(predictor)!=1 || !predictor %in% object$predictor_names)
    stop("One training predictor name is required")
  j <- match(predictor,object$predictor_names)
  block <- if(!is.null(object$block_draws))object$block_draws[[predictor]]else NULL
  if(is.null(block) && !is.null(object$coefficient_draws)) {
    ids <- 1 + (if(object$method=="GD")object$p else 0) + (j-1)*object$h + seq_len(object$h)
    block <- object$coefficient_draws[ids,,drop=FALSE]
  }
  if(is.null(block))stop("Actual block draws unavailable for this predictor; means do not supply intervals")
  if(length(probs)!=2 || any(!is.finite(probs)) || any(probs<=0 | probs>=1) || probs[1]>=probs[2])
    stop("Two ordered interior probabilities are required")
  dev <- if(object$method=="WS")block[-1,,drop=FALSE]else block
  draws <- apply_ssgl_basis(coords,object$basis)%*%dev
  if(quantity=="beta") {
    theta <- if(object$method=="WS")block[1,]else .ssgl_theta_draws(object)[j,]
    draws <- sweep(draws,2,theta,"+")
  }
  q <- t(apply(draws,1,stats::quantile,probs=probs,names=FALSE,type=7))
  data.frame(site=seq_len(nrow(coords)),predictor=predictor,quantity=quantity,
             mean=rowMeans(draws),SD=apply(draws,1,stats::sd),lower=q[,1],upper=q[,2])
}

summary.ssgl_fit <- function(object, ...) {
  list(method=object$method,theta=posterior_intervals(object,"theta"),
       intercept=posterior_intervals(object,"beta0"),allocation=allocation_summary(object),
       diagnostics=object$saved_diagnostics,
       qualification="Finite diagnostics do not establish convergence or interval calibration")
}

print.ssgl_fit <- function(x, ...) {
  cat(x$method,"SSGL;",x$p,"predictors;",x$h,"coordinates per group;",
      if(isTRUE(x$saved_fixture))"existing saved-output fixture" else "explicit opt-in fit","\n")
  invisible(x)
}

load_saved_example <- function() {
  path <- system.file("extdata","saved_example.rds",package="GDSSGL")
  if (!nzchar(path)) stop("Saved example is not installed")
  readRDS(path)
}

# All sampling entry points are gated, including explicit function calls.
# No sampler is invoked at namespace load, in the saved demo, or in tests.
.ssgl_fit_original <- function(y,X,coords,basis,lambda0,lambda1,n_iter,burn,chains,seeds,method) {
  if (!isTRUE(getOption("GDSSGL.allow_sampling",FALSE)))
    stop("Sampling disabled: fitting requires explicit opt-in via GDSSGL.allow_sampling")
  if (!method %in% c("GD","WS") || !.m4b_vector(y) ||
      !.m4b_scalar(lambda0) || !.m4b_scalar(lambda1) ||
      !.m4b_int(chains) || !.m4b_int(n_iter) || !.m4b_int(burn,0) ||
      !.m4b_vector(seeds) || any(abs(seeds)>.Machine$integer.max))
    stop("Invalid GDSSGL fitting arguments")
  .ssgl_inputs(X,coords,y)
  if (is.null(basis)) basis <- make_ssgl_basis(coords)
  validated <- .ssgl_validate_training(y,X,coords,basis)
  meta <- validated$metadata; B <- validated$B; p <- ncol(X);ws <- method=="WS"
  if (length(lambda0)!=1 || length(lambda1)!=1 || !is.finite(lambda0) ||
      !is.finite(lambda1) || lambda0<=lambda1 || lambda1<=0) stop("Require lambda0 > lambda1 > 0")
  if (chains!=as.integer(chains) || chains<1 || chains>3 || length(seeds)!=chains ||
      any(!is.finite(seeds)) || any(seeds!=as.integer(seeds)) || anyDuplicated(seeds))
    stop("One to three original dispersed chains require distinct integer seeds")
  if (n_iter!=as.integer(n_iter) || burn!=as.integer(burn) || n_iter<=burn || burn<0)
    stop("Integer n_iter > burn >= 0 required")
  Bblock <- if(ws)cbind(1,B)else B;h <- ncol(Bblock)
  W <- cbind(1,if(ws)NULL else X,build_spatial_design(X,Bblock))
  pa <- list(lambda0=lambda0,lambda1=lambda1,a_sigma=.5,b_sigma=stats::var(y)/2,
             a_theta=1,b_theta=1,a_gamma=1,b_gamma=p)
  route <- .m4b_route(y,W,p,h,ws,FALSE)
  if (!is.finite(pa$b_sigma) || pa$b_sigma<=0 ||
      as.double(n_iter)*ncol(W)>.Machine$integer.max ||
      !is.finite(lambda0^2) || lambda1^2==0) stop("Invalid scale or output dimensions")
  original_rng_kind <- RNGkind();on.exit(do.call(RNGkind,as.list(original_rng_kind)),add=TRUE)
  fits <- lapply(seq_len(chains),function(ch){
    g <- if(ch==1)rep(0,p)else if(ch==2)rep(1,p)else rep(c(0,1),length.out=p)
    init <- list(xi=c(mean(y),rep(0,ncol(W)-1)),gamma=g,
                 tau=(h+1)/ifelse(g==1,pa$lambda1,pa$lambda0)^2,
                 omega=if(ws)numeric(0)else rep(2,p),sigma2=stats::var(y),
                 pi_gamma=(1+sum(g))/(1+2*p),lambda_theta2=1)
    RNGkind("Mersenne-Twister","Inversion","Rejection");set.seed(seeds[ch])
    prior <- c(if(ws)numeric(0)else 1/init$omega,rep(1/init$tau,each=h))
    co <- cc_regression_conditional(y,W,prior,init$sigma2,FALSE)
    init$xi <- as.vector(co$mean+t(chol(co$covariance))%*%stats::rnorm(ncol(W)))
    if (identical(route,"GD_C4")) {
      d <- m4b_gd_native(y,W,p,h,as.integer(n_iter),pa,init,as.integer(burn))
      audit <- list(chain=ch,route=route,requested=3L,effective=d$optimizer$method,
                    source_sha256="970a8d50796870f211de1f565b56cdcbc1099d532c017afb237014c0a7f93643")
    } else {
      stopifnot(identical(route,"WS_legacy"),isTRUE(ws))
      d <- gc_sampler(y,W,p,h,ws,FALSE,as.integer(n_iter),pa,init,FALSE)
      audit <- list(chain=ch,route=route,
                    source_sha256="baebfc07d35152eaef52a714cb21b783d7180d3cd45e9bdc58b1ccb84aff3854")
    }
    list(draws=d,seed=seeds[ch],initialization=init,implementation=audit)
  })
  keep <- seq.int(burn+1,n_iter)
  xi <- do.call(cbind,lapply(fits,function(f)f$draws$xi[,keep,drop=FALSE]))
  q <- do.call(cbind,lapply(fits,function(f)f$draws$q_alpha[,keep,drop=FALSE]))
  g <- do.call(cbind,lapply(fits,function(f)f$draws$gamma[,keep,drop=FALSE]))
  structure(list(method=method,p=p,h=h,basis=meta,predictor_name_mode=if(is.null(colnames(X)))"positional" else "named",predictor_names=if(is.null(colnames(X)))paste0("X",seq_len(p))else colnames(X),
                 coefficient_mean=rowMeans(xi),coefficient_draws=xi,beta0_draws=xi[1,],
                 RB_PIP=rowMeans(q),raw_PIP=rowMeans(g),parameters=pa,
                 fits=fits,n_iter=n_iter,burn=burn,seeds=seeds,saved_fixture=FALSE,
                 saved_diagnostics=list(status="NOT_SCORED; no automatic convergence certification")),
            class="ssgl_fit")
}

gd_ssgl <- function(y,X,coords,basis=NULL,lambda0,lambda1,n_iter=5000L,burn=2000L,
                    chains=3L,seeds) {
  .ssgl_fit_original(y,X,coords,basis,lambda0,lambda1,n_iter,burn,chains,seeds,"GD")
}

ws_ssgl <- function(y,X,coords,basis=NULL,lambda0,lambda1,n_iter=5000L,burn=2000L,
                    chains=3L,seeds) {
  .ssgl_fit_original(y,X,coords,basis,lambda0,lambda1,n_iter,burn,chains,seeds,"WS")
}
