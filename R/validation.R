# Pure checks only: no RNG, native calls, refitting or replacement of metadata.
.ssgl_validate_basis_metadata <- function(meta) {
  fail <- function() stop("Invalid stored full-rank training basis metadata")
  integer1 <- function(x) is.numeric(x) && length(x)==1L && is.finite(x) && x==floor(x)
  finite <- function(x,n) is.numeric(x) && is.null(dim(x)) && length(x)==n && all(is.finite(x))
  if (!is.list(meta) || !integer1(meta$n_basis) || meta$n_basis<4L ||
      !integer1(meta$centered_rank) || meta$centered_rank<1L ||
      !identical(meta$centered,TRUE) || !identical(meta$full_rank_centered,TRUE)) fail()
  k <- meta$n_basis; r <- meta$centered_rank; h <- k*k
  if (r>=h || !integer1(meta$raw_h) || meta$raw_h!=h ||
      !integer1(meta$raw_rank) || meta$raw_rank<r || meta$raw_rank>h ||
      !integer1(meta$rank_loss_from_centering) || meta$rank_loss_from_centering!=h-r ||
      !finite(meta$train_mean,h) || abs(sum(meta$train_mean)-1)>1e-9 ||
      !finite(meta$basis_rank_tolerance,1) || meta$basis_rank_tolerance<=0 ||
      meta$basis_rank_tolerance>=1) fail()
  for (axis in c("x","y")) {
    b <- meta[[paste0("boundary_",axis)]]; q <- meta[[paste0("knots_",axis)]]
    if (!finite(b,2) || b[1]>=b[2] || !finite(q,k-4L) ||
        any(diff(q)<0) || any(q<=b[1] | q>=b[2])) fail()
  }
  if (identical(meta$full_rank_method,"svd")) {
    v <- meta$svd_v
    if (!is.matrix(v) || !is.numeric(v) || !identical(dim(v),as.integer(c(h,r))) ||
        any(!is.finite(v)) || !finite(meta$svd_d,r) || any(meta$svd_d<=0) ||
        max(abs(crossprod(v)-diag(r)))>1e-8) fail()
  } else if (identical(meta$full_rank_method,"qr")) {
    q <- meta$selected_columns
    if (!finite(q,r) || any(q!=floor(q)) || anyDuplicated(q) || any(q<1 | q>h)) fail()
  } else fail()
  invisible(TRUE)
}

.ssgl_validate_training <- function(y,X,coords,basis) {
  .ssgl_inputs(X,coords,y)
  meta <- if(inherits(basis,"ssgl_basis"))basis$metadata else basis
  .ssgl_validate_basis_metadata(meta)
  # Compare saved centering to this training design; never recompute/replace it.
  raw <- meta; raw$train_mean <- rep(0,meta$raw_h)
  phi <- apply_basis_metadata(coords,raw)
  if (max(abs(colMeans(phi)-meta$train_mean))>1e-10)
    stop("Stored basis centering does not match supplied training locations")
  B <- apply_centered_basis_metadata_fullrank(coords,meta)
  if (!is.matrix(B) || any(!is.finite(B)) || ncol(B)!=meta$centered_rank ||
      max(abs(colMeans(B)))>1e-10 ||
      qr(B,tol=meta$basis_rank_tolerance)$rank!=meta$centered_rank)
    stop("Training basis must have positive retained rank and original centering")
  if (inherits(basis,"ssgl_basis") &&
      (!is.matrix(basis$B) || !identical(dim(basis$B),dim(B)) ||
       any(!is.finite(basis$B)) || max(abs(basis$B-B))>1e-10))
    stop("Supplied basis values disagree with stored metadata")
  if (nrow(X)<ncol(X)*(ncol(B)+1L))
    stop("Current native kernel requires n >= p * (r + 1)")
  list(metadata=meta,B=B)
}
