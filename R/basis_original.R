tensor_basis <-
function (bx, by) 
{
    out <- matrix(0, nrow(bx), ncol(bx) * ncol(by))
    for (i in seq_len(ncol(bx))) {
        for (j in seq_len(ncol(by))) {
            out[, (i - 1L) * ncol(by) + j] <- bx[, i] * by[, 
                j]
        }
    }
    out
}
fit_basis_metadata <-
function (coords, n_basis = 4L, centered = TRUE) 
{
    coords <- as.matrix(coords)
    boundary_x <- if (min(coords[, 1]) >= 0 && max(coords[, 1]) <= 
        1) {
        c(0, 1)
    }
    else {
        range(coords[, 1])
    }
    boundary_y <- if (min(coords[, 2]) >= 0 && max(coords[, 2]) <= 
        1) {
        c(0, 1)
    }
    else {
        range(coords[, 2])
    }
    bx <- splines::bs(coords[, 1], df = n_basis, intercept = TRUE, 
        Boundary.knots = boundary_x)
    by <- splines::bs(coords[, 2], df = n_basis, intercept = TRUE, 
        Boundary.knots = boundary_y)
    phi <- tensor_basis(bx, by)
    list(n_basis = n_basis, knots_x = attr(bx, "knots"), knots_y = attr(by, 
        "knots"), boundary_x = boundary_x, boundary_y = boundary_y, 
        train_mean = if (centered) colMeans(phi) else rep(0, 
            ncol(phi)), centered = centered)
}
apply_basis_metadata <-
function (coords, metadata) 
{
    coords <- as.matrix(coords)
    bx <- splines::bs(coords[, 1], knots = metadata$knots_x, 
        Boundary.knots = metadata$boundary_x, intercept = TRUE)
    by <- splines::bs(coords[, 2], knots = metadata$knots_y, 
        Boundary.knots = metadata$boundary_y, intercept = TRUE)
    phi <- tensor_basis(bx, by)
    sweep(phi, 2, metadata$train_mean, "-")
}
build_spatial_design <-
function (X, phi) 
{
    X <- as.matrix(X)
    z <- matrix(0, nrow(X), ncol(X) * ncol(phi))
    for (j in seq_len(ncol(X))) {
        idx <- ((j - 1L) * ncol(phi) + 1L):(j * ncol(phi))
        z[, idx] <- phi * X[, j]
    }
    z
}
fit_centered_basis_metadata_fullrank <-
function (coords, n_basis = 4L, tolerance = 1e-10, method = c("svd", 
    "qr")) 
{
    method <- match.arg(method)
    meta <- fit_basis_metadata(coords, n_basis, centered = TRUE)
    phi <- apply_basis_metadata(coords, meta)
    if (method == "svd") {
        sv <- svd(phi)
        rank <- sum(sv$d > tolerance * max(sv$d))
        selected <- seq_len(rank)
        meta$svd_v <- sv$v[, seq_len(rank), drop = FALSE]
        meta$svd_d <- sv$d[seq_len(rank)]
    }
    else {
        qr_phi <- qr(phi, tol = tolerance)
        rank <- qr_phi$rank
        selected <- sort(qr_phi$pivot[seq_len(rank)])
    }
    meta$raw_h <- ncol(phi)
    meta$raw_rank <- qr(apply_basis_metadata(coords, fit_basis_metadata(coords, 
        n_basis, centered = FALSE)), tol = tolerance)$rank
    meta$centered_rank <- rank
    meta$basis_rank_tolerance <- tolerance
    meta$full_rank_centered <- TRUE
    meta$full_rank_method <- method
    meta$selected_columns <- selected
    meta$rank_loss_from_centering <- ncol(phi) - rank
    meta
}
apply_centered_basis_metadata_fullrank <-
function (coords, metadata) 
{
    phi <- apply_basis_metadata(coords, metadata)
    if (isTRUE(metadata$full_rank_centered)) {
        if (identical(metadata$full_rank_method, "svd")) {
            phi <- phi %*% metadata$svd_v
        }
        else {
            phi <- phi[, metadata$selected_columns, drop = FALSE]
        }
    }
    phi
}
