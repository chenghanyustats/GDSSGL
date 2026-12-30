\name{GDSSGL}
\alias{GDSSGL}
\alias{make_ssgl_basis}
\alias{apply_ssgl_basis}
\alias{gd_ssgl}
\alias{ws_ssgl}
\alias{posterior_components}
\alias{posterior_intervals}
\alias{surface_intervals}
\alias{allocation_summary}
\alias{load_saved_example}
\alias{summary.ssgl_fit}
\alias{predict.ssgl_fit}
\alias{print.ssgl_fit}
\title{Global slopes and spatial deviations in saved GD and WS fits}
\description{Use a saved fit to separate the average slope over the training sites from the deviation at each location. The package also provides a comparison with whole-surface shrinkage. The examples use previously saved simulation results. Sampling is disabled by default.}
\usage{
make_ssgl_basis(coords, K = 6L, tolerance = 1e-10)
apply_ssgl_basis(coords, basis)
gd_ssgl(y, X, coords, basis = NULL, lambda0, lambda1,
        n_iter = 5000L, burn = 2000L, chains = 3L, seeds)
ws_ssgl(y, X, coords, basis = NULL, lambda0, lambda1,
        n_iter = 5000L, burn = 2000L, chains = 3L, seeds)
posterior_components(object, coords)
posterior_intervals(object, quantity = c("theta", "beta0"),
                    probs = c(.025, .975))
allocation_summary(object)
surface_intervals(object, coords, predictor,
                  quantity = c("beta", "u"),
                  probs = c(.025, .975))
load_saved_example()
\method{summary}{ssgl_fit}(object, ...)
\method{predict}{ssgl_fit}(object, new_X, new_coords, ...)
\method{print}{ssgl_fit}(x, ...)
}
\arguments{
\item{coords, new_coords}{Finite two-column coordinates on the original processed scale.}
\item{K}{Marginal B-spline basis resolution; rank reduction follows the original full-rank SVD.}
\item{tolerance}{Original basis rank tolerance.}
\item{basis}{Stored training basis metadata or an ssgl_basis object.}
\item{y}{Processed response, with no additional transformation performed here.}
\item{X, new_X}{Finite predictor matrices in the original training column order and units. Named training designs require identical, unique, nonempty names in prediction, in order. An originally unnamed training matrix uses explicit positional matching only; names must remain absent or match generated X1, X2, ... labels.}
\item{lambda0, lambda1}{Explicit original spike and slab rates, with lambda0 greater than lambda1 greater than zero.}
\item{n_iter, burn}{Total original sweeps and discarded warmup per chain.}
\item{chains}{Number of chains, from one to three. Each chain has a distinct starting value.}
\item{seeds}{One distinct integer seed per chain; never selected automatically.}
\item{object, x}{An ssgl_fit object, including a source-qualified saved fixture.}
\item{quantity}{Scalar global coefficients or intercept for posterior_intervals; complete beta or deviation u for surface_intervals.}
\item{predictor}{A single original training predictor name.}
\item{probs}{Two ordered interior interval probabilities; type-7 quantiles.}
\item{...}{Reserved for compatible S3 method calls.}
}
\details{
\strong{What is being regularized?} GD applies separate shrinkage to the global slope and the centered spatial deviation. Its slab probability concerns the deviation alone. The WS slab probability concerns the entire coefficient surface, including its average. A large global slope can therefore support the WS slab even when the deviation is small. The two probabilities answer different questions.

\strong{Saved example.} The example uses S1 (original label W1), replicate 043, with 700 training and 250 test observations and ten predictors. Use \code{load_saved_example()} and select \code{objects$GD} or \code{objects$WS}. At each location the posterior mean coefficient is the sum of the global posterior mean and the local posterior mean deviation. The constant intercept is separate. Selected draws for surface intervals are available only for X3. Point predictions have no predictive intervals. Saved diagnostic labels describe the original fits.

\strong{Inputs.} For n observations, supply a numeric response vector of length n, a finite numeric n by p predictor matrix and n aligned coordinate pairs. The wrapper supplies the intercept. Keep the training predictor order, units and unique nonempty names for prediction. With an unnamed training matrix use positional matching or its generated X1, X2, ... names. The basis uses the training knots, centering and singular scales at all locations. Recomputing the center over a prediction set changes the meaning of the global slope.

\strong{Restrictions.} The native design requires n at least p times (r + 1), where r is the retained basis rank. Eligible GD designs use CASPER with balanced block elimination. WS retains the earlier whole-surface implementation. Chain counts of one to three require distinct seeds. The wrapper does not implement the four-chain historical MODIS setup or tune rates. The iteration defaults describe the example. The fitting functions require explicit opt-in via the \code{GDSSGL.allow_sampling} option. The examples and tests use saved fits. They do not assess live sampling or runtime.

\strong{Installed documentation.} To locate the offline tutorial, the provenance notice and the license terms, use the following calls.
\preformatted{
system.file("doc", "getting-started.html", package = "GDSSGL")
system.file("NOTICE", package = "GDSSGL")
system.file("LICENSE", package = "GDSSGL")
}
}
\value{Basis functions return training metadata and basis values. Fit functions return ssgl_fit objects with original native draws, parameters, initialization and explicit diagnostic status. Components return posterior mean theta, u and beta. Scalar intervals return means, SDs and lower/upper quantiles. Prediction returns a posterior mean vector. Allocation summaries retain the GD deviation versus WS whole-surface estimand. The saved example returns existing training/test inputs, grid coordinates and GD/WS objects.}
\examples{
options(GDSSGL.allow_sampling = FALSE)
e <- load_saved_example()
g <- e$objects$GD
b <- posterior_components(g, e$test$coords)
c(global = unname(b$theta[3]), deviation = b$u[1, 3],
  complete = b$beta[1, 3])
allocation_summary(g)[c(1, 3), ]
p <- predict(g, e$test$X, e$test$coords)
mean((p - e$test$y)^2)
}
