#' ---
#' title: "Global slopes and spatial deviations in GDSSGL"
#' author: "Cheng-Han Yu and Qishi Zhan"
#' output: html_document
#' vignette: >
#'   %\VignetteIndexEntry{Global slopes and spatial deviations in GDSSGL}
#'   %\VignetteEngine{knitr::knitr}
#'   %\VignetteEncoding{UTF-8}
#' ---
#' 
#' Can a predictor have a substantial association across a region while showing little spatial variation? GD–SSGL separates the training-average coefficient from its spatial deviation. This tutorial compares two saved fits for one simulated dataset. It uses no new draws. Performance across datasets must be assessed separately.
#' 
#' | Question | Function | Output |
#' |---|---|---|
#' | What is the average association? | `posterior_intervals(g)` | Global coefficients and marginal intervals |
#' | Where does a coefficient differ from that average? | `posterior_components(g, coords)` | Global mean, deviation, complete coefficient |
#' | How well do held-out point predictions work? | `predict(g, X, coords)` | Posterior mean predictions evaluated on held-out data |
#' 
#' ## 1. Inspect the saved data
#' 
#' Install GDSSGL 0.1.3 using the README instructions. This tutorial uses the bundled simulation example. The installed HTML copy opens offline. Rebuilding it also requires knitr and Pandoc.
#' 
## ----setup, include=FALSE-----------------------------------------------------
options(GDSSGL.allow_sampling=FALSE, digits=15)
Sys.unsetenv("GDSSGL_RUN_AUTHORIZED_FIT")
suppressPackageStartupMessages(library(GDSSGL))
stopifnot(as.character(packageVersion("GDSSGL"))=="0.1.3")
knitr_available <- requireNamespace("knitr",quietly=TRUE)
out <- Sys.getenv("GDSSGL_TUTORIAL_OUTPUT")
if(!nzchar(out))out <- tempfile("GDSSGL_tutorial_")
if(file.exists(out))stop("Tutorial destination exists; choose a fresh directory")
dir.create(out,recursive=TRUE)

#' 
## ----inputs-------------------------------------------------------------------
e <- load_saved_example()
g <- e$objects$GD
w <- e$objects$WS
data.frame(split=c("training","test"),rows=c(nrow(e$train$X),nrow(e$test$X)),predictors=c(ncol(e$train$X),ncol(e$test$X)))
colnames(e$train$X)
range(e$train$coords)
stopifnot(nrow(e$train$X)==length(e$train$y),nrow(e$test$X)==length(e$test$y),
          nrow(e$train$coords)==nrow(e$train$X),identical(colnames(e$test$X),colnames(e$train$X)))

#' 
#' The example uses simulation S1, replicate 043, originally labeled W1. The ten predictors are X1 through X10. The simulated coordinates have no recorded physical units. We use the supplied training and test inputs on their existing scales and reserve the test responses for evaluation.
#' 
#' ## 2. Use the training basis at new sites
#' 
## ----basis--------------------------------------------------------------------
train_B <- apply_ssgl_basis(e$train$coords,e$basis)
test_B <- apply_ssgl_basis(e$test$coords,e$basis)
data.frame(K=e$basis$n_basis,retained_rank=ncol(train_B),max_training_column_mean=max(abs(colMeans(train_B))),max_test_column_mean=max(abs(colMeans(test_B))))
head(e$basis$svd_d)

#' 
#' K sets the resolution of each marginal cubic spline basis. The training column means are essentially zero, so the average slope is defined over the training sites. At new sites we reuse the training knots, centering and singular values. Centering again at the test sites would change the interpretation of the average slope.
#' 
#' ## 3. Understand fitting without executing it
#' 
#' The spike rate exceeds the slab rate. In this example K = 6 and the rates are 30 and 2. The original fits used three dispersed starts and 5,000 iterations per chain, discarding the first 2,000. These choices are specific to this example. The fitting functions accept one to three chains. GD uses CASPER with balanced block elimination. This tutorial reads earlier saved fits and does not validate new sampling.
#' 

#' 
#' ## 4. Know what the saved diagnostics establish
#' 
## ----diagnostics--------------------------------------------------------------
g$saved_diagnostics
w$saved_diagnostics
g$seeds
c(iterations=g$n_iter,burn=g$burn,pooled_theta_draws=ncol(g$theta_draws))

#' 
#' The saved GD fit carries an advisory warning. The WS fit passed the original checks. The example retains pooled draws and the original diagnostic labels. It lacks the chain identifiers and allocation histories needed to reassess chain agreement or transitions.
#' 
#' ## 5. Decompose one coefficient
#' 
## ----components---------------------------------------------------------------
b <- posterior_components(g,e$test$coords)
j <- match("X3",g$predictor_names)
site <- 1L
site_example <- data.frame(site=site,predictor="X3",global_mean=b$theta[j],deviation_mean=b$u[site,j],complete_mean=b$beta[site,j])
print(site_example,row.names=FALSE)
stopifnot(abs(b$theta[j]+b$u[site,j]-b$beta[site,j])<1e-12)
head(posterior_intervals(g,quantity="theta"),3)
surface_intervals(g,e$test$coords[1:3,,drop=FALSE],"X3",quantity="u")
surface_intervals(g,e$test$coords[1:3,,drop=FALSE],"X3",quantity="beta")

#' 
#' For X3, the average slope plus the deviation at site 1 gives the local slope. The intercept enters the response separately. Form intervals for the local slope from paired draws of its two components. Adding the endpoints of marginal intervals would ignore their dependence. The example retains the spatial draws needed for these intervals only for X3.
#' 
#' ## 6. Which part of the coefficient receives less shrinkage?
#' 
#' X1 and X3 illustrate why the group matters. The global slope is the average coefficient over the training sites. In GD–SSGL the slab applies to the spatial deviation. In WS–SSGL it applies to the whole coefficient surface, including that average.
#' 
## ----allocation---------------------------------------------------------------
ag <- allocation_summary(g)
aw <- allocation_summary(w)
stopifnot(all(ag$target == "spatial_deviation"),
          all(aw$target == "whole_surface"))
show_groups <- function(fit, a, method) {
  vars <- c("X1", "X3")
  th <- posterior_intervals(fit, quantity = "theta")
  i <- match(vars, a$predictor)
  h <- match(vars, th$parameter)
  stopifnot(!anyNA(i), !anyNA(h), !anyDuplicated(a$predictor),
            !anyDuplicated(th$parameter))
  data.frame(predictor = vars, model = method, global_mean = th$mean[h],
             target = a$target[i], raw_PIP = a$raw_PIP[i],
             RB_PIP = a$RB_PIP[i], row.names = NULL)
}
groups <- rbind(show_groups(g, ag, "GD"), show_groups(w, aw, "WS"))
groups <- groups[order(groups$predictor, groups$model), ]
print(groups, row.names = FALSE, digits = 5)
write.csv(groups, file.path(out, "X1_X3.csv"), row.names = FALSE)

#' 
#' For X1, both models estimate an average slope close to one. GD–SSGL assigns almost no posterior probability to the slab for the spatial deviation. WS–SSGL assigns nearly all its probability to the slab for the whole surface. The average slope alone can contribute to this second result, so a high WS probability by itself does not establish spatial variation. For X3, both probabilities are close to one. The site calculation above shows how a large local deviation can accompany a small average slope.
#' 
#' `raw_PIP` is the fraction of retained draws assigned to the slab. The Rao–Blackwellized estimate `RB_PIP` averages the corresponding conditional probabilities. For X1 under GD–SSGL, the recorded fraction is zero while the conditional average is positive and extremely small. Both prior components are continuous. These probabilities describe slab allocation, not the probability that a coefficient is nonzero. Use the estimated slopes, deviations and intervals to assess magnitude.
#' 
#' ## 7. Predict, reconstruct and evaluate
#' 
## ----prediction---------------------------------------------------------------
p <- predict(g,e$test$X,e$test$coords)
reconstructed <- b$beta0 + sum(e$test$X[1,]*b$beta[1,])
stopifnot(length(p)==length(e$test$y),all(is.finite(p)),abs(p[1]-reconstructed)<1e-12)
mspe_gd <- mean((p-e$test$y)^2)
data.frame(first_prediction=p[1],reconstructed=reconstructed,GD_MSPE=mspe_gd)

#' 
#' At each test site, the point prediction adds the intercept to the sum of the predictor values times their local coefficient estimates. Mean squared prediction error (MSPE) averages the squared differences from the held-out responses. The coefficient intervals describe slopes. The prediction function returns point estimates only.
#' 
#' ## 8. Inspect WS on the same held-out observations
#' 
## ----ws-----------------------------------------------------------------------
pw <- predict(w,e$test$X,e$test$coords)
mspe_ws <- mean((pw-e$test$y)^2)
data.frame(method=c("GD","WS"),heldout_MSPE=c(mspe_gd,mspe_ws))
write.csv(data.frame(observed=e$test$y,prediction=p,squared_error=(p-e$test$y)^2),file.path(out,"GD_predictions.csv"),row.names=FALSE)
write.csv(data.frame(observed=e$test$y,prediction=pw,squared_error=(pw-e$test$y)^2),file.path(out,"WS_predictions.csv"),row.names=FALSE)
write.csv(ag,file.path(out,"GD_allocation.csv"),row.names=FALSE)
write.csv(aw,file.path(out,"WS_allocation.csv"),row.names=FALSE)
write.csv(site_example,file.path(out,"site_decomposition.csv"),row.names=FALSE)

#' 
#' GD has lower MSPE than WS on these 250 test sites. A comparison across simulations requires results from all eligible replicates. The tutorial saves predictions, allocation summaries, the site decomposition and the X1 and X3 comparison.
#' 
#' ## 9. Using your own data
#' 
## ----own-data-----------------------------------------------------------------
# Demonstrate preparation checks on the bundled data, without fitting.
training_frame <- data.frame(y=e$train$y,e$train$X,check.names=FALSE)
y_own <- as.numeric(training_frame$y)
X_own <- as.matrix(training_frame[,g$predictor_names,drop=FALSE])
coords_own <- as.matrix(e$train$coords)
stopifnot(is.numeric(y_own),all(is.finite(y_own)),var(y_own)>0,
          is.numeric(X_own),all(is.finite(X_own)),!anyDuplicated(colnames(X_own)),
          all(nzchar(colnames(X_own))),is.numeric(coords_own),ncol(coords_own)==2L,
          all(is.finite(coords_own)),nrow(coords_own)==length(y_own),nrow(X_own)==length(y_own))
cat("PASS own-data shape/finite/name checks on bundled inputs; no fitting\n")
cat("Tutorial CSVs written to the fresh GDSSGL_TUTORIAL_OUTPUT directory (or a new R temporary directory).\n")
stopifnot(isFALSE(getOption("GDSSGL.allow_sampling")))

#' 
#' Keep the predictor order, units and training transformations fixed at prediction sites. Document the reference level for each factor. The fitting function supplies the intercept, so omit an intercept column. Use the same coordinate order and units throughout. With p predictors and retained basis rank r, the native implementation requires at least p(r + 1) observations. These checks assess input structure only.
#' 

#' 
#' ## Reading the results
#' 
#' The two estimates for X1 illustrate how a strong average association can coexist with little spatial variation. In the saved output, compare the two allocation targets before interpreting the probabilities. The six CSV files from this tutorial describe S1 replicate 043 only. The paper's cross-replicate summaries and its satellite application require additional data and calculations outside this package.
