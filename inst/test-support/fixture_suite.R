# Shared deterministic suite; only saved records and pure R calculations.
run_fixture_suite <- function(reference_path, out) {
  old <- options(GDSSGL.allow_sampling=FALSE, digits=17)
  on.exit(options(old),add=TRUE)
  ns <- asNamespace("GDSSGL"); calls <- 0L; originals <- list()
  # Block every native interface, including RNG probes and conditional draws.
  native <- c("cc_evaluate","cc_fixed_block","cc_gaussian_draws","cc_sampler",
              "cc_regression_conditional","recert_rng_probe","recert_c1_run",
              "recert_global_run","recert_partial_p1_run","gc_evaluate","gc_marginal",
              "gc_restore_draws","gc_snapshot_evaluate","gc_sampler",
              "m4b_fixed_native","m4b_gd_native")
  block <- function(...) { calls <<- calls+1L; stop("NATIVE_CALL_FORBIDDEN_IN_TEST") }
  for(n in native) {
    originals[[n]] <- get(n,ns); unlockBinding(n,ns);assign(n,block,ns);lockBinding(n,ns)
  }
  on.exit(for(n in native){unlockBinding(n,ns);assign(n,originals[[n]],ns);lockBinding(n,ns)},add=TRUE)
  rng <- if(exists(".Random.seed",.GlobalEnv))get(".Random.seed",.GlobalEnv)else NULL
  if(dir.exists(out))stop("Output exists")
  dir.create(out,recursive=TRUE)
  ref <- readRDS(reference_path);e <- load_saved_example();rows <- list();negative <- list()
  add <- function(name,a,b,tol=1e-10) {
    if(!is.numeric(a) || !is.numeric(b) || typeof(a)!=typeof(b) ||
       !identical(dim(a),dim(b)) || length(a)!=length(b)) stop("Numeric type/dimension mismatch: ",name)
    if(any(is.nan(a)) || any(is.nan(b)) || !identical(as.vector(is.na(a)),as.vector(is.na(b)))) stop("Missingness mismatch: ",name)
    ok <- !is.na(a)
    if(!any(ok) || any(!is.finite(a[ok])) || any(!is.finite(b[ok])))stop("Nonfinite reference/observed: ",name)
    er <- max(abs(a[ok]-b[ok]))
    if(!is.finite(er) || er>tol)stop("Numeric comparison failed: ",name)
    rows[[length(rows)+1L]] <<- data.frame(test=name,numeric_values=sum(ok),maximum_absolute_error=er,tolerance=tol,status="PASS")
  }
  reject <- function(name,expr) {
    z <- tryCatch({force(expr);NULL},error=function(e)e)
    if(!inherits(z,"error"))stop("Negative control incorrectly accepted: ",name)
    if(name %in% c("GD sampling disabled", "WS sampling disabled") &&
       !startsWith(conditionMessage(z), "Sampling disabled:"))
      stop("Unexpected sampling guard response: ",name)
    negative[[length(negative)+1L]] <<- data.frame(test=name,status="REJECTED_AS_REQUIRED",message=conditionMessage(z))
    invisible(TRUE)
  }
  for(m in c("GD","WS")) {
    f<-e$objects[[m]];r<-ref[[m]];z<-posterior_components(f,e$grid_coords)
    add(paste(m,"theta"),unname(z$theta),r$theta);add(paste(m,"u"),z$u,r$u)
    add(paste(m,"beta"),z$beta,r$beta);add(paste(m,"prediction"),predict(f,e$test$X,e$test$coords),r$prediction)
    q<-posterior_intervals(f)
    for(n in c("mean","SD","lower","upper"))add(paste(m,n),q[[n]],r[[paste0("theta_",n)]])
    for(v in c("u","beta")) {
      si<-surface_intervals(f,r$surface_coords,"X3",v)
      add(paste(m,v,"lower"),si$lower,r[[paste0(v,"_lower")]])
      add(paste(m,v,"upper"),si$upper,r[[paste0(v,"_upper")]])
    }
    al<-allocation_summary(f)
    add(paste(m,"raw allocation probability"),al$raw_PIP,r$raw_PIP,1e-12)
    add(paste(m,"RB allocation probability"),al$RB_PIP,r$RB_PIP,1e-12)
    target<-if(m=="GD")"spatial_deviation" else "whole_surface"
    stopifnot(identical(al$predictor,r$predictor),all(al$target==target),identical(r$allocation_target,rep(target,f$p)),
              all(al$raw_PIP>=0 & al$raw_PIP<=1),all(al$RB_PIP>=0 & al$RB_PIP<=1))
    reject(paste(m,"infinite reference"),add("bad",z$theta,replace(r$theta,1,Inf)))
    reject(paste(m,"flattened matrix"),add("bad",z$u,as.vector(r$u)))
    reject(paste(m,"character reference"),add("bad",unname(z$theta),as.character(r$theta)))
    reject(paste(m,"missing reference"),add("bad",unname(z$theta),replace(r$theta,1,NA_real_)))
    reject(paste(m,"NaN reference"),add("bad",unname(z$theta),replace(r$theta,1,NaN)))
    reject(paste(m,"wrong raw probability"),add("bad",al$raw_PIP,replace(r$raw_PIP,1,.5)))
    reject(paste(m,"wrong RB probability"),add("bad",al$RB_PIP,replace(r$RB_PIP,1,.5)))
    reject(paste(m,"reversed named design"),predict(f,e$test$X[,10:1],e$test$coords))
    rev<-e$test$X[,10:1];colnames(rev)<-NULL
    reject(paste(m,"stripped reversed names"),predict(f,rev,e$test$coords))
    bad<-e$test$X;colnames(bad)[2]<-colnames(bad)[1]
    reject(paste(m,"duplicate names"),predict(f,bad,e$test$coords))
    colnames(bad)[2]<-"";reject(paste(m,"empty names"),predict(f,bad,e$test$coords))
  }
  stopifnot(!identical(allocation_summary(e$objects$GD)$target,allocation_summary(e$objects$WS)$target))
  b<-make_ssgl_basis(e$train$coords,6L);original<-apply_ssgl_basis(e$train$coords,e$basis)
  add("training_basis_kernel",tcrossprod(b$B),tcrossprod(original),1e-9)
  stopifnot(ncol(b$B)==35L,max(abs(colMeans(b$B)))<1e-12)
  add("stored_prediction_basis",apply_ssgl_basis(e$test$coords,e$basis),apply_ssgl_basis(e$test$coords,e$objects$GD$basis),0)
  val<-get(".ssgl_validate_training",ns);meta<-get(".ssgl_validate_basis_metadata",ns)
  val(e$train$y,e$train$X,e$train$coords,e$basis)
  for(item in c("train_mean","centered_rank","svd_v","knots_x","boundary_y")) {
    bad<-e$basis
    if(item=="train_mean")bad[[item]][1]<-bad[[item]][1]+.1
    if(item=="centered_rank")bad[[item]]<-0L
    if(item=="svd_v")bad[[item]]<-as.vector(bad[[item]])
    if(item=="knots_x")bad[[item]][1]<-Inf
    if(item=="boundary_y")bad[[item]]<-rev(bad[[item]])
    reject(paste("bad metadata",item),meta(bad))
  }
  bad<-e$basis;bad$train_mean<-rev(bad$train_mean)
  reject("wrong training centering",val(e$train$y,e$train$X,e$train$coords,bad))
  reject("native dimension limit",val(e$train$y,e$train$X[,rep(1:10,3)],e$train$coords,e$basis))
  # Dimension case with valid unique names ensures it reaches the n/p/r guard.
  large<-e$train$X[,rep(1:10,3)];colnames(large)<-paste0("Z",1:30)
  reject("native n >= p*(r+1) guard",val(e$train$y,large,e$train$coords,e$basis))
  pos<-e$objects$GD;pos$predictor_name_mode<-"positional";unnamed<-e$test$X;colnames(unnamed)<-NULL
  add("explicit originally unnamed positional design",predict(pos,unnamed,e$test$coords),ref$GD$prediction)
  reject("invalid K",make_ssgl_basis(e$train$coords,3))
  reject("invalid rank tolerance",make_ssgl_basis(e$train$coords,6,0))
  reject("GD sampling disabled",gd_ssgl(e$train$y,e$train$X,e$train$coords,lambda0=30,lambda1=2,seeds=1:3))
  reject("WS sampling disabled",ws_ssgl(e$train$y,e$train$X,e$train$coords,lambda0=30,lambda1=2,seeds=4:6))
  now<-if(exists(".Random.seed",.GlobalEnv))get(".Random.seed",.GlobalEnv)else NULL
  stopifnot(identical(rng,now),calls==0L,isFALSE(getOption("GDSSGL.allow_sampling")))
  write.csv(do.call(rbind,rows),file.path(out,"EXPECTED_VS_OBSERVED.csv"),row.names=FALSE)
  write.csv(do.call(rbind,negative),file.path(out,"NEGATIVE_CONTROLS.csv"),row.names=FALSE)
  writeLines(c("PASS finite/type/dimension/missingness reference checks", "PASS raw/RB numeric probabilities and distinct GD/WS targets",
               "PASS pure input/basis/dimension/name validation", "PASS sampling forced off; all native entry points blocked; native calls=0; RNG unchanged"),file.path(out,"DETERMINISTIC_TESTS_PASS.txt"))
  cat("PASS",sum(vapply(rows,function(r)r$numeric_values,numeric(1))),"numeric values;",length(negative),"negative controls; native calls",calls,"\n")
}
