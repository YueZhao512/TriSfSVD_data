library(TriSfSVD)
ns <- asNamespace("TriSfSVD")
defaults <- formals(Trisfsvd)
stopifnot(identical(eval(defaults$alpha_candidates),c(.001,.01,.1,1,10,15,20,50,100,200,500,1000)),
          defaults$max_outer_iter==30, defaults$tol_outer==.002,
          defaults$max_iter==40000, defaults$eps==1e-4)
get_pen <- get("get.pen", ns)
normalize_grid <- get(".normalize_time_grid", ns)
expect_error <- function(expr, pattern) {
  err <- tryCatch({force(expr); NULL}, error=identity)
  stopifnot(inherits(err,"error"), grepl(pattern,conditionMessage(err)))
}

# Independent identity: integrated curvature of the natural interpolating spline.
for (times in list(1:8,c(1,2,3.5,5,8,12),c(1,3,8))) {
  values <- sin(times/3)+cos(times/2)
  Omega <- get_pen(times)$OMEGA
  d2 <- splinefun(times,values,method="natural")(times,deriv=2)
  integral <- sum(diff(times)*(head(d2,-1)^2+head(d2,-1)*tail(d2,-1)+tail(d2,-1)^2)/3)
  stopifnot(abs(drop(crossprod(values,Omega %*% values))-integral)<1e-9,
            max(abs(Omega-t(Omega)))<1e-10,
            min(eigen(Omega,symmetric=TRUE,only.values=TRUE)$values)>-1e-10,
            max(abs(Omega %*% rep(1,length(times))))<1e-10,
            max(abs(Omega %*% times))<1e-10,
            max(abs(get_pen(7+2*times)$OMEGA-Omega/8))<1e-10)
}
stopifnot(all(get_pen(5)$OMEGA==0),all(get_pen(c(2,7))$OMEGA==0))
for (bad in list(numeric(),c(1,1,2),c(3,1,2),c(1,NA,4),c(1,Inf,4))) {
  expect_error(get_pen(bad),"finite|increasing")
}
cat("PASS: roughness matches integrated natural-spline curvature; small grids, null space, and time scaling.\n")

# Unsorted subject times, feature-specific unions, missing values and empty pairs.
raw_X <- list(A=list(f1=c(40,20),f2=c(1,NA)),
              B=list(f1=c(60,80),f2=2),
              C=list(f1=numeric(),f2=3))
raw_times <- list(A=list(f1=c(5,1),f2=c(.2,.8)),
                  B=list(f1=c(3,5),f2=.7),
                  C=list(f1=numeric(),f2=.2))
aligned <- alignIrregularData(raw_X,raw_times)
stopifnot(identical(aligned$time_grid,list(f1=c(1,3,5),f2=c(.2,.7))),
          identical(aligned$X$A$f1,c(20,NA_real_,40)),
          identical(aligned$X$B$f1,c(NA_real_,60,80)),
          all(is.na(aligned$X$C$f1)),identical(aligned$X$A$f2,c(1,NA_real_)))
duplicate_times <- raw_times
duplicate_times$A$f1 <- c(1,1)
expect_error(alignIrregularData(raw_X,duplicate_times),"Duplicate times")
expect_error(normalize_grid(aligned$X,c(1,2,3)),"has length")
expect_error(normalize_grid(raw_X),"aligned")
cat("PASS: alignment preserves time-value pairs and masks; rejects invalid grids.\n")

make_X <- function(grids) {
  set.seed(84)
  lapply(seq_len(12),function(i) lapply(grids,function(tt) {
    phase <- if(length(tt)>1) (tt-min(tt))/diff(range(tt)) else 0
    values <- (1+i/15)*(sin(1.5*pi*phase)+.5)+rnorm(length(tt),sd=.12)
    if(length(tt)>3) values[(i-1L)%%length(tt)+1L] <- NA_real_
    values
  }))
}
fit_small <- function(X,time_grid=NULL,parallel=FALSE,use_sgl=TRUE,alpha=c(.05,.5)) {
  set.seed(123)
  Trisfsvd(X=X,k=2,gamma_candidates=c(0,.02),alpha_candidates=alpha,
           theta_candidates=c(0,.02),lambda_candidates=c(0,.01),
           max_outer_iter=2,tol_outer=1e-5,use_sgl=use_sgl,verbose=FALSE,
           max_iter=1500,eps=1e-6,gamma_adaptive_power=0,
           theta_adaptive_power=0,lambda_adaptive_power=0,
           extend_weight_domain=0,extend_weight_smooth=0,extend_weight_group=0,
           subj_overlap=TRUE,var_overlap=TRUE,subreg_overlap=TRUE,
           parallel=parallel,n_cores=2,extend_weight_u=0,backtracking=TRUE,
           time_grid=time_grid)
}
reconstruction <- function(fit,j) {
  Reduce(`+`,lapply(fit$results_list,function(r) r$s*outer(r$u,r$varphi_list[[j]])))
}
regular_X <- make_X(rep(list(1:6),3))
regular_default <- fit_small(regular_X)
regular_explicit <- fit_small(regular_X,1:6)
stopifnot(isTRUE(all.equal(regular_default,regular_explicit,tolerance=1e-12)))
cat("PASS: explicit regular time_grid reproduces the backward-compatible default.\n")

grids <- list(c(1,2,3.5,5,8,12),c(0,.4,1.8,3,3.5,6.5,7.2,9),c(2,3,5))
X <- make_X(grids)
X_before <- X
serial <- fit_small(X,grids)
parallel_fit <- fit_small(X,grids,parallel=TRUE)
scaled <- fit_small(X,lapply(grids,function(g) 4+2*g),alpha=8*c(.05,.5))
for (j in seq_along(grids)) {
  stopifnot(identical(length(serial$results_list[[1]]$varphi_list[[j]]),length(grids[[j]])),
            all(is.finite(reconstruction(serial,j))),
            max(abs(reconstruction(serial,j)-reconstruction(parallel_fit,j)))<1e-7,
            max(abs(reconstruction(serial,j)-reconstruction(scaled,j)))<1e-6)
}
stopifnot(identical(X,X_before),identical(serial$time_grid,grids))
cat("PASS: unequal irregular feature grids, missing entries, two ranks, serial/parallel agreement, and equivalent time units.\n")

# Check final rank scales against independent least squares on observed residuals.
residual <- do.call(rbind,lapply(X,unlist,use.names=FALSE))
original <- residual
scale_difference <- numeric(length(serial$results_list))
for (k in seq_along(serial$results_list)) {
  layer <- serial$results_list[[k]]
  signal <- outer(as.numeric(layer$u),unlist(layer$varphi_list,use.names=FALSE))
  observed <- !is.na(residual)
  denominator <- sum(signal[observed]^2)
  residual_scale <- sum(residual[observed]*signal[observed])/denominator
  original_scale <- sum(original[observed]*signal[observed])/denominator
  stopifnot(abs(layer$s-residual_scale)<1e-8*max(1,abs(residual_scale)),
            is.logical(layer$outer_converged),layer$outer_iterations<=2,
            isTRUE(all.equal(layer$outer_converged,max(layer$outer_change)<1e-5)),
            length(layer$selected_alpha)==length(grids),length(layer$selected_lambda)==length(grids))
  scale_difference[k] <- abs(original_scale-residual_scale)
  residual <- residual-layer$s*signal
}
stopifnot(any(scale_difference[-1]>1e-6))
cat("PASS: overlapping rank scales use current residuals, and convergence metadata records the stopping rule.\n")

# Real plotting uses the physical time range recorded by the fit.
plot_file <- tempfile(fileext=".pdf")
grDevices::pdf(plot_file)
graphics::par(xaxs="i")
get("plot_association_one_feature",ns)(
  j=1,sample_index=1:4,X=X,results_list=serial$results_list,
  ranks=1:2,time_grid=grids[[1]])
stopifnot(isTRUE(all.equal(graphics::par("usr")[1:2],range(grids[[1]]))))
grDevices::dev.off()
unlink(plot_file)
cat("PASS: plots retain actual time coordinates.\n")

small_grids <- list(5,c(2,7),c(1,4,9),c(1,3,5,8))
small_fit <- fit_small(make_X(small_grids),small_grids)
stopifnot(all(vapply(small_fit$results_list[[1]]$varphi_list,length,integer(1))==1:4),
          all(is.finite(unlist(small_fit$results_list[[1]]$varphi_list))))
cat("PASS: mixed one-, two-, three-, and four-point feature grids.\n")

# Group-only smoothing must use the scalar squared norm, as in the objective.
Omega <- get_pen(c(1,3,5,8))$OMEGA
u <- c(1,2,3)
y <- c(1,3,2,5)
group_solution <- get("fista_ga_lasso",ns)(
  U=diag(4),y=y,alpha=.2,u=u,theta=0,w2_j=1,tau=1.01,
  eps=1e-10,max_iter=10000,Omega=Omega,varphi_index=integer())
analytic_solution <- solve(diag(4)+.2*sum(u^2)*Omega,y)
stopifnot(max(abs(group_solution-analytic_solution))<1e-7)
group_serial <- fit_small(X,grids,use_sgl=FALSE)
group_parallel <- fit_small(X,grids,use_sgl=FALSE,parallel=TRUE)
for(j in seq_along(grids)) {
  stopifnot(max(abs(reconstruction(group_serial,j)-reconstruction(group_parallel,j)))<1e-7)
}
cat("PASS: group-only smoothing matches its analytic solution and serial/parallel fits agree.\n")

block <- get("as_block_matrix",ns)(X,align="strict")
stopifnot(identical(dim(block),c(length(X),sum(lengths(grids)))),
          isTRUE(all.equal(unname(block[,seq_along(grids[[1]])]),
                           do.call(rbind,lapply(X,`[[`,1)),check.attributes=FALSE)))
cat("PASS: association-data blocks preserve each feature's actual number of columns.\n")

# Independently integrate squared spline curvature after each fitted rank.
check_weighted_loadings <- function(fit) {
  ordinary <- vapply(fit$results_list, function(layer) {
    energy <- sum(unlist(layer$varphi_list, use.names = FALSE)^2)
    roughness <- vapply(seq_along(fit$time_grid), function(j) {
      x <- fit$time_grid[[j]]
      if (length(x) < 3L) return(0)
      phi <- as.numeric(layer$varphi_list[[j]])
      curvature <- stats::splinefun(x, phi, method = "natural")(x, deriv = 2L)
      left <- head(curvature, -1L)
      right <- tail(curvature, -1L)
      sum(diff(x) * (left^2 + left * right + right^2) / 3)
    }, numeric(1))
    norm2 <- energy + sum(layer$selected_alpha * roughness)
    stopifnot(energy > 0, abs(norm2 - 1) < 1e-8)
    energy
  }, numeric(1))
  stopifnot(any(ordinary < 1 - 1e-6))
}
for (fit in list(regular_default, serial, parallel_fit, scaled, group_serial,
                 group_parallel, small_fit)) check_weighted_loadings(fit)
