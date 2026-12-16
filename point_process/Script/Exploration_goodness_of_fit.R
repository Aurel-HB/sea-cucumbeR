## ---------------------------------------------------------------------------
## Goodness-of-fit for fitted point process models (parametric bootstrap with
## refitting + global envelope tests with the extreme rank length (erl) ordering)
##
## For each model the script builds THREE curves from the data and from each
## simulation (every simulation is refitted, as in your original code):
##   R : quantiles of the smoothed residual field (first-order / Q-Q check)
##   L : Linhom(r) - r  using the fitted intensity (second-order check)
##   J : Jinhom(r)      using the fitted intensity (distance-based check)
## and tests them with GET::global_envelope_test(type = "erl"), singly and
## combined (two-step procedure, Fend & Redenbach 2025, Sec. 6.4).
## ---------------------------------------------------------------------------

### ### ### ### ###
#Load packages ####
### ### ### ### ###
library(spatstat)
library(GET)
library(here)
library(future.apply)

### ### ### ###
#Load data ####
### ### ### ###
list_PPP <- readRDS(paste(
  here(),"/via3_data_exploration/Data/processed/list_PPP_tuyau_2025.rds",
  sep=""))

process_list <- readRDS(paste(
  here(),"/point_process/Output/process_list.rds",sep=""))

goodness_of_fit <- readRDS(paste(
  here(),"/point_process/Output/goodness_of_fit.rds",sep=""))

### ### ### ### ###
#Prepare data  ####
### ### ### ### ###
probs <- seq(0.005, 0.995, length.out = 513)   # probability grid for Q-Q curve

## Residual curve ####
resid_curve <- function(fit, sigma, type = "pearson", probs) {
  r <- Smooth(residuals(fit, type = type), sigma = sigma)
  v <- as.vector(r$v)
  v <- v[is.finite(v)]
  quantile(v, probs = probs, names = FALSE)   # same length for every pattern
}

## Second-order curves, with the *fitted* intensity ####
summary_curves <- function(X, fit, rL, rJ) {
  L <- Linhom(X, lambda = fit, r = rL, correction = "translate")
  J <- Jinhom(X, lambda = fit, r = rJ)
  list(L = L[[fvnames(L, ".y")]] - rL,
       J = J[[fvnames(J, ".y")]])
}

## Refit function to fit model on simulation ####
refit <- function(Xsim,fit,model){
  formula <- formula(fit)
  
  # IHP
  if(model == "ihP"){
      fit_sim <- ppm(Xsim,formula)
  }
  
  # LGCP
  if(model == "LGCP"){
    if (npoints(Xsim) <= 4) {return(NULL)} 
    else {   
      fit_sim <- kppm(Xsim, trend = formula, clusters = "LGCP",
                      model = "matern", nu = 0.3)  # same settings as fit_LGCP}
  }}
  
  # LWPP
  if(model == "lwppp"){
    # 1) find an estimate of lambda Poisson using the previous Poisson model
    #formula_list <- strsplit(paste(as.character(formula(process_list[[3]])[2])),
    #                        split=" ")
    #formula_ihP <- as.character(formula(process_list[[3]])[1])
    #for (i in 1:(length(formula_list[[1]])-2)){
    #  formula_ihP <- paste(formula_ihP,formula_list[[1]][[i]],sep=" ")
    #}
    #fit_ihP <- ppm(Xsim,as.formula(formula_ihP))
    # calculate the local version of the K-function
    localKfunction <- localK(Xsim, verbose = TRUE)
    # find an estimate of the interaction term
    theo <- localKfunction$theo
    nX <- npoints(Xsim)
    r <- localKfunction$r
    dr <- c(diff(r), diff(r)[nX - 1])
    l1 <- vector(l = nX)
    for(i in 1:nX){
      progressreport(i,nX)
      term  <- sign(localKfunction[[i]] - theo) * 
        (localKfunction[[i]] - theo)^2 / theo * dr
      l1[i] <- exp(pmin(sum(term, na.rm = TRUE),700)) # avoid inf value
    }
    pp1 <- Xsim
    pp1$marks <- l1
    
    # smooth the surface with the Nadaraya-Watson smoother
    im0_kernel <- Smooth(pp1, sigma = bw.diggle(pp1), positive = TRUE)
    #bw.CvL=Cronie and van Lieshout's 
    #Criterion for Bandwidth Selection for Kernel Density
    
    #Log-transform the kernel (if all values are positive)
    im0_kernel_log <- log(im0_kernel + 1e-6)
    # Standardizing to avoid extreme values 
    im0_kernel_log_scaled <- im0_kernel_log
    im0_kernel_log_scaled[["v"]] <- scale(im0_kernel_log[["v"]])
    summary(im0_kernel_log_scaled)
    
    if (summary(im0_kernel_log_scaled)$empty){
      {return(NULL)}
    } else {
      
      # Fit the final model, maintaining the same covariate dependence specification
      fit_sim <- ppm(Xsim,formula)
    }
  }
  return(fit_sim)
}

## Main function ####
## fit   : model fitted to the observed pattern X0
## refit : function(X) returning the SAME model type fitted to a new pattern X.
##         It must redo EVERYTHING you did for the data (including recomputing
##         any covariate that is derived from the point pattern itself).
gof_refit <- function(fit, X0, refit, model, nsim = 299, sigma = 0.05,
                      type = "pearson", rmax_L = 0.1, rmax_J = 0.05,
                      nr = 513, seed = 1) {
  set.seed(seed)
  rL <- seq(0, rmax_L, length.out = nr)
  rJ <- seq(0, rmax_J, length.out = nr)
  
  one <- function(X, f) {
    sc <- summary_curves(X, f, rL, rJ)
    list(R = resid_curve(f, sigma, type, probs), L = sc$L, J = sc$J)
  }
  
  obs <- one(X0, fit)
  Xsim  <- simulate(fit, nsim = nsim)
 
  # parallelization
  #plan(multisession, workers = parallel::detectCores() - 1)
  #
  #out <- future_lapply(seq_len(nsim), function(i) {
  #  tryCatch({
  #    fi <- refit(Xsim[[i]], fit, model)
  #    if (is.null(fi)) NULL else one(Xsim[[i]], fi)
  #  }, error = function(e) NULL)
  #}, future.seed = TRUE)
  #
  #out <- out[!vapply(out, is.null, logical(1))]
  #plan(sequential)
  
  out <- vector("list", nsim)
  for (i in seq_len(nsim)) {
    out[[i]] <- tryCatch({
      fi <- refit(Xsim[[i]],fit,model)
      if (is.null(fi)){ NULL} else {one(Xsim[[i]], fi)}
    }, error = function(e) NULL)
  }
  out <- out[!vapply(out, is.null, logical(1))]
  if (length(out) < 0.9 * nsim){
    warning("More than 10% of the simulations failed to refit: p-values may be biased.")
  message(length(out), " of ", nsim, " simulations used.")}
  
  ## build a GET curve_set; for R subtract the mean simulated curve
  ## (ranks, hence the erl test, are unchanged; the plot becomes a worm plot)
  mk <- function(k, r, center = FALSE) {
    S <- sapply(out, `[[`, k)
    o <- obs[[k]]
    keep <- is.finite(o) & rowSums(!is.finite(S)) == 0 &
      apply(cbind(o, S), 1, function(x) diff(range(x)) > 0)
    S <- S[keep, , drop = FALSE]; o <- o[keep]; r <- r[keep]
    if (center) { m <- rowMeans(S); S <- S - m; o <- o - m }
    create_curve_set(list(r = r, obs = o, sim_m = S))
  }
  cs <- list(R = mk("R", probs, center = TRUE),
             L = mk("L", rL),
             J = mk("J", rJ))
  
  gt <- function(x) global_envelope_test(x, type = "erl", alpha = 0.05,
                                         alternative = "two.sided")
  tests <- list(resid = gt(cs$R), L = gt(cs$L), J = gt(cs$J),
                omnibus_L_J = global_envelope_test(cs[c("L", "J")], type = "erl",
                                                   alpha = 0.05, alternative = "two.sided", nstep = 2),
                omnibus_all = global_envelope_test(cs, type = "erl",
                                                   alpha = 0.05, alternative = "two.sided", nstep = 2))
  p <- sapply(tests, function(t) attr(t, "p"))
  return(list(tests = tests, p = p, n_valid = length(out)))

  }

### ### ###
# Run ####
### ### ###

goodness_of_fit <- list()

#temporary
ihP_LGCP_process_list <- list()
lwppp_process_list <- list()
for (i in 1:length (process_list)){
  name <- names(process_list)[i]
  stn <- strsplit(name, split="_")[[1]][[3]]
  model <- strsplit(name, split="_")[[1]][[2]]
  
  if (model=="lwppp"){
    lwppp_process_list[[name]] <- process_list[[name]]
  } else{
    ihP_LGCP_process_list[[name]] <- process_list[[name]]
  }
}
rm(name)


for (name in names(ihP_LGCP_process_list)){
  stn <- strsplit(name, split="_")[[1]][[3]]
  model <- strsplit(name, split="_")[[1]][[2]]
  X0 <- list_PPP[[stn]]
  fit <- process_list[[name]]
  res   <- gof_refit(fit,   X0, refit,   nsim = 299, model)
  goodness_of_fit[[name]] <- res
}
 # pb at stn 127

# param test by hand
nsim = 299; sigma = 0.05;
type = "pearson"; rmax_L = 0.1; rmax_J = 0.05;
nr = 513; seed = 1

## X0 is your observed pattern
# res_ihP   <- gof_refit(fit_ihP,   X0, refit_ihP,   nsim = 299)
# res_LGCP  <- gof_refit(fit_LGCP,  X0, refit_LGCP,  nsim = 299)
# res_lwppp <- gof_refit(fit_lwppp, X0, refit_lwppp, nsim = 299)
# rbind(ihP = res_ihP$p, LGCP = res_LGCP$p, lwppp = res_lwppp$p)
#
# plot(res_ihP$tests$resid, ylab = "smoothed residual quantile - mean of simulations",
#      xlab = "probability level")           # global-envelope worm plot
# plot(res_ihP$tests$L)
# plot(res_ihP$tests$omnibus_all)
#
# Speed-up: replace the for-loop by parallel::mclapply / future.apply::future_lapply
# (kppm refits dominate the run time).