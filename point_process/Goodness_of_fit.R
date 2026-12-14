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
library(spatstat)
library(GET)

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

## Prepare data ####
fit <- process_list[["fit_ihP_205"]]
X0 <- list_PPP[["205"]]
model <- "IHP"
refit <- function(Xsim,fit,model){
  formula <- formula(fit)
  fit_sim <- ppm(Xsim,formula)
  return(fit_sim)
}

## Main function ####
## fit   : model fitted to the observed pattern X0
## refit : function(X) returning the SAME model type fitted to a new pattern X.
##         It must redo EVERYTHING you did for the data (including recomputing
##         any covariate that is derived from the point pattern itself).
gof_refit <- function(fit, X0, refit, nsim = 299, sigma = 0.05,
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
  
  out <- vector("list", nsim)
  for (i in seq_len(nsim)) {
    out[[i]] <- tryCatch({
      fi <- refit(Xsim[[i]],fit,"IHP")
      if (is.null(fi)) NULL else one(Xsim[[i]], fi)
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
  list(tests = tests, p = p, n_valid = length(out))
}

## Refit functions (one per model) ####
## Refit exactly as for the data. Adapt the calls to YOUR model specifications.
refit_ihP <- function(X) ppm(X, formula(fit_ihP))

refit_LGCP <- function(X) {
  if (npoints(X) <= 4) return(NULL)
  kppm(X, trend = formula(fit_LGCP), clusters = "LGCP",
       model = "matern", nu = 0.3)          # same settings as fit_LGCP
}

refit_lwppp <- function(X) {
  ## 1. recompute the covariate/offset (local K minus CSR value) FROM X
  ## 2. fit the Poisson model with that covariate/offset
  stop("fill in: recompute the data-derived covariate from X, then fit")
}

## Run ####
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