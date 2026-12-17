###############################################################################
# This code realize a quick check of Baddeley's residual diagnostics and 
# Second-order check with simulation envelopes to test adjustment
#
# Goodness-of-fit for IPP / LGCP / LWPP on narrow strips (1.5 m wide, long axis y)
#
# Two diagnostics, one parametric bootstrap, one global envelope test:
#
#  (A) FIRST ORDER  : Q-Q plot of the smoothed Pearson residual field
#                     (Baddeley et al. 2005): observed quantiles vs. quantiles
#                     expected under the fitted model, estimated by Monte Carlo.
#  (B) SECOND ORDER : inhomogeneous K-function of the pattern PROJECTED on the
#                     long axis (y). Simple, reproducible, 1D. Under a Poisson
#                     process K(t) = 2t, so we test K(t) - 2t.
#
#  Each curve is tested with a global envelope test (GET package, type "erl"),
#  and the two curves are combined in one test (Mrkvicka et al. 2017).
#
# IMPORTANT (parametric bootstrap, Dao & Genton 2014 logic):
#  - simulations come from the FITTED model,
#  - every simulated pattern is RE-FITTED with the refit(fit, Xsim, model),
#  - the statistics of each simulation are computed from ITS OWN refit.
#  Without the refit the test is conservative (data used twice).
#
###############################################################################


### ### ### ### ###
#Load packages ####
### ### ### ### ###
library(spatstat)
library(here)
library(GET)
library(ggplot2)

### ### ### ###
#Load data ####
### ### ### ###
list_PPP <- readRDS(paste(
  here(),"/via3_data_exploration/Data/processed/list_PPP_tuyau_2025.rds",
  sep=""))

process_list <- readRDS(paste(
  here(),"/point_process/Output/process_list.rds",sep=""))

### ### ### ### ###
#Prepare data  ####
### ### ### ### ###

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

# Smoothed Pearson residual field -> vector of pixel values (no NA)
get_resid_values <- function(fit, sigma, eps) {
  res <- tryCatch(residuals(fit, type = "pearson"), error = function(e) NULL)
  # fallback for kppm if residuals.kppm is not available in your version:
  # residuals of the underlying Poisson (first-order) fit.
  #if (is.null(res) && inherits(fit, "kppm"))
  #  res <- tryCatch(residuals(as.ppm(fit), type = "pearson"),
  #                  error = function(e) NULL)
  if (is.null(res)) return(NULL)
  s <- Smooth(res, sigma = sigma, eps = eps)   # same window + eps => same grid
  v <- as.vector(s$v)
  v[is.finite(v)]
}

# Linear intensity (points per metre along y) at the points' y coordinates:
# integrate the fitted 2D intensity over x (width) for each pixel row.
linear_intensity_at <- function(fit, ys, eps) {
  lam <- tryCatch(predict(fit, eps = eps), error = function(e) NULL)
  #if (is.null(lam) && inherits(fit, "kppm"))
  #  lam <- tryCatch(predict(as.ppm(fit), eps = eps), error = function(e) NULL)
  if (is.null(lam) || !is.im(lam)) return(NULL)
  prof <- rowSums(lam$v, na.rm = TRUE) * lam$xstep     # intensity per metre
  approx(lam$yrow, prof, xout = ys, rule = 2)$y
}

# 1D inhomogeneous K on y with translation edge correction, returned as
# K(t) - 2t  (=0 under an inhomogeneous Poisson process).
#   K(t) = sum_{i!=j} 1(d_ij <= t) / ( lam_i * lam_j * (L - d_ij) )
# where (L - d_ij) is the length of the overlap of the window with its shift.
k1_centered <- function(y, lam, L, tvec) {
  n <- length(y)
  if (n < 2 || any(!is.finite(lam)) || any(lam <= 0)) return(NULL)
  d    <- abs(outer(y, y, "-"))
  lam2 <- outer(lam, lam)
  keep <- upper.tri(d) & d <= max(tvec)
  d    <- d[keep]
  w    <- 2 / (lam2[keep] * (L - d))                   # x2: both orderings i,j
  ord  <- order(d)
  cw   <- c(0, cumsum(w[ord]))
  k    <- findInterval(tvec, d[ord])
  cw[k + 1] - 2 * tvec
}

# All statistics for one (fit, pattern) pair. Returns NULL on any problem.
compute_stats <- function(fit, X, ctx) {
  v <- get_resid_values(fit, ctx$sigma, ctx$eps)
  if (is.null(v) || length(v) < 10) return(NULL)
  qq  <- quantile(v, probs = ctx$probs, names = FALSE, type = 7)
  lam <- linear_intensity_at(fit, X$y, ctx$eps)
  if (is.null(lam)) return(NULL)
  k1  <- k1_centered(X$y, lam, ctx$L, ctx$tvec)
  if (is.null(k1) || any(!is.finite(k1)) || any(!is.finite(qq))) return(NULL)
  list(qq = qq, k1 = k1)
}

# p-value from a GET result (NA if unavailable)
get_p <- function(res) {
  p <- tryCatch(as.numeric(attr(res, "p")), error = function(e) NA_real_)
  if (length(p) == 0) NA_real_ else p[1]
}

# Refit function to fit model on simulation
refit <- function(Xsim,fit,model){
  formula <- formula(fit)
  
  # IHP
  if(model == "IHP"){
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
  if(model == "LWPP"){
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
      fit_sim <- ppm(Xsim,formula,
                     covariates = list(
                       im0_kernel_log_scaled = im0_kernel_log_scaled))
    }
  }
  return(fit_sim)
}

# ---------------------------------------------------------------------------
# Main function: one station, all models
# ---------------------------------------------------------------------------
# PPP   : observed ppp (window = plain rectangle, long axis y, metres)
# stn   : station id (used for names)
# fits  : NAMED list, e.g. list(IHP = fit_ihP, LGCP = fit_LGCP, LWPP = fit_lwppp)
# refit : your function refit(fit, Xsim, model) -> fitted object or NULL.
#         `model` receives the NAME used in `fits` ("IHP", "LGCP", "LWPP").
# nsim  : number of simulations (99 => smallest possible p-value is 0.01)
# sigma : smoothing bandwidth (m) of the residual field (default 0.375 m)
# eps   : pixel size (m) -> square pixels (instead of a fixed 128x128 grid)
# probs : quantile levels of the Q-Q curve (denser in the tails on purpose).
#         Using ~100 levels instead of ALL pixels keeps memory low and avoids
#         pretending that ~10^5 strongly dependent pixels are independent.
# t_max : max distance for K1. Default = min(L/4, 10 mean spacings): beyond
#         ~L/4 the edge-corrected estimate becomes unreliable.
# min_pts: simulated patterns with fewer points count as FAILED.
gof_station <- function(PPP, stn, fits, refit,
                        nsim = 99, sigma = 0.375, eps = 0.1,
                        probs = c(0.001, 0.005, seq(0.01, 0.99, by = 0.01),
                                  0.995, 0.999),
                        t_max = NULL, nt = 40, min_pts = 10,
                        type = "erl", alpha = 0.05, seed = 123) {
  
  W   <- Window(PPP)
  L   <- diff(W$yrange)
  if (is.null(t_max)) t_max <- min(L / 4, 10 * L / npoints(PPP))
  tvec <- seq(t_max / nt, t_max, length.out = nt)
  ctx  <- list(sigma = sigma, eps = eps, probs = probs, L = L, tvec = tvec)
  
  out_df <- data.frame(); plots_qq <- list(); plots_k1 <- list()
  
  for (k in seq_along(fits)) {
    model <- names(fits)[k]
    fit   <- fits[[k]]
    tag   <- paste(model, stn, sep = "_")
    message(tag, ": observed statistics")
    
    obs <- compute_stats(fit, PPP, ctx)
    if (is.null(obs)) {
      warning(tag, ": statistics could not be computed on the observed fit.")
      out_df <- rbind(out_df, data.frame(station = stn, model = model,
                                         p_qq = NA, p_k1 = NA, p_combined = NA, failure_rate = NA,
                                         nsim_valid = 0))
      next
    }
    
    sim_qq <- matrix(NA_real_, length(probs), nsim)
    sim_k1 <- matrix(NA_real_, length(tvec),  nsim)
    set.seed(seed + k)                       # independent, reproducible per model
    
    for (i in seq_len(nsim)) {
      # 1) simulate from the FITTED model
      Xs <- tryCatch(simulate(fit, nsim = 1, drop = TRUE),
                     error = function(e) NULL)
      if (inherits(Xs, "solist")) Xs <- Xs[[1]]
      if (is.null(Xs) || npoints(Xs) < min_pts) next          # counted as failure
      # 2) RE-FIT with the exact same procedure (your function)
      fs <- tryCatch(refit(fit = fit, Xsim = Xs, model = model),
                     error = function(e) NULL)
      if (is.null(fs)) next
      # 3) statistics of the simulation come from ITS OWN refit
      st <- tryCatch(compute_stats(fs, Xs, ctx), error = function(e) NULL)
      if (!is.null(st)) { sim_qq[, i] <- st$qq; sim_k1[, i] <- st$k1 }
      rm(Xs, fs, st); gc(FALSE)                                # keep memory low
      if (i %% 10 == 0) message(tag, ": ", i, "/", nsim)
    }
    
    ok         <- colSums(is.na(sim_qq)) == 0 & colSums(is.na(sim_k1)) == 0
    nsim_valid <- sum(ok)
    fail_rate  <- 1 - nsim_valid / nsim
    sim_qq <- sim_qq[, ok, drop = FALSE]
    sim_k1 <- sim_k1[, ok, drop = FALSE]
    
    p_qq <- p_k1 <- p_all <- NA_real_
    if (nsim_valid >= 19) {            # below that the test is meaningless
      # Curve sets: obs = observed curve, sim_m = one column per simulation.
      # ERL ("extreme rank length", Myllymaki et al. 2017) ranks each curve by
      # how extreme it is at ANY of its points, using pointwise ranks. It is
      # rank-based, so it needs no variance estimate (good for noisy Q-Q
      # tails) and gives a global p-value plus a global envelope (lo/hi).
      cs_qq <- create_curve_set(list(r = probs, obs = obs$qq, sim_m = sim_qq))
      cs_k1 <- create_curve_set(list(r = tvec,  obs = obs$k1, sim_m = sim_k1))
      res_qq <- global_envelope_test(cs_qq, type = type, alpha = alpha)
      res_k1 <- global_envelope_test(cs_k1, type = type, alpha = alpha)
      # Combined test over both curves (Mrkvicka et al. 2017): one p-value
      # controlling the type I error across first and second order.
      res_all <- global_envelope_test(list(cs_qq, cs_k1), type = type,
                                      alpha = alpha)
      p_qq <- get_p(res_qq); p_k1 <- get_p(res_k1); p_all <- get_p(res_all)
      
      # Q-Q plot (Baddeley 2005): x = expected quantile (mean of simulations)
      q_mean <- rowMeans(sim_qq)
      d1 <- data.frame(x = q_mean, obs = obs$qq, lo = res_qq$lo, hi = res_qq$hi)
      plots_qq[[tag]] <- ggplot(d1, aes(x)) +
        geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.3) +
        geom_abline(slope = 1, intercept = 0, linetype = 2) +
        geom_line(aes(y = obs), colour = "red") +
        labs(title = paste0(tag, " - Q-Q Pearson residuals (p = ",
                            signif(p_qq, 3), ")"),
             x = "Expected quantile (simulations)",
             y = "Observed quantile")
      
      d2 <- data.frame(t = tvec, obs = obs$k1, lo = res_k1$lo, hi = res_k1$hi)
      plots_k1[[tag]] <- ggplot(d2, aes(t)) +
        geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.3) +
        geom_hline(yintercept = 0, linetype = 2) +
        geom_line(aes(y = obs), colour = "red") +
        labs(title = paste0(tag, " - 1D inhom. K(t)-2t (p = ",
                            signif(p_k1, 3), ")"),
             x = "t (m, along y)", y = "K(t) - 2t")
    } else {
      warning(tag, ": only ", nsim_valid, " valid simulations; test skipped.")
    }
    
    out_df <- rbind(out_df, data.frame(
      station = stn, model = model, p_qq = p_qq, p_k1 = p_k1,
      p_combined = p_all, failure_rate = fail_rate, nsim_valid = nsim_valid))
  }
  list(results = out_df, plots_qq = plots_qq, plots_k1 = plots_k1)
}

### ### ### ### ### ### ###
# Run for all stations ####
### ### ### ### ### ### ###

all_results <- data.frame(); all_qq <- list(); all_k1 <- list()

for (stn in names(list_PPP)){
  fit_IHP  <- process_list[[paste("fit_ihP_",stn,sep="")]]
  fit_LGCP <- process_list[[paste("fit_LGCP_",stn,sep="")]]
  fit_LWPP <- process_list[[paste("fit_lwppp_",stn,sep="")]]
  
  g <- gof_station(PPP=list_PPP[[stn]], stn=stn,
                  fits  = list(IHP  = fit_IHP, 
                               LGCP = fit_LGCP, 
                               LWPP = fit_LWPP),
                  refit = refit,
                  nsim  = 99)
  
  all_results <- rbind(all_results, g$results)
  all_qq <- c(all_qq, g$plots_qq)   # names: IHP_96, LGCP_96, LWPP_96, ...
  all_k1 <- c(all_k1, g$plots_k1)
}

saveRDS(all_results,
        paste(here(),"/point_process/Output/Result_goodness_fit.rds", sep = ""))
saveRDS(all_qq,
        paste(here(),"/point_process/Output/QQ_pearson_residual.rds", sep = ""))
saveRDS(all_k1,
        paste(here(),"/point_process/Output/Envelop_K_1D.rds", sep = ""))


# ---------------------------------------------------------------------------
# TEST by step of the main function
# ---------------------------------------------------------------------------
#PPP=list_PPP[["96"]]; stn="96";
#fits = list(IHP = process_list$fit_ihP_96, LGCP = process_list$fit_LGCP_96,
#LWPP = process_list$fit_lwppp_96); refit;
#nsim = 99; sigma = 0.375; eps = 0.1;
#probs = c(0.001, 0.005, seq(0.01, 0.99, by = 0.01),
#          0.995, 0.999);
#t_max = NULL; nt = 40; min_pts = 10;
#type = "erl"; alpha = 0.05; seed = 123

# g <- gof_station(PPP=list_PPP[["96"]], stn=96,
#                  fits  = list(IHP = process_list$fit_ihP_96, 
#                               LGCP = process_list$fit_LGCP_96, 
#                               LWPP = process_list$fit_lwppp_96),
#                  refit = refit,
#                  nsim  = 99)