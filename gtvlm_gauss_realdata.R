# ==============================================================================
# STANDALONE R TOOLKIT: GAUSSIAN-RATE GENERALIZED TIME-VARYING LOGISTIC MODEL
#                       (GTVLM) FOR REAL-DATA FITTING & FORECASTING
# ==============================================================================
# Extracted and adapted from: R_Code_BMB_refactored.R
# Manuscript: "A Logistic Growth Model with a Gaussian Time-Varying Rate for
#              Adapting Cell and Microbial Populations"
# Authors:    Redouane Betrouni & Tewfik Kernane
#
# Purpose:
#   User-ready, self-contained R script exclusively for the Gaussian-rate GTVLM:
#     dy/dt = r(t) * y(t) * (1 - y(t) / K),
#     r(t)  = A * exp(-0.5 * ((t - t0) / sigma)^2)
#
#   Given any real-data vectors (time, response), the main interface
#   gtvlm_fit_forecast() performs:
#     1. Numerically stable bounded multi-start NLS estimation (LHS + nlminb)
#        via overflow-free logit-linearization and strict convergence filtering.
#     2. Computation of derived mathematical & biological characteristics
#        (K_eff, saturation ratio rho, unique inflection point t*, peak velocity,
#        characteristic doubling times, and parametric/empirical AUC).
#     3. Computation of goodness-of-fit and penalized information criteria
#        (MSE, RMSE, MAE, R^2, Adjusted R^2, AIC, BIC, AICc).
#     4. Multi-step ahead forecasting controlled by h.ahead (e.g., h.ahead = 4),
#        or arbitrary user-specified future_times, with optional parametric
#        residual bootstrap confidence bands.
#     5. Publication-quality ggplot2 visualization of observed real data,
#        fitted Gaussian-rate GTVLM curve, and future predictions (plus
#        optional plot of the inferred latent growth rate r(t)).
#
# Required CRAN package: ggplot2 (plus base R: stats, parallel)
# ==============================================================================

library(ggplot2)


# ##############################################################################
# SECTION 1: CORE GAUSSIAN-RATE GTVLM ANALYTICAL FUNCTIONS
#            (Extracted from R_Code_BMB_refactored.R)
# ##############################################################################

# Gaussian intrinsic growth rate r(t)
gtvlm_rate <- function(t, A, t0, sigma) {
  A * exp(-0.5 * ((t - t0) / sigma)^2)
}

# Cumulative growth integral R(t) = int_0^t r(tau) dtau (cancellation-safe form)
gtvlm_cum_rate <- function(t, A, t0, sigma) {
  A * sqrt(2 * pi) * sigma * (pnorm((t - t0) / sigma) - pnorm(-t0 / sigma))
}

# Overflow-free evaluation of y(t) via logit-linearization (Proposition 2)
gtvlm_gauss <- function(t, K, y0, A, t0, sigma) {
  if (any(c(K, y0, A, sigma) <= 0) || y0 >= K) return(rep(NA_real_, length(t)))
  R_t <- gtvlm_cum_rate(t, A, t0, sigma)
  K * plogis(log(y0 / (K - y0)) + R_t)
}

# Closed-form inverse function t(y) for y in [y0, K_eff) (Proposition 4)
gtvlm_inverse <- function(y, K, y0, A, t0, sigma) {
  R_inf <- A * sqrt(2 * pi) * sigma * pnorm(t0 / sigma)
  K_eff <- K * plogis(log(y0 / (K - y0)) + R_inf)
  if (any(y < y0 | y >= K_eff)) stop("Target y must lie in [y0, K_eff).")
  prob <- pnorm(-t0 / sigma) +
    log((y * (K - y0)) / (y0 * (K - y))) / (A * sqrt(2 * pi) * sigma)
  prob <- pmin(pmax(prob, 0), 1)
  t0 + sigma * qnorm(prob)
}

# Derive all theoretical & biological quantities (Propositions 1-4, Theorem 1, Corollary 1)
gtvlm_properties <- function(K, y0, A, t0, sigma, T_auc = NULL) {
  K <- unname(K); y0 <- unname(y0); A <- unname(A); t0 <- unname(t0); sigma <- unname(sigma)
  R_inf <- A * sqrt(2 * pi) * sigma * pnorm(t0 / sigma)
  K_eff <- K * plogis(log(y0 / (K - y0)) + R_inf)
  rho   <- K_eff / K
  y_t0  <- gtvlm_gauss(t0, K, y0, A, t0, sigma)

  # Unique inflection point via g(t) = r(t)*(1 - 2*y(t)/K) - (t - t0)/sigma^2 = 0
  g_fun <- function(t) {
    rt <- gtvlm_rate(t, A, t0, sigma)
    yt <- gtvlm_gauss(t, K, y0, A, t0, sigma)
    rt * (1 - 2 * yt / K) - (t - t0) / (sigma^2)
  }

  t_star <- NA_real_; y_star <- NA_real_; peak_vel <- NA_real_
  if (is.finite(g_fun(0)) && g_fun(0) > 0) {
    upper <- max(t0 + 6 * sigma, 10)
    while (is.finite(g_fun(upper)) && g_fun(upper) > 0 && upper < 1e6) upper <- upper * 2
    if (is.finite(g_fun(upper)) && g_fun(upper) <= 0) {
      t_star   <- uniroot(g_fun, interval = c(0, upper), tol = 1e-10)$root
      y_star   <- gtvlm_gauss(t_star, K, y0, A, t0, sigma)
      peak_vel <- gtvlm_rate(t_star, A, t0, sigma) * y_star * (1 - y_star / K)
    }
  }

  # Exact Proposition 4 existence condition: y0 <= K/2 < K_eff
  t_half_K <- if (y0 <= K / 2 && K_eff > K / 2) {
    if (abs(y0 - K / 2) < 1e-12) 0 else gtvlm_inverse(K / 2, K, y0, A, t0, sigma)
  } else {
    NA_real_
  }
  t_half_Keff <- if (y0 <= K_eff / 2) {
    if (abs(y0 - K_eff / 2) < 1e-12) 0 else gtvlm_inverse(K_eff / 2, K, y0, A, t0, sigma)
  } else {
    NA_real_
  }
  t_dt_init <- if (2 * y0 < K_eff) gtvlm_inverse(2 * y0, K, y0, A, t0, sigma) else NA_real_
  t_dt_min  <- log(2) / gtvlm_rate(max(0, t0), A, t0, sigma)

  auc_val <- if (!is.null(T_auc) && is.finite(T_auc) && T_auc > 0) {
    tryCatch(
      integrate(function(u) gtvlm_gauss(u, K, y0, A, t0, sigma), lower = 0, upper = T_auc)$value,
      error = function(e) NA_real_
    )
  } else {
    NA_real_
  }

  list(
    R_inf = R_inf,
    K_eff = K_eff,
    saturation_ratio = rho,
    y_at_t0 = y_t0,
    t_inflection = t_star,
    y_inflection = y_star,
    rel_inflection_height = y_star / K,
    peak_velocity = peak_vel,
    t_half_K = t_half_K,
    t_half_Keff = t_half_Keff,
    t_doubling_init = t_dt_init,
    t_doubling_min = t_dt_min,
    auc = auc_val
  )
}


# ##############################################################################
# SECTION 2: OPTIMIZATION, DIAGNOSTICS & EVALUATION METRICS
#            (Extracted from R_Code_BMB_refactored.R)
# ##############################################################################

# Zero-dependency Latin Hypercube Sampler over box bounds
lhs_design <- function(n, lower, upper, seed = 42) {
  set.seed(seed)
  d <- length(lower)
  mat <- matrix(NA_real_, nrow = n, ncol = d)
  for (j in seq_len(d)) {
    perm <- sample.int(n)
    u <- (perm - runif(n)) / n
    mat[, j] <- lower[j] + u * (upper[j] - lower[j])
  }
  colnames(mat) <- names(lower)
  mat
}

# Fit metrics under standard Gaussian likelihood (k = q + 1) or constant-free convention
compute_metrics <- function(observed, predicted, n_params,
                            convention = c("standard", "paper")) {
  convention <- match.arg(convention)
  n <- length(observed)
  res <- observed - predicted
  sse <- sum(res^2)
  mse <- sse / n
  rmse <- sqrt(mse)
  mae <- mean(abs(res))
  tss <- sum((observed - mean(observed))^2)
  r2 <- if (tss > 0) 1 - sse / tss else NA_real_
  adj_r2 <- if (!is.na(r2) && (n - n_params - 1L) > 0L) {
    1 - (1 - r2) * (n - 1) / (n - n_params - 1)
  } else {
    NA_real_
  }

  if (convention == "standard") {
    k_ll <- n_params + 1L
    aic  <- n * log(mse) + n * (log(2 * pi) + 1) + 2 * k_ll
    bic  <- n * log(mse) + n * (log(2 * pi) + 1) + k_ll * log(n)
    aicc <- if (n - k_ll - 1 > 0) aic + (2 * k_ll * (k_ll + 1)) / (n - k_ll - 1) else NA_real_
  } else {
    aic  <- n * log(mse) + 2 * n_params
    bic  <- n * log(mse) + n_params * log(n)
    aicc <- if (n - n_params - 1 > 0) aic + (2 * n_params * (n_params + 1)) / (n - n_params - 1) else NA_real_
  }

  data.frame(
    MSE = mse,
    RMSE = rmse,
    MAE = mae,
    R2 = r2,
    Adj_R2 = adj_r2,
    AIC = aic,
    BIC = bic,
    AICc = aicc
  )
}

# Check whether an optimum sits on a box boundary
check_bound_hit <- function(par, lower, upper, rel_tol = 1e-5) {
  span <- pmax(abs(upper - lower), 1e-12)
  near_lo <- (par - lower) <= rel_tol * span
  near_hi <- (upper - par) <= rel_tol * span
  setNames(near_lo | near_hi, names(lower))
}

# Bounded nlminb multi-start with strict preference for converged starts
run_nlminb_multistart <- function(starts, obj_fn, lower, upper, iter_max = 1000L) {
  best_conv_obj <- Inf; best_conv_fit <- NULL; n_conv <- 0L
  best_any_obj  <- Inf; best_any_fit  <- NULL

  for (i in seq_len(nrow(starts))) {
    fi <- tryCatch(
      nlminb(as.numeric(starts[i, ]), obj_fn,
             lower = as.numeric(lower), upper = as.numeric(upper),
             control = list(iter.max = iter_max, eval.max = 2L * iter_max, rel.tol = 1e-10)),
      error = function(e) NULL
    )
    if (!is.null(fi) && is.finite(fi$objective) && fi$objective < 1e29) {
      if (fi$objective < best_any_obj) {
        best_any_obj <- fi$objective; best_any_fit <- fi
      }
      if (fi$convergence == 0L) {
        n_conv <- n_conv + 1L
        if (fi$objective < best_conv_obj) {
          best_conv_obj <- fi$objective; best_conv_fit <- fi
        }
      }
    }
  }

  if (!is.null(best_conv_fit)) {
    return(list(fit = best_conv_fit, n_converged = n_conv, converged = TRUE))
  }
  if (!is.null(best_any_fit)) {
    warning("No nlminb start achieved convergence == 0; returning best finite iterate.")
    return(list(fit = best_any_fit, n_converged = 0L, converged = FALSE))
  }
  stop("All multi-start optimization attempts failed.")
}

# Fit Gaussian-Rate GTVLM (free or fixed K, identity or log error scale)
fit_gtvlm_unified <- function(time, response,
                              t_origin = min(time),
                              K_fixed = NULL,
                              error_scale = c("identity", "log"),
                              scale_factor = 1,
                              n_starts = 40L,
                              warm_start = NULL,
                              iter_max = 1000L,
                              K_upper_mult = 5.0,
                              seed = 42) {
  error_scale <- match.arg(error_scale)
  t_rel <- as.numeric(time) - t_origin
  y_raw <- as.numeric(response)
  if (error_scale == "log" && any(y_raw <= 0)) {
    stop("error_scale = 'log' requires strictly positive response values.")
  }

  y_sc   <- y_raw / scale_factor
  n      <- length(y_sc)
  t_span <- max(t_rel)
  if (t_span <= 0) stop("Time vector must contain at least two distinct values.")
  y_max  <- max(y_sc)
  y0_bar <- max(mean(y_sc[t_rel == min(t_rel)]), 1e-4)

  loss_fn <- function(pred_sc) {
    if (any(!is.finite(pred_sc)) || any(pred_sc <= 0)) return(1e30)
    if (error_scale == "log") sum((log(y_sc) - log(pred_sc))^2) else sum((y_sc - pred_sc)^2)
  }

  if (!is.null(K_fixed)) {
    K_sc  <- K_fixed / scale_factor
    lower <- c(p0 = 1e-4, A = 0.01, t0 = -1.0 * t_span, sigma = max(t_span / 50, 1e-3))
    upper <- c(p0 = min(0.50, max(0.25, 3.0 * y0_bar / K_sc)), A = 10 / max(t_span / n, 1e-3),
               t0 = 2.5 * t_span, sigma = 4.0 * t_span)
    n_p   <- 4L
    obj_fn <- function(par) loss_fn(gtvlm_gauss(t_rel, K_sc, par[1] * K_sc, par[2], par[3], par[4]))
  } else {
    lower <- c(K = y_max * 0.8, p0 = 1e-6, A = 1e-4,
               t0 = -0.25 * t_span, sigma = max(t_span / 50, 1e-3))
    upper <- c(K = y_max * K_upper_mult, p0 = min(0.95, max(0.50, (2.0 * y0_bar) / y_max)),
               A = 10 / max(t_span / n, 1e-3), t0 = 1.25 * t_span, sigma = 3.0 * t_span)
    n_p   <- 5L
    obj_fn <- function(par) loss_fn(gtvlm_gauss(t_rel, par[1], par[2] * par[1], par[3], par[4], par[5]))
  }

  starts <- lhs_design(n_starts, lower, upper, seed = seed)
  if (!is.null(warm_start)) {
    ws <- pmin(pmax(as.numeric(warm_start), lower + 1e-7), upper - 1e-7)
    starts <- rbind(ws, starts)
  }

  opt <- run_nlminb_multistart(starts, obj_fn, lower, upper, iter_max = iter_max)
  ph  <- setNames(opt$fit$par, names(lower))
  hit <- check_bound_hit(ph, lower, upper)

  if (!is.null(K_fixed)) {
    coefs <- c(K = K_fixed, y0 = ph["p0"] * K_fixed, A = ph["A"], t0 = ph["t0"], sigma = ph["sigma"])
  } else {
    K_hat <- ph["K"] * scale_factor
    coefs <- c(K = K_hat, y0 = ph["p0"] * K_hat, A = ph["A"], t0 = ph["t0"], sigma = ph["sigma"])
  }
  names(coefs) <- c("K", "y0", "A", "t0", "sigma")

  fitted_raw <- gtvlm_gauss(t_rel, coefs["K"], coefs["y0"], coefs["A"], coefs["t0"], coefs["sigma"])
  props      <- gtvlm_properties(coefs["K"], coefs["y0"], coefs["A"], coefs["t0"], coefs["sigma"], T_auc = t_span)
  met_est    <- if (error_scale == "log") compute_metrics(log(y_raw), log(fitted_raw), n_p) else compute_metrics(y_raw, fitted_raw, n_p)
  met_raw    <- compute_metrics(y_raw, fitted_raw, n_p)

  list(
    model = "gtvlm_gauss", par_internal = ph, coefficients = coefs,
    bounds = list(lower = lower, upper = upper), bound_hit = hit,
    K_fixed = K_fixed, error_scale = error_scale, scale_factor = scale_factor,
    K_upper_mult = K_upper_mult,
    n_params = n_p, t_origin = t_origin, time = as.numeric(time), time_rel = t_rel,
    response = y_raw, fitted = fitted_raw, residuals = y_raw - fitted_raw,
    sse_raw = sum((y_raw - fitted_raw)^2), n_converged = opt$n_converged,
    converged = opt$converged, properties = props,
    metrics_est = met_est, metrics_raw = met_raw
  )
}


# ##############################################################################
# SECTION 3: FORECASTING, BOOTSTRAP UNCERTAINTY & PLOTTING UTILITIES
# ##############################################################################

# Generate future predictions for h.ahead steps (or custom future_times)
predict_gtvlm <- function(fit_obj, h.ahead = 4L, dt = NULL, future_times = NULL) {
  u_times <- sort(unique(fit_obj$time))
  if (!is.null(future_times)) {
    t_fut <- as.numeric(future_times)
  } else {
    h.ahead <- as.integer(h.ahead)
    if (is.na(h.ahead) || h.ahead < 0L) stop("h.ahead must be a non-negative integer.")
    if (h.ahead == 0L) return(NULL)
    step_dt <- if (is.null(dt)) median(diff(u_times)) else as.numeric(dt)
    if (!is.finite(step_dt) || step_dt <= 0) stop("Step size dt must be strictly positive.")
    t_fut <- max(u_times) + seq_len(h.ahead) * step_dt
  }

  t_fut_rel <- t_fut - fit_obj$t_origin
  cc <- fit_obj$coefficients
  y_pred <- gtvlm_gauss(t_fut_rel, cc["K"], cc["y0"], cc["A"], cc["t0"], cc["sigma"])
  r_pred <- gtvlm_rate(t_fut_rel, cc["A"], cc["t0"], cc["sigma"])

  data.frame(
    step        = seq_along(t_fut),
    time        = t_fut,
    time_rel    = t_fut_rel,
    predicted   = y_pred,
    growth_rate = r_pred
  )
}

# Parametric residual bootstrap for parameters, curve, future predictions, and r(t)
bootstrap_gtvlm <- function(fit_obj, t_eval_grid, pred_times = NULL,
                            B = 200L, conf_level = 0.95, n_starts = 10L,
                            parallel_boot = FALSE, seed = 2026) {
  n <- length(fit_obj$response)
  alpha_lo <- (1 - conf_level) / 2
  alpha_hi <- 1 - alpha_lo
  t_eval_rel <- t_eval_grid - fit_obj$t_origin
  t_pred_rel <- if (!is.null(pred_times)) pred_times - fit_obj$t_origin else NULL

  if (fit_obj$error_scale == "log") {
    sd_eps <- sqrt(sum((log(fit_obj$response) - log(fit_obj$fitted))^2) / (n - fit_obj$n_params))
  } else {
    sd_eps <- sqrt(fit_obj$sse_raw / (n - fit_obj$n_params))
  }

  one_boot <- function(b) {
    set.seed(seed + b)
    y_sim <- if (fit_obj$error_scale == "log") {
      fit_obj$fitted * exp(rnorm(n, 0, sd_eps))
    } else {
      fit_obj$fitted + rnorm(n, 0, sd_eps)
    }

    fb <- tryCatch(
      fit_gtvlm_unified(
        time = fit_obj$time, response = y_sim,
        t_origin = fit_obj$t_origin, K_fixed = fit_obj$K_fixed,
        error_scale = fit_obj$error_scale, scale_factor = fit_obj$scale_factor,
        n_starts = n_starts, warm_start = fit_obj$par_internal,
        iter_max = 600L, K_upper_mult = fit_obj$K_upper_mult,
        seed = seed + b
      ),
      error = function(e) NULL
    )
    if (is.null(fb)) return(NULL)
    cc <- fb$coefficients
    pr <- fb$properties
    list(
      par = c(
        K = unname(cc["K"]), y0 = unname(cc["y0"]), A = unname(cc["A"]),
        t0 = unname(cc["t0"]) + fit_obj$t_origin, sigma = unname(cc["sigma"]),
        K_eff = unname(pr$K_eff), saturation_ratio = unname(pr$saturation_ratio),
        t_inflection = unname(pr$t_inflection) + fit_obj$t_origin,
        peak_velocity = unname(pr$peak_velocity),
        t_doubling_min = unname(pr$t_doubling_min)
      ),
      y_grid = gtvlm_gauss(t_eval_rel, cc["K"], cc["y0"], cc["A"], cc["t0"], cc["sigma"]),
      r_grid = gtvlm_rate(t_eval_rel, cc["A"], cc["t0"], cc["sigma"]),
      y_pred = if (!is.null(t_pred_rel)) {
        gtvlm_gauss(t_pred_rel, cc["K"], cc["y0"], cc["A"], cc["t0"], cc["sigma"])
      } else {
        NULL
      }
    )
  }

  if (parallel_boot && B >= 50L && requireNamespace("parallel", quietly = TRUE)) {
    n_cores <- max(1L, min(parallel::detectCores() - 1L, B))
    cl <- parallel::makeCluster(n_cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterExport(
      cl,
      varlist = c("gtvlm_rate", "gtvlm_cum_rate", "gtvlm_gauss", "gtvlm_inverse",
                  "gtvlm_properties", "lhs_design", "compute_metrics",
                  "check_bound_hit", "run_nlminb_multistart", "fit_gtvlm_unified"),
      envir = .GlobalEnv
    )
    parallel::clusterExport(
      cl,
      varlist = c("fit_obj", "n", "sd_eps", "t_eval_rel", "t_pred_rel",
                  "n_starts", "seed"),
      envir = environment()
    )
    boot_list <- parallel::parLapply(cl, seq_len(B), one_boot)
    parallel::stopCluster(cl); on.exit(NULL)
  } else {
    boot_list <- lapply(seq_len(B), one_boot)
  }

  ok <- !vapply(boot_list, is.null, logical(1))
  if (!any(ok)) stop("All bootstrap replications failed.")

  boot_par <- do.call(rbind, lapply(boot_list[ok], `[[`, "par"))
  boot_y   <- do.call(rbind, lapply(boot_list[ok], `[[`, "y_grid"))
  boot_r   <- do.call(rbind, lapply(boot_list[ok], `[[`, "r_grid"))

  pred_ci <- if (!is.null(t_pred_rel)) {
    boot_yp <- do.call(rbind, lapply(boot_list[ok], `[[`, "y_pred"))
    data.frame(
      lower = apply(boot_yp, 2, quantile, probs = alpha_lo, na.rm = TRUE),
      upper = apply(boot_yp, 2, quantile, probs = alpha_hi, na.rm = TRUE)
    )
  } else {
    NULL
  }

  list(
    n_valid    = sum(ok),
    conf_level = conf_level,
    ci_params  = t(apply(boot_par, 2, quantile, probs = c(alpha_lo, 0.5, alpha_hi), na.rm = TRUE)),
    grid_ci    = data.frame(
      time       = t_eval_grid,
      y_lower    = apply(boot_y, 2, quantile, probs = alpha_lo, na.rm = TRUE),
      y_upper    = apply(boot_y, 2, quantile, probs = alpha_hi, na.rm = TRUE),
      rate_lower = apply(boot_r, 2, quantile, probs = alpha_lo, na.rm = TRUE),
      rate_upper = apply(boot_r, 2, quantile, probs = alpha_hi, na.rm = TRUE)
    ),
    pred_ci    = pred_ci
  )
}

# Plot real data, fitted Gaussian-rate GTVLM curve, and h.ahead future predictions
plot_gtvlm <- function(fit_obj, pred_df = NULL, boot_obj = NULL,
                       show_Keff = TRUE, show_metrics_subtitle = TRUE,
                       xlab = "Time", ylab = "Response",
                       title = "Gaussian-Rate GTVLM Fit and Forecast",
                       base_size = 12) {
  cc <- fit_obj$coefficients
  t_min <- min(fit_obj$time)
  t_max <- max(fit_obj$time)
  has_forecast <- !is.null(pred_df) && nrow(pred_df) > 0L

  # Dense curve over observed horizon
  t_obs_grid <- seq(t_min, t_max, length.out = 250L)
  df_fit_line <- data.frame(
    time   = t_obs_grid,
    value  = gtvlm_gauss(t_obs_grid - fit_obj$t_origin, cc["K"], cc["y0"], cc["A"], cc["t0"], cc["sigma"]),
    Series = "Fitted GTVLM"
  )

  # Dense curve over forecast horizon (if h.ahead > 0)
  if (has_forecast) {
    t_fut_end  <- max(pred_df$time)
    t_fut_grid <- seq(t_max, t_fut_end, length.out = 100L)
    df_fut_line <- data.frame(
      time   = t_fut_grid,
      value  = gtvlm_gauss(t_fut_grid - fit_obj$t_origin, cc["K"], cc["y0"], cc["A"], cc["t0"], cc["sigma"]),
      Series = "Forecast"
    )
    df_lines <- rbind(df_fit_line, df_fut_line)
    df_lines$Series <- factor(df_lines$Series, levels = c("Fitted GTVLM", "Forecast"))
  } else {
    df_lines <- df_fit_line
    df_lines$Series <- factor(df_lines$Series, levels = "Fitted GTVLM")
  }

  df_obs <- data.frame(time = fit_obj$time, response = fit_obj$response)

  # Build plot
  p <- ggplot()

  # Optional bootstrap confidence band
  if (!is.null(boot_obj) && !is.null(boot_obj$grid_ci)) {
    gci <- boot_obj$grid_ci
    gci_obs <- gci[gci$time <= t_max + 1e-12, , drop = FALSE]
    p <- p + geom_ribbon(
      data = gci_obs, aes(x = time, ymin = y_lower, ymax = y_upper),
      fill = "#CFE2F3", alpha = 0.75
    )
    if (has_forecast) {
      gci_fut <- gci[gci$time >= t_max - 1e-12, , drop = FALSE]
      p <- p + geom_ribbon(
        data = gci_fut, aes(x = time, ymin = y_lower, ymax = y_upper),
        fill = "#FADBD8", alpha = 0.75
      )
    }
  }

  # Optional effective carrying capacity reference line (only if visually proportionate)
  K_eff_val <- unname(fit_obj$properties$K_eff)
  y_plot_max <- max(c(df_obs$response, df_lines$value), na.rm = TRUE)
  if (show_Keff && is.finite(K_eff_val) && K_eff_val <= 1.35 * y_plot_max) {
    p <- p +
      geom_hline(yintercept = K_eff_val, linetype = "dotted", color = "#4D4D4D", linewidth = 0.6) +
      annotate(
        "text", x = t_min, y = K_eff_val,
        label = sprintf("K_eff = %.4g", K_eff_val),
        hjust = 0, vjust = -0.4, size = 3.4, color = "#333333"
      )
  }

  # Forecast origin vertical separator
  if (has_forecast) {
    p <- p + geom_vline(xintercept = t_max, linetype = "dotted", color = "#666666", linewidth = 0.7)
  }

  # Fitted & forecast curves
  p <- p +
    geom_line(data = df_lines, aes(x = time, y = value, color = Series, linetype = Series),
              linewidth = 1.0) +
    geom_point(data = df_obs, aes(x = time, y = response),
               color = "#1A1A1A", shape = 16, size = 2.1)

  # Highlight exact h.ahead forecast points
  if (has_forecast) {
    p <- p + geom_point(
      data = pred_df, aes(x = time, y = predicted),
      color = "#B22222", fill = "#F5B7B1", shape = 23, size = 2.8, stroke = 0.9
    )
  }

  col_map <- c("Fitted GTVLM" = "#1F4E79", "Forecast" = "#B22222")
  lty_map <- c("Fitted GTVLM" = "solid",   "Forecast" = "dashed")

  met <- fit_obj$metrics_raw
  sub_txt <- if (show_metrics_subtitle) {
    sprintf("R^2 = %.4f | RMSE = %.4g | AIC = %.2f | BIC = %.2f | K_eff = %.4g",
            met$R2, met$RMSE, met$AIC, met$BIC, K_eff_val)
  } else {
    NULL
  }

  p +
    scale_color_manual(values = col_map[levels(df_lines$Series)]) +
    scale_linetype_manual(values = lty_map[levels(df_lines$Series)]) +
    theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position  = "bottom",
      legend.title     = element_blank(),
      plot.subtitle    = element_text(size = base_size - 2, color = "#333333")
    ) +
    labs(title = title, subtitle = sub_txt, x = xlab, y = ylab)
}

# Plot inferred Gaussian intrinsic growth rate r(t) across observed + forecast window
plot_gtvlm_rate <- function(fit_obj, pred_df = NULL, boot_obj = NULL,
                            xlab = "Time", ylab = "Intrinsic Growth Rate r(t)",
                            title = "Inferred Gaussian Intrinsic Growth Rate r(t)",
                            base_size = 12) {
  cc <- fit_obj$coefficients
  t_min <- min(fit_obj$time)
  t_max <- max(fit_obj$time)
  t_end <- if (!is.null(pred_df) && nrow(pred_df) > 0L) max(pred_df$time) else t_max

  t_grid <- seq(t_min, t_end, length.out = 300L)
  df_rate <- data.frame(
    time = t_grid,
    rate = gtvlm_rate(t_grid - fit_obj$t_origin, cc["A"], cc["t0"], cc["sigma"])
  )

  t0_orig     <- unname(cc["t0"]) + fit_obj$t_origin
  t_star_orig <- unname(fit_obj$properties$t_inflection) + fit_obj$t_origin

  p <- ggplot(df_rate, aes(x = time, y = rate))
  if (!is.null(boot_obj) && !is.null(boot_obj$grid_ci)) {
    p <- p + geom_ribbon(
      data = boot_obj$grid_ci,
      aes(x = time, ymin = rate_lower, ymax = rate_upper),
      inherit.aes = FALSE, fill = "#CFE2F3", alpha = 0.75
    )
  }
  p <- p + geom_line(color = "#1F4E79", linewidth = 1.05)

  if (!is.null(pred_df) && nrow(pred_df) > 0L) {
    p <- p + geom_vline(xintercept = t_max, linetype = "dotdash", color = "#666666", linewidth = 0.65)
  }
  if (is.finite(t0_orig) && t0_orig >= t_min && t0_orig <= t_end) {
    p <- p + geom_vline(xintercept = t0_orig, linetype = "dashed", color = "#B22222", linewidth = 0.8)
  }
  if (is.finite(t_star_orig) && t_star_orig >= t_min && t_star_orig <= t_end) {
    p <- p + geom_vline(xintercept = t_star_orig, linetype = "dotted", color = "#1E7A1E", linewidth = 0.9)
  }

  p +
    theme_bw(base_size = base_size) +
    theme(panel.grid.minor = element_blank()) +
    labs(title = title, x = xlab, y = ylab)
}


# ##############################################################################
# SECTION 4: MAIN USER-FACING INTERFACE FOR REAL DATA
# ##############################################################################

#' Fit Gaussian-Rate GTVLM to Real Data, Compute All Metrics, Forecast, and Plot
#'
#' @param time Numeric vector of observation times (regular or irregular).
#' @param response Numeric vector of observed population sizes / counts / OD values.
#' @param h.ahead Non-negative integer: number of future time steps to predict (default = 4).
#' @param dt Optional positive forecast step size (default: median step of unique times).
#' @param future_times Optional numeric vector of custom future timepoints (overrides h.ahead/dt).
#' @param K_fixed Optional known carrying capacity K (default = NULL estimates K freely).
#' @param error_scale "identity" (additive NLS) or "log" (multiplicative/log-scale NLS).
#' @param scale_factor Optional numeric divisor for numerical stability on large counts
#'                     (default = NULL auto-scales when max(response) > 1e4).
#' @param n_starts Number of Latin hypercube multi-starts for nlminb (default = 40).
#' @param iter_max Maximum nlminb iterations per start (default = 1000).
#' @param K_upper_mult Upper bound multiplier on K relative to max(response) (default = 5.0).
#' @param seed Random seed for reproducible LHS starts (default = 42).
#' @param conf_band Logical: compute parametric residual bootstrap CIs? (default = FALSE).
#' @param B_boot Number of bootstrap replicates when conf_band = TRUE (default = 200).
#' @param conf_level Confidence level for bootstrap intervals (default = 0.95).
#' @param parallel_boot Logical: parallelize bootstrap across CPU cores? (default = FALSE).
#' @param show_Keff Logical: draw horizontal K_eff reference line on plot? (default = TRUE).
#' @param plot Logical: display trajectory + forecast plot? (default = TRUE).
#' @param plot_rate Logical: also display inferred growth rate r(t) plot? (default = FALSE).
#' @param xlab,ylab,title Plot axis labels and title.
#' @param save_plot Optional file path (e.g., "gtvlm_forecast.eps" or ".png") to save plot.
#' @param verbose Logical: print formatted estimation, metrics, and forecast tables? (default = TRUE).
#'
#' @return Invisible list of class "gtvlm_result" containing parameter estimates,
#'         derived properties, goodness-of-fit metrics, future predictions,
#'         optional bootstrap CIs, and ggplot2 objects.
gtvlm_fit_forecast <- function(time, response,
                               h.ahead = 4L,
                               dt = NULL,
                               future_times = NULL,
                               K_fixed = NULL,
                               error_scale = c("identity", "log"),
                               scale_factor = NULL,
                               n_starts = 40L,
                               iter_max = 1000L,
                               K_upper_mult = 5.0,
                               seed = 42,
                               conf_band = FALSE,
                               B_boot = 200L,
                               conf_level = 0.95,
                               parallel_boot = FALSE,
                               show_Keff = TRUE,
                               plot = TRUE,
                               plot_rate = FALSE,
                               xlab = "Time",
                               ylab = "Response",
                               title = "Gaussian-Rate GTVLM Fit and Forecast",
                               save_plot = NULL,
                               verbose = TRUE) {
  error_scale <- match.arg(error_scale)
  if (length(time) != length(response)) {
    stop("'time' and 'response' must have the same length.")
  }

  ok <- is.finite(time) & is.finite(response)
  if (!all(ok)) {
    warning(sprintf("Removed %d non-finite (NA/NaN/Inf) observation(s).", sum(!ok)))
    time     <- time[ok]
    response <- response[ok]
  }
  if (length(time) < 6L) {
    warning("Fewer than 6 observations supplied; parameter estimates may be weakly identified.")
  }

  # Auto-scale very large responses internally for numerical conditioning
  if (is.null(scale_factor)) {
    y_hi <- max(abs(response))
    scale_factor <- if (y_hi > 1e4) 10^floor(log10(y_hi)) else 1
  }

  # 1. Fit Gaussian-rate GTVLM via bounded LHS multi-start NLS
  fit <- fit_gtvlm_unified(
    time = time, response = response,
    t_origin = min(time), K_fixed = K_fixed,
    error_scale = error_scale, scale_factor = scale_factor,
    n_starts = n_starts, iter_max = iter_max,
    K_upper_mult = K_upper_mult, seed = seed
  )

  # 2. Compute h.ahead future predictions
  preds <- predict_gtvlm(fit, h.ahead = h.ahead, dt = dt, future_times = future_times)

  # 3. Optional parametric residual bootstrap CIs
  boot_obj <- NULL
  if (isTRUE(conf_band)) {
    t_end <- if (!is.null(preds)) max(preds$time) else max(fit$time)
    t_grid <- seq(min(fit$time), t_end, length.out = 200L)
    boot_obj <- bootstrap_gtvlm(
      fit, t_eval_grid = t_grid,
      pred_times = if (!is.null(preds)) preds$time else NULL,
      B = B_boot, conf_level = conf_level,
      parallel_boot = parallel_boot, seed = seed + 1000L
    )
    if (!is.null(preds) && !is.null(boot_obj$pred_ci)) {
      preds$lower <- boot_obj$pred_ci$lower
      preds$upper <- boot_obj$pred_ci$upper
    }
  }

  # 4. Assemble clean summary tables (original time scale + relative time scale)
  cc <- fit$coefficients
  pr <- fit$properties
  t0_orig <- unname(cc["t0"]) + fit$t_origin
  t_star_orig <- unname(pr$t_inflection) + fit$t_origin

  # Empirical trapezoidal AUC over unique sorted mean times
  ord_u <- tapply(fit$response, fit$time, mean)
  tu <- as.numeric(names(ord_u)); yu <- as.numeric(ord_u)
  emp_auc <- sum(diff(tu) * (head(yu, -1) + tail(yu, -1)) / 2)

  param_tbl <- data.frame(
    Parameter = c("K", "y0", "A", "t0 (rel)", "t0 (orig)", "sigma"),
    Estimate  = c(unname(cc["K"]), unname(cc["y0"]), unname(cc["A"]),
                  unname(cc["t0"]), t0_orig, unname(cc["sigma"])),
    stringsAsFactors = FALSE
  )

  prop_tbl <- data.frame(
    Quantity = c(
      "R_inf (cumulative growth)",
      "K_eff (effective asymptote)",
      "rho = K_eff / K (saturation ratio)",
      "t* (inflection time, orig scale)",
      "y(t*) (inflection height)",
      "y(t*) / K (relative inflection height)",
      "y'(t*) (peak growth velocity)",
      "t_{K/2} (half-capacity time, orig scale)",
      "t_DT (initial doubling time, orig scale)",
      "t_{DT,min} (min instantaneous doubling time)",
      "Parametric AUC",
      "Empirical Trapezoidal AUC"
    ),
    Value = c(
      pr$R_inf, pr$K_eff, pr$saturation_ratio,
      t_star_orig, pr$y_inflection, pr$rel_inflection_height,
      pr$peak_velocity,
      if (is.finite(pr$t_half_K)) pr$t_half_K + fit$t_origin else NA_real_,
      if (is.finite(pr$t_doubling_init)) pr$t_doubling_init + fit$t_origin else NA_real_,
      pr$t_doubling_min, pr$auc, emp_auc
    ),
    stringsAsFactors = FALSE
  )

  # 5. Build ggplot2 visualizations
  p_traj <- plot_gtvlm(
    fit, pred_df = preds, boot_obj = boot_obj,
    show_Keff = show_Keff, xlab = xlab, ylab = ylab, title = title
  )
  p_rate <- plot_gtvlm_rate(
    fit, pred_df = preds, boot_obj = boot_obj, xlab = xlab
  )

  if (!is.null(save_plot)) {
    ggsave(filename = save_plot, plot = p_traj, width = 7.2, height = 4.6)
    if (verbose) cat(sprintf("Saved trajectory & forecast plot to '%s'\n", save_plot))
  }
  if (isTRUE(plot)) print(p_traj)
  if (isTRUE(plot_rate)) print(p_rate)

  out <- structure(
    list(
      fit             = fit,
      parameters      = param_tbl,
      properties      = prop_tbl,
      metrics         = fit$metrics_raw,
      metrics_est     = fit$metrics_est,
      predictions     = preds,
      bootstrap       = boot_obj,
      plot_trajectory = p_traj,
      plot_rate       = p_rate
    ),
    class = "gtvlm_result"
  )

  if (isTRUE(verbose)) print(out)
  invisible(out)
}

# Clean S3 print method for gtvlm_result
print.gtvlm_result <- function(x, digits = 4, ...) {
  f <- x$fit
  cat("\n==============================================================================\n")
  cat(" GAUSSIAN-RATE GTVLM ESTIMATION & FORECASTING SUMMARY\n")
  cat("==============================================================================\n")
  cat(sprintf("Observations: n = %d | Time range: [%.4g, %.4g] | Free params: q = %d | Scale: %s\n",
              length(f$response), min(f$time), max(f$time), f$n_params, f$error_scale))
  cat(sprintf("Optimization: converged = %s (%d converged multi-starts) | Boundary hit = %s\n",
              f$converged, f$n_converged, any(f$bound_hit)))

  cat("\n--- 1. Parameter Estimates ---\n")
  pt <- x$parameters
  pt$Estimate <- round(pt$Estimate, digits)
  print(pt, row.names = FALSE)

  cat("\n--- 2. Derived Mathematical & Biological Properties ---\n")
  pr <- x$properties
  pr$Value <- round(pr$Value, digits)
  print(pr, row.names = FALSE)

  cat("\n--- 3. Goodness-of-Fit & Information Criteria (Raw Scale) ---\n")
  print(round(x$metrics, digits), row.names = FALSE)
  if (f$error_scale == "log") {
    cat("\n--- 3b. Log-Scale Estimation Objective Metrics ---\n")
    print(round(x$metrics_est, digits), row.names = FALSE)
  }

  if (!is.null(x$bootstrap)) {
    cat(sprintf("\n--- 4. %.0f%% Parametric Residual Bootstrap CIs (B = %d valid) ---\n",
                100 * x$bootstrap$conf_level, x$bootstrap$n_valid))
    print(round(x$bootstrap$ci_params, digits))
  }

  if (!is.null(x$predictions)) {
    cat(sprintf("\n--- %s. Future Predictions (h.ahead = %d) ---\n",
                if (!is.null(x$bootstrap)) "5" else "4", nrow(x$predictions)))
    pd <- x$predictions
    num_cols <- vapply(pd, is.numeric, logical(1))
    pd[num_cols] <- lapply(pd[num_cols], round, digits = digits)
    print(pd, row.names = FALSE)
  }
  cat("==============================================================================\n")
  invisible(x)
}


# ##############################################################################
# SECTION 5: READY-TO-RUN EXAMPLES ON REAL DATA
# ##############################################################################
# Set RUN_EXAMPLE <- TRUE (or copy and adapt the call below with your own data)

RUN_EXAMPLE <- FALSE

if (RUN_EXAMPLE) {
  # Example A: High-resolution microbial plate-reader curve (Well A1, growthcurver)
  if (requireNamespace("growthcurver", quietly = TRUE)) {
    data("growthdata", package = "growthcurver")
    t_obs <- growthdata$time
    y_obs <- pmax(growthdata$A1 - min(growthdata$A1) + 1e-4, 1e-4)

    res_A1 <- gtvlm_fit_forecast(
      time        = t_obs,
      response    = y_obs,
      h.ahead     = 4,          # Predict 4 steps ahead beyond max(time)
      dt          = 1.0,        # Optional: forecast at +1, +2, +3, +4 hours
      error_scale = "identity",
      n_starts    = 40L,
      conf_band   = FALSE,      # Set TRUE for 95% bootstrap confidence bands
      plot        = TRUE,
      plot_rate   = TRUE,
      xlab        = "Time (hours)",
      ylab        = "Optical Density (OD600)",
      title       = "Gaussian-Rate GTVLM Fit & 4-Hour Forecast (Well A1)"
    )
  } else {
    # Example B: Self-contained real-data demo (classic Pearl-Reed US population,
    #            in millions, decennial census 1790-1910, forecasting 4 decades ahead)
    t_obs <- seq(1790, 1910, by = 10)
    y_obs <- c(3.929, 5.308, 7.240, 9.638, 12.866, 17.069, 23.192,
               31.443, 38.558, 50.156, 62.948, 75.995, 91.972)

    res_demo <- gtvlm_fit_forecast(
      time      = t_obs,
      response  = y_obs,
      h.ahead   = 4,            # Automatically infers dt = 10 -> predicts 1920, 1930, 1940, 1950
      conf_band = FALSE,
      plot      = TRUE,
      xlab      = "Year",
      ylab      = "Population (millions)",
      title     = "Gaussian-Rate GTVLM Fit & 4-Step Forecast"
    )
  }
}

