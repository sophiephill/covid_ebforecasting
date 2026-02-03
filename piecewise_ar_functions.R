
# Construct design matrix for piecewise autoregressive model
#
# Args:
#   y            : Vector of observed incidence values
#   t_start      : Index of outbreak start time
#   t_end        : Index of outbreak end time
#   t_peak       : Index of outbreak peak time
#   growth_order : Autoregressive order during growth phase (default = 1)
#   decay_order  : Autoregressive order during decay phase (default = 1)
#   population   : Population size used for scaling (default = 1)
#   intercept    : Logical; include intercept term if TRUE
#
# Returns:
#   Design matrix X for fitting the piecewise autoregressive model
getX <- function(y, 
                 t_start, t_end, t_peak,
                 growth_order = 1, 
                 decay_order = 1,
                 population = 1,
                 intercept = TRUE) {

  y <- y / population
  
  # build lag matrix from y_work 
  max_lag <- pmax(growth_order, decay_order)
  Ylag <- sapply(1:max_lag, function(k) {
    dplyr::lag(y, n = k, default = 0)
  })
  
  ## filter to current wave
  Ylag <- Ylag[t_start:t_end,, drop=FALSE]
  y <- y[t_start:t_end]
  n <- length(y)
  t <- t_start:t_end
  colnames(Ylag) <- paste0("lag", 1:max_lag)
  
  # partition pre/post peak
  y_prepeak  <- Ylag[, 1:growth_order, drop = FALSE] * (t <= t_peak) 
  y_postpeak <- Ylag[, 1:decay_order,  drop = FALSE] * (t >  t_peak)
  
  # build design matrix X (intercept optional)
  X <- matrix(nrow = n, ncol = 0)
  if (intercept) {
    X <- cbind("intercept" = rep(1, n) * (t <= t_peak))
  }
  parnames <- colnames(X)
  X <- cbind(X, y_prepeak, y_postpeak)
  colnames(X) <- c(parnames, 
                   paste0("growth", 1:growth_order),
                   paste0("decay", 1:decay_order))
  return(X)
}


######################### Least-squares estimation

# Fit a linear model with optional ridge regularization (Gaussian prior)
# for a single outbreak wave.
#
# Args:
#   X              : Design matrix (typically from getX)
#   y              : Vector of observed incidence values
#   lambda         : Ridge penalty parameter(s). Can be scalar or vector.
#                    Default = 0 (no regularization)
#   prior_means    : Vector of prior means for coefficients. Used if lambda > 0
#                    and a prior is specified. Default = NA
#   intercept_prior: Logical; whether to apply prior to the intercept term.
#                    Default = FALSE
#
# Returns:
#   A list with components:
#     coef       : Estimated coefficients (after applying any prior)
#     var        : Estimated variance of each coefficient
#     fitted     : Fitted values for the observed y
#     prior_var  : Prior variance(s) used (1 / lambda)
ls_fit_wave <- function(X, y, 
                        lambda = 0, prior_means = NA,
                        intercept_prior = FALSE) {
  t <- seq_along(y)
  p <- ncol(X)
  y_orig <- y
  
  # is a column of 1s included
  fit_intercept <- (sd(X[,1]) < 1e-8) & (all(X[,1] > 0)) 
  
  ## Add ridge penalty aka Gaussian prior 
  prior <- unlist(prior)
  if (baseline_prior & length(lambda) > 1) {
    # if there's a prior on the intercept specify separate intercept penalty
    reg_params <- sqrt(c(lambda[1], rep(lambda[2], p - 1)))
    } else {
      reg_params <- rep(sqrt(lambda), p) 
      if (!baseline_prior & fit_intercept) {
        reg_params[1] <- 0 # otherwise don't penalize intercept
        prior <- c(1, prior)  # dummy  prior for intercept
      }
    }
  
  prior_var <- 1 / lambda
  Xaug <- X
  yaug <- y
  
  regularize <- all(lambda > 0) & all(!is.na(prior))
  Lambda <- matrix(0, ncol = p, nrow = p)
  if (regularize) {
    Lambda <- diag(reg_params, nrow = p, ncol = p)
    Xaug <- rbind(Xaug, Lambda)
    yaug <- c(yaug, reg_params * prior)
  } 
  ## solve
  beta_hat <- qr.solve(Xaug, yaug)
  ar_pars <- beta_hat
  if (fit_intercept) ar_pars <- ar_pars[-1]
  names(beta_hat) <- colnames(Xaug)
  
  ## get fitted
  fitted_vals <- getFittedLS(X, beta_hat)$fitted
  
  # get variance
  cholCov <- chol(crossprod(X) + Lambda)
  V_beta <- chol2inv(cholCov) 
  reg_sigma2 <- sum((y - fitted_vals)^2) / (length(y) - p)
  var_beta <- V_beta * reg_sigma2
  
  return(list("coef" = beta_hat, 
              "var" = diag(var_beta), 
              "fitted" = fitted_vals,
              "prior_var" = prior_var))
}

# Compute fitted values  X %*% phi for a linear model 
# Args:
#   X        : Design matrix
#   phi      : Coefficient vector
#
# Returns:
#   A list with component:
#     fitted : Vector of fitted values, either on the original scale or log-differenced
getFittedLS <- function(X, phi) {
  return(list(fitted = drop(X %*% phi)))
}

#### Replace zeros in a numeric vector with linearly interpolated values
fill_all_zeros_linear <- function(x) {
  x <- as.numeric(x)
  
  # Replace zeros with NA for interpolation
  y <- x
  y[y == 0] <- NA
  
  # If first or last are NA, approx() cannot fill them → carry nearest value
  if (is.na(y[1])) {
    first_non_na <- which(!is.na(y))[1]
    y[1] <- y[first_non_na]
  }
  
  if (is.na(y[length(y)])) {
    last_non_na <- rev(which(!is.na(y)))[1]
    y[length(y)] <- y[last_non_na]
  }
  
  # Linear interpolation across NAs
  y_interp <- approx(seq_along(y), y, seq_along(y))$y
  
  return(y_interp)
}

# Forecast future values from a piecewise autoregressive model
#
# Recursively generates h-step-ahead forecasts from a
# piecewise AR model with different coefficients before and after a
# specified peak time.
#
# Args:
#   yprev         : Vector of observed values up to the current time
#   phi           : Coefficient vector including intercept and AR terms
#                   (intercept first, then AR coefficients)
#   time_so_far   : Current time index corresponding to yprev
#   time_to_peak  : Time index at which the outbreak peaks
#   growth_order  : AR order used before the peak
#   decay_order   : AR order used after the peak
#   horizon       : Number of steps ahead to forecast
#
# Returns:
#   Numeric vector of length `horizon` containing forecasts
forecastHorizon <- function(yprev, phi,
                            time_so_far, time_to_peak, 
                            growth_order, decay_order, 
                            horizon) {
  yprev <- rev(yprev)
  
  y_postpeak <- c()
  preds <- numeric(horizon)
  for (h in 1:horizon) {
    t <- time_so_far + h
    
    if (t <= time_to_peak) {
      my_par <- c(phi[1], head(phi[-1], growth_order))
    } else {
      int0 <- phi[1]
      my_par <- c(int0, tail(phi[-1], decay_order))
    }
    ycurr <- head(yprev, pmin(length(my_par) - 1, length(y)))
    preds[h] <- sum(c(1, ycurr) * my_par)
    preds[h] <- pmax(0, preds[h])
    
    yprev <- c(preds[h], yprev)
  }
  return(preds)
}

# One step ahead cross-validation to tune ridge penalty for a single outbreak wave
#
# Args:
#   X               : Design matrix
#   y               : Response vector
#   lambda_grid     : Vector of candidate ridge penalties
#   prior           : Prior mean vector for coefficients
#   baseline_prior  : Logical; whether to apply shrinakge to thhe intercept
#   h               : Forecast horizon used for CV error (default = 1)
#
# Returns:
#   A list with components:
#     lambda_opt   : Selected regularization parameter
#     pars         : Estimated coefficients for each lambda
#     cv_error     : Mean CV error for each lambda
#     lambda_grid  : Grid of lambda values tested
#
# Details:
#   - For each lambda, the model is refit at each time t and used to
#     predict t + h.
#   - Errors are aggregated as RMSE.
cv_ls_fit_wave <- function(X, y,
                           lambda_grid,
                           prior,
                           baseline_prior = FALSE,
                           h = 1) {
  
  n <- length(y)
  n_lam <- length(lambda_grid)
  # Detect whether an intercept column is present
  fit_intercept <- (sd(X[,1]) < 1e-4) & (all(X[,1] > 0))
  min_col <- ncol(X)
  
  cv_err <- matrix(NA, nrow = n_lam, ncol = 0)
  ests <- matrix(NA, nrow = n_lam, ncol = ncol(X))
  for (k in seq_len(n_lam)) {
    lambda <- lambda_grid[k]
    errs <- c()
    
    # Rolling-origin CV
    for (t in seq(min_col, n - h)) {
      X_train <- X[1:t, , drop = FALSE]
      y_train <- y[1:t]
      X_test  <- X[(t + 1):(t + h), , drop = FALSE]
      y_test  <- y[(t + 1):(t + h)]
      
      # Fit model, defaulting to zero coefficients if singular
      tryCatch(fit <- ls_fit_wave(
        X = X_train,
        y = y_train,
        lambda = lambda,
        prior = prior,
        baseline_prior = baseline_prior,
        log_diff = log_diff,
        scale_regparam = scale_regparam
      ), 
      error = function(e) list(coef = rep(0, ncol(X_train))))
      
      # Extract AR coefficients
      ar_order <- ncol(X_train) - as.integer(fit_intercept)
      phi <- tail(fit$coef, ar_order)
      
      # One-step-ahead prediction
      y_hat <- sum(rev(tail(y_train, ar_order)) * phi)
      if (fit_intercept) {
        y_hat <- y_hat + fit$coef[1]
      }
      errs <- c(errs, sqrt(mean((y_test - y_hat)^2)))
    }
    ests[k, ] <- fit$coef
    cv_err[k] <- mean(errs)
  }
  
  best_idx <- which.min(cv_err)
  
  list(
    lambda_opt = lambda_grid[best_idx],
    pars = ests, 
    cv_error   = cv_err,
    lambda_grid = lambda_grid
  )
}


# Incrementally increase ridge penalty until intercept is positive
#
# Used for fitting waves retrospectively when little shrinkage is needed
#
# Args:
#   X               : Design matrix
#   y               : Response vector
#   prior           : Prior mean vector
#   ar_grid         : Grid of penalties tested
#   h               : Forecast horizon for CV
#   grid_search     : Logical; perform full grid search if TRUE
#
# Returns:
#   A list with components:
#     lambda_opt : Selected penalty (intercept, AR)
#     cv_err     : CV error matrix (or NA if not computed)
#
# Details:
#   - If `grid_search = FALSE`, the function exits early once a
#     strictly positive solution is found.
#   - If `grid_search = TRUE`, penalties are chosen to minimize CV error
tune_positive_intercept <- function(X, y,
                     prior,
                     ar_grid = NA,
                     h = 1, 
                     grid_search = FALSE,
                     scale_regparam = scale_regparam) {
  
  ## place small shrinkage on intercept towards y[1] for stability
  b0_precision <- 1e-10
  
  if (grid_search) { ##  grid search over intercept and ar prior vars
    cv_err <- matrix(NA, nrow = length(b0_grid), ncol = length(ar_grid))
    n <- length(y)
    for (j in seq_along(ar_grid)) {
      lam2 <- ar_grid[j]
      errs <- c()
      for (t in seq(ncol(X) - 1, n - h)) {
        X_train <- X[1:t, , drop = FALSE]
        y_train <- y[1:t]
        X_test  <- X[(t + 1):(t + h), , drop = FALSE]
        y_test  <- y[(t + 1):(t + h)]
        
        tryCatch(fit <- ls_fit_wave(
          X = X_train,
          y = y_train,
          lambda = c(b0_precision, lam2),
          prior = prior,
          baseline_prior = TRUE
        ), 
        error = function(e) list(coef = rep(-1, ncol(X_train))))
        
        ar_order <- length(prior) - 1
        phi <- tail(fit$coef, ar_order)
        y_hat <- sum(rev(tail(y_train, ar_order)) * phi)
        y_hat <- y_hat + fit$coef[1]
        errs <- c(errs, mean((y_test - y_hat)^2))
      }
        
      if (any(fit$coef < 0)) {
        cv_err[i, j] <- 1e16
      } else {
        cv_err[i, j] <- mean(errs)
      }
    } 
    best_ind <- which(cv_err == min(cv_err), arr.ind = TRUE)
    best_ind <- min(best_ind)
    
    b0_ind <- best_ind[1]
    ar_ind <- best_ind[2]
    best_lambda <- c(b0_precision, ar_grid[ar_ind])
  } else {
    stop <- FALSE
    for (j in seq_along(ar_grid)) {
      if (stop) break
      lam2 <- ar_grid[j]
      
      tryCatch(fit <- ls_fit_wave(
        X = X,
        y = y,
        lambda = c(b0_precision, lam2),
        prior = prior,
        baseline_prior = TRUE
      ), 
      error = function(e) list(coef = rep(-1, ncol(X_train))))
      
      if (all(fit$coef > 0)) { 
        stop <- TRUE
        break
      }
    }
    best_lambda <- c(b0_precision, lam2) 
    cv_err = NA
  }
  return(list(lambda_opt = best_lambda, cv_err = cv_err))
}


# Compute rolling forecast residuals for a piecewise AR model
#
# Fits the model at successive time points and computes multi-step
# forecast residuals relative to observed data.
#
# Args:
#   X             : Design matrix
#   y             : Response vector
#   time_to_peak  : Peak time used for regime switching
#   lambda        : Ridge penalty
#   prior         : Prior mean vector
#   horizon       : Forecast horizon
#
# Returns:
#   Matrix of residuals with rows corresponding to forecast origins
#   and columns corresponding to forecast horizons
getResiduals <- function(X, y, time_to_peak,
                         lambda,
                         prior,
                         horizon) {
  
  n <- length(y)
  fit_intercept <- (sd(X[,1]) < 1e-4) & (all(X[,1] > 0))
  min_col <- ncol(X)
  
  ts <- seq(min_col, n - 1)
  resids <- matrix(NA, nrow = length(ts), ncol = horizon)
  for (i in seq_along(ts)) {
    t <- ts[i]
    X_train <- X[1:t, , drop = FALSE]
    y_train <- y[1:t]
    
    y_test  <- y[(t+1):(t + horizon)]
    
    fit <- ls_fit_wave(
      X = X_train,
      y = y_train,
      lambda = lambda,
      prior = prior,
      baseline_prior = baseline_prior,
    )
    phi <- fit$coef
    if (!fit_intercept) phi <- c(0, phi)
    y_hat <- forecastHorizon(y_train, phi = phi, time_so_far = t,
                             time_to_peak = time_to_peak, 
                             growth_order = 1, decay_order = 1,
                             horizon = horizon)
    resids[i,] <- y_test - y_hat
  }
  
  return(resids)
}


