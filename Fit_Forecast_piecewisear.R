
setwd("~/Desktop/research/CrossExcite/")
library(tidyverse)
library(MASS)
library(glmnet)
source("set_study_dates.R")
source("spline_function.R")
source("piecewise_ar_functions.R")

###### Load truth data
full_inc_cases <- load_truth(truth_source = c("JHU"),
                        target_variable = c("inc case"),
                        location = state.name,
                        truth_end_date = NULL, # retrieves most recent data
                        temporal_resolution = "weekly")
full_inc_cases <- full_inc_cases %>% rename(inc = value) 
full_inc_cases$inc <- pmax(0, full_inc_cases$inc)

state.pops <- full_inc_cases %>% group_by(location_name) %>% summarise(pop = first(population)) %>% arrange(location_name)

## Determine which states are neighbors
library(tigris)
states <- states(cb = TRUE) %>% filter(NAME %in% state.name) %>% arrange(NAME)
row.names(states) <- state.name

library(surveillance)
adjmat <- poly2adjmat(states)
nbOrder <- nbOrder(adjmat)
colnames(nbOrder) <- state.name

###############################################################
########## Fit/forecast one state at a time
HORIZON <- 4 
G_ORDER <- 1
D_ORDER <- 1

## Default priors when no waves have been observed
G_DEFAULT_PRIOR <- rep(1 / G_ORDER, G_ORDER)
D_DEFAULT_PRIOR <- rep(0.8, D_ORDER)

## Baseline settings: fit intercept while forecasting?
FORECAST_INTERCEPT <- FALSE

## Min observations to fit AR model, else use default parameters
D_MIN_OBS <- G_MIN_OBS <- 3

## Which source of priors to use
PRIOR_SEASON <- TRUE
PRIOR_NEIGHBORS <- FALSE

## group states based on population
PRIOR_POPULATION <- FALSE
cuts <- quantile(state.pops$pop, probs = c(0, 0.3, 0.6, 0.9, 1))
pop_group <- state.pops
pop_group$loc_ind <- 1:50
pop_group$pop_group <- cut(state.pops$pop, breaks = cuts, include.lowest = TRUE,
                           labels = c("small", "medium", "large", "very large"))

## Load in the data that was available that date
VERSIONED_DATA <- TRUE
ESTIMATE_UNCERTAINTY <- TRUE

MODEL_NAME <- paste0("**AR", G_ORDER, 
                     ifelse(PRIOR_NEIGHBORS, "_neighbors", ""),
                     ifelse(PRIOR_POPULATION, "_population", ""),
                     ifelse(PRIOR_SEASON, "_season", ""),
                     ifelse(VERSIONED_DATA, "_versioned", ""))
MODEL_NAME

####
pb <- txtProgressBar(min = 0, max = length(the_forecast_dates), style = 3)
TEST_IND <- 1:50
res <- c()
for (up_to_date in the_forecast_dates[]) {
  num_obs_weeks <- sum(unique(full_inc_cases$target_end_date) <= up_to_date)
  forecast_dates <- as.Date(up_to_date + 7 * (1:HORIZON))
  
  #### TRUTH DATA
  if (VERSIONED_DATA) {
    inc_cases <- load_truth(truth_source = c("JHU"),
                            target_variable = c("inc case"),
                            location = state.name,
                            as_of = as.Date(up_to_date) + 1,
                            data_location = "covidData",
                            temporal_resolution = "weekly")
    inc_cases <- inc_cases %>% rename(inc = value)
    inc_cases$inc <- pmax(0, inc_cases$inc) 
  } else {
    inc_cases <- full_inc_cases 
  }
  
  ##### STAGE 1: RETROSPECTIVE FIT
  retro_pars <- c()
  current_status <- list()
  state_fits <- list()
  for (ii in 1:50) {
    mystate <- state.name[ii]
    state_df <- (inc_cases %>% filter(target_end_date <= up_to_date, location_name == mystate)
                 %>% mutate(incLag = lag(inc, n = 1, default = 0)))
    mypop <- state.pops$pop[state.pops$location_name == mystate]
    
    ###### Break up series into waves based on smoothed derivatives
    outbreak_periods <- get_wave_breaks(state_df$inc, mypop, 
                                         spar = c(0.4, 0.6), 
                                         spline_break = 13)
    
    
    if (length(outbreak_periods) == 0) {
      current_status[[ii]] <- c(1, 0, 0)
      next
    }
    ### Classify current status (growth decay, baseline) in state
    curr_period <- outbreak_periods[outbreak_periods[,"start"] == outbreak_periods[,"end"], ]
    if (length(curr_period) == 0) {
      end_last_wave <- max(c(1, outbreak_periods[,"end"]))
      curr_period <- c(end_last_wave, 0, 0)
    }
    current_status[[ii]] <- curr_period
    
    ### Fit retrospective periods
    retro_periods <- outbreak_periods[outbreak_periods[,"start"] != outbreak_periods[,"end"], , drop = FALSE]
    if (length(retro_periods) == 0) next
    
    state_fitted <- numeric(max(retro_periods[,"end"])) 
    
    coln <- c("start", "peak", "end", 
              "time_to_peak", "intercept", 
              paste0("growth", 1:G_ORDER),  
              paste0("decay", 1:D_ORDER))
    state_retro_pars <- matrix(NA, ncol = length(coln), 
                               nrow = nrow(retro_periods),
                               dimnames = list(1:nrow(retro_periods), coln))
    for (i in 1:nrow(retro_periods)) {
      tstart <- retro_periods[i, "start"]
      tpeak <- retro_periods[i, "peak"]
      tend <- retro_periods[i, "end"] 
   
      tmp.df <- state_df[tstart:tend, ] 
  
      ### Least-Squares:
      y <- tmp.df$inc + 1
      X <- getX(state_df$inc + 1, 
                t_start = tstart,  t_end = tend, t_peak =  tpeak,
                growth_order = G_ORDER, decay_order = D_ORDER,
                intercept = TRUE)
      
      intercept_prior <- y[1]
      
      ## choose smallest penalty that achieves positive intercept
      cv_fit <- tune_positive_intercept(X, y,
                                        b0_grid = 10^-10,
                                        prior = c(intercept_prior, G_DEFAULT_PRIOR, D_DEFAULT_PRIOR),
                                        ar_grid = 10^seq(-1, 16, by = 2),
                                        h = 1)
      use_lambda <- cv_fit$lambda_opt
      
      ls_fit <- ls_fit_wave(X, y, use_lambda,
                            baseline_prior = TRUE,
                            prior = c(intercept_prior, G_DEFAULT_PRIOR, D_DEFAULT_PRIOR))
      
      ar_pars <- ls_fit$coef
      state_fitted[tstart:tend] <- ls_fit$fitted
      
      state_retro_pars[i,] <- c(tstart, tpeak, tend, 
                                tpeak - tstart + 1, 
                                ar_pars)
    }
    
    state_fits[[ii]] <- state_fitted
    retro_pars <- rbind(retro_pars, cbind("state" = ii, state_retro_pars))
  }

  ################################################
  ######## STAGE 2: FORECAST AHEAD
  res.date <- c()
  for (j in seq_along(state.name)[TEST_IND]) {
    mystate <- state.name[j]
    state_df <- inc_cases %>% filter(target_end_date <= up_to_date, location_name == mystate)
    mypop <- state.pops$pop[state.pops$location_name == mystate]
    
    ## Are cases increasing, decreasing, or baseline
    curr_period <- current_status[[j]]
    curr_phase <- case_when(any(curr_period == 0) ~ "baseline",
                            curr_period["peak"] == curr_period["start"] ~ "growth",
                            TRUE ~ "decay")
    
    ## Current wave data
    tstart <- curr_period[1]
    tmp.df <- state_df[tstart:nrow(state_df), ]
    
    ## Linearly interpolate between 0s
    tmp.df$inc <- fill_all_zeros_linear(tmp.df$inc)
    y <- tmp.df$inc 
    time_so_far <- nrow(tmp.df)
    
    ## Sufficient data for least squares
    too_few_observations <- time_so_far <= pmax(G_MIN_OBS, D_MIN_OBS) 
    
    ################# 
    #### 2A: SET PRIORS
    match_states <- j
    if (PRIOR_NEIGHBORS) {
      match_states <- c(match_states, which(nbOrder[j,] == 1))
    } else if (PRIOR_POPULATION) {
      mygroup <- pop_group[pop_group$loc_ind == j, ]$pop_group
      match_states <- pop_group[pop_group$pop_group == mygroup, ]$loc_ind
      }
    my_hist <- retro_pars[retro_pars[,"state"] %in% match_states, , drop=FALSE]
    
    default_prior <- length(my_hist) == 0
    if (default_prior) {
      my_hist <- data.frame(1, 9, G_DEFAULT_PRIOR, D_DEFAULT_PRIOR)
      names(my_hist) <- c("start", "time_to_peak", 
                          paste0("growth", 1:G_ORDER),  paste0("decay", 1:D_ORDER))
    } 
    my_hist <- my_hist[order(my_hist[,"start"]), , drop=FALSE]
    prev_wave_starts <- as.numeric(my_hist[,"start"])
    
    no_season_match <- FALSE
    if (PRIOR_SEASON & !default_prior) {
      start_date <- state_df$target_end_date[tstart]
      my_month <- lubridate::month(start_date)
      my_season <- matchSeason(my_month)
      
      prev_starts <- state_df$target_end_date[prev_wave_starts]
      prev_months <- lubridate::month(prev_starts)
      prev_seasons <- matchSeason(prev_months)
      
      season_match <- which(prev_seasons == my_season)
      if (length(season_match) == 0) {
        no_season_match <- TRUE
      } else {
        best_match <- season_match
      }
    } else {## use most recent wave
      best_match <- which.max(prev_wave_starts) 
    }
    
    if (no_season_match) {
      priors <- data.frame(1, 9, G_DEFAULT_PRIOR, D_DEFAULT_PRIOR)
      names(priors) <- c("start", "time_to_peak", 
                          paste0("growth", 1:G_ORDER),  paste0("decay", 1:D_ORDER))
    } else {
      priors <- colMeans(my_hist[best_match, , drop = FALSE]) 
    }
    
    d_prior <- priors[paste0("decay", 1:D_ORDER)]
    g_prior <- priors[paste0("growth", 1:G_ORDER)]
    prior <- c(g_prior, d_prior)
    if (FORECAST_INTERCEPT) prior <- c(y[1], prior) 
    
    prior_time_to_peak <- priors[["time_to_peak"]]
    
    ## bound time to peak in [0, 5] weeks
    prior_time_to_peak <- pmax(prior_time_to_peak, time_so_far)
    prior_time_to_peak <- pmin(time_so_far + HORIZON, prior_time_to_peak)
    
    
    ########### Check for flat peak
    yy <- tail(tmp.df$inc, 5)
    mean_gr <- mean(diff(log(yy + 1)), na.rm = TRUE) 
    ## have cases gone down over the past couple weeks:
    decaying <- ifelse(time_so_far >= 3, last(yy) - yy[3] < 0, TRUE)
    flat_peak <- length(time_so_far >= 5) & (abs(mean_gr) < 0.1) & !decaying
    
    ############# Fit/Forecast current wave
    if (curr_phase == "baseline" | flat_peak) {
      preds <- rep(last(tmp.df$inc), HORIZON)
      fitted_curr <- tmp.df$inc
      forecast_curr_ar <- preds
    } else if (too_few_observations) {
      if (length(prior) < 3) prior <- c(0, prior)
      preds <- forecastHorizon(y, unlist(prior), time_so_far, 
                               time_to_peak = prior_time_to_peak, 
                               growth_order = G_ORDER, decay_order = D_ORDER, 
                               horizon = HORIZON)
      fitted_curr <- tmp.df$inc
      forecast_curr_ar <- preds
    } else if (curr_phase == "decay") {
      tpeak <- curr_period["peak"] 
      time_to_peak <- tpeak - tstart + 1
      
      X <- getX(state_df$inc + 1, 
                t_start = tstart,  t_peak = tpeak, t_end = length(state_df$inc),
                intercept = BASELINE_PRIOR & FORECAST_INTERCEPT, 
                growth_order = G_ORDER, decay_order = D_ORDER)
    
      ls_fit <- ls_fit_wave(X, y, 
                            baseline_prior = FORECAST_INTERCEPT,
                            lambda = 1, prior = prior)
     
      opt_par <- ls_fit$coef
      no_intercept <- length(opt_par) == G_ORDER + D_ORDER
      if (no_intercept) opt_par <- c(0, opt_par)
      
      ### Forecast ahead using ar model
      preds <- forecastHorizon(y, opt_par,
                               time_so_far, time_to_peak, 
                               growth_order = G_ORDER, decay_order = D_ORDER, 
                               horizon = HORIZON)
      fitted_curr <- ls_fit$fitted
      forecast_curr_ar <- preds
      prior_var <- ls_fit$prior_var
      
    } else if (curr_phase == "growth") {
      X <- getX(state_df$inc + 1, 
                t_start = tstart, 
                t_end = length(state_df$inc), 
                t_peak = tstart + prior_time_to_peak - 1,
                growth_order = G_ORDER, decay_order = D_ORDER,
                intercept = FORECAST_INTERCEPT)
      p <- ncol(X) 
      
      if (time_so_far > p + 1) {
        cv_fit <-  cv_ls_fit_wave(X[,1:p], y, 
                                  baseline_prior = FORECAST_INTERCEPT,
                                  lambda_grid = 10^(-12:12),
                                  prior = prior,
                                  h = 1)   
        opt_lambda <- cv_fit$lambda_opt
        } else {
        opt_lambda <- max(y)
      }
      
      ls_fit <- ls_fit_wave(X, y,
                            baseline_prior = FORECAST_INTERCEPT,
                            lambda = opt_lambda, 
                            prior = prio) 
      opt_par <- ls_fit$coef
      no_intercept <- length(opt_par) == G_ORDER + D_ORDER
      if (no_intercept) opt_par <- c(0, opt_par)
       
      ### Forecast ahead using ar model, account for uncertainty in peak time
      peak_options <- seq(time_so_far, time_so_far + HORIZON)
      
      ## flag irregular data dumps
      raw_growth_rates <- y[-1] / y[-length(y)]
      flagged <- tail(raw_growth_rates > 2, 6)
      irregularity_score <- as.integer(any(flagged)) 
      
      growth_factor <- pmin(4, mean_gr / 0.1)
      min_timing <- time_so_far
      adj_time_to_peak <- (prior_time_to_peak - irregularity_score * min_timing 
                           + growth_factor)
      adj_time_to_peak <- pmin(pmax(min(peak_options), adj_time_to_peak), max(peak_options))
      
      weights <- dnorm(peak_options, m = adj_time_to_peak, s = 0.5)
      weights <- weights / sum(weights)
      
      ## Forecast ahead with AR
      pred_mat <- matrix(0, nrow = length(peak_options), ncol = HORIZON)
      for (p in seq_along(peak_options)) {
        p_preds <- forecastHorizon(y, opt_par,
                                 time_so_far, 
                                 time_to_peak = peak_options[p],
                                 growth_order = G_ORDER, decay_order = D_ORDER,
                                 horizon = HORIZON) 
        pred_mat[p,] <- p_preds
      }
      preds <- colSums(pred_mat * weights)
      
      fitted_curr <- ls_fit$fitted
      forecast_curr_ar <- preds
      prior_var <- ls_fit$var
    }
    
    ################################################
    ######## STAGE 3: Prediction uncertainty
    if (ESTIMATE_UNCERTAINTY) {
      if (curr_phase == "baseline" | flat_peak) {
        print("uncertainty undefined for flat periods")
        forecast_ci <- rbind(preds, preds)
        forecast_mean <- preds
      } else if (time_so_far <= 5) {
        set.seed(123)
        n_samp <- 1e3
        sim_resids <- matrix(NA, nrow = n_samp, ncol = length(y) - 1)
        for (s in 1:n_samp) {
          # Sample realization of curve
          tmp_tpeak <- ifelse(curr_phase == "decay", tpeak, 
                              sample(peak_options, size = 1, prob = weights))
          time_to_peak <- ifelse(curr_phase == "decay", tpeak - tstart + 1, tmp_tpeak)
          
          tmp_phi <- rnorm(length(prior), mean = prior, sd = 0.5)
          if (!(BASELINE_PRIOR & FORECAST_INTERCEPT)) tmp_phi <- c(0, tmp_phi)
          
          # forecast ahead with sampled pars
          tmp_preds <- forecastHorizon(y[1], tmp_phi,
                                       time_so_far, 
                                       time_to_peak = tmp_tpeak,
                                       growth_order = G_ORDER, decay_order = D_ORDER,
                                       horizon = HORIZON) 
          sim_resids[s, ] <- y[-1] - tmp_preds[1:(length(y) - 1)]
        }
        if (FIT_INC) sim_resids <- sim_resids * mypop
        x <- tail(forecast_curr, length(y) - 1)
        forecast_mean <- x + apply(sim_resids, 2, mean) 
        forecast_ci   <- x + apply(sim_resids, 2, quantile, probs = c(0.025, 0.975))
        forecast_ci <- apply(forecast_ci, 2, function(x) pmax(0, x))
        ### if not enough data to forecast some horizons, no interval provided
        while (ncol(forecast_ci) < HORIZON) forecast_ci <- cbind(c(0, 0), forecast_ci)
      } else {
        # ---- Monte Carlo Forecasting ----
        set.seed(123)
        n_samp <- 1e3
        sim_preds <- matrix(NA, nrow = n_samp, ncol = HORIZON)
        for (s in 1:n_samp) {
          # Sample realization of curve
          tmp_tpeak <- ifelse(curr_phase == "decay", tpeak, 
                              sample(peak_options, size = 1, prob = weights))
          time_to_peak <- ifelse(curr_phase == "decay", tpeak - tstart + 1, tmp_tpeak)
          
          # tmp_phi <- rnorm(length(prior), mean = prior, sd = 0.5)
          tmp_phi <- rnorm(length(prior), mean = ls_fit$coef, sd = sqrt(ls_fit$var))
          if (!(BASELINE_PRIOR & FORECAST_INTERCEPT)) tmp_phi <- c(0, tmp_phi)
          
          # forecast ahead with sampled pars
          tmp_preds <- forecastHorizon(y, tmp_phi,
                                       time_so_far, 
                                       time_to_peak = tmp_tpeak,
                                       growth_order = G_ORDER, decay_order = D_ORDER,
                                       horizon = HORIZON) 
          
          ## sample residuals
          resids <- getResiduals(X, y, 
                                 time_to_peak = time_to_peak,
                                 lambda = opt_lambda, prior = prior, 
                                 horizon = HORIZON,
                                 baseline_prior = FORECAST_INTERCEPT)
          tmp_resid <- apply(resids, 2, function(x) sample(x[!is.na(x)], size = 1))
          
          sim_preds[s, ] <- tmp_preds + tmp_resid
        }
        forecast_mean <- apply(sim_preds, 2, mean) 
        forecast_ci   <- apply(sim_preds, 2, quantile, probs = c(0.025, 0.975))
        forecast_ci <- apply(forecast_ci, 2, function(x) pmax(0, x))
      }
    }
    forecast_curr <- forecast_curr_ar 

    ########################################################
    ####### Save results
    ## store res matching structure of load_forecasts() 
    loc_ind <- first(inc_cases[inc_cases$location_name == state.name[j], "location"])
    loc_ind <- as.integer(loc_ind)
    state_res <- data.frame("model" = MODEL_NAME, 
                      "forecast_date" = as.Date(up_to_date),
                      "location" = loc_ind,
                      "horizon" = 1:HORIZON, "temporal_resolution" = "wk", 
                      "target_variable" = "inc case",
                      "target_end_date" = forecast_dates, 
                      "type" = "point", "quantile" = NA,
                      "value" = forecast_curr, 
                      "location_name" = state.name[j], "population" = mypop,
                      "geo_type" = "state", "geo_value" = state.abb[j],
                      "abbreviation" = toupper(state.abb[j]),
                      "full_location_name" = state.name[j],
                      row.names = c())
    res.date <- rbind(res.date, state_res)
    
    
    ### data past horizon for plot
    state_df_ext <- (full_inc_cases 
                     %>% filter(target_end_date <= up_to_date + 7 * HORIZON, 
                                location_name == mystate))
    
    ##### Plot fit/forecast for a specific state and date
    if (length(TEST_IND) < 10 ) {
      state_filt <- retro_pars[,"state"] == j
      num_retro_weeks <- max(c(0, retro_pars[state_filt, "end"]))
      retro_dates <- head(state_df$target_end_date, num_retro_weeks)
      ylimits <- c(state_df_ext$inc, forecast_curr, fitted_curr)

      par(mfrow = c(1, 1))
      plot(inc ~ target_end_date, data = state_df_ext, t = "l",
           ylim = range(ylimits),
           # main = paste(mystate, "forecast from", format(as.Date(up_to_date), "%b %d %Y")),
           ylab = "Weekly Cases", xlab = "", cex.lab = 1.2)
      points((inc) ~ target_end_date, data = state_df_ext[retro_pars[state_filt,"peak"],], col = "#E99216", pch=19)
      points((inc) ~ target_end_date, data = state_df_ext[retro_pars[state_filt,"end"],], col = "darkred", pch=1, cex = 1.5)
      points((inc) ~ target_end_date, data = state_df_ext[retro_pars[state_filt,"start"],], col = "#166DE9", pch=19)
      if (curr_period[2] > 0) points((inc) ~ target_end_date, 
                                          data = state_df_ext[curr_period["start"],], 
                                          col = "#166DE9", pch=19)
      if (curr_period[1] != curr_period[2]) {
        points((inc) ~ target_end_date, 
               data = state_df_ext[curr_period["peak"],], 
               col = "#E99216", pch=19)
      } 
      abline(v = up_to_date, col = 1, lwd = 2)
      
      ### fitted
      if (length(retro_dates) > 0) lines(state_fits[[j]] ~ retro_dates, col = "blue", lty = 2)
      lines((fitted_curr) ~ tmp.df$target_end_date, col = "blue", lty = 2)
      
      ### forecast
      plt_forecast_dates <- c(up_to_date, forecast_dates)
      plt_forecast_curr <- c(last(fitted_curr), forecast_curr)
      lines(plt_forecast_curr ~ plt_forecast_dates, col = "#FFB300", lty = 2, lwd = 2)
      points(forecast_curr ~ forecast_dates, data = tail(tmp.df, HORIZON), col = "#FFB300")
      
      if (ESTIMATE_UNCERTAINTY) {
        lower <- forecast_ci[1, ]
        upper <- forecast_ci[2, ]
        # lines(forecast_mean ~ forecast_dates, col = "#FFB300")
        polygon(x = c(forecast_dates, rev(forecast_dates)), 
                y = c(lower, rev(upper)),
                col = adjustcolor("#FFB300", alpha.f = 0.25), border = NA)
      }
      
      legend("topleft", col = c("blue", "#FFB300","#166DE9", "#E99216", "darkred"),
             lty = c(2, 2, -1, -1, -1), pch = c(-1,-1, 19,19,1), lwd =2,
             bty = "n", cex = 1.4,
             legend = c("Fitted", "Forecast", 
                        "Wave start", "Wave peak", "Wave end")) 
    }
  }
  res <- rbind(res, res.date)
  setTxtProgressBar(pb, which(the_forecast_dates == up_to_date))
}


file <- paste0("mypreds/ls", gsub("\\*\\*SOPHIE", "", MODEL_NAME), ".csv")
# write.csv(res, file, row.names = FALSE)

file2 <- paste0("mypreds/errors/errors", gsub("\\*\\*SOPHIE", "", MODEL_NAME), ".csv")
# write.csv(abs_errorLS, file2, row.names = FALSE)
