##### Identify approximate breakpoints using derivatives of smoothed incidence series
## @x: incidence series
## @pop: population size to adjust cases
## @spar: smoothing bandwidth for spline; can be length 1 or 2
get_wave_breaks <- function(x, pop, spar = 0.5, spline_break = 13) {
  x_inds <- 1:length(x)
  n <- length(x)
  if (n < 10) {
    sm.curve <- zoo::rollmean(x, k = 3, align = "center", fill = "extend")
    deriv <- c(0, diff(sm.curve))
    d2 <- c(0, diff(deriv))
  } else if (n > 30) {
    # fit separate spline to start/end data since it's smoothed over by subsequent outbreaks
    # include buffer around the breakpoint to prevent break in derivatives
    buffer <- 5  
    xi1 <- 1:(spline_break + buffer)                # first segment
    xi3 <- (n - spline_break - buffer + 1):n        # last segment
    xi2 <- (spline_break - buffer):(n - spline_break + buffer)  # middle segment
    
    # Allow different smoothing params
    spar1 <- spar[1]
    spar2 <- if (length(spar) >= 2) spar[2] else spar1
    spar3 <- if (length(spar) == 3) spar[3] else spar2
    
    # Fit splines
    spl1 <- smooth.spline(xi1, x[xi1], spar = spar1)
    spl2 <- smooth.spline(xi2, x[xi2], spar = spar2)
    spl3 <- smooth.spline(xi3, x[xi3], spar = spar3)
    
    # Predicted smoothed curves
    sm.curve <- c(head(predict(spl1, xi1)$y, spline_break),
                  predict(spl2, (spline_break + 1):(n - spline_break))$y,
                  tail(predict(spl3, xi3)$y, spline_break))
    
    # First derivatives
    deriv <- c(head(predict(spl1, xi1, deriv = 1)$y, spline_break),
               predict(spl2, (spline_break + 1):(n - spline_break), deriv = 1)$y,
               tail(predict(spl3, xi3, deriv = 1)$y, spline_break))
  } else {## if still early in pandemic only need one spline
    spl <- smooth.spline(x_inds, x, spar = spar[1])
    sm.curve <- predict(spl, x_inds)$y
    deriv <- predict(spl, x_inds, deriv = 1)$y
    d2 <- predict(spl, x_inds, deriv = 2)$y
  }
  sm.curve <- pmax(0, sm.curve)
  
  ## Identify start/peak/end from smoothed derivatives
  sign_change <- c(0, diff(sign(deriv)))
  wave_starts <- which((sign_change == 2)) # where deriv changes from negative to positive
  wave_peaks  <- which((sign_change == -2)) # where deriv changes from positive to negative
  
  ## valleys where incidence is flat: scaled_d1 < 1 for at least 2 weeks
  scaled_d1 <- 1e5 * deriv / pop
  is_flat <- abs(scaled_d1) < 2
  rle_flat <- rle(is_flat)
  # ensures condition is met >2 times in a row:
  rle_flat$values <- (rle_flat$values) & (rle_flat$lengths > 1) 
  flat_zones <- which(inverse.rle(rle_flat))
  
  ### If wave starts during a baseline period, move it forward to non-baseline
  for (s in seq_along(wave_starts)) {
    ss_new <- wave_starts[s]
    while (ss_new %in% flat_zones) ss_new <- ss_new + 1
    wave_starts[s] <- ss_new
  }
  wave_starts <- sort(unique(wave_starts))
  
  ## In most cases derivative can't identify start of first wave since incidence is 0 prior
  # Instead identify instead when inc > threshold 
  missing_first_peak <- FALSE
  if (length(wave_starts) + length(wave_peaks) >= 2) missing_first_peak <- min(wave_peaks) < min(wave_starts)
  
  if (missing_first_peak) {
    over_threshold <- which(1e5 * x / pop > 0.5)
    first_wave_start <- min(c(over_threshold, Inf))
    ## safety in case first date based on threshold is after first identified peak
    no_match <- first_wave_start > min(wave_peaks)
    first_nonflat <- min(which(!seq_along(x) %in% flat_zones))
    first_wave_start <- ifelse(no_match, first_nonflat, first_wave_start)
    if (!first_wave_start %in% wave_starts) wave_starts <- c(first_wave_start, wave_starts) 
  }
  
  ### need at least 2 observations to declare a new wave
  wave_starts <- wave_starts[wave_starts <= (n - 1)]
  
  ### From estimated stationary points define wave start/stops
  outbreak_periods <- c()
  for (ss in wave_starts) {
    next_peaks <- wave_peaks[wave_peaks > ss]
    if (length(next_peaks) == 0) next_peaks <- ss
    
    pp <- min(next_peaks)
    not_yet_peaked <- pp == ss
    
    next_base <- flat_zones[flat_zones > (pp + 1)]
    if ((length(next_base) == 0) | not_yet_peaked) { ## peak hasn't occurred yet
      next_base <- ss
    }
    
    next_starts <- wave_starts[wave_starts > ss]
    if (length(next_starts) == 0) next_starts <- ss
    
    # define the end where the next wave begins or when incidence is flat
    ee_cands <- c(min(next_starts), min(next_base))
    ee <- ifelse(all(ee_cands == ss), ss, min(ee_cands[ee_cands > ss]))
    
    flat_peak <- (ss != pp) & (ss != ee) & all(pp:ee %in% flat_zones)
    curr_flat_peak <- flat_peak & (abs(n - pp) < 4)
    retro_flat_peak <- flat_peak & (abs(n - pp) >= 4)
    if (curr_flat_peak) ee <- ss
    if (!retro_flat_peak) outbreak_periods <- rbind(outbreak_periods, c(ss, pp, ee))
  }

  # enforce minimum spacing between start/peak/end: an outbreak should have at least 3 weeks in growth/decay phase
  timesToEnd <- outbreak_periods[,3] - outbreak_periods[,1]
  timesToPeak <- outbreak_periods[,2] - outbreak_periods[,1]
  timesPeakToEnd <- ifelse(timesToEnd > 0, outbreak_periods[,3] - outbreak_periods[,2], 10)
  valid <- function(tp, te, tpe) (tp + te == 0) | ((tp > 2) & (tpe > 2)) 
  outbreak_periods <- outbreak_periods[valid(timesToPeak, timesToEnd, timesPeakToEnd), , drop = FALSE]
  
  if (length(outbreak_periods) == 0) {
    return(outbreak_periods)
  }
  
  colnames(outbreak_periods) <- c("start", "peak", "end")
  return(outbreak_periods)
}
