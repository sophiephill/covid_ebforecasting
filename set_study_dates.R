
##### Set study period
library(covidHubUtils)

## Study period defined by forecast-up-to dates
## Start is week you start forecasting from, selected after most states' March 2020 outbreak
## End is last available data on 3/4/2023
study_start <- as.Date("2020-07-04")  
study_end  <-  as.Date("2023-03-04") 

# forecasts of interest
inc_case_targets <- paste(1:4, "wk ahead inc case")

## forecast date means forecast up to date
## Forecast up to 4 weeks ahead so last date is 4 weeks before latest data
the_forecast_dates <- seq(study_start, study_end - 28, by = "week")
num_forecast_periods <- length(the_forecast_dates)

## Earliest target we use is one week after study_start
## Last target we use is study_end
first_target_week <- as.Date(calc_target_week_end_date(study_start, horizon = 1))
the_target_end_dates <- seq(first_target_week, study_end, by = "week")
