
## vignette: https://reichlab.io/covidHubUtils/articles/covidHubUtils-overview.html
## function reference: https://reichlab.io/covidHubUtils/reference/index.html
## model reference: https://covid19forecasthub.org/community/
library(ggplot2)
library(tidyverse)
library(covidHubUtils)

source("set_study_dates.R")

## For Compatibility with load_forecasts
## they make you specify 3 weeks before the desired target_end_date
last_target_week_tmp <- study_end - 21
tmp_target_end_dates <- seq(from = first_target_week, last_target_week_tmp, by = "week")

############################
##### load data from covidData (to get versioned truths)
truth_CD <- load_truth(truth_source = c("JHU"),
                       target_variable = c("inc case"),
                       location = state.name,
                       truth_end_date = NULL, # retrieves most recent data
                       temporal_resolution = "weekly")
truth_CD$location <- as.integer(truth_CD$location)
summary(truth_CD$target_end_date)
head(truth_CD)

########################################################
######### Score forecasts: append my predictions to df of all model forecasts
hub_forecasts <- read.csv("covidHubUtils/CovidHubForecasts_Jul20to23.csv")
for (f in list.files("mypreds")) {
  if (!grepl("csv", f)) next
  if (!grepl("versioned", f)) next
  tmp <- read.csv(paste0("mypreds/", f))
  hub_forecasts <- rbind(hub_forecasts, tmp)
  print(first(tmp$model))
}

hub_forecasts$forecast_date <- as.Date(hub_forecasts$forecast_date)
for (col in names(truth_CD)) {
  target_class <- class(truth_CD[[col]])
  if (target_class == "Date") {
    hub_forecasts[, col] <- as.Date(hub_forecasts[,col])
  } else {
    hub_forecasts[,col] <- as(hub_forecasts[,col], target_class)
  }
}

scored_forecasts <- score_forecasts(hub_forecasts, truth_CD, metrics = "abs_error")


################################################
#### Plot 
mean_abs_error <- (scored_forecasts %>% group_by(model, horizon) 
                   %>% summarise(mean_abs_error = mean(abs_error, na.rm = TRUE)) 
                   %>% arrange(mean_abs_error))
## filter to my models
cmp_prior <- (mean_abs_error
              %>% filter(grepl("SOPHIE", model, fixed = TRUE) | grepl("baseline", model, fixed = TRUE))
            %>% arrange(horizon, mean_abs_error))


## relative improvement of best model over baseline
my_best_model <- "NonSpatial_Season"
(cmp_prior %>% filter(model %in% c("COVIDhub-baseline", my_best_model)) %>% group_by(horizon) 
  %>% summarise(best_mod = min(mean_abs_error), baseline = max(mean_abs_error))
  %>% mutate(abs_diff = baseline - best_mod, rel_diff = round(100 * abs_diff / baseline, 2))
  %>% dplyr::select(horizon, rel_diff)
)


# compare priors in 2x2 grid
(ggplot(cmp_prior %>% filter(horizon %in% 1:4) %>% mutate(horizon = paste("Horizon", horizon)),
        aes(x = reorder_within(model, -mean_abs_error, horizon),
            y = mean_abs_error)) +
    geom_col(fill = "steelblue") +
    coord_flip() +
    facet_wrap(~ horizon, ncol = 2, scales = "free_y") +
    scale_x_reordered() +
    labs(#title = "Mean Absolute Error by Forecast Horizon",
         x = "", y = "Mean Absolute Error") +
    theme_minimal(base_size = 16))


# compare all models
my_best_models <- c("**SOPHIE_AR1_season_versioned")
renamed_models <- c("**AR1_NonSpatial_Season")
myhorizon <- 4
ggplot(mean_abs_error 
       %>% filter(horizon == myhorizon, 
                                 !grepl("SOPHIE", model, fixed=TRUE) | model %in% my_best_models)
       %>% mutate(model = case_when(
         model == my_best_models[1] ~ renamed_models[1],
         model == my_best_models[2] ~ renamed_models[2],
         TRUE ~ model
       )), 
       aes(x = reorder(model, -mean_abs_error), y = mean_abs_error)) +
  geom_col(fill = "steelblue") +
  coord_flip() + labs(#title = paste("Mean Absolute Error,", myhorizon, "week horizon"), 
                      x = "", y = "Overall Mean Absolute Error") +
  theme_minimal(base_size = 16)



################################################
######### Forecast availability
grid <- expand.grid(model = unique(hub_forecasts$model), 
                    target_end_date = unique(hub_forecasts$target_end_date))

coverage <- (hub_forecasts %>% distinct(model, target_end_date, location)
             %>% group_by(model, target_end_date) 
             %>% summarise(n_states = n(), .groups = 'drop'))

avail <- (grid %>% left_join(coverage, by = c("model", "target_end_date")) 
          %>% mutate(n_states = replace_na(n_states, 0),
                     target_end_date = as.Date(target_end_date)))

(ggplot(avail, aes(x = target_end_date, y = model, fill = n_states)) +
    geom_tile(color = "white") +
    scale_fill_gradient(low = "lightgrey", high = "steelblue", 
                        name = "Number of states") +
    labs(x = "", y = "", title = "Forecast Availability by Model") +
    theme_minimal(base_size = 12) +
    scale_x_date(date_breaks = "6 months", date_labels = "%b %Y") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid = element_blank()) )




##### ARCHIVE: Loading Data

######################################################
########## Determine eligible models
all_models <- get_all_models()
length(all_models)

excluded_models <- c()
keep_models <- c()

for (m in all_models) {
  forecasts_case <- tryCatch(
    {
      load_forecasts(models = m, dates = tmp_target_end_dates, 
                     date_window_size = 6, 
                     locations = state.name, 
                     types = c("point"),
                     targets = inc_case_targets, 
                     source = "zoltar",
                     verbose = FALSE, 
                     as_of = NULL, hub = "US")
    },
    warning = function(w) {
      # if a warning happens, return NULL so we can check below
      return(NULL)
    },
    error = function(e) {
      # if an error happens, also return NULL
      return(NULL)
    }
  )
  
  if (is.null(forecasts_case)) {
    excluded_models <- c(excluded_models, m)
    next
  }
  
  num_avail_states <- length(unique(forecasts_case$location_name))
  num_avail_dates <- length(unique(forecasts_case$target_end_date))
  
  if ((num_avail_dates > 70) & (num_avail_states > 25)) {
    keep_models <- c(m, keep_models)
  } else {
    excluded_models <- c(m, excluded_models)
  }
}

keep_models

# saveRDS(keep_models, "covidHubUtils/covidHubKeepModels.RDS")

#######################################################################
####### load forecast data
keep_models <- readRDS("covidHubUtils/covidHubKeepModels.RDS")

prev_hub_forecasts <- load_forecasts(models = keep_models[19],
                                     dates = the_target_end_dates, date_window_size = 6,
                                     locations = state.name, types = c("point"),
                                     targets = inc_case_targets, source = "zoltar",
                                     verbose = FALSE, hub = "US",
                                     as_of = "2022-01-15")
dim(hub_forecasts)
# write.csv(hub_forecasts, "covidHubUtils/CovidHubForecasts_Jul20to23.csv", row.names = FALSE)
