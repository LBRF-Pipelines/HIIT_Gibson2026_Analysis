#######################################
### MEP preprocessing import script ###
#######################################

# Author: Austin Hurst


### Import required packages ###

library(readr)
library(purrr)
library(tibble)
library(dplyr)
library(tidyr)
library(arrow)



### Import trial metadata files ###

# Get file list

info_files <- list.files(
  "./_Data/mep_info", pattern = "*.csv",
  full.names = TRUE
)


# Import trial-by-trial task data

col_overrides <- cols(
  state = col_character()
)

trialdat <- map_df(info_files, function(f) {
  fname <- gsub("_trial.csv", "", basename(f))
  df <- read_csv(f, col_types = col_overrides, progress = FALSE)
  df <- add_column(df, fname = fname, .before = 1)
  df
})


# Wrangle metadata and extract id/session info from filename

trialdat <- trialdat %>%
  mutate(filename = fname) %>%
  separate(fname, c("id1", "id2", "ses_type", "session"), sep = "_") %>%
  unite(id1, id2, col = "id") %>%
  mutate(
    id = as.factor(id),
    ses_type = as.factor(ses_type),
    session = as.factor(tolower(session)),
    pulse_interval = ifelse(ses_type == "SR", 0, pulse_interval)
  )

trialdat$session <- factor(
  trialdat$session, levels = c("pre", "post1", "post2")
)


# Separate metadata into SR curve and paired-pulse trials

sr_dat <- trialdat %>%
  subset(ses_type == "SR") %>%
  mutate(
    state = as.numeric(state)
  ) %>%
  select(-ses_type)

pp_dat <- trialdat %>%
  subset(ses_type == "PP") %>%
  mutate(
    state = as.factor(state)
  ) %>%
  select(-ses_type)



### Import EMG data ###

# Get file list

emg_files <- list.files(
  "./_Data/emg", pattern = "*.arrow",
  full.names = TRUE
)


# Import EMG data into a single data frame

emgdat <- map_df(emg_files, function(f) {
  fname <- gsub("_emg.arrow", "", basename(f))
  df <- read_feather(f)
  df <- add_column(df, filename = fname, .before = 1)
  df
})


# Modify data types to reduce RAM usage

emgdat <- emgdat %>%
  mutate(
    filename = as.factor(filename),
    frame = as.integer(frame)
  )
