#################################
### HIIT MEP modelling script ###
#################################

# Author: Austin Hurst


### Import required packages ###

library(dplyr)
library(brms)
library(bayestestR)



### Set sampling settings for all models ###

n_warmup <- 3000
n_samples <- 8000
n_chains <- 4
n_cores <- 4

set.seed(530453080)



### Remove bad MEPs from data ###

# Find MI trials where pre-pulse EMG activity is > 4x the overall median
# pre-pulse EMG during imagery

median_madm <- median(prepulse_emg$madmed)

bad_by_emg <- prepulse_emg %>%
  ungroup() %>%
  mutate(
    bad_by_madm = (madmed > 4 * median_madm)
  ) %>%
  subset(bad_by_madm)


# Find MEPs with very small amplitudes (< 25 mV) or amplitudes smaller than
# the pre-pulse noise for that trial

bad_by_ampl <- mep_peaks %>%
  subset(ampl < 25) %>%
  mutate(bad_by_ampl = TRUE)

bad_by_snr <- mep_peaks %>%
  left_join(prepulse_emg, by = c("filename", "frame")) %>%
  subset(ampl > 25) %>%
  subset((ampl / minmax) <= 1 & pulse == 1) %>%
  mutate(bad_by_snr = TRUE)


# Remove all bad trials from MEP data

trimmed_meps <- mep_peaks %>%
  subset(!is.na(ampl)) %>%
  anti_join(bad_by_emg, by = c("filename", "frame")) %>%
  anti_join(bad_by_ampl, by = c("filename", "frame", "pulse")) %>%
  anti_join(bad_by_snr, by = c("filename", "frame", "pulse"))



### Run SR curve model ###

# Flag participants with excessive missing data

sr_cell_counts <- sr_dat %>%
  inner_join(trimmed_meps, by = c("filename", "frame")) %>%
  mutate(
    state = as.factor(state)
  ) %>%
  group_by(id, session, state, .drop = FALSE) %>%
  summarize(
    count = n()
  )

too_many_missing_sr <- sr_cell_counts %>%
  subset(count < 4)


# Wrangle and scale SR curve data for model

sr_mep_dat <- sr_dat %>%
  inner_join(trimmed_meps, by = c("filename", "frame")) %>%
  anti_join(too_many_missing_sr, by = "id") %>%
  select(-c(pulse_interval, pwr_a, pulse)) %>%
  mutate(
    id = as.factor(as.character(id)),
    state = factor(state, levels = 100 + (0:4 * 10), ordered = TRUE)
  ) %>%
  group_by(id) %>%
  mutate(
    # Scale per-participant based on the mean of their 3 largest MEPs
    ampl_s = ampl / mean(rev(sort(ampl))[1:3])
  ) %>%
  ungroup() %>%
  mutate(
    ampl_sqs = sqrt(ampl_s),
    ampl_gz = (ampl_sqs - mean(ampl_sqs)) / sd(ampl_sqs)
  )

contrasts(sr_mep_dat$session) <- contr.equalprior_pairs(3)
contrasts(sr_mep_dat$state) <- contr.equalprior_pairs(5)


# Actually run SR curve model

bf_ampl_sr <- bf(
  ampl_gz ~ state * session + (state * session | id)
)

mod_tmp_sr <- brm(
  bf_ampl_sr, data = sr_mep_dat,
  prior = c(
    prior(normal(0, 2), class = b),
    prior(exponential(1), class = sd),
    prior(exponential(1), class = sigma)
  ),
  chains = 0
)

mod_sr <- update(
  mod_tmp_sr, newdata = sr_mep_dat,
  recompile = FALSE,
  iter = n_samples, warmup = n_warmup,
  chains = n_chains, cores = n_cores
)
