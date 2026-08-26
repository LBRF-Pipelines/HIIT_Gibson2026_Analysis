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


# Gather excluded MEPs by type for reporting

key <- c("filename", "frame", "pulse")

exclusion_info <- mep_peaks %>%
  left_join(
    select(bad_by_emg, c(filename, frame, bad_by_madm)), by = key[1:2]
  ) %>%
  left_join(
    select(bad_by_ampl, c(filename, frame, pulse, bad_by_ampl)), by = key
  ) %>%
  left_join(
    select(bad_by_snr, c(filename, frame, pulse, bad_by_snr)), by = key
  ) %>%
  mutate(
    no_mep = is.na(ampl),
    bad_by_madm = !is.na(bad_by_madm),
    bad_by_ampl = !is.na(bad_by_ampl),
    bad_by_snr = !is.na(bad_by_snr)
  )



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



### Run SICI model ###

# Flag participants with excessive missing data

pp_cell_counts <- pp_dat %>%
  inner_join(trimmed_meps, by = c("filename", "frame")) %>%
  mutate(
    state = as.factor(state)
  ) %>%
  group_by(id, session, state, .drop = FALSE) %>%
  summarize(
    count = n()
  )

too_many_missing_sici <- pp_cell_counts %>%
  subset(state == "SICI" & count < 4)

too_many_missing_baseline <- too_many_missing_sr %>%
  subset(state == 120)


# Gather baseline (120% SR) data and maximum MEP amplitudes

baseline_ampl <- sr_dat %>%
  inner_join(trimmed_meps, by = c("filename", "frame")) %>%
  subset(state == 120) %>%
  mutate(
    id = as.character(id),
    state = "120% SR",
    pulse = 1
  ) %>%
  select(c(id, session, frame, state, pulse, ampl))

ampl_max <- sr_dat %>%
  inner_join(trimmed_meps, by = c("filename", "frame")) %>%
  group_by(id) %>%
  summarize(
    ampl_max = mean(rev(sort(ampl))[1:3])
  )


# Merge SICI and baseline data, discarding any unusable participants

pp_mep_dat <- pp_dat %>%
  inner_join(trimmed_meps, by = c("filename", "frame")) %>%
  select(c(id, session, frame, state, pulse, ampl)) %>%
  mutate(
    id = as.character(id),
    state = as.character(state),
  )

sici_mep_dat <- pp_mep_dat %>%
  subset(state == "SICI") %>%
  bind_rows(baseline_ampl) %>%
  anti_join(too_many_missing_baseline, by = "id") %>%
  anti_join(too_many_missing_sici, by = "id")


# Scale and prepare SICI data for model

sici_mep_dat <- sici_mep_dat %>%
  left_join(ampl_max, by = "id") %>%
  group_by(id) %>%
  mutate(
    # Scale per-participant by the mean of their 3 largest SR curve MEPs
    ampl_s = ampl / ampl_max
  ) %>%
  ungroup() %>%
  mutate(
    state = as.factor(state),
    ampl_sqs = sqrt(ampl_s),
    ampl_gz = (ampl_sqs - mean(ampl_sqs)) / sd(ampl_sqs)
  )

contrasts(sici_mep_dat$session) <- contr.equalprior_pairs(3)
contrasts(sici_mep_dat$state) <- contr.equalprior_pairs(2)


# Actually run SICI model

bf_ampl_pp <- bf(
  ampl_gz ~ state * session + (state * session | id)
)

mod_tmp_pp <- brm(
  bf_ampl_pp, data = sici_mep_dat,
  prior = c(
    prior(normal(0, 2), class = b),
    prior(exponential(1), class = sd),
    prior(exponential(1), class = sigma)
  ),
  chains = 0
)

mod_sici <- update(
  mod_tmp_pp, newdata = sici_mep_dat,
  recompile = FALSE,
  iter = n_samples, warmup = n_warmup,
  chains = n_chains, cores = n_cores
)



### Run ICF model ###

# Flag participants with excessive missing data

too_many_missing_icf <- pp_cell_counts %>%
  subset(state == "ICF" & count < 4)


# Wrangle and scale ICF data for model

icf_mep_dat <- pp_mep_dat %>%
  subset(state == "ICF") %>%
  bind_rows(baseline_ampl) %>%
  anti_join(too_many_missing_baseline, by = "id") %>%
  anti_join(too_many_missing_icf, by = "id") %>%
  left_join(ampl_max, by = "id") %>%
  group_by(id) %>%
  mutate(
    # Scale per-participant by the mean of their 3 largest SR curve MEPs
    ampl_s = ampl / ampl_max
  ) %>%
  ungroup() %>%
  mutate(
    state = as.factor(state),
    ampl_sqs = sqrt(ampl_s),
    ampl_gz = (ampl_sqs - mean(ampl_sqs)) / sd(ampl_sqs)
  )

contrasts(icf_mep_dat$session) <- contr.equalprior_pairs(3)
contrasts(icf_mep_dat$state) <- contr.equalprior_pairs(2)


# Actually run ICF model

mod_icf <- update(
  mod_tmp_pp, newdata = icf_mep_dat,
  recompile = FALSE,
  iter = n_samples, warmup = n_warmup,
  chains = n_chains, cores = n_cores
)



### Run LICI model ###

# Flag participants with too many bad conditioning pulses

lici_cell_counts <- pp_dat %>%
  subset(state == "LICI") %>%
  inner_join(trimmed_meps, by = c("filename", "frame")) %>%
  mutate(
    pulse = as.factor(pulse)
  ) %>%
  group_by(id, session, pulse, .drop = FALSE) %>%
  summarize(
    count = n()
  )

too_many_missing_lici <- lici_cell_counts %>%
  subset(pulse == 1 & count < 4)


# Only flag trials as unusable if high background EMG or CS is bad

bad_meps <- mep_peaks %>%
  anti_join(trimmed_meps, by = c("filename", "frame", "pulse")) %>%
  select(c(filename, frame, pulse)) %>%
  mutate(viable = FALSE)

baseline_ampl_full <- sr_dat %>%
  inner_join(mep_peaks, by = c("filename", "frame")) %>%
  left_join(bad_meps, by = c("filename", "frame", "pulse")) %>%
  anti_join(bad_by_emg, by = c("filename", "frame")) %>%
  subset(state == 120) %>%
  mutate(
    id = as.character(id),
    state = "120% SR",
    pulse = 1,
    viable = ifelse(is.na(viable), TRUE, FALSE)
  ) %>%
  select(c(id, session, frame, state, pulse, ampl, viable))


# Wrangle LICI data for model

lici_mep_dat_full <- pp_dat %>%
  inner_join(mep_peaks, by = c("filename", "frame")) %>%
  left_join(bad_meps, by = c("filename", "frame", "pulse")) %>%
  anti_join(bad_by_emg, by = c("filename", "frame")) %>%
  subset(state == "LICI") %>%
  mutate(
    viable = ifelse(is.na(viable), TRUE, FALSE)
  )

lici_bad_pulse1 <- lici_mep_dat_full %>%
  subset(pulse == 1 & !viable) %>%
  anti_join(too_many_missing_lici, by = "id") %>%
  anti_join(bad_by_emg, by = c("filename", "frame"))

lici_mep_dat <- lici_mep_dat_full %>%
  subset(pulse == 2) %>%
  bind_rows(baseline_ampl_full) %>%
  anti_join(too_many_missing_lici, by = "id") %>%
  anti_join(lici_bad_pulse1, by = c("filename", "frame")) %>%
  left_join(ampl_max, by = "id") %>%
  group_by(id) %>%
  mutate(
    ampl_s = ampl / ampl_max
  ) %>%
  ungroup() %>%
  mutate(
    state = as.factor(state),
    ampl_sqs = sqrt(ampl_s),
    ampl_gz = (ampl_sqs - mean(ampl_sqs)) / sd(ampl_sqs)
  )

contrasts(lici_mep_dat$session) <- contr.equalprior_pairs(3)
contrasts(lici_mep_dat$state) <- contr.equalprior_pairs(2)


# Run logistic regression on LICI data

bf_lici_pp <- bf(
  viable ~ state * session + (state * session | id)
)

mod_tmp_lici <- brm(
  bf_lici_pp, data = lici_mep_dat,
  family = "bernoulli",
  prior = c(
    prior(normal(0, 1.5), class = b),
    prior(exponential(1), class = sd)
  ),
  chains = 0
)

mod_lici_binary <- update(
  mod_tmp_lici, newdata = lici_mep_dat,
  recompile = FALSE,
  iter = n_samples, warmup = n_warmup,
  chains = n_chains, cores = n_cores
)
