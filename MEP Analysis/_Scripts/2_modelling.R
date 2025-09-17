#################################
### HIIT MEP modelling script ###
#################################

# Author: Austin Hurst


### Import required packages ###

library(dplyr)
library(brms)
library(bayestestR)



### Removing bad MEPs from data ###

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


