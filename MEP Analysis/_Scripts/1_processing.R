################################
### MEP summarization script ###
################################

# Author: Austin Hurst


### Import required packages ###

library(dplyr)
library(tidyr)

source("./_Scripts/_settings.R")
source("./_Scripts/utils.R")


### Outline ###

# - Check metadata for wonky trials (pwr mismatches & extra trials)
# - Demean and filter EMG data
# - Summarize pre-pulse EMG activity
# - Summarize amplitudes of pulse artifacts
# - Fix any sessions with backwards electrodes (inverted MEPs)
# - Detect MEP peaks, valleys, & onsets (initial pass)
# - Refine detection of MEP peaks, valleys, & onsets


### Additional cleaning of the trial metadata ###

# Check for and remove any extra trials per session
# (Several SR sessions have 1 to 7 extra trials for some reason)

pp_dat <- pp_dat %>%
  filter(frame <= pp_trial_count)

sr_dat <- sr_dat %>%
  filter(frame <= sr_trial_count)


# Check for consistent TMS power levels within subjects

# If power mismatch encountered, drop all sessions for ID or only drop
# odd session out?

# NOTE: SR 100 is the integer baseline, can calculate expected RMT values
# from that

sr_pwr <- sr_dat %>%
  group_by(id, state) %>%
  summarize(
    single_pulse = all(pwr_a == 0),
    all_equal = length(unique(pwr_b)) == 1,
    pwr = pwr_b[1]
  ) %>%
  mutate(
    rmt = pwr[state == 100],
    pwr_expected = round(rmt * (state / 100))
  )

pp_pwr <- pp_dat %>%
  group_by(id, state) %>%
  summarize(
    single_pulse = all(pwr_a == 0),
    all_equal = length(unique(pwr_a)) == 1 & length(unique(pwr_b)) == 1,
    valid_pwr = all((state == "LICI") == (pwr_a == pwr_b)),
    pwr_a = pwr_a[1],
    pwr_b = pwr_b[1]
  )

sr_bad_states <- subset(sr_pwr, !single_pulse | !all_equal)
sr_dat <- sr_dat %>%
  anti_join(sr_bad_states, by = c("id", "state"))

pp_bad_states <- subset(pp_pwr, single_pulse | !all_equal | !valid_pwr)
pp_dat <- pp_dat %>%
  anti_join(pp_bad_states, by = c("id", "state"))



### Preprocess EMG data ###

# Drop data from any trials excluded above

emgdat <- emgdat %>%
  semi_join(rbind(sr_dat, pp_dat), by = c("filename", "frame"))


# Get durations of EMG frames to check for any outliers

frame_durations <- emgdat %>%
  group_by(filename, frame) %>%
  summarize(
    max_time = max(time),
    n_frames = n()
  )


# Discard unnecessary EMG data following MEP period

emgdat <- emgdat %>%
  subset(time * 1000 <= max_time)


# Demean and filter line noise from the EMG signal for each trial

emgdat <- emgdat %>%
  group_by(filename, frame) %>%
  mutate(
    emg = emg - median(emg),
    emg_filt = dft_filt(emg, line_hz, srate, window = 1000)
  )


# Summarize EMG activity in pre-pulse period for later checking

prepulse_emg <- emgdat %>%
  filter(time * 1000 < pulse_on - 1) %>%
  filter(time * 1000 >= (pulse_on - emg_baseline_window)) %>%
  group_by(filename, frame) %>%
  summarize(
    rms = sqrt(mean(emg_filt ** 2)),
    madmed = mad(emg_filt),
    max_deviation = max(abs(emg_filt - median(emg_filt)) / mad(emg_filt)),
    minmax = max(emg_filt) - min(emg_filt)
  )


# Summarize TMS pulse artifact amplitudes in EMG signal

pulse_tmin <- (pulse_on - 5) / 1000
pulse_tmax <- (max_pulse_on + 5) / 1000

lici_pulse_onsets <- trialdat %>%
  subset(state == "LICI") %>%
  mutate(
    pulse = 2,
    pulse_onset = pulse_on + pulse_interval
  )

pulse_onsets <- trialdat %>%
  mutate(
    pulse = 1,
    pulse_onset = pulse_on + ifelse(state == "LICI", 0, pulse_interval)
  ) %>%
  rbind(lici_pulse_onsets) %>%
  select(c(filename, frame, pulse, pulse_onset))

emg_pulses <- emgdat %>%
  filter(time >= pulse_tmin & time <= pulse_tmax) %>%
  right_join(
    pulse_onsets, by = c("filename", "frame"),
    relationship = "many-to-many"
  ) %>%
  group_by(filename, frame, pulse) %>%
  filter(time * 1000 >= (pulse_onset)) %>%
  filter(time * 1000 <= (pulse_onset + pulse_window)) %>%
  summarize(
    pulse_amp = max(abs(emg_filt))
  ) %>%
  mutate(
    filename = as.factor(filename)
  )


# Extract post-pulse MEP windows following each supra-threshold pulse

mep_windows <- emgdat %>%
  filter(time * 1000 >= pulse_on) %>%
  filter(time * 1000 <= (max_pulse_on + 100)) %>%
  right_join(
    pulse_onsets, by = c("filename", "frame"),
    relationship = "many-to-many"
  ) %>%
  group_by(filename, frame, pulse) %>%
  filter(time * 1000 <= (pulse_onset + mep_window[2])) %>%
  filter(time * 1000 >= (pulse_onset + mep_window[1])) %>%
  select(c(filename, frame, pulse, time, emg, emg_filt))


# Detect and correct for recordings with inverted electrodes

mean_meps <- mep_windows %>%
  group_by(filename, frame) %>%
  mutate(time = time - min(time)) %>%
  group_by(filename, time) %>%
  mutate(
    mean_emg = mean(emg_filt)
  )

peak_orders <- mean_meps %>%
  group_by(filename) %>%
  summarize(
    tmin_avg = min(time[mean_emg == min(mean_emg)]),
    tmax_avg = min(time[mean_emg == max(mean_emg)]),
    max_first = tmax_avg < tmin_avg
  ) %>%
  select(c(filename, max_first))

emgdat <- emgdat %>%
  left_join(peak_orders, by = "filename") %>%
  mutate(
    emg = ifelse(max_first, emg, -emg),
    emg_filt = ifelse(max_first, emg_filt, -emg_filt)
  ) %>%
  select(-max_first)

mep_windows <- mep_windows %>%
  left_join(peak_orders, by = "filename") %>%
  mutate(
    emg = ifelse(max_first, emg, -emg),
    emg_filt = ifelse(max_first, emg_filt, -emg_filt)
  ) %>%
  select(-max_first)



### Summarize MEPs using EMG data ###

# Detect peaks/amplitudes of MEPs (initial pass)

mep_peaks_init <- mep_windows %>%
  group_by(filename, frame, pulse) %>%
  group_modify(
    ~ detect_peaks(.x$emg_filt, .x$time)
  ) %>%
  mutate(
    ampl = vmax - vmin,
    wonky = tmin < tmax
  )


# Detect onsets of MEPs (initial pass)

mep_onsets <- mep_windows %>%
  left_join(
    select(mep_peaks_init, c(filename, frame, pulse, tmax, wonky)),
    by = c("filename", "frame", "pulse")
  ) %>%
  filter(!wonky) %>%
  filter(time <= tmax & time >= (tmax - max_peak_latency * 0.001)) %>%
  left_join(
    select(prepulse_emg, c(filename, frame, madmed)),
    by = c("filename", "frame")
  ) %>%
  group_by(filename, frame, pulse) %>%
  summarize(
    onset = detect_onset(emg_filt, time, madmed)
  )

mep_peaks_init <- mep_peaks_init %>%
  left_join(mep_onsets, by = c("filename", "frame", "pulse"))


# Get median MEP onsets and tmax/tmin values for each participant

avg_timecourses <- mep_peaks_init %>%
  subset(!wonky & grepl("_SR_", filename) & ampl > 50) %>%
  mutate(
    id = substr(filename, 1, 5)
  ) %>%
  group_by(id) %>%
  summarize(
    onset_avg = median(onset, na.rm = TRUE) - 1,
    tmax_avg = median(tmax) - 1,
    tmin_avg = median(tmin) - 1,
  )

mep_timing_est <- pulse_onsets %>%
  mutate(
    id = substr(filename, 1, 5)
  ) %>%
  left_join(avg_timecourses, by = "id") %>%
  mutate(
    pulse_onset = pulse_onset * 0.001,
    onset_est = floor((pulse_onset + onset_avg) * 1000) / 1000,
    tmax_est = pulse_onset + tmax_avg,
    tmin_est = pulse_onset + tmin_avg,
  ) %>%
  select(c(filename, frame, pulse, onset_est, tmax_est, tmin_est))


# Refine MEP peak detection using median timecourse info for each participant

mep_peaks <- mep_windows %>%
  left_join(mep_timing_est, by = c("filename", "frame", "pulse")) %>%
  group_by(filename, frame, pulse) %>%
  filter(time >= (onset_est - 0.0015) & time <= (tmin_est + 0.006)) %>%
  group_modify(
    ~ refine_peaks(.x$emg_filt, .x$time, .x$tmin_est)
  ) %>%
  mutate(
    ampl = vmax - vmin,
  )


# Redo onset detection after MEP refinement

mep_onsets <- mep_windows %>%
  left_join(
    select(mep_peaks, c(filename, frame, pulse, tmax)),
    by = c("filename", "frame", "pulse")
  ) %>%
  filter(time <= tmax & time >= (tmax - max_peak_latency * 0.001)) %>%
  left_join(
    select(prepulse_emg, c(filename, frame, madmed)),
    by = c("filename", "frame")
  ) %>%
  group_by(filename, frame, pulse) %>%
  summarize(
    onset = detect_onset(emg_filt, time, madmed)
  )

mep_peaks <- mep_peaks %>%
  left_join(mep_onsets, by = c("filename", "frame", "pulse"))


# Join summarized MEP data to trial metadata

pp_meps <- pp_dat %>%
  right_join(
    subset(mep_peaks, grepl("PP", filename)),
    by = c("filename", "frame")
  ) %>%
  left_join(prepulse_emg, by = c("filename", "frame")) %>%
  select(-pulse_interval)

sr_meps <- sr_dat %>%
  right_join(
    subset(mep_peaks, grepl("SR", filename)),
    by = c("filename", "frame")
  ) %>%
  left_join(prepulse_emg, by = c("filename", "frame")) %>%
  select(-pulse_interval)
