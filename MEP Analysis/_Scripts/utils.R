##########################################
### Utility Functions for MEP Analysis ###
##########################################

library(dplyr)
library(tibble)
library(pracma)
library(ggplot2)



### Signal Processing Functions ###

# A line noise filter based on discrete Fourier transformation (DFT).
# Based on the 'zero' method of FieldTrip's ft_preproc_dftfilter, except it
# only supports a single channel at a time.

dft_filt <- function(signal, line_hz, srate, window = NA) {

  # Get the maximum number of samples divisible by the line noise frequency
  nsamples <- length(signal)
  if (is.na(window)) {
    n <- as.integer(nsamples / line_hz) * line_hz
  } else {
    n <- as.integer(window / line_hz) * line_hz
  }

  # Temporary subtract the mean from the signal
  sigmean <- mean(signal)
  signal <- signal - sigmean

  # Generate a complex sine wave at the line noise frequency
  time <- (1:nsamples - 1) / srate
  k <- 2 * pi * line_hz * time
  noise_tmp <- exp(1i * k)

  # Estimate the amplitude of the line noise from the signal
  ampl <- 2 * t(signal[1:n]) %*% pinv(t(noise_tmp[1:n]))
  noise_est <- noise_tmp * as.vector(ampl)

  # Subtract the estimated line noise from the signal and re-add the mean
  filtered <- Re(signal - noise_est) + sigmean

  filtered
}


dft_filt_sine <- function(signal, line_hz, srate, window = NA) {

  # Get the maximum number of samples divisible by the line noise frequency
  nsamples <- length(signal)
  if (is.na(window)) {
    n <- as.integer(nsamples / line_hz) * line_hz
  } else {
    n <- as.integer(window / line_hz) * line_hz
  }

  # Temporary subtract the mean from the signal
  sigmean <- mean(signal)
  signal <- signal - sigmean

  # Generate a complex sine wave at the line noise frequency
  time <- (1:nsamples - 1) / srate
  k <- 2 * pi * line_hz * time
  noise_tmp <- exp(1i * k)

  # Estimate the amplitude of the line noise from the signal
  ampl <- 2 * t(signal[1:n]) %*% pinv(t(noise_tmp[1:n]))
  noise_est <- noise_tmp * as.vector(ampl)

  # Subtract the estimated line noise from the signal and re-add the mean
  sine <- Re(noise_est) + sigmean

  sine
}


# A function for upsampling signals using spline interpolation.

spline_upsample <- function(signal, time, new_srate) {

  # Calculate the current and new periods for the signal
  current_period <- min(time - lag(time), na.rm = TRUE)
  new_period <- 1 / new_srate

  # If the new sample rate is higher, do spline interpolation
  if (new_period < current_period) {
    f <- splinefun(time, signal, method = "monoH.FC")
    time <- seq(min(time), max(time), by = new_period)
    signal <- f(time)
  }

  tibble(time = time, signal = signal)
}



### Peak Detection Functions ###

detect_peaks <- function(signal, time, min_srate) {

  # Get the values and timestamps of each inflection point (change in
  # direction) in the signal. This prevents points at edges from being
  # considered minima/maxima.
  dx <- signal - lag(signal)
  indices <- which(sign(dx) != sign(lead(dx)))
  inflections <- signal[indices]
  inflections_t <- time[indices]

  # Look for MEP min/max values within the window
  mep_max <- max(inflections)
  mep_min <- min(inflections)

  # Get timestamps of MEP max/min values
  mep_max_t <- min(inflections_t[inflections == mep_max])
  mep_min_t <- min(inflections_t[inflections == mep_min])

  # Return list of values
  tibble(
    vmax = mep_max, vmin = mep_min,
    tmax = mep_max_t, tmin = mep_min_t
  )

}


refine_peaks <- function(signal, time, tmin_est = NA) {

  # Get the values and timestamps of each inflection point (change in
  # direction) in the signal. This prevents points at edges from being
  # considered minima/maxima.
  dat <- tibble(signal = signal, time = time) %>%
    mutate(
      dx = signal - lag(signal),
      dir_change = sign(dx) != sign(lead(dx)),
      increasing = dx > 0
    )

  # Get max first
  valid_peaks <- dat %>%
    subset(dir_change & increasing & time < tmin_est[1]) %>%
    arrange(-signal)

  mep_max <- valid_peaks$signal[1]
  mep_max_t <- valid_peaks$time[1]

  # Get min after tmax
  mep_min <- NA
  mep_min_t <- NA
  if (!is.na(mep_max)) {

    # If any peaks > 0 following tmax, ignore any subsequent valleys as likely
    # being from secondary MEPs
    extra_peaks <- dat %>%
      subset(dir_change & increasing & time > tmin_est[1] & signal > 0) %>%
      arrange(time)

    tmin_limit <- ifelse(nrow(extra_peaks) > 0, extra_peaks$time, Inf)

    valid_valleys <- dat %>%
      subset(dir_change & !increasing & time > mep_max_t) %>%
      mutate(
        ignore = (time >= tmin_limit & any(time < tmin_limit & signal < 0)),
      ) %>%
      subset(!ignore) %>%
      arrange(signal)

    mep_min <- valid_valleys$signal[1]
    mep_min_t <- valid_valleys$time[1]
  }

  # Return list of values
  tibble(
    vmax = mep_max, vmin = mep_min,
    tmax = mep_max_t, tmin = mep_min_t
  )

}


detect_onset <- function(signal, time, baseline_var) {

  # Identify any points where signal is within 2x the baseline MADM
  # of zero and then leaves in samples prior to MEP peak
  near_baseline <- signal < baseline_var * 2
  if (!any(near_baseline)) {
    # If no samples near baseline, perform rough baseline correction
    # (happens if pulse artifact is large enough)
    signal <- signal - min(signal)
    near_baseline <- signal < baseline_var * 2
  }
  before_spike <- near_baseline & !lead(near_baseline)

  if (any(before_spike, na.rm = TRUE)) {
    onset <- max(which(before_spike))
  } else {
    onset <- length(time) - 1  # default to sample before peak
  }

  time[onset]
}



### Visualization Functions ###

plot_psd <- function(signal, srate, db = TRUE) {
  psd_dat <- spec.pgram(signal, pad = 1, taper = 0.2, plot = FALSE)
  freqs_hz <- psd_dat$freq * srate
  pwr <- psd_dat$spec
  if (db) {
    pwr <- log(pwr)
  }
  ggplot() +
    geom_line(aes(x = freqs_hz, y = pwr)) +
    xlab("Frequency (Hz)") +
    ylab("Power (dB)")
}

plot_mep <- function(amp, time, window = c(-0.5, 0.2)) {
  ggplot() +
    geom_line(aes(x = time, y = amp)) +
    geom_vline(x_intercept = peaks)
}
