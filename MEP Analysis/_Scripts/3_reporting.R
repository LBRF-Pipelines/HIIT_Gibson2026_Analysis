#######################################
### HIIT MEP model reporting script ###
#######################################

# Author: Austin Hurst


### Import required packages ###

library(dplyr)
library(emmeans)
library(bayestestR)



### Get MEP exclusion rates per model ###

# Get MEP exclusion rates for SR curve model

sr_exclusion_rates <- sr_dat %>%
  left_join(exclusion_info, by = c("filename", "frame")) %>%
  anti_join(too_many_missing_sr, by = "id") %>%
  summarize(
    pct_no_mep = mean(no_mep) * 100,
    pct_bad_by_emg = mean(bad_by_madm) * 100,
    pct_bad_by_ampl = mean(bad_by_ampl & !bad_by_madm) * 100,
    pct_bad_by_snr = mean(bad_by_snr & !bad_by_madm) * 100,
    pct_bad = mean(no_mep | bad_by_madm | bad_by_ampl | bad_by_snr) * 100,
  )


# Get MEP exclusion rates for SICI model

baseline_dat <- subset(sr_dat, state == 120) %>%
  mutate(state = as.character(state))

sici_exclusion_rates <- subset(pp_dat, state == "SICI") %>%
  bind_rows(baseline_dat) %>%
  left_join(exclusion_info, by = c("filename", "frame")) %>%
  anti_join(too_many_missing_baseline, by = "id") %>%
  anti_join(too_many_missing_sici, by = "id") %>%
  summarize(
    pct_no_mep = mean(no_mep) * 100,
    pct_bad_by_emg = mean(bad_by_madm) * 100,
    pct_bad_by_ampl = mean(bad_by_ampl & !bad_by_madm) * 100,
    pct_bad_by_snr = mean(bad_by_snr & !bad_by_madm) * 100,
    pct_bad = mean(no_mep | bad_by_madm | bad_by_ampl | bad_by_snr) * 100,
  )


# Get MEP exclusion rates for ICF model

icf_exclusion_rates <- subset(pp_dat, state == "ICF") %>%
  bind_rows(baseline_dat) %>%
  left_join(exclusion_info, by = c("filename", "frame")) %>%
  anti_join(too_many_missing_baseline, by = "id") %>%
  anti_join(too_many_missing_icf, by = "id") %>%
  summarize(
    pct_no_mep = mean(no_mep) * 100,
    pct_bad_by_emg = mean(bad_by_madm) * 100,
    pct_bad_by_ampl = mean(bad_by_ampl & !bad_by_madm) * 100,
    pct_bad_by_snr = mean(bad_by_snr & !bad_by_madm) * 100,
    pct_bad = mean(no_mep | bad_by_madm | bad_by_ampl | bad_by_snr) * 100,
  )


# Get MEP exclusion rates for LICI model

lici_exclusion_tmp <- subset(pp_dat, state == "LICI") %>%
  bind_rows(baseline_dat) %>%
  left_join(exclusion_info, by = c("filename", "frame")) %>%
  anti_join(too_many_missing_baseline, by = "id") %>%
  anti_join(too_many_missing_lici, by = "id")

lici_exclusion_rates <- lici_exclusion_tmp %>%
  subset(pulse == 1) %>%
  summarize(
    pct_bad_by_emg = mean(bad_by_madm) * 100,
    pct_no_mep = mean(state == "LICI" & no_mep & !bad_by_madm) * 100,
    pct_bad_by_ampl = mean(state == "LICI" & bad_by_ampl & !bad_by_madm) * 100,
    pct_bad_by_snr = mean(state == "LICI" & bad_by_snr & !bad_by_madm) * 100,
    pct_bad = mean(
      bad_by_madm | (state == "LICI" & (no_mep | bad_by_ampl | bad_by_snr))
    ) * 100,
  )

lici_exclusion_rates_p2 <- lici_exclusion_tmp %>%
  subset(pulse == 2) %>%
  summarize(
    pct_no_mep = mean(no_mep) * 100,
    pct_bad_by_emg = mean(bad_by_madm) * 100,
    pct_bad_by_ampl = mean(bad_by_ampl & !bad_by_madm) * 100,
    pct_bad_by_snr = mean(bad_by_snr & !bad_by_madm) * 100,
    pct_bad = mean(no_mep | bad_by_madm | bad_by_ampl | bad_by_snr) * 100,
  )



### Summarize SR curve model ###

# Allow back-transforming estimates to % of estimated max

tran_sr <- make.tran("scale", y = sr_mep_dat$ampl_s, inner = "sqrt")
mod_sr_s <- update(ref_grid(mod_sr), tran = tran_sr)


# Get overall estimated marginal means

emm_ampl_sr <- emmeans(
  mod_sr_s, ~ state * session, level = 0.9, type = "response"
)
emm_ampl_sr_z <- emmeans(mod_sr, ~ state * session, level = 0.9)


# Test overall effect of TMS intensity on MEP amplitude

emm_sr_pwr <- emmeans(mod_sr_s, ~ state, type = "response")

emm_sr_pwr_z <- contrast(
  emmeans(mod_sr, ~ state), interaction = "consec"
)
describe_posterior(emm_sr_pwr_z, ci = 0.9, rope_ci = 1)


# Test overall effect of HIIT on MEP amplitude

emm_sr_eff <- mod_sr_s %>%
  emmeans(~ session, type = "response") %>%
  regrid() %>%
  pairs()

emm_sr_eff_z <- contrast(
  emmeans(mod_sr, ~ session), interaction = "pairwise"
)
describe_posterior(emm_sr_eff_z, ci = 0.9, rope_ci = 1)


# Get magnitudes of HIIT effects on MEP amplitude across power levels

emm_sr_diffs <- mod_sr_s %>%
  emmeans(~ session | state, type = "response") %>%
  regrid() %>%
  contrast(interaction = "trt.vs.ctrl")

emm_sr_diffs_z <- contrast(
  emmeans(mod_sr, ~ session | state), interaction = "trt.vs.ctrl"
)
describe_posterior(emm_sr_diffs_z, ci = 0.9, rope_ci = 1)



### Summarize SICI model ###

# Allow back-transforming estimates to % of estimated max

tran_sici <- make.tran("scale", y = sici_mep_dat$ampl_s, inner = "sqrt")
mod_sici_s <- update(ref_grid(mod_sici), tran = tran_sici)


# Get overall estimated marginal means

emm_ampl_sici <- emmeans(
  mod_sici_s, ~ state * session, level = 0.9, type = "response"
)
emm_ampl_sici_z <- emmeans(mod_sici, ~ state * session, level = 0.9)


# Test overall presence/magnitude of SICI

emm_sici_avg <- mod_sici_s %>%
  emmeans(~ state, type = "response") %>%
  regrid() %>%
  pairs()

emm_sici_avg_z <- pairs(emmeans(mod_sici, ~ state))
describe_posterior(emm_sici_avg_z, ci = 0.9, rope_ci = 1)


# Test effects of HIIT on baseline and SICI pulses separately

emm_sici_diffs_z <- contrast(
  emmeans(mod_sici, ~ session | state), interaction = "pairwise"
)
describe_posterior(emm_sici_diffs_z, ci = 0.9, rope_ci = 1)


# Test effect of HIIT on magnitude of SICI

emm_sici_diffs <- mod_sici_s %>%
  emmeans(~ state * session, type = "response") %>%
  regrid() %>%
  contrast(interaction = "pairwise")

emm_sici_eff_z <- contrast(
  emmeans(mod_sici, ~ state * session), interaction = "pairwise"
)
describe_posterior(emm_sici_eff_z, ci = 0.9, rope_ci = 1)



### Summarize ICF model ###

# Allow back-transforming estimates to % of estimated max

tran_icf <- make.tran("scale", y = icf_mep_dat$ampl_s, inner = "sqrt")
mod_icf_s <- update(ref_grid(mod_icf), tran = tran_icf)


# Get overall estimated marginal means

emm_ampl_icf <- emmeans(
  mod_icf_s, ~ state * session, level = 0.9, type = "response"
)
emm_ampl_icf_z <- emmeans(mod_icf, ~ state * session, level = 0.9)


# Test overall presence/magnitude of ICF

emm_icf_avg <- mod_icf_s %>%
  emmeans(~ state, type = "response") %>%
  regrid() %>%
  pairs()

emm_icf_avg_z <- pairs(emmeans(mod_icf, ~ state))
describe_posterior(emm_icf_avg_z, ci = 0.9, rope_ci = 1)


# Test effects of HIIT on baseline and ICF pulses separately

emm_icf_diffs_z <- contrast(
  emmeans(mod_icf, ~ session | state), interaction = "pairwise"
)
describe_posterior(emm_icf_diffs_z, ci = 0.9, rope_ci = 1)


# Test effect of HIIT on magnitude of ICF

emm_icf_diffs <- mod_icf_s %>%
  emmeans(~ state * session, type = "response") %>%
  regrid() %>%
  contrast(interaction = "pairwise")

emm_icf_eff_z <- contrast(
  emmeans(mod_icf, ~ state * session), interaction = "pairwise"
)
describe_posterior(emm_icf_eff_z, ci = 0.9, rope_ci = 1)



### Summarize LICI model ###

# Get overall estimated marginal means

emm_prob_lici <- emmeans(
  mod_lici_binary, ~ state * session, level = 0.9, type = "response"
)
emm_prob_lici_z <- emmeans(mod_lici_binary, ~ state * session, level = 0.9)


# Test overall presence/magnitude of LICI

emm_lici_avg <- mod_lici_binary %>%
  emmeans(~ state, type = "response")

emm_lici_avg %>%
  regrid() %>%
  pairs() %>%
  describe_posterior(ci = 0.9) %>%
  as_tibble()


# Look at effects of exercise on MEP viability separately for each MEP type

emm_lici_session <- mod_lici_binary %>%
  emmeans(~ session | state, type = "response")

emm_lici_session %>%
  regrid() %>%
  pairs() %>%
  describe_posterior(ci = 0.9) %>%
  as_tibble()


# Test effect of HIIT on magnitude of LICI

mod_lici_binary %>%
  emmeans(~ state | session, type = "response") %>%
  regrid() %>%
  contrast(interaction = "pairwise", level = 0.9)

mod_lici_binary %>%
  emmeans(~ state * session, type = "response") %>%
  regrid() %>%
  contrast(interaction = "pairwise") %>%
  describe_posterior(ci = 0.9) %>%
  as_tibble()
