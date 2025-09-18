#######################################
### HIIT MEP model reporting script ###
#######################################

# Author: Austin Hurst


### Import required packages ###

library(dplyr)
library(emmeans)
library(bayestestR)


### Summarize SR curve model ###

# Allow back-transforming estimates to % of estimated max

tran_sr <- make.tran("scale", y = sr_mep_dat$ampl_s, inner = "sqrt")
mod_sr <- update(ref_grid(mod_sr), tran = tran_sr)


# Get overall estimated marginal means

emm_ampl_sr <- emmeans(
  mod_sr, ~ state * session, level = 0.9, type = "response"
)
emm_ampl_sr_z <- emmeans(mod_sr, ~ state * session, level = 0.9)


# Test overall effect of TMS intensity on MEP amplitude

emm_sr_pwr <- emmeans(mod_sr, ~ state, type = "response")

emm_sr_pwr_z <- contrast(
  emmeans(mod_sr, ~ state), interaction = "consec"
)
describe_posterior(emm_sr_pwr_z, ci = 0.9, rope_ci = 1)


# Test overall effect of HIIT on MEP amplitude

emm_sr_eff <- mod_sr %>%
  emmeans(~ session, type = "response") %>%
  regrid() %>%
  pairs()

emm_sr_eff_z <- contrast(
  emmeans(mod_sr, ~ session), interaction = "pairwise"
)
describe_posterior(emm_sr_eff_z, ci = 0.9, rope_ci = 1)


# Get magnitudes of HIIT effects on MEP amplitude across power levels

emm_sr_diffs <- mod_sr %>%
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
mod_sici <- update(ref_grid(mod_sici), tran = tran_sici)


# Get overall estimated marginal means

emm_ampl_sici <- emmeans(
  mod_sici, ~ state * session, level = 0.9, type = "response"
)
emm_ampl_sici_z <- emmeans(mod_sici, ~ state * session, level = 0.9)


# Test overall presence/magnitude of SICI

emm_sici_avg <- mod_sici %>%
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

emm_sici_diffs <- mod_sici %>%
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
mod_icf <- update(ref_grid(mod_icf), tran = tran_icf)


# Get overall estimated marginal means

emm_ampl_icf <- emmeans(
  mod_icf, ~ state * session, level = 0.9, type = "response"
)
emm_ampl_icf_z <- emmeans(mod_icf, ~ state * session, level = 0.9)


# Test overall presence/magnitude of ICF

emm_icf_avg <- mod_icf %>%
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

emm_icf_diffs <- mod_icf %>%
  emmeans(~ state * session, type = "response") %>%
  regrid() %>%
  contrast(interaction = "pairwise")

emm_icf_eff_z <- contrast(
  emmeans(mod_icf, ~ state * session), interaction = "pairwise"
)
describe_posterior(emm_icf_eff_z, ci = 0.9, rope_ci = 1)
