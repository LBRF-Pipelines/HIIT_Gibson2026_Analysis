##############################################
### HIIT Tracelab results reporting script ###
##############################################


### Import required packages and functions ###

library(dplyr)
library(emmeans)
library(bayestestR)



### Get demographics for sample ###

demographics <- cleandat %>%
  group_by(participant, hiit_order) %>%
  summarize(
    db_id = db_id[1],
    gender = sex[1],
    age = age[1],
    handedness = handedness[1],
    figure_set = figure_set[1]
  ) %>%
  ungroup() %>%
  mutate(
    figure_set = as.factor(figure_set),
    hiit_order = as.factor(hiit_order)
  )



### Report on exclusion rates ###

n_trials_original <- fulldat %>%
  anti_join(incomplete, by = "db_id") %>%
  nrow()

trial_cols <- c("id", "session", "block", "trial")

filtered_trials <- fulldat %>%
  anti_join(incomplete, by = "db_id") %>%
  left_join(
    select(no_shape_trials, all_of(c(trial_cols, "no_shape"))),
    by = merge_key_fulldat
  ) %>%
  left_join(
    select(incomplete_trials, all_of(c(trial_cols, "incomplete"))),
    by = merge_key_fulldat
  ) %>%
  left_join(
    select(gap_trials, all_of(c(trial_cols, "any_gaps"))),
    by = merge_key_fulldat
  ) %>%
  left_join(
    select(backwards_traces, all_of(c(trial_cols, "err_rev_ratio"))),
    by = merge_key_fulldat
  ) %>%
  ungroup() %>%
  summarize(
    no_shape = mean(!is.na(no_shape)) * 100,
    incomplete = mean(!is.na(incomplete)) * 100,
    large_gap = mean(!is.na(any_gaps)) * 100,
    backwards = mean(!is.na(err_rev_ratio)) * 100,
  )



### Report effects from model ###

# Create back-transform function to allow reporting units in pixels

tran_err <- make.tran("scale", y = err_dat$err, inner = "log")
mod_vresp_px <- update(ref_grid(mod_vresp), tran = tran_err)

emm_err_px <- emmeans(
  mod_vresp_px, ~ repeated * session * group, type = "response", level = 0.9
)


# Report main effects from model

emm_eff_shape <- emmeans(mod_vresp_px, ~ repeated, type = "response")
emm_eff_shape_z <- pairs(emmeans(mod_vresp, ~ repeated))
describe_posterior(emm_eff_shape_z, ci = 0.9, rope_ci = 1)

emm_eff_session <- emmeans(mod_vresp_px, ~ session, type = "response")
emm_eff_session_z <- pairs(emmeans(mod_vresp, ~ session))
describe_posterior(emm_eff_session_z, ci = 0.9, rope_ci = 1)

emm_eff_group <- emmeans(mod_vresp_px, ~ group, type = "response")
emm_eff_group_z <- pairs(emmeans(mod_vresp, ~ group))
describe_posterior(emm_eff_group_z, ci = 0.9, rope_ci = 1)


# Report on effect of response velocity

emm_eff_vresp <- emtrends(mod_vresp, ~ 1, var = "log_vresp_z")
emm_eff_vresp_group <- pairs(emtrends(mod_vresp, ~ group, var = "log_vresp_z"))
describe_posterior(emm_eff_vresp, ci = 0.9, rope_ci = 1)
describe_posterior(emm_eff_vresp_group, ci = 0.9, rope_ci = 1)


# Report on shape learning effects

emm_learning_groupwise <- mod_vresp %>%
  emmeans(~ repeated * session | group) %>%
  pairs(interaction = "trt.vs.ctrl")

describe_posterior(emm_learning_groupwise, ci = 0.9, rope_ci = 1)

emm_learning_eff <- mod_vresp %>%
  emmeans(~ repeated * session * group, type = "response") %>%
  pairs(interaction = "trt.vs.ctrl")

describe_posterior(emm_learning_eff, ci = 0.9, rope_ci = 1)
