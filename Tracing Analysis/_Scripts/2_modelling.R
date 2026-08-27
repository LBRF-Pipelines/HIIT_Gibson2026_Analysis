######################################
### HIIT Tracelab modelling script ###
######################################


### Import required packages and functions ###

library(brms)
library(bayestestR)



### Set sampling settings for all models ###

n_warmup <- 3000
n_samples <- 8000
n_chains <- 4
n_cores <- 4

set.seed(530453080)



### Clean & wrangle data before running model ###

# Identify and remove participants with incomplete data

incomplete <- fulldat %>%
  group_by(db_id) %>%
  summarize(
    sessions = length(unique(session_num)),
    blocks = length(unique(session_num * 10 + block_num))
  ) %>%
  subset(blocks < 15)

cleandat <- fulldat %>%
  anti_join(incomplete, by = "db_id")


# Identify and remove trials where tracing was backwards

backwards_traces <- figtrace_equidist %>%
  anti_join(incomplete, by = c("id" = "db_id")) %>%
  group_by(id, session, block, trial) %>%
  mutate(
    err = line_length(x, y, trace.x, trace.y),
    err_rev = line_length(x, y, rev(trace.x), rev(trace.y))
  ) %>%
  summarize(
    eqd_err_mean = mean(err),
    eqd_err_mean_rev = mean(err_rev),
    err_rev_ratio = mean(err) / mean(err_rev)
  ) %>%
  subset(err_rev_ratio > 2)

merge_key_fulldat <- c(
  "db_id" = "id",
  "session_num" = "session",
  "block_num" = "block",
  "trial_num" = "trial"
)

cleandat <- cleandat %>%
  anti_join(backwards_traces, by = merge_key_fulldat)


# Wrangle & add group condition based on ID number

cleandat <- cleandat %>%
  mutate(
    random = figure_type == "random",
    hiit_order = case_when(
      participant <= 15 ~ "after",
      participant > 30 ~ "after",
      TRUE ~ "before"
    )
  )


### Run model looking at effects of HIIT group on shape learning ###

# Get conversion factor from pixels to mm for screen used

screen_size <- 24 # inches
screen_x <- 1920
screen_y <- 1080
mm_per_px <- (screen_size * 25.4) / sqrt(screen_x ** 2 + screen_y ** 2)

# Prepare data for modelling

err_dat <- cleandat %>%
  subset(!is.na(vresp)) %>%
  mutate(
    id = db_id,
    err = dtw_angle_err_mean,
    log_err = log(err),
    log_err_z = scale(log_err),
    complexity = log(sinuosity),
    log_vresp_z = scale(log(vresp)),
    session = as.factor(session_num),
    repeated = as.factor(!random),
    group = as.factor(hiit_order)
  )

contrasts(err_dat$session) <- contr.equalprior_pairs(3)
contrasts(err_dat$repeated) <- contr.equalprior_pairs(2)
contrasts(err_dat$group) <- contr.equalprior_pairs(2)


# Actually run the model

if (dir.exists("./mod_cache")) {

  # If model cache exists, reload model results
  mod_vresp <- readRDS("./mod_cache/mod_vresp.Rds")

} else {

  bf_vresp <- bf(
    log_err_z ~ log_vresp_z * session * repeated * group +
      (log_vresp_z * session * repeated | id)
  )

  mod_vresp_tmp <- brm(
    bf_vresp, data = err_dat,
    prior = c(
      prior(normal(0, 2), class = b),
      prior(exponential(1), class = sd),
      prior(exponential(1), class = sigma)
    ),
    chains = 0
  )

  mod_vresp <- update(
    mod_vresp_tmp, newdata = err_dat,
    recompile = FALSE,
    iter = n_samples, warmup = n_warmup,
    chains = n_chains, cores = n_cores
  )

  # Save model output to RData for future re-use

  dir.create("./mod_cache")
  saveRDS(mod_vresp, file = "./mod_cache/mod_vresp.Rds")

}
