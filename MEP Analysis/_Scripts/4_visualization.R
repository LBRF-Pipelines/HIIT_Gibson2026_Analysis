################################################
### Plots & Visualizations for HIIT MEP Data ###
################################################

# Author: Austin Hurst


### Import required packages ###

library(dplyr)
library(bayestestR)
library(ggplot2)



### Plot SR Curve Model ###

pd <- position_dodge(0.6)

sr_plot_dat <- emm_ampl_sr %>%
  describe_posterior(ci = 0.9, test = c()) %>%
  as_tibble()

ggplot(sr_plot_dat, aes(x = state, y = Median, color = session)) +
  geom_line(aes(group = session), lty = 2, position = pd, alpha = 0.5) +
  geom_point(position = pd, size = 2.3) +
  geom_errorbar(
    aes(ymin = CI_low, ymax = CI_high), width = 0, position = pd,
    linewidth = 0.8
  ) +
  ylab("MEP Amplitude (Scaled)") +
  xlab("TMS Intensity (% of RMT)") +
  scale_color_discrete(
    name = "Time",
    labels = c("Baseline", "Post-HIIT", "Post-HIIT (30 min)")
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1), limits = c(0, 0.7)
  ) +
  theme_classic() +
  theme(
    axis.title.x = element_text(margin = margin(t = 7)),
    axis.title.y = element_text(margin = margin(r = 5))
  )



### Plot Paired Pulse Models ###

# Plot SICI Data

pd <- position_dodge(0.4)

sici_plot_dat <- emm_ampl_sici %>%
  describe_posterior(ci = c(0.9, 0.6), test = c()) %>%
  as_tibble() %>%
  mutate(.width = CI)

ggplot(sici_plot_dat, aes(x = state, y = Median, color = session)) +
  geom_line(aes(group = session), lty = 2, position = pd, alpha = 0.5) +
  geom_pointinterval(
    aes(ymin = CI_low, ymax = CI_high), position = pd
  ) +
  ylab("MEP Amplitude (Scaled)") +
  xlab("Pulse Type") +
  scale_color_discrete(
    name = "Time",
    labels = c("Baseline", "Post-HIIT", "Post-HIIT (30 min)")
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1)
  ) +
  theme_classic() +
  theme(
    axis.title.x = element_text(margin = margin(t = 7)),
    axis.title.y = element_text(margin = margin(r = 5))
  )


# Plot ICF Data

pd <- position_dodge(0.4)

icf_plot_dat <- emm_ampl_icf %>%
  describe_posterior(ci = c(0.9, 0.6), test = c()) %>%
  as_tibble() %>%
  mutate(.width = CI)

ggplot(icf_plot_dat, aes(x = state, y = Median, color = session)) +
  geom_line(aes(group = session), lty = 6, position = pd, alpha = 0.5) +
  geom_point(position = pd, size = 2) +
  geom_pointinterval(
    aes(ymin = CI_low, ymax = CI_high), position = pd
  ) +
  ylab("MEP Amplitude (Scaled)") +
  xlab("Pulse Type") +
  scale_color_discrete(
    name = "Time",
    labels = c("Baseline", "Post-HIIT", "Post-HIIT (30 min)")
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0.2, 0.5)
  ) +
  theme_classic() +
  theme(
    axis.title.x = element_text(margin = margin(t = 7)),
    axis.title.y = element_text(margin = margin(r = 5))
  )



# Combined SICI and ICF plot

sici_plot_dat <- emm_ampl_sici %>%
  describe_posterior(ci = 0.9, test = c()) %>%
  as_tibble() %>%
  mutate(type = "SICI")

icf_plot_dat <- emm_ampl_icf %>%
  describe_posterior(ci = 0.9, test = c()) %>%
  as_tibble() %>%
  mutate(type = "ICF")

pp_plot_dat <- bind_rows(sici_plot_dat, icf_plot_dat) %>%
  mutate(
    state = ifelse(state == "120% SR", "Baseline", "Conditioned"),
    type = factor(type, levels = c("SICI", "ICF"))
  )

ggplot(pp_plot_dat, aes(x = state, y = Median, color = session)) +
  geom_line(aes(group = session), lty = 2, position = pd, alpha = 0.5) +
  geom_point(position = pd, size = 2) +
  geom_errorbar(
    aes(ymin = CI_low, ymax = CI_high), width = 0, position = pd,
    linewidth = 0.7
  ) +
  ylab("MEP Amplitude (Scaled)") +
  xlab("MEP Type") +
  scale_color_discrete(
    name = "Time",
    labels = c("Baseline", "Post-HIIT", "Post-HIIT (30 min)")
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1), limits = c(0, 0.5)
  ) +
  theme_classic() +
  theme(
    axis.title.x = element_text(margin = margin(t = 7)),
    axis.title.y = element_text(margin = margin(r = 5)),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
  ) +
  facet_wrap(~ type) +
  ylim(0, 0.5)



# Plot LICI Data

pd <- position_dodge(0.4)

lici_plot_dat <- emm_prob_lici %>%
  describe_posterior(ci = c(0.9, 0.6), test = c()) %>%
  as_tibble() %>%
  mutate(.width = CI)

ggplot(lici_plot_dat, aes(x = state, y = Median, color = session)) +
  geom_line(aes(group = session), lty = 2, position = pd, alpha = 0.5) +
  geom_pointinterval(aes(ymin = CI_low, ymax = CI_high), position = pd) +
  ylab("Probability Of Viable MEP") +
  xlab("Pulse Type") +
  scale_color_discrete(
    name = "Time",
    labels = c("Baseline", "Post-HIIT", "Post-HIIT (30 min)")
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1)
  ) +
  theme_classic() +
  theme(
    axis.title.x = element_text(margin = margin(t = 7)),
    axis.title.y = element_text(margin = margin(r = 5))
  )
