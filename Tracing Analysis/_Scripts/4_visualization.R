###############################################
### HIIT Tracelab data visualization script ###
###############################################


### Import required packages and functions ###

library(dplyr)
library(emmeans)
library(bayestestR)
library(ggplot2)



### Plot raw mean errors (in px) across sessions/figures/groups ###

emm_err_px %>%
  describe_posterior(ci = c(0.6, 0.9), test = c())


err_px_plot_dat <- emm_err_px %>%
  describe_posterior(ci = 0.9, test = c()) %>%
  as_tibble() %>%
  mutate(
    group = ifelse(
      group == "after", "HIIT After (Consolidation)", "HIIT Before (Priming)"
    )
  )

pd <- position_dodge(0.35)

ggplot(
  err_px_plot_dat,
  aes(x = session, y = Median, color = repeated)
) +
  geom_line(aes(group = repeated), lty = 2, alpha = 0.5) +
  geom_point(position = pd, size = 2.5) +
  geom_errorbar(
    aes(ymin = CI_low, ymax = CI_high), width = 0, position = pd,
    linewidth = 0.7
  ) +
  xlab("Learning Session") +
  ylab("Mean Error (px)") +
  scale_color_discrete(
    name = "Figure Type", labels = c("Random", "Repeated")
  ) +
  theme_bw() +
  theme(
    axis.title.x = element_text(margin = margin(t = 6)),
    axis.title.y = element_text(margin = margin(r = 5)),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(size = .1, color = "grey50"),
    panel.grid.minor.y = element_blank()
  ) +
  facet_wrap(~ group)



### Plot shape learning across groups/sessions ###

pd <- position_dodge(0.35)

eff_plot_dat <- mod_vresp %>%
  emmeans(~ repeated | (session * group)) %>%
  pairs() %>%
  describe_posterior(ci = 0.9, test = c()) %>%
  as_tibble()

ggplot(eff_plot_dat, aes(x = session, y = Median, color = group)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(aes(group = group), lty = 2, position = pd, alpha = 0.5) +
  geom_point(position = pd, size = 2.5) +
  geom_errorbar(
    aes(ymin = CI_low, ymax = CI_high), width = 0, position = pd,
    linewidth = 0.7
  ) +
  xlab("Learning Session") +
  ylab("Shape Learning Effect (d)") +
  scale_color_discrete(
    name = "HIIT Group", labels = c("Consolidation", "Priming")
  ) +
  theme_classic() +
  theme(
    axis.title.x = element_text(margin = margin(t = 6)),
    axis.title.y = element_text(margin = margin(r = 5))
  )
