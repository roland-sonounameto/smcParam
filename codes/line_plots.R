#================

library(dplyr)
library(tidyverse)
library(readxl)
library(ggplot2)
library(tidyr)

# Calculer moyenne et erreur standard par date et groupe d'âge
time_stats <- all_simul_merged %>%
  group_by(arm,date, age_group) %>%
  summarise(
    mean_prev = mean(prevalenceRate, na.rm = TRUE),
    se_prev = sd(prevalenceRate, na.rm = TRUE) / sqrt(n()),
    lower = mean_prev - 1.96 * se_prev,
    upper = mean_prev + 1.96 * se_prev,
    .groups = 'drop'
  )

time_stats$date <- as.Date(time_stats$date)

# Create the line plot with confidence intervals
ggplot(time_stats, aes(x = date, y = mean_prev, color = age_group, group = age_group)) +
  geom_line(size = 1) +
  geom_point(size = 2) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = age_group), 
              alpha = 0.2, color = NA) +  # Confidence interval ribbon
  facet_wrap(~ arm, scales = "free_y") +  # Facet by arm
  labs(
    title = " ",
    subtitle = " ",
    x = "Date",
    y = "Mean Prevalence",
    color = "Age Group",
    fill = "Age Group"
  ) +
  theme_bw() +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.minor = element_blank(),
    strip.background = element_blank()
  )
