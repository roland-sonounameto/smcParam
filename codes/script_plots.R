library(dplyr)
library(ggplot2)


# Calcul pour plusieurs métriques
time_stats_multi <- all_simul_merged %>%
  pivot_longer(cols = c(nUncomp, nSevere, prevalenceRate, incidenceRate),
               names_to = "metric",
               values_to = "value" ) %>%
  group_by(date, age_group, EIR, year, month, metric) %>%
  summarise(
    mean_value = mean(value, na.rm = TRUE),
    se_value = sd(value, na.rm = TRUE) / sqrt(n()),
    .groups = 'drop'
  )

ggplot(time_stats_multi, aes(x = date, y = mean_value, color = age_group)) +
  geom_line(linewidth = 0.8) +
  geom_ribbon(aes(ymin = mean_value - se_value,
                  ymax = mean_value + se_value,
                  fill = age_group),
              alpha = 0.1, color = NA) +
  facet_grid(metric ~ ., scales = "free_y") +
  labs(title = "Évolution de plusieurs métriques",
       x = "Date", y = "Valeur moyenne",
       color = "Groupe d'âge", fill = "Groupe d'âge") +
  theme_minimal()

ggplot(time_stats_multi %>% 
                        filter(metric == 'prevalenceRate'), aes(x = date, y = mean_value, color = age_group)) +
  geom_line(linewidth = 0.8, alpha = 0.7) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = mean_value - se_value,
                    ymax = mean_value + se_value),
                width = 0.1, alpha = 0.6) +
  labs(title = " ",
       x = "Date", y = " Prevalence",
       color = " ") +
  theme_minimal() +
  facet_wrap(~ age_group, scales = "free_y")  # Pour mieux voir chaque groupe


library(ggplot2)
library(dplyr)

# Assuming your data is in a dataframe called 'df'
# Convert date to Date format if needed
df$date <- as.Date(df$date)

# Create the line plot with confidence intervals
ggplot(time_stats_multi, aes(x = date, y = mean_nUncomp, color = age_group, group = age_group)) +
  geom_line(size = 1) +
  geom_point(size = 2) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = age_group), 
              alpha = 0.2, color = NA) +  # Confidence interval ribbon
  facet_wrap(~ arm, scales = "free_y") +  # Facet by arm
  labs(
    title = "Mean nUncomp by Age Group Over Time",
    subtitle = "With 95% Confidence Intervals",
    x = "Date",
    y = "Mean nUncomp",
    color = "Age Group",
    fill = "Age Group"
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "gray90", color = NA)
  )
