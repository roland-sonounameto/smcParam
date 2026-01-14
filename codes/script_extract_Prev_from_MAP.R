# =============================================================================
# MALARIA PREVALENCE ANALYSIS - VELINGARA, SENEGAL (2010-2024)
# =============================================================================

# Load required libraries
library(malariaAtlas)
library(tidyverse)
library(sf)
library(exactextractr)
library(patchwork)

# =============================================================================
# 1. DOWNLOAD AND LOAD SENEGAL SHAPEFILE
# =============================================================================
cat("Downloading Senegal administrative boundaries...\n")

# Method 1: Using malariaAtlas package (RECOMMENDED - Most reliable)
sen_shp_full <- getShp(ISO = "SEN", admin_level = "admin2")

# Filter for Velingara department
# Note: There are multiple "Velingara" areas in Senegal
sen_shp <- sen_shp_full %>%
  filter(str_detect(name_2, regex("v[ée]lingara", ignore_case = TRUE)))

cat(sprintf("\nFound %d administrative unit(s) matching 'Velingara':\n", nrow(sen_shp)))
print(sen_shp %>% st_drop_geometry() %>% select(name_1, name_2, name_0))


# Quick visualization
plot(st_geometry(sen_shp), main = "Velingara Administrative Boundaries", 
     col = "lightblue", border = "darkblue", lwd = 2)

# =============================================================================
# 2. DOWNLOAD MALARIA PREVALENCE RASTERS (2010-2024)
# =============================================================================

pfpr_rasters <- getRaster(
  dataset_id = "Malaria__202508_Global_Pf_Parasite_Rate",
  shp = sen_shp,
  year = 2000:2015
)

# Quick visualization of all years
autoplot_MAPraster(pfpr_rasters) +
  labs(title = "PfPR2-10 Rasters for Velingara (2010-2024)")

# =============================================================================
# 3. EXTRACT PREVALENCE DATA BY YEAR
# =============================================================================

# Check the class of pfpr_rasters and convert if needed
cat(sprintf("Raster object class: %s\n", class(pfpr_rasters)[1]))

# Convert SpatRasterCollection to individual rasters if needed
library(terra)

# If it's a SpatRasterCollection, we need to process each year separately
if (inherits(pfpr_rasters, "SpatRasterCollection")) {
  cat("Converting SpatRasterCollection to SpatRaster stack...\n")
  cat(sprintf("Number of elements in collection: %d\n", length(pfpr_rasters)))
  
  # Convert SpatRasterCollection to a single SpatRaster with multiple layers
  # Method 1: Try to merge/stack all rasters
  tryCatch({
    # Get all rasters from collection and stack them
    raster_list <- list()
    for (i in 1:length(pfpr_rasters)) {
      cat(sprintf("  Extracting raster %d...\n", i))
      raster_list[[i]] <- pfpr_rasters[i]  # Use single bracket
    }
    
    # Stack all rasters together
    pfpr_rasters_stacked <- rast(raster_list)
    cat(sprintf("✓ Created stacked raster with %d layers\n", nlyr(pfpr_rasters_stacked)))
    
    # Now extract from the stacked raster
    pfpr_stats <- exact_extract(
      pfpr_rasters_stacked,
      sen_shp,
      c('mean', 'min', 'max', 'stdev', 'median'),
      progress = TRUE
    )
    
  }, error = function(e) {
    cat("Method 1 failed, trying alternative approach...\n")
    
    # Method 2: Process each raster individually
    pfpr_stats_list <- list()
    
    for (i in 1:length(pfpr_rasters)) {
      cat(sprintf("Processing year %d of %d...\n", i, length(pfpr_rasters)))
      
      # Extract the i-th raster using single bracket
      year_raster <- pfpr_rasters[i]
      
      # Extract statistics
      stats <- exact_extract(
        year_raster,
        sen_shp,
        c('mean', 'min', 'max', 'stdev', 'median'),
        progress = FALSE
      )
      
      pfpr_stats_list[[i]] <- stats
    }
    
    # Combine all years into one dataframe
    pfpr_stats <<- bind_cols(pfpr_stats_list)
  })
  
} else if (inherits(pfpr_rasters, "SpatRaster")) {
  # If it's already a SpatRaster, extract directly
  cat("Processing SpatRaster directly...\n")
  pfpr_stats <- exact_extract(
    pfpr_rasters,
    sen_shp,
    c('mean', 'min', 'max', 'stdev', 'median'),
    progress = TRUE
  )
} else {
  # If it's a RasterStack or RasterBrick (old raster package)
  cat("Processing with raster package...\n")
  library(raster)
  pfpr_stats <- exact_extract(
    pfpr_rasters,
    sen_shp,
    c('mean', 'min', 'max', 'stdev', 'median'),
    progress = TRUE
  )
}

cat(sprintf("Extracted data dimensions: %d rows x %d columns\n", 
            nrow(pfpr_stats), ncol(pfpr_stats)))

# =============================================================================
# 4. CREATE CLEAN TIME SERIES DATAFRAME
# =============================================================================
cat(sprintf("Column names found: %d\n", length(names(pfpr_stats))))

# Display first few column names to understand structure
cat("\nFirst 10 column names:\n")
print(head(names(pfpr_stats), 10))

# Identify columns containing PfPR data (try multiple patterns)
mean_cols <- grep("^mean\\.", names(pfpr_stats), value = TRUE)

# Filter out mask columns
mean_cols <- mean_cols[!grepl("mask|sparsely", mean_cols, ignore.case = TRUE)]

cat(sprintf("\nFound %d data columns (after filtering masks)\n", length(mean_cols)))

# Build comprehensive time series
velingara_time_series <- tibble(
  year = 2000:(2000 + length(mean_cols) - 1),
  location = sen_shp$name_2[1],
  region = sen_shp$name_1[1]
)

# Extract mean values
if (length(mean_cols) > 0) {
  velingara_time_series$pfpr_mean <- as.numeric(pfpr_stats[1, mean_cols]) * 100
  
  # Also extract min, max, median if available
  min_cols <- grep("^min\\.", names(pfpr_stats), value = TRUE)
  min_cols <- min_cols[!grepl("mask|sparsely", min_cols, ignore.case = TRUE)]
  
  max_cols <- grep("^max\\.", names(pfpr_stats), value = TRUE)
  max_cols <- max_cols[!grepl("mask|sparsely", max_cols, ignore.case = TRUE)]
  
  median_cols <- grep("^median\\.", names(pfpr_stats), value = TRUE)
  median_cols <- median_cols[!grepl("mask|sparsely", median_cols, ignore.case = TRUE)]
  
  stdev_cols <- grep("^stdev\\.", names(pfpr_stats), value = TRUE)
  stdev_cols <- stdev_cols[!grepl("mask|sparsely", stdev_cols, ignore.case = TRUE)]
  
  n_years <- length(mean_cols)
  
  if (length(min_cols) >= n_years) {
    velingara_time_series$pfpr_min <- as.numeric(pfpr_stats[1, min_cols[1:n_years]]) * 100
  }
  if (length(max_cols) >= n_years) {
    velingara_time_series$pfpr_max <- as.numeric(pfpr_stats[1, max_cols[1:n_years]]) * 100
  }
  if (length(median_cols) >= n_years) {
    velingara_time_series$pfpr_median <- as.numeric(pfpr_stats[1, median_cols[1:n_years]]) * 100
  }
  if (length(stdev_cols) >= n_years) {
    velingara_time_series$pfpr_sd <- as.numeric(pfpr_stats[1, stdev_cols[1:n_years]]) * 100
  }
} else {
  stop("ERROR: No valid prevalence columns found. Please check the raster data structure.")
}

# Display results
cat("\n--- PREVALENCE DATA (2010-2024) ---\n")
print(velingara_time_series, n = 15)

# =============================================================================
# 5. TIME SERIES VISUALIZATION
# =============================================================================
cat("\nCreating time series visualizations...\n")

# Main trend plot with confidence bounds
plot_trend <- ggplot(velingara_time_series, aes(x = year, y = pfpr_mean)) +
  geom_ribbon(aes(ymin = pfpr_min, ymax = pfpr_max), 
              fill = "steelblue", alpha = 0.2) +
  geom_line(color = "darkred", size = 1.2) +
  geom_point(color = "darkred", size = 3, shape = 21, fill = "white", stroke = 2) +
  geom_text(aes(label = sprintf("%.1f%%", pfpr_mean)), 
            vjust = -1.5, size = 3, color = "darkred") +
  labs(
    title = "Malaria Prevalence (PfPR2-10) in Velingara, Senegal",
    subtitle = "2010-2024 | Shaded area shows min-max range across district",
    x = "Year",
    y = "Prevalence (%)",
    caption = "Source: Malaria Atlas Project (MAP)"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank()
  ) +
  scale_x_continuous(breaks = 2010:2024) +
  scale_y_continuous(limits = c(0, max(velingara_time_series$pfpr_max, na.rm = TRUE) * 1.1))

print(plot_trend)

# Change over time plot
velingara_time_series_change <- velingara_time_series %>%
  mutate(
    change_from_2010 = pfpr_mean - pfpr_mean[1],
    pct_change = ((pfpr_mean - pfpr_mean[1]) / pfpr_mean[1]) * 100
  )

plot_change <- ggplot(velingara_time_series_change, aes(x = year, y = change_from_2010)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_bar(aes(fill = change_from_2010 > 0), stat = "identity", width = 0.7) +
  scale_fill_manual(values = c("TRUE" = "coral", "FALSE" = "steelblue"),
                    guide = "none") +
  labs(
    title = "Change in Malaria Prevalence (from 2010 baseline)",
    x = "Year",
    y = "Percentage Point Change",
    caption = "Positive values indicate increase from 2010"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  ) +
  scale_x_continuous(breaks = seq(2010, 2024, 2))

print(plot_change)

# =============================================================================
# 6. SPATIAL VISUALIZATION FOR SELECTED YEARS
# =============================================================================
cat("\nCreating spatial comparison maps...\n")

# Extract prevalence for key years: 2010, 2017, 2024
years_to_plot <- c(2010, 2017, 2024)
spatial_data <- sen_shp

for (yr in years_to_plot) {
  year_idx <- which(velingara_time_series$year == yr)
  if (length(year_idx) > 0) {
    spatial_data[[paste0("pfpr_", yr)]] <- velingara_time_series$pfpr_mean[year_idx]
  }
}

# Create spatial plots
plot_2010 <- ggplot(spatial_data) +
  geom_sf(aes(fill = pfpr_2010), color = "white", size = 1) +
  scale_fill_viridis_c(option = "magma", name = "PfPR (%)", 
                       limits = c(0, max(velingara_time_series$pfpr_mean, na.rm = TRUE))) +
  labs(title = "2010") +
  theme_void() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

plot_2017 <- ggplot(spatial_data) +
  geom_sf(aes(fill = pfpr_2017), color = "white", size = 1) +
  scale_fill_viridis_c(option = "magma", name = "PfPR (%)",
                       limits = c(0, max(velingara_time_series$pfpr_mean, na.rm = TRUE))) +
  labs(title = "2017") +
  theme_void() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

plot_2024 <- ggplot(spatial_data) +
  geom_sf(aes(fill = pfpr_2024), color = "white", size = 1) +
  scale_fill_viridis_c(option = "magma", name = "PfPR (%)",
                       limits = c(0, max(velingara_time_series$pfpr_mean, na.rm = TRUE))) +
  labs(title = "2024") +
  theme_void() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

combined_spatial <- plot_2010 + plot_2017 + plot_2024 +
  plot_annotation(
    title = "Malaria Prevalence Evolution in Velingara",
    subtitle = "Key years: 2010, 2017, 2024",
    caption = "Source: Malaria Atlas Project"
  )

print(combined_spatial)

# =============================================================================
# 7. EXPORT RESULTS
# =============================================================================
cat("\n=============================================================\n")
cat("Saving results...\n")
cat("=============================================================\n")

# Save time series data
write_csv(
  velingara_time_series,
  "velingara_pfpr_2010_2024.csv"
)

# Save change data
write_csv(
  velingara_time_series_change,
  "velingara_pfpr_change_analysis.csv"
)

# Save spatial data with all years
spatial_output <- sen_shp
for (i in 1:nrow(velingara_time_series)) {
  yr <- velingara_time_series$year[i]
  spatial_output[[paste0("pfpr_", yr)]] <- velingara_time_series$pfpr_mean[i]
}

st_write(
  spatial_output,
  "velingara_spatial_pfpr.gpkg",
  delete_dsn = TRUE,
  quiet = TRUE
)

# Save plots
ggsave("velingara_trend.png", plot_trend, width = 12, height = 6, dpi = 300)
ggsave("velingara_change.png", plot_change, width = 10, height = 6, dpi = 300)
ggsave("velingara_spatial_comparison.png", combined_spatial, width = 14, height = 5, dpi = 300)

cat("\n✓ Files saved successfully:\n")
cat("  - velingara_pfpr_2010_2024.csv (time series data)\n")
cat("  - velingara_pfpr_change_analysis.csv (change from baseline)\n")
cat("  - velingara_spatial_pfpr.gpkg (spatial data with all years)\n")
cat("  - velingara_trend.png (trend plot)\n")
cat("  - velingara_change.png (change plot)\n")
cat("  - velingara_spatial_comparison.png (spatial comparison)\n")

# =============================================================================
# 8. SUMMARY STATISTICS AND INSIGHTS
# =============================================================================
cat("\n=============================================================\n")
cat("SUMMARY STATISTICS - VELINGARA MALARIA PREVALENCE (2010-2024)\n")
cat("=============================================================\n\n")

cat(sprintf("Location: %s, %s Region\n", 
            sen_shp$name_2[1], sen_shp$name_1[1]))
cat(sprintf("Analysis period: 2010-2024 (15 years)\n\n"))

cat("--- OVERALL STATISTICS ---\n")
cat(sprintf("Mean prevalence (2010-2024): %.2f%%\n", 
            mean(velingara_time_series$pfpr_mean, na.rm = TRUE)))
cat(sprintf("Median prevalence: %.2f%%\n",
            median(velingara_time_series$pfpr_mean, na.rm = TRUE)))
cat(sprintf("Standard deviation: %.2f percentage points\n\n",
            sd(velingara_time_series$pfpr_mean, na.rm = TRUE)))

cat("--- EXTREMES ---\n")
cat(sprintf("Highest prevalence: %.2f%% (Year %d)\n",
            max(velingara_time_series$pfpr_mean, na.rm = TRUE),
            velingara_time_series$year[which.max(velingara_time_series$pfpr_mean)]))
cat(sprintf("Lowest prevalence: %.2f%% (Year %d)\n\n",
            min(velingara_time_series$pfpr_mean, na.rm = TRUE),
            velingara_time_series$year[which.min(velingara_time_series$pfpr_mean)]))

cat("--- TRENDS ---\n")
absolute_change <- velingara_time_series$pfpr_mean[15] - velingara_time_series$pfpr_mean[1]
percent_change <- (absolute_change / velingara_time_series$pfpr_mean[1]) * 100
cat(sprintf("Change 2010→2024: %.2f percentage points (%.1f%%)\n",
            absolute_change, percent_change))

# Calculate linear trend
if (nrow(velingara_time_series) > 5) {
  trend_model <- lm(pfpr_mean ~ year, data = velingara_time_series)
  trend_slope <- coef(trend_model)[2]
  cat(sprintf("Average annual change: %.3f percentage points/year\n",
              trend_slope))
  
  if (trend_slope < -0.1) {
    cat("→ Declining trend (good progress!)\n")
  } else if (trend_slope > 0.1) {
    cat("→ Increasing trend (concerning)\n")
  } else {
    cat("→ Relatively stable\n")
  }
}

cat("\n--- RECENT STATUS (2024) ---\n")
cat(sprintf("Current prevalence: %.2f%%\n", 
            velingara_time_series$pfpr_mean[15]))
cat(sprintf("Range within district: %.2f%% - %.2f%%\n",
            velingara_time_series$pfpr_min[15],
            velingara_time_series$pfpr_max[15]))

# WHO classification
current_pfpr <- velingara_time_series$pfpr_mean[15]
if (current_pfpr < 1) {
  classification <- "Very low transmission"
} else if (current_pfpr < 5) {
  classification <- "Low transmission"
} else if (current_pfpr < 10) {
  classification <- "Low-moderate transmission"
} else if (current_pfpr < 35) {
  classification <- "Moderate-high transmission"
} else {
  classification <- "High transmission"
}
cat(sprintf("WHO classification: %s\n", classification))

cat("\n=============================================================\n")
cat("Analysis complete! Check the output files for detailed data.\n")
cat("=============================================================\n")