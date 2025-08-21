setwd("~/Desktop/ERW PG project/Benthic inv")

# Load libraries
library(tidyverse)
library(readxl)  # Added missing library for read_xlsx
library(vegan)
library(mvabund)
library(car)
library(ggplot2)
library(emmeans)
library(viridis)


benthic_data <- read_xlsx("processed_benthic_data_with_biomass_and_metadata.xlsx")

cat("=== ERW BENTHIC INVERTEBRATE ANALYSIS - ENHANCED ===\n")

# =============================================================================
# 1. DATA PREPARATION
# =============================================================================
cat("\n1. DATA PREPARATION\n")

# Check data structure
str(benthic_data)

# Summarize by mesocosm and taxon
benthic_summary <- benthic_data %>%
  group_by(Mesocosm, WaterType, ERW_t_ha, Taxon) %>%
  summarise(Count = sum(Count, na.rm = TRUE), 
            Biomass = sum(Total_Biomass_mg, na.rm = TRUE), 
            .groups = "drop") %>%
  filter(Count > 0 | Biomass > 0)

# Community totals
community_totals <- benthic_summary %>%
  group_by(Mesocosm, WaterType, ERW_t_ha) %>%
  summarise(Total_Count = sum(Count), 
            Total_Biomass = sum(Biomass), 
            Taxa_Richness = n_distinct(Taxon), 
            .groups = "drop")

# Create wide matrices
taxa_wide_count <- benthic_summary %>%
  select(Mesocosm, Taxon, Count) %>%
  pivot_wider(names_from = Taxon, values_from = Count, values_fill = 0)

taxa_wide_biomass <- benthic_summary %>%
  select(Mesocosm, Taxon, Biomass) %>%
  pivot_wider(names_from = Taxon, values_from = Biomass, values_fill = 0)

# Join with metadata
meta_data <- community_totals %>% select(Mesocosm, WaterType, ERW_t_ha)
taxa_wide_count <- left_join(meta_data, taxa_wide_count, by = "Mesocosm")
taxa_wide_biomass <- left_join(meta_data, taxa_wide_biomass, by = "Mesocosm")

cat("Samples:", nrow(meta_data), "| Taxa:", ncol(taxa_wide_count) - 3, "\n")

# =============================================================================
# 2. DATA DISTRIBUTION & NORMALITY TESTING
# =============================================================================
cat("\n2. DATA DISTRIBUTION ANALYSIS\n")

# Community analysis data with transformations
community_analysis <- community_totals %>%
  mutate(Log_Count = log1p(Total_Count), Log_Biomass = log1p(Total_Biomass),
         WaterType = factor(WaterType), ERW_numeric = as.numeric(ERW_t_ha),
         ERW_factor = factor(ERW_t_ha))

# Test normality
normality_tests <- data.frame(
  Variable = c("Total_Count", "Log_Count", "Total_Biomass", "Log_Biomass"),
  Shapiro_p = c(shapiro.test(community_analysis$Total_Count)$p.value,
                shapiro.test(community_analysis$Log_Count)$p.value,
                shapiro.test(community_analysis$Total_Biomass)$p.value,
                shapiro.test(community_analysis$Log_Biomass)$p.value))

cat("Normality tests (Shapiro-Wilk p-values):\n")
print(normality_tests)

# Test variance homogeneity
cat("Levene's test p-values:\n")
cat("Total Biomass:", leveneTest(Total_Biomass ~ WaterType, data = community_analysis)$`Pr(>F)`[1], "\n")
cat("Log Biomass:", leveneTest(Log_Biomass ~ WaterType, data = community_analysis)$`Pr(>F)`[1], "\n")

# Identify rare taxa (present in <20% of samples)
taxon_stats <- benthic_summary %>%
  group_by(Taxon) %>%
  summarise(prevalence = mean(Count > 0), mean_count = mean(Count), .groups = "drop")

rare_taxa <- taxon_stats %>% filter(prevalence < 0.2) %>% pull(Taxon)
cat("Rare taxa excluded:", length(rare_taxa), "\n")

# Create cleaned matrices
common_taxa <- setdiff(colnames(taxa_wide_count)[-c(1:3)], rare_taxa)
taxa_matrix_count <- taxa_wide_count %>%
  select(all_of(c("Mesocosm", "WaterType", "ERW_t_ha", common_taxa))) %>%
  column_to_rownames("Mesocosm") %>% select(-WaterType, -ERW_t_ha) %>% as.matrix()

taxa_matrix_biomass <- taxa_wide_biomass %>%
  select(all_of(c("Mesocosm", "WaterType", "ERW_t_ha", common_taxa))) %>%
  column_to_rownames("Mesocosm") %>% select(-WaterType, -ERW_t_ha) %>% as.matrix()

# =============================================================================
# 2B. DESCRIPTIVE STATISTICS
# =============================================================================
cat("\n2B. DESCRIPTIVE STATISTICS\n")

# Long-format data for easier grouping
community_long <- community_analysis %>%
  select(WaterType, ERW_numeric, ERW_factor, Total_Count, Total_Biomass, Taxa_Richness) %>%
  pivot_longer(cols = c(Total_Count, Total_Biomass, Taxa_Richness),
               names_to = "Metric", values_to = "Value")

# Summary stats function
summary_stats <- function(data, group_vars) {
  data %>%
    group_by(across(all_of(group_vars)), Metric) %>%
    summarise(
      N = n(),
      Mean = mean(Value, na.rm = TRUE),
      SD = sd(Value, na.rm = TRUE),
      Min = min(Value, na.rm = TRUE),
      Max = max(Value, na.rm = TRUE),
      .groups = "drop"
    )
}

# Summary by WaterType
cat("Summary by WaterType:\n")
summary_by_water <- summary_stats(community_long, c("WaterType"))
print(summary_by_water)

# Summary by ERW level (factor)
cat("\nSummary by ERW Level:\n")
summary_by_erw <- summary_stats(community_long, c("ERW_factor"))
print(summary_by_erw)

# Summary by WaterType & ERW level
cat("\nSummary by WaterType x ERW Level:\n")
summary_by_both <- summary_stats(community_long, c("WaterType", "ERW_factor"))
print(summary_by_both)

# =============================================================================
# 3. DISSIMILARITY ANALYSIS
# =============================================================================
cat("\n3. DISSIMILARITY ANALYSIS\n")

bray_count <- vegdist(taxa_matrix_count, method = "bray")
bray_biomass <- vegdist(taxa_matrix_biomass, method = "bray")

cat("Count dissimilarity range:", round(range(bray_count), 3), "\n")
cat("Biomass dissimilarity range:", round(range(bray_biomass), 3), "\n")

# =============================================================================
# 4. PERMANOVA ANALYSIS (CORRECTED)
# =============================================================================
cat("\n4. PERMANOVA ANALYSIS\n")
# Prepare metadata for modeling
meta_model <- community_analysis %>%
  select(Mesocosm, WaterType, ERW_numeric, ERW_factor) %>%
  column_to_rownames("Mesocosm")

set.seed(123)
# PERMANOVA tests
perm_count_cat <- adonis2(taxa_matrix_count ~ ERW_factor * WaterType, 
                          data = meta_model, method = "bray", permutations = 999)
perm_biomass_cat <- adonis2(taxa_matrix_biomass ~ ERW_factor * WaterType, 
                            data = meta_model, method = "bray", permutations = 999)
perm_count_num <- adonis2(taxa_matrix_count ~ ERW_numeric * WaterType, 
                          data = meta_model, method = "bray", permutations = 999)
perm_biomass_num <- adonis2(taxa_matrix_biomass ~ ERW_numeric * WaterType, 
                            data = meta_model, method = "bray", permutations = 999)

# Print complete PERMANOVA results
cat("\n=== COMPLETE PERMANOVA RESULTS ===\n")

cat("\n--- Count Data (Categorical ERW) ---\n")
print(perm_count_cat)

cat("\n--- Biomass Data (Categorical ERW) ---\n")
print(perm_biomass_cat)

cat("\n--- Count Data (Numeric ERW) ---\n")
print(perm_count_num)

cat("\n--- Biomass Data (Numeric ERW) ---\n")
print(perm_biomass_num)

# Extract and report p-values systematically
cat("\n=== SUMMARY OF P-VALUES ===\n")

# For categorical ERW models
cat("Count (categorical ERW):\n")
cat("  ERW_factor p:", perm_count_cat$`Pr(>F)`[1], "\n")
cat("  WaterType p:", perm_count_cat$`Pr(>F)`[2], "\n")
cat("  ERW_factor:WaterType p:", perm_count_cat$`Pr(>F)`[3], "\n")

cat("Biomass (categorical ERW):\n")
cat("  ERW_factor p:", perm_biomass_cat$`Pr(>F)`[1], "\n")
cat("  WaterType p:", perm_biomass_cat$`Pr(>F)`[2], "\n")
cat("  ERW_factor:WaterType p:", perm_biomass_cat$`Pr(>F)`[3], "\n")

# For numeric ERW models
cat("Count (numeric ERW):\n")
cat("  ERW_numeric p:", perm_count_num$`Pr(>F)`[1], "\n")
cat("  WaterType p:", perm_count_num$`Pr(>F)`[2], "\n")
cat("  ERW_numeric:WaterType p:", perm_count_num$`Pr(>F)`[3], "\n")

cat("Biomass (numeric ERW):\n")
cat("  ERW_numeric p:", perm_biomass_num$`Pr(>F)`[1], "\n")
cat("  WaterType p:", perm_biomass_num$`Pr(>F)`[2], "\n")
cat("  ERW_numeric:WaterType p:", perm_biomass_num$`Pr(>F)`[3], "\n")

# Test dispersion homogeneity
disp_count <- betadisper(bray_count, meta_model$WaterType)
disp_biomass <- betadisper(bray_biomass, meta_model$WaterType)
cat("\nDispersion homogeneity test p-values:\n")
cat("Count:", anova(disp_count)$`Pr(>F)`[1], "\n")
cat("Biomass:", anova(disp_biomass)$`Pr(>F)`[1], "\n")

# Optional: Create a summary table for easier interpretation
summary_table <- data.frame(
  Model = c("Count_Categorical", "Count_Categorical", "Count_Categorical",
            "Biomass_Categorical", "Biomass_Categorical", "Biomass_Categorical",
            "Count_Numeric", "Count_Numeric", "Count_Numeric",
            "Biomass_Numeric", "Biomass_Numeric", "Biomass_Numeric"),
  Term = rep(c("ERW", "WaterType", "ERW:WaterType"), 4),
  P_value = c(perm_count_cat$`Pr(>F)`[1:3],
              perm_biomass_cat$`Pr(>F)`[1:3],
              perm_count_num$`Pr(>F)`[1:3],
              perm_biomass_num$`Pr(>F)`[1:3]),
  Significant = c(perm_count_cat$`Pr(>F)`[1:3] < 0.05,
                  perm_biomass_cat$`Pr(>F)`[1:3] < 0.05,
                  perm_count_num$`Pr(>F)`[1:3] < 0.05,
                  perm_biomass_num$`Pr(>F)`[1:3] < 0.05)
)

cat("\n=== PERMANOVA SUMMARY TABLE ===\n")
print(summary_table)

# =============================================================================
# 5. NMDS & PCA ORDINATION (UPDATED with viridis colorblind-friendly palette)
# =============================================================================
cat("\n5. NMDS & PCA ORDINATION\n")

# --- NMDS Analysis ---
set.seed(123)
nmds_count <- metaMDS(taxa_matrix_count, distance = "bray", k = 2, trymax = 100)
nmds_biomass <- metaMDS(taxa_matrix_biomass, distance = "bray", k = 2, trymax = 100)
cat("NMDS stress - Count:", round(nmds_count$stress, 3), "| Biomass:", round(nmds_biomass$stress, 3), "\n")

# Extract scores
nmds_scores_count <- scores(nmds_count, display = "sites")
nmds_scores_biomass <- scores(nmds_biomass, display = "sites")

# Set up consistent colors and shapes using viridis colorblind-friendly palette
water_levels <- unique(as.character(meta_model$WaterType))

# CORRECTED: Sort ERW levels numerically to ensure ascending color order
erw_levels <- sort(as.numeric(unique(as.character(meta_model$ERW_factor))))
erw_levels <- as.character(erw_levels)

# Create master viridis palette for all 6 ERW levels (0, 5, 10, 20, 50, 100)
all_erw_levels <- c("0", "5", "10", "20", "50", "100")
master_erw_colors <- viridis(length(all_erw_levels), option = "rocket")
names(master_erw_colors) <- all_erw_levels

# Extract colors only for ERW levels present in this dataset
erw_colors <- master_erw_colors[erw_levels]
names(erw_colors) <- erw_levels

# Define ERW levels to show in legend (filtered to 0, 20, 50, 100)
erw_legend_levels <- c("0", "20", "50", "100")
erw_legend_colors <- master_erw_colors[erw_legend_levels]
names(erw_legend_colors) <- erw_legend_levels

# Water type colors (using viridis endpoints for maximum contrast)
water_colors <- c("salmon", "#4ECDC4")[1:length(water_levels)]
names(water_colors) <- water_levels

# Create alpha versions for ellipses
erw_colors_alpha <- adjustcolor(erw_colors, alpha.f = 0.3)
names(erw_colors_alpha) <- names(erw_colors)

water_colors_alpha <- adjustcolor(water_colors, alpha.f = 0.3)
names(water_colors_alpha) <- names(water_colors)

# Shape mapping for water types
water_shapes <- c(16, 17)[1:length(water_levels)]
names(water_shapes) <- water_levels
shape_map <- ifelse(as.character(meta_model$WaterType) == water_levels[1], 16, 17)

# Enhanced plotting function with legends - FORCE ellipses regardless of sample size
plot_nmds_enhanced <- function(scores, grouping, group_type = "WaterType", plot_title = "", ellipse_col, fill_ellipse = FALSE) {
  plot(scores, type = "n", main = plot_title, xlab = "NMDS1", ylab = "NMDS2")
  
  # Add grid
  grid(col = "lightgray", lty = 3, lwd = 0.5)
  
  # FORCE ellipses for all groups regardless of sample size
  group_counts <- table(grouping)
  
  for (g in names(group_counts)) {
    idx <- grouping == g
    group_points <- scores[idx, , drop = FALSE]
    
    # Fix color lookup - ensure we're using the right key
    color_key <- as.character(g)
    color_to_use <- ellipse_col[color_key]
    
    # If color is NA, try to fix it with viridis fallback colors
    if (is.na(color_to_use) || is.null(color_to_use)) {
      # For ERW treatments, use master viridis palette for fallback
      if (g %in% c("0", "5", "10", "20", "50", "100")) {
        color_to_use <- master_erw_colors[g]
      } else {
        color_to_use <- viridis(1, begin = 0.5, option = "rocket")
      }
    }
    
    if (group_counts[g] >= 3) {
      # Standard ellipse for groups with 3+ points
      tryCatch({
        if (fill_ellipse) {
          ordiellipse(scores[idx, ], groups = rep(1, sum(idx)),
                      draw = "polygon",
                      col = adjustcolor(color_to_use, alpha.f = 0.2),
                      border = color_to_use, lwd = 3)
        } else {
          ordiellipse(scores[idx, ], groups = rep(1, sum(idx)),
                      draw = "lines",
                      col = color_to_use, lwd = 4)
        }
      }, error = function(e) {
        # Fall back to convex hull for this group
        if (nrow(group_points) >= 3) {
          hull_idx <- chull(group_points)
          hull_points <- group_points[c(hull_idx, hull_idx[1]), ]
          if (fill_ellipse) {
            polygon(hull_points, col = adjustcolor(color_to_use, alpha.f = 0.2), 
                    border = color_to_use, lwd = 3)
          } else {
            lines(hull_points, col = color_to_use, lwd = 4)
          }
        }
      })
    } else if (group_counts[g] == 2) {
      # For 2 points, draw ellipse-like shape or line
      tryCatch({
        if (fill_ellipse) {
          ordiellipse(scores[idx, ], groups = rep(1, sum(idx)),
                      draw = "polygon",
                      col = adjustcolor(color_to_use, alpha.f = 0.2),
                      border = color_to_use, lwd = 2)
        } else {
          ordiellipse(scores[idx, ], groups = rep(1, sum(idx)),
                      draw = "lines",
                      col = color_to_use, lwd = 2)
        }
      }, error = function(e) {
        # Draw circles around both points
        for (pt in 1:nrow(group_points)) {
          symbols(group_points[pt,1], group_points[pt,2], 
                  circles = 0.15, inches = FALSE, add = TRUE,
                  fg = color_to_use, lwd = 2)
        }
      })
    } else if (group_counts[g] == 1) {
      # Draw circle around single point
      symbols(group_points[1,1], group_points[1,2], 
              circles = 0.2, inches = FALSE, add = TRUE,
              fg = color_to_use, lwd = 3)
    }
  }
  
  # Add points with ERW colors and water type shapes (AFTER ellipses so they're on top)
  points(scores, col = erw_colors[meta_model$ERW_factor], 
         pch = shape_map, cex = 1.3, lwd = 1.5)
  
  # Determine which legend to show based on what ellipses represent
  if (group_type == "ERW") {
    # For ERW ellipse plots: water type shapes on top left, ERW colors on top right
    legend("topleft", 
           legend = water_levels, 
           pch = water_shapes[water_levels], 
           col = "black",
           title = "Water Type",
           cex = 0.8,
           bg = "white",
           box.col = "gray")
    
    # Show only filtered ERW levels (0, 20, 50, 100) in legend
    legend("topright", 
           legend = paste(erw_legend_levels, "t/ha"), 
           col = erw_legend_colors[erw_legend_levels], 
           pch = 16, 
           title = "ERW Treatment",
           cex = 0.8,
           bg = "white",
           box.col = "gray")
  } else {
    # For water type ellipse plots
    legend("topright", 
           legend = water_levels, 
           col = water_colors[water_levels], 
           pch = 16, 
           title = "Water Type",
           cex = 0.8,
           bg = "white",
           box.col = "gray")
    
    legend("topleft", 
           legend = water_levels, 
           pch = water_shapes[water_levels], 
           col = "black",
           title = "Water Type",
           cex = 0.8,
           bg = "white",
           box.col = "gray")
  }
}

# --- Align meta_model with NMDS scores before plotting ---
meta_model_count_aligned <- meta_model[rownames(nmds_scores_count), ]
meta_model_biomass_aligned <- meta_model[rownames(nmds_scores_biomass), ]

# Plot NMDSs with enhanced legends - SPECIFIC GROUPINGS FOR EACH SUBPLOT
par(mfrow = c(2, 2), mar = c(5, 4, 4, 2))

# a) Abundance NMDS with WaterType ellipses (UNSHADED LINES)
plot_nmds_enhanced(nmds_scores_count, meta_model_count_aligned$WaterType, "WaterType",
                   "a) Abundance", water_colors, FALSE)

# b) Abundance NMDS with ERW ellipses (UNSHADED LINES)
plot_nmds_enhanced(nmds_scores_count, meta_model_count_aligned$ERW_factor, "ERW", 
                   "b) Abundance", erw_colors, FALSE)

# c) Biomass NMDS with WaterType ellipses (UNSHADED LINES)
plot_nmds_enhanced(nmds_scores_biomass, meta_model_biomass_aligned$WaterType, "WaterType", 
                   "c) Biomass", water_colors, FALSE)

# d) Biomass NMDS with ERW ellipses (UNSHADED LINES)
plot_nmds_enhanced(nmds_scores_biomass, meta_model_biomass_aligned$ERW_factor, "ERW", 
                   "d) Biomass", erw_colors, FALSE)

par(mfrow = c(1, 1))

# =============================================================================
# 5B. PCA ANALYSIS - Benthic Invertebrates (UPDATED with consistent viridis colors)
# =============================================================================
cat("\n5B. PCA ANALYSIS (Filtering rare taxa: count ≤ 5 based on count data only)\n")

# Identify taxa to retain based on count threshold
taxa_sums_count <- colSums(taxa_matrix_count)
retained_taxa <- names(taxa_sums_count[taxa_sums_count > 5])

# Filter both count and biomass matrices using the same set of retained taxa
taxa_matrix_count_filtered <- taxa_matrix_count[, retained_taxa, drop = FALSE]
taxa_matrix_biomass_filtered <- taxa_matrix_biomass[, retained_taxa, drop = FALSE]

# Perform PCA on scaled data
pca_count <- rda(taxa_matrix_count_filtered, scale = TRUE)
pca_biomass <- rda(taxa_matrix_biomass_filtered, scale = TRUE)

# Prepare environmental variables - create dummy variables for each treatment level
erw_levels_sorted <- sort(as.numeric(unique(as.character(meta_model$ERW_factor))))
erw_levels_sorted <- as.character(erw_levels_sorted)
water_levels <- unique(meta_model$WaterType)

# Create dummy variables for each ERW treatment level
erw_dummy <- model.matrix(~ ERW_factor - 1, data = meta_model)
colnames(erw_dummy) <- paste0("ERW_", gsub("ERW_factor", "", colnames(erw_dummy)))

# Create dummy variables for each water type
water_dummy <- model.matrix(~ WaterType - 1, data = meta_model)
colnames(water_dummy) <- paste0("Water_", gsub("WaterType", "", colnames(water_dummy)))

# Combine all treatment variables
env_vars <- data.frame(erw_dummy, water_dummy)
rownames(env_vars) <- rownames(meta_model)

# --- CRITICAL FIX: Align env_vars with the PCA sites ---
# Get the actual site names from PCA results
pca_count_sites <- rownames(scores(pca_count, display = "sites"))
pca_biomass_sites <- rownames(scores(pca_biomass, display = "sites"))

# Subset environmental variables to match PCA sites exactly
env_vars_aligned_count <- env_vars[pca_count_sites, , drop = FALSE]
env_vars_aligned_biomass <- env_vars[pca_biomass_sites, , drop = FALSE]

# Fit environmental vectors to the PCA ordination
env_fit_count <- envfit(pca_count, env_vars_aligned_count, permutations = 999)
env_fit_biomass <- envfit(pca_biomass, env_vars_aligned_biomass, permutations = 999)

# Display environmental fitting results
cat("\nEnvironmental vector fitting results (Count data):\n")
print(env_fit_count)
cat("\nEnvironmental vector fitting results (Biomass data):\n")
print(env_fit_biomass)

# Extract species (taxa) loadings for first 3 PCs
loadings_count <- scores(pca_count, choices = 1:3, display = "species")
loadings_biomass <- scores(pca_biomass, choices = 1:3, display = "species")

# Display top contributing taxa for PC1 and PC2 (Count)
cat("\nTop taxa driving PC1 and PC2 (Count):\n")
print(loadings_count[order(abs(loadings_count[,1]), decreasing = TRUE), ][1:5, ])
print(loadings_count[order(abs(loadings_count[,2]), decreasing = TRUE), ][1:5, ])

# Display top contributing taxa for PC1 and PC2 (Biomass)
cat("\nTop taxa driving PC1 and PC2 (Biomass):\n")
print(loadings_biomass[order(abs(loadings_biomass[,1]), decreasing = TRUE), ][1:5, ])
print(loadings_biomass[order(abs(loadings_biomass[,2]), decreasing = TRUE), ][1:5, ])

# Show variance explained by the first three PCs
cat("\nPCA (Count) % variance explained:\n")
print(summary(pca_count)$cont$importance[2, 1:3])
cat("\nPCA (Biomass) % variance explained:\n")
print(summary(pca_biomass)$cont$importance[2, 1:3])

# Create enhanced PCA biplot function with environmental vectors (UPDATED with consistent viridis colors)
plot_enhanced_pca_biplot <- function(pca_obj, env_fit_obj, title, scaling = 2) {
  # Get site scores (mesocosm positions)
  site_scores <- scores(pca_obj, choices = 1:2, display = "sites", scaling = scaling)
  # Get species scores (taxa arrows)
  species_scores <- scores(pca_obj, choices = 1:2, display = "species", scaling = scaling)
  # Get environmental vector scores
  env_scores <- scores(env_fit_obj, display = "vectors")
  
  # Get metadata for the mesocosms (ensure same order as site_scores)
  mesocosm_names <- rownames(site_scores)
  plot_meta <- meta_model[mesocosm_names, , drop = FALSE]
  
  # Filter out any missing data
  complete_cases <- complete.cases(plot_meta)
  if (!all(complete_cases)) {
    site_scores <- site_scores[complete_cases, , drop = FALSE]
    plot_meta <- plot_meta[complete_cases, , drop = FALSE]
  }
  
  # Get ERW levels in ascending numerical order for PCA plot
  erw_levels_plot <- sort(as.numeric(unique(as.character(plot_meta$ERW_factor))))
  erw_levels_plot <- as.character(erw_levels_plot)
  erw_colors_pca <- erw_colors[erw_levels_plot]
  names(erw_colors_pca) <- erw_levels_plot
  
  # Set up shapes for water types
  water_levels_plot <- unique(plot_meta$WaterType)
  water_shapes_pca <- water_shapes[water_levels_plot]
  
  # Map colors and shapes to each mesocosm
  point_colors <- erw_colors_pca[as.character(plot_meta$ERW_factor)]
  point_shapes <- water_shapes_pca[as.character(plot_meta$WaterType)]
  
  # Calculate axis ranges
  env_scale <- 2.5
  x_range <- range(c(site_scores[,1], species_scores[,1], env_scores[,1] * env_scale))
  y_range <- range(c(site_scores[,2], species_scores[,2], env_scores[,2] * env_scale))
  
  # Expand ranges slightly for better visualization
  x_range <- x_range + c(-0.15, 0.15) * diff(x_range)
  y_range <- y_range + c(-0.15, 0.15) * diff(y_range)
  
  # Create base plot
  plot(site_scores, type = "n",
       xlim = x_range, ylim = y_range,
       xlab = paste0("PC1 (", round(summary(pca_obj)$cont$importance[2,1] * 100, 1), "%)"),
       ylab = paste0("PC2 (", round(summary(pca_obj)$cont$importance[2,2] * 100, 1), "%)"),
       main = title)
  
  # Add grid
  grid(col = "lightgray", lty = 2)
  
  # Add origin lines
  abline(h = 0, v = 0, col = "gray", lty = 2)
  
  # Add mesocosm points with consistent viridis colors
  points(site_scores, col = point_colors, pch = point_shapes, cex = 1.2, lwd = 1.5)
  
  # Add species arrows (taxa)
  arrows(0, 0, species_scores[,1], species_scores[,2],
         length = 0.08, angle = 20, col = "blue", lwd = 1.2)
  
  # Add species labels
  text(species_scores[,1], species_scores[,2],
       labels = rownames(species_scores),
       col = "blue", cex = 0.7, pos = 4, offset = 0.2)
  
  # Add environmental vectors
  env_r2 <- env_fit_obj$vectors$r
  env_p <- env_fit_obj$vectors$pvals
  
  # Create significance stars
  sig_stars <- ifelse(env_p < 0.001, "***", 
                      ifelse(env_p < 0.01, "**", 
                             ifelse(env_p < 0.05, "*", "")))
  
  # Define colors for environmental arrows using viridis palette
  water_type_colors <- list(
    "Ground" = "salmon",
    "River" = "#4ECDC4"
  )
  
  # Add arrows for each treatment level
  for (i in 1:nrow(env_scores)) {
    var_name <- rownames(env_scores)[i]
    
    # Determine arrow color based on specific treatment
    if (grepl("ERW", var_name)) {
      # Extract ERW treatment level and match to consistent viridis color
      erw_level <- gsub("ERW_", "", var_name)
      arrow_color <- erw_colors_pca[erw_level]
      if (is.na(arrow_color)) {
        arrow_color <- master_erw_colors[erw_level]
        if (is.na(arrow_color)) {
          arrow_color <- viridis(1, option = "viridis")
        }
      }
    } else {
      # Use colors for water types
      water_type <- gsub("Water_", "", var_name)
      arrow_color <- water_type_colors[[water_type]]
      if (is.null(arrow_color)) arrow_color <- viridis(1, begin = 0.5, option = "viridis")
    }
    
    # Calculate arrow tip position
    tip_x <- env_scores[i,1] * env_scale
    tip_y <- env_scores[i,2] * env_scale
    
    # Add arrow
    arrows(0, 0, tip_x, tip_y, 
           length = 0.12, angle = 25, col = arrow_color, lwd = 2.5)
    
    # Clean up label name
    clean_label <- gsub("ERW_|Water_", "", var_name)
    if (grepl("ERW", var_name)) {
      clean_label <- paste0(clean_label, " t/ha")
    }
    
    # Create labels with significance
    if (env_p[i] < 0.05) {
      label_text <- paste0(clean_label, "\n(R²=", round(env_r2[i], 3), sig_stars[i], ")")
    } else {
      label_text <- clean_label
    }
    
    # Position label
    angle <- atan2(tip_y, tip_x)
    offset <- 0.35
    label_x <- tip_x + cos(angle) * offset
    label_y <- tip_y + sin(angle) * offset
    
    # Add label
    text(label_x, label_y, 
         labels = label_text, 
         col = arrow_color, cex = 0.9, font = 2, 
         adj = c(0.5, 0.5))
  }
  
  # Add legends using consistent viridis colors
  legend("topright", 
         legend = paste("ERW:", erw_levels_plot, "t/ha"), 
         col = erw_colors_pca, 
         pch = 16, 
         title = "ERW Treatment",
         cex = 0.7,
         bg = "white",
         box.col = "gray")
  
  legend("topleft", 
         legend = paste("Water:", water_levels_plot), 
         pch = water_shapes_pca, 
         col = "black",
         title = "Water Type",
         cex = 0.7,
         bg = "white",
         box.col = "gray")
}

# Plot enhanced PCA biplots side by side
par(mfrow = c(1, 2), mar = c(5, 4, 4, 2))
plot_enhanced_pca_biplot(pca_count, env_fit_count, "a) Abundance")
plot_enhanced_pca_biplot(pca_biomass, env_fit_biomass, "b) Biomass")
par(mfrow = c(1, 1))

# =============================================================================
# 6. TOTAL BIOMASS AND COUNT LINEAR MODELS
# =============================================================================
cat("\n6. TOTAL BIOMASS AND COUNT ANALYSIS\n")

# Fit comprehensive models
lm_biomass_cat <- lm(Log_Biomass ~ ERW_factor * WaterType, data = community_analysis)
lm_biomass_num <- lm(Log_Biomass ~ ERW_numeric * WaterType, data = community_analysis)
lm_count_cat <- lm(Log_Count ~ ERW_factor * WaterType, data = community_analysis)
lm_count_num <- lm(Log_Count ~ ERW_numeric * WaterType, data = community_analysis)
lm_richness_num <- lm(Taxa_Richness ~ ERW_numeric * WaterType, data = community_analysis)

# Test for quadratic relationships
lm_biomass_quad <- lm(Log_Biomass ~ poly(ERW_numeric, 2) * WaterType, data = community_analysis)
lm_count_quad <- lm(Log_Count ~ poly(ERW_numeric, 2) * WaterType, data = community_analysis)
lm_richness_quad <- lm(Taxa_Richness ~ poly(ERW_numeric, 2) * WaterType, data = community_analysis)

# Print model results
cat("Linear model results (ANOVA p-values):\n")

cat("\n--- LOG BIOMASS MODELS ---\n")
cat("Log Biomass ~ ERW(categorical) * WaterType:\n")
print(Anova(lm_biomass_cat, type = "III"))

cat("\nLog Biomass ~ ERW(numeric) * WaterType:\n")
print(Anova(lm_biomass_num, type = "III"))

cat("\n--- LOG COUNT MODELS ---\n")
cat("Log Count ~ ERW(categorical) * WaterType:\n")
print(Anova(lm_count_cat, type = "III"))

cat("\nLog Count ~ ERW(numeric) * WaterType:\n")
print(Anova(lm_count_num, type = "III"))

cat("\n--- TAXA RICHNESS MODELS ---\n")
cat("Taxa Richness ~ ERW(numeric) * WaterType:\n")
print(Anova(lm_richness_num, type = "III"))



# =============================================================================
# 9. ENHANCED INDIVIDUAL TAXON ANALYSIS WITH PLOT
# =============================================================================
cat("\n9. ENHANCED INDIVIDUAL TAXON ANALYSIS\n")

# Prepare taxon data with better error handling
taxon_responses <- LP_summary %>%
  mutate(
    Count = as.numeric(Count),
    Biomass = as.numeric(Biomass),
    Log_Count = log1p(as.numeric(Count)), 
    Log_Biomass = log1p(as.numeric(Biomass)),
    WaterType = factor(WaterType), 
    ERW_numeric = as.numeric(ERW_t_ha),
    ERW_factor = factor(ERW_t_ha, levels = as.character(erw_levels))
  ) %>%
  filter(!is.na(Count), !is.na(Biomass), !is.na(ERW_t_ha), !is.na(WaterType)) %>%
  group_by(Taxon) %>% 
  filter(sum(Count > 0, na.rm = TRUE) >= 5) %>% 
  ungroup()

# Initialize results list
results_list <- list()

# Get unique taxa to analyze
unique_taxa <- unique(taxon_responses$Taxon)
cat("Analyzing", length(unique_taxa), "taxa with sufficient data\n")

# Analyze each taxon
for (taxon_name in unique_taxa) {
  cat("Processing taxon:", taxon_name, "\n")
  
  taxon_data <- taxon_responses %>% filter(Taxon == taxon_name)
  
  for (response_type in c("Log_Count", "Log_Biomass")) {
    y_var <- taxon_data[[response_type]]
    
    if (var(y_var, na.rm = TRUE) == 0) {
      cat("No variation in", response_type, "for taxon:", taxon_name, "\n")
      results_list[[paste(taxon_name, response_type, sep = "_")]] <- data.frame(
        Taxon = taxon_name, 
        Response = response_type, 
        n_samples = nrow(taxon_data),
        ERW_num_p = NA, 
        Water_num_p = NA, 
        Interaction_num_p = NA, 
        ERW_num_slope = NA, 
        R_squared_num = NA, 
        stringsAsFactors = FALSE
      )
      next
    }
    
    tryCatch({
      model <- lm(y_var ~ ERW_numeric * WaterType, data = taxon_data)
      anova_res <- anova(model)
      
      ERW_p <- if(nrow(anova_res) >= 1) anova_res["ERW_numeric", "Pr(>F)"] else NA
      Water_p <- if(nrow(anova_res) >= 2) anova_res["WaterType", "Pr(>F)"] else NA
      Inter_p <- if(nrow(anova_res) >= 3) anova_res["ERW_numeric:WaterType", "Pr(>F)"] else NA
      
      ERW_slope <- coef(model)["ERW_numeric"]
      R2 <- summary(model)$r.squared
      
      results_list[[paste(taxon_name, response_type, sep = "_")]] <- data.frame(
        Taxon = taxon_name,
        Response = response_type,
        n_samples = nrow(taxon_data),
        ERW_num_p = ERW_p,
        Water_num_p = Water_p,
        Interaction_num_p = Inter_p,
        ERW_num_slope = ERW_slope,
        R_squared_num = R2,
        stringsAsFactors = FALSE
      )
      
    }, error = function(e) {
      cat("Error fitting model for taxon:", taxon_name, "response:", response_type, "\n")
      results_list[[paste(taxon_name, response_type, sep = "_")]] <- data.frame(
        Taxon = taxon_name,
        Response = response_type,
        n_samples = nrow(taxon_data),
        ERW_num_p = NA,
        Water_num_p = NA,
        Interaction_num_p = NA,
        ERW_num_slope = NA,
        R_squared_num = NA,
        stringsAsFactors = FALSE
      )
    })
  }
}

# Combine all results
all_results <- do.call(rbind, results_list)

# Define significance threshold
alpha <- 0.05

# Filter for significant taxa
significant_results <- all_results %>%
  filter(ERW_num_p < alpha | Interaction_num_p < alpha) %>%
  filter(!is.na(ERW_num_p))

# Print summary
cat("\nSignificant Taxa Summary:\n")
cat("Total taxa analyzed:", length(unique_taxa), "\n")
cat("Taxa with significant ERW or interaction effects:", length(unique(significant_results$Taxon)), "\n")

if(nrow(significant_results) > 0) {
  print(significant_results[, c("Taxon", "Response", "ERW_num_p", "Interaction_num_p", "R_squared_num")])
  
  # Get list of significant taxa
  significant_taxa <- unique(significant_results$Taxon)
  
  # Create the enhanced plot matching the uploaded image
  cat("\nCreating enhanced taxon response plot...\n")
  
  # Prepare data for plotting - use original Count data (not log-transformed) for the plot
  plot_data <- taxon_responses %>%
    filter(Taxon %in% significant_taxa) %>%
    # Group by ERW dose and water type to sum across significant taxa
    group_by(ERW_numeric, WaterType) %>%
    summarise(
      Total_Count = sum(Count, na.rm = TRUE),
      Log_Total_Count = log1p(sum(Count, na.rm = TRUE)),
      .groups = 'drop'
    )
  
  # Create the main plot using ggplot2
  library(ggplot2)
  
  # Create the plot matching the uploaded image style
  p <- ggplot(plot_data, aes(x = ERW_numeric, y = Log_Total_Count)) +
    # Add confidence bands first (so they're behind points)
    geom_smooth(aes(color = WaterType, fill = WaterType), 
                method = "lm", se = TRUE, alpha = 0.2, size = 1.2) +
    # Add points with consistent colors and shapes
    geom_point(aes(color = WaterType, shape = WaterType), 
               size = 2.5, alpha = 0.8, stroke = 1.2) +
    # Use consistent color scheme
    scale_color_manual(name = "Water Type", 
                       values = c("Ground" = "salmon", "River" = "#4ECDC4"),
                       labels = c("Ground", "River")) +
    scale_fill_manual(name = "Water Type", 
                      values = c("Ground" = "salmon", "River" = "#4ECDC4"),
                      labels = c("Ground", "River")) +
    scale_shape_manual(name = "Water Type", 
                       values = c("Ground" = 16, "River" = 17),
                       labels = c("Ground", "River")) +
    # Set axis labels and limits to match the uploaded image
    labs(
      x = "ERW Dose (t/ha)",
      y = "Log(Count + 1)",
      title = paste("Response of Significant Taxa (n =", length(significant_taxa), ")")
    ) +
    # Match the axis range from the uploaded image
    scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
    scale_y_continuous(limits = c(1.5, 4.0), breaks = seq(1.5, 4.0, 0.5)) +
    # Apply clean theme matching the uploaded image
    theme_minimal() +
    theme(
      panel.grid.major = element_line(color = "lightgray", size = 0.5),
      panel.grid.minor = element_line(color = "lightgray", size = 0.3),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      axis.text = element_text(size = 10),
      axis.title = element_text(size = 12),
      plot.title = element_text(size = 13, face = "bold"),
      legend.position = "right",
      legend.title = element_text(size = 11, face = "bold"),
      legend.text = element_text(size = 10),
      legend.background = element_rect(fill = "white", color = "gray", size = 0.5),
      legend.margin = margin(5, 5, 5, 5)
    ) +
    # Ensure proper legend layout
    guides(
      color = guide_legend(override.aes = list(size = 3)),
      shape = guide_legend(override.aes = list(size = 3)),
      fill = "none"
    )
  
  # Display the plot
  print(p)
  
  # Fit overall model for significant taxa and print summary
  overall_model <- lm(Log_Total_Count ~ ERW_numeric * WaterType, data = plot_data)
  overall_r2 <- round(summary(overall_model)$r.squared, 3)
  
  cat("\nOverall Model Summary for Significant Taxa:\n")
  cat("R² =", overall_r2, "\n")
  print(summary(overall_model))
  print(anova(overall_model))
  
  # Print the significant taxa included
  cat("\nSignificant taxa included in plot:\n")
  cat(paste(significant_taxa, collapse = ", "), "\n")
  
} else {
  cat("No taxa showed significant ERW or interaction effects.\n")
  cat("Consider relaxing the significance threshold or checking your data.\n")
}



# =============================================================================
# 8. POST-HOC ANALYSIS FOR CATEGORICAL TREATMENTS
# =============================================================================
cat("\n8. POST-HOC ANALYSIS\n")

# Perform post-hoc tests if main effects are significant
perform_posthoc <- function(model, response_name) {
  anova_result <- Anova(model, type = "III")
  
  cat(paste("\n--- POST-HOC ANALYSIS FOR", response_name, "---\n"))
  print(anova_result)
  
  # Check if ERW main effect is significant
  erw_p <- anova_results
  