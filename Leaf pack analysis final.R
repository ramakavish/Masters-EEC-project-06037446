# ERW Ecological Effects Analysis - Enhanced Version
# Analysis of leaf pack invertebrate community responses to ERW treatments
setwd("~/Desktop/ERW PG project/Leaf pack inv")

# Load libraries
library(tidyverse)
library(vegan)
library(mvabund)
library(car)
library(ggplot2)
library(viridis)

# Load data (uncomment and adjust filename as needed)
# LP_inv_data <- read.csv("your_data_file.csv")

# For testing purposes, create sample data structure if real data not available
if (!exists("LP_inv_data")) {
  cat("Creating sample data for testing purposes...\n")
  set.seed(123)
  LP_inv_data <- expand.grid(
    Mesocosm = paste0("M", 1:24),
    Taxon = c("Acari", "Asellus", "Chironomidae", "Lymnaeidae", "Ephemeroptera"),
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      WaterType = rep(c("Ground", "River"), length.out = n()),
      ERW_t_ha = rep(c(0, 5, 10, 20, 50, 100), length.out = n()),
      Count = rpois(n(), lambda = 5),
      Total_Biomass_mg = rgamma(n(), shape = 2, rate = 1)
    )
}

cat("=== ERW ECOLOGICAL ANALYSIS ===\n")

# =============================================================================
# 1. DATA PREPARATION
# =============================================================================
cat("\n1. DATA PREPARATION\n")

# Check data structure
str(LP_inv_data)

# Summarize by mesocosm and taxon
LP_summary <- LP_inv_data %>%
  group_by(Mesocosm, WaterType, ERW_t_ha, Taxon) %>%
  summarise(Count = sum(Count, na.rm = TRUE), 
            Biomass = sum(Total_Biomass_mg, na.rm = TRUE), 
            .groups = "drop") %>%
  filter(Count > 0 | Biomass > 0)

# Community totals
community_totals <- LP_summary %>%
  group_by(Mesocosm, WaterType, ERW_t_ha) %>%
  summarise(Total_Count = sum(Count), 
            Total_Biomass = sum(Biomass), 
            Taxa_Richness = n_distinct(Taxon), 
            .groups = "drop")

# Create wide matrices
taxa_wide_count <- LP_summary %>%
  select(Mesocosm, Taxon, Count) %>%
  pivot_wider(names_from = Taxon, values_from = Count, values_fill = 0)

taxa_wide_biomass <- LP_summary %>%
  select(Mesocosm, Taxon, Biomass) %>%
  pivot_wider(names_from = Taxon, values_from = Biomass, values_fill = 0)

# Join with metadata
meta_data <- community_totals %>% select(Mesocosm, WaterType, ERW_t_ha)
taxa_wide_count <- left_join(meta_data, taxa_wide_count, by = "Mesocosm")
taxa_wide_biomass <- left_join(meta_data, taxa_wide_biomass, by = "Mesocosm")

cat("Samples:", nrow(meta_data), "| Taxa:", ncol(taxa_wide_count) - 3, "\n")

# =============================================================================
# 2. ENHANCED COLOR PALETTE SETUP
# =============================================================================
cat("\n2. ENHANCED COLOR PALETTE SETUP\n")

# Get ERW levels in ascending numerical order
erw_levels <- sort(unique(LP_inv_data$ERW_t_ha))
water_levels <- unique(LP_inv_data$WaterType)

# Create consistent color palette using viridis rocket that scales linearly with concentration
n_erw <- length(erw_levels)
erw_colors <- viridis(n_erw, option = "rocket", begin = 0.1, end = 0.9)
names(erw_colors) <- as.character(erw_levels)

# Water type colors and shapes
water_colors <- c("Ground" = "salmon", "River" = "#4ECDC4")
water_shapes <- c("Ground" = 16, "River" = 17)

# Print color mapping
cat("ERW Treatment Color Mapping (rocket palette):\n")
for(i in seq_along(erw_levels)) {
  cat(sprintf("%3d t/ha: %s\n", erw_levels[i], erw_colors[i]))
}

# =============================================================================
# 3. DATA DISTRIBUTION & NORMALITY TESTING
# =============================================================================
cat("\n3. DATA DISTRIBUTION ANALYSIS\n")

# Community analysis data with transformations
community_analysis <- community_totals %>%
  mutate(Log_Count = log1p(Total_Count), 
         Log_Biomass = log1p(Total_Biomass),
         WaterType = factor(WaterType), 
         ERW_numeric = as.numeric(ERW_t_ha),
         ERW_factor = factor(ERW_t_ha, levels = as.character(erw_levels)))

# Test normality
normality_tests <- data.frame(
  Variable = c("Total_Count", "Log_Count", "Total_Biomass", "Log_Biomass"),
  Shapiro_p = c(
    shapiro.test(community_analysis$Total_Count)$p.value,
    shapiro.test(community_analysis$Log_Count)$p.value,
    shapiro.test(community_analysis$Total_Biomass)$p.value,
    shapiro.test(community_analysis$Log_Biomass)$p.value
  )
)
cat("Normality tests (Shapiro-Wilk p-values):\n")
print(normality_tests)

# Test variance homogeneity
cat("Levene's test p-values:\n")
cat("Total Biomass:", leveneTest(Total_Biomass ~ WaterType, data = community_analysis)$`Pr(>F)`[1], "\n")
cat("Log Biomass:", leveneTest(Log_Biomass ~ WaterType, data = community_analysis)$`Pr(>F)`[1], "\n")

# Identify rare taxa (present in <20% of samples)
taxon_stats <- LP_summary %>%
  group_by(Taxon) %>%
  summarise(prevalence = mean(Count > 0), mean_count = mean(Count), .groups = "drop")

rare_taxa <- taxon_stats %>% filter(prevalence < 0.2) %>% pull(Taxon)
cat("Rare taxa excluded:", length(rare_taxa), "\n")

# Create cleaned matrices
common_taxa <- setdiff(colnames(taxa_wide_count)[-c(1:3)], rare_taxa)
lp_taxamatrix_count <- taxa_wide_count %>%
  select(all_of(c("Mesocosm", "WaterType", "ERW_t_ha", common_taxa))) %>%
  column_to_rownames("Mesocosm") %>% 
  select(-WaterType, -ERW_t_ha) %>% 
  as.matrix()

lp_taxamatrix_biomass <- taxa_wide_biomass %>%
  select(all_of(c("Mesocosm", "WaterType", "ERW_t_ha", common_taxa))) %>%
  column_to_rownames("Mesocosm") %>% 
  select(-WaterType, -ERW_t_ha) %>% 
  as.matrix()

# =============================================================================
# 4. DISSIMILARITY ANALYSIS
# =============================================================================
cat("\n4. DISSIMILARITY ANALYSIS\n")

bray_count <- vegdist(lp_taxamatrix_count, method = "bray")
bray_biomass <- vegdist(lp_taxamatrix_biomass, method = "bray")

cat("Count dissimilarity range:", round(range(bray_count), 3), "\n")
cat("Biomass dissimilarity range:", round(range(bray_biomass), 3), "\n")

# =============================================================================
# 5. PERMANOVA ANALYSIS
# =============================================================================
cat("\n5. PERMANOVA ANALYSIS\n")

# Prepare metadata for modeling
meta_model <- community_analysis %>%
  select(Mesocosm, WaterType, ERW_numeric, ERW_factor) %>%
  column_to_rownames("Mesocosm")

set.seed(123)
# PERMANOVA tests
perm_count_cat <- adonis2(lp_taxamatrix_count ~ ERW_factor * WaterType, 
                          data = meta_model, method = "bray", permutations = 999)
perm_biomass_cat <- adonis2(lp_taxamatrix_biomass ~ ERW_factor * WaterType, 
                            data = meta_model, method = "bray", permutations = 999)
perm_count_num <- adonis2(lp_taxamatrix_count ~ ERW_numeric * WaterType, 
                          data = meta_model, method = "bray", permutations = 999)
perm_biomass_num <- adonis2(lp_taxamatrix_biomass ~ ERW_numeric * WaterType, 
                            data = meta_model, method = "bray", permutations = 999)

cat("PERMANOVA Results:\n")
cat("Count (categorical ERW) - ERW p:", perm_count_cat$`Pr(>F)`[1], "| Water p:", perm_count_cat$`Pr(>F)`[2], "\n")
cat("Biomass (categorical ERW) - ERW p:", perm_biomass_cat$`Pr(>F)`[1], "| Water p:", perm_biomass_cat$`Pr(>F)`[2], "\n")
cat("Count (numeric ERW) - ERW p:", perm_count_num$`Pr(>F)`[1], "| Water p:", perm_count_num$`Pr(>F)`[2], "\n")
cat("Biomass (numeric ERW) - ERW p:", perm_biomass_num$`Pr(>F)`[1], "| Water p:", perm_biomass_num$`Pr(>F)`[2], "\n")

# Test dispersion homogeneity
disp_count <- betadisper(bray_count, meta_model$WaterType)
disp_biomass <- betadisper(bray_biomass, meta_model$WaterType)
cat("Dispersion test p-values - Count:", anova(disp_count)$`Pr(>F)`[1], "| Biomass:", anova(disp_biomass)$`Pr(>F)`[1], "\n")

# =============================================================================
# 6. ENHANCED NMDS ANALYSIS WITH CONSISTENT COLORS
# =============================================================================
cat("\n6. ENHANCED NMDS ANALYSIS\n")

# Perform NMDS
set.seed(123)
nmds_count <- metaMDS(lp_taxamatrix_count, distance = "bray", k = 2, trymax = 100)
nmds_biomass <- metaMDS(lp_taxamatrix_biomass, distance = "bray", k = 2, trymax = 100)

cat("NMDS stress values - Count:", round(nmds_count$stress, 3), "| Biomass:", round(nmds_biomass$stress, 3), "\n")

# Extract NMDS scores
nmds_scores_count <- scores(nmds_count, display = "sites")
nmds_scores_biomass <- scores(nmds_biomass, display = "sites")

# Enhanced plotting function with consistent colors
plot_nmds_enhanced <- function(scores, grouping, group_type = "WaterType", plot_title = "", 
                               ellipse_col, fill_ellipse = FALSE, show_water_color_legend = FALSE) {
  plot(scores, type = "n", main = plot_title, xlab = "NMDS1", ylab = "NMDS2")
  
  # Add grid
  grid(col = "lightgray", lty = 3, lwd = 0.5)
  
  # Add ellipses
  group_counts <- table(grouping)
  cat("Group counts for", plot_title, ":\n")
  print(group_counts)
  
  for (g in names(group_counts)) {
    idx <- grouping == g
    color_key <- as.character(g)
    color_to_use <- ellipse_col[color_key]
    
    if (is.na(color_to_use) || is.null(color_to_use)) {
      color_to_use <- "gray50"
    }
    
    cat("Processing group:", g, "with", group_counts[g], "points, color:", color_to_use, "\n")
    
    if (group_counts[g] >= 3) {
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
        cat("Ellipse failed for group", g, ":", e$message, "\n")
        group_points <- scores[idx, , drop = FALSE]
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
      group_points <- scores[idx, , drop = FALSE]
      for (pt in 1:nrow(group_points)) {
        symbols(group_points[pt,1], group_points[pt,2], 
                circles = 0.15, inches = FALSE, add = TRUE,
                fg = color_to_use, lwd = 2)
      }
    } else if (group_counts[g] == 1) {
      group_points <- scores[idx, , drop = FALSE]
      symbols(group_points[1,1], group_points[1,2], 
              circles = 0.2, inches = FALSE, add = TRUE,
              fg = color_to_use, lwd = 3)
    }
  }
  
  # Add points with consistent ERW colors and water type shapes
  point_colors <- erw_colors[as.character(meta_model$ERW_factor)]
  point_shapes <- water_shapes[as.character(meta_model$WaterType)]
  
  points(scores, col = point_colors, pch = point_shapes, cex = 1.3, lwd = 1.5)
  
  # Add legends
  if (show_water_color_legend) {
    legend("topright", 
           legend = water_levels, 
           col = water_colors[water_levels], 
           pch = 16, 
           title = "Water Type",
           cex = 0.8,
           bg = "white",
           box.col = "gray")
  } else {
    legend("topright", 
           legend = paste(erw_levels, "t/ha"), 
           col = erw_colors[as.character(erw_levels)], 
           pch = 16, 
           title = "ERW Treatment",
           cex = 0.8,
           bg = "white",
           box.col = "gray")
  }
  
  legend("topleft", 
         legend = water_levels, 
         pch = water_shapes[water_levels], 
         col = "black",
         title = "Water Type",
         cex = 0.8,
         bg = "white",
         box.col = "gray")
}

# Plot NMDSs with enhanced legends and consistent colors
par(mfrow = c(2, 2), mar = c(5, 4, 4, 2))

# a) Abundance NMDS with WaterType ellipses
plot_nmds_enhanced(nmds_scores_count, meta_model$WaterType, "WaterType",
                   "a) Abundance", water_colors, FALSE, show_water_color_legend = TRUE)

# b) Count NMDS with ERW ellipses
plot_nmds_enhanced(nmds_scores_count, meta_model$ERW_factor, "ERW", 
                   "b) Abundance", erw_colors, FALSE, show_water_color_legend = FALSE)

# c) Biomass NMDS with WaterType ellipses
plot_nmds_enhanced(nmds_scores_biomass, meta_model$WaterType, "WaterType", 
                   "c) Biomass", water_colors, FALSE, show_water_color_legend = TRUE)

# d) Biomass NMDS with ERW ellipses
plot_nmds_enhanced(nmds_scores_biomass, meta_model$ERW_factor, "ERW", 
                   "d) Biomass", erw_colors, FALSE, show_water_color_legend = FALSE)

par(mfrow = c(1, 1))

# =============================================================================
# 7. ENHANCED PCA ANALYSIS WITH CONSISTENT COLORS
# =============================================================================
cat("\n7. ENHANCED PCA ANALYSIS\n")

run_leafpack_pca <- function() {
  cat("Running enhanced PCA on leaf pack data...\n")
  
  available_taxa <- colnames(lp_taxamatrix_count)
  cat("Available taxa:", paste(available_taxa, collapse = ", "), "\n")
  
  count_totals <- colSums(lp_taxamatrix_count)
  biomass_totals <- colSums(lp_taxamatrix_biomass)
  
  key_taxa <- c("Acari", "Asellus", "acari", "asellus", "ACARI", "ASELLUS")
  available_key_taxa <- intersect(key_taxa, available_taxa)
  
  count_keepers <- names(count_totals[count_totals > 1])
  biomass_keepers <- names(biomass_totals[biomass_totals > 0])
  
  exclude_taxa <- c("Lymnaeidae", "lymnaeidae", "LYMNAEIDAE")
  count_keepers <- count_keepers[!count_keepers %in% exclude_taxa]
  biomass_keepers <- biomass_keepers[!biomass_keepers %in% exclude_taxa]
  
  count_keepers <- unique(c(count_keepers, available_key_taxa))
  biomass_keepers <- unique(c(biomass_keepers, available_key_taxa))
  
  count_keepers <- count_keepers[!count_keepers %in% exclude_taxa]
  biomass_keepers <- biomass_keepers[!biomass_keepers %in% exclude_taxa]
  
  common_keepers <- intersect(count_keepers, biomass_keepers)
  
  cat("Taxa selected for PCA (excluding Lymnaeidae):", paste(common_keepers, collapse = ", "), "\n")
  
  if (length(common_keepers) < 2) {
    cat("ERROR: Too few taxa for PCA analysis\n")
    return(NULL)
  }
  
  count_final <- lp_taxamatrix_count[, common_keepers, drop = FALSE]
  biomass_final <- lp_taxamatrix_biomass[, common_keepers, drop = FALSE]
  
  cat("Final PCA matrices - Count:", ncol(count_final), "taxa | Biomass:", ncol(biomass_final), "taxa\n")
  
  pca_count <- rda(count_final, scale = TRUE)
  pca_biomass <- rda(biomass_final, scale = TRUE)
  
  erw_dummy <- model.matrix(~ ERW_factor - 1, data = meta_model)
  colnames(erw_dummy) <- paste0("ERW_", gsub("ERW_factor", "", colnames(erw_dummy)))
  
  water_dummy <- model.matrix(~ WaterType - 1, data = meta_model)
  colnames(water_dummy) <- paste0("Water_", gsub("WaterType", "", colnames(water_dummy)))
  
  env_vars <- data.frame(erw_dummy, water_dummy)
  rownames(env_vars) <- rownames(meta_model)
  
  env_fit_count <- envfit(pca_count, env_vars, permutations = 999)
  env_fit_biomass <- envfit(pca_biomass, env_vars, permutations = 999)
  
  count_variance <- summary(pca_count)$cont$importance[2, 1:min(3, ncol(count_final))] * 100
  biomass_variance <- summary(pca_biomass)$cont$importance[2, 1:min(3, ncol(biomass_final))] * 100
  
  cat("Count PCA - PC1:", round(count_variance[1], 1), "% | PC2:", round(count_variance[2], 1), "%\n")
  cat("Biomass PCA - PC1:", round(biomass_variance[1], 1), "% | PC2:", round(biomass_variance[2], 1), "%\n")
  
  count_loadings <- scores(pca_count, choices = 1:2, display = "species")
  biomass_loadings <- scores(pca_biomass, choices = 1:2, display = "species")
  
  # Enhanced PCA biplot function with consistent colors
  plot_enhanced_pca_biplot <- function(pca_obj, env_fit_obj, plot_title, scaling = 2) {
    site_scores <- scores(pca_obj, choices = 1:2, display = "sites", scaling = scaling)
    species_scores <- scores(pca_obj, choices = 1:2, display = "species", scaling = scaling)
    env_scores <- scores(env_fit_obj, display = "vectors")
    
    mesocosm_names <- rownames(site_scores)
    plot_meta <- meta_model[mesocosm_names, ]
    
    # Use consistent color mapping
    point_colors <- erw_colors[as.character(plot_meta$ERW_factor)]
    point_shapes <- water_shapes[as.character(plot_meta$WaterType)]
    
    env_scale <- 2.5
    
    x_range <- range(c(site_scores[,1], species_scores[,1], env_scores[,1] * env_scale))
    y_range <- range(c(site_scores[,2], species_scores[,2], env_scores[,2] * env_scale))
    
    x_range <- x_range + c(-0.15, 0.15) * diff(x_range)
    y_range <- y_range + c(-0.15, 0.15) * diff(y_range)
    
    plot(site_scores, type = "n", 
         xlim = x_range, ylim = y_range,
         xlab = paste0("PC1 (", round(summary(pca_obj)$cont$importance[2,1] * 100, 1), "%)"),
         ylab = paste0("PC2 (", round(summary(pca_obj)$cont$importance[2,2] * 100, 1), "%)"),
         main = plot_title)
    
    grid(col = "lightgray", lty = 2)
    abline(h = 0, v = 0, col = "gray", lty = 2)
    
    points(site_scores, col = point_colors, pch = point_shapes, cex = 1.2, lwd = 1.5)
    
    arrows(0, 0, species_scores[,1], species_scores[,2], 
           length = 0.08, angle = 20, col = "blue", lwd = 1.2)
    
    text(species_scores[,1], species_scores[,2], 
         labels = rownames(species_scores), 
         col = "blue", cex = 0.7, pos = 4, offset = 0.2)
    
    env_r2 <- env_fit_obj$vectors$r
    env_p <- env_fit_obj$vectors$pvals
    
    sig_stars <- ifelse(env_p < 0.001, "***", 
                        ifelse(env_p < 0.01, "**", 
                               ifelse(env_p < 0.05, "*", "")))
    
    water_type_colors <- list(
      "Ground" = "salmon",
      "River" = "#4ECDC4"
    )
    
    for (i in 1:nrow(env_scores)) {
      var_name <- rownames(env_scores)[i]
      
      if (grepl("ERW", var_name)) {
        erw_level <- gsub("ERW_", "", var_name)
        arrow_color <- erw_colors[erw_level]
        if (is.na(arrow_color)) {
          arrow_color <- "gray50"
        }
      } else {
        water_type <- gsub("Water_", "", var_name)
        arrow_color <- water_type_colors[[water_type]]
        if (is.null(arrow_color)) arrow_color <- "gray50"
      }
      
      tip_x <- env_scores[i,1] * env_scale
      tip_y <- env_scores[i,2] * env_scale
      
      arrows(0, 0, tip_x, tip_y, 
             length = 0.12, angle = 25, col = arrow_color, lwd = 2.5)
      
      clean_label <- gsub("ERW_|Water_", "", var_name)
      if (grepl("ERW", var_name)) {
        clean_label <- paste0(clean_label, " t/ha")
      }
      
      if (env_p[i] < 0.05) {
        label_text <- paste0(clean_label, "\n(R²=", round(env_r2[i], 3), sig_stars[i], ")")
      } else {
        label_text <- clean_label
      }
      
      angle <- atan2(tip_y, tip_x)
      offset <- 0.25
      label_x <- tip_x + cos(angle) * offset
      label_y <- tip_y + sin(angle) * offset
      
      text(label_x, label_y, 
           labels = label_text, 
           col = arrow_color, cex = 0.9, font = 2, 
           adj = c(0.5, 0.5))
    }
    
    # Consistent legends
    legend("topright", 
           legend = paste("ERW:", erw_levels, "t/ha"), 
           col = erw_colors[as.character(erw_levels)], 
           pch = 16, 
           title = "ERW Treatment",
           cex = 0.7,
           bg = "white",
           box.col = "gray")
    
    legend("topleft", 
           legend = paste("Water:", water_levels), 
           pch = water_shapes[water_levels], 
           col = "black",
           title = "Water Type",
           cex = 0.7,
           bg = "white",
           box.col = "gray")
  }
  
  par(mfrow = c(1, 2), mar = c(5, 4, 4, 2))
  plot_enhanced_pca_biplot(pca_count, env_fit_count, "a) Abundance")
  plot_enhanced_pca_biplot(pca_biomass, env_fit_biomass, "b) Biomass")
  par(mfrow = c(1, 1))
  
  return(list(
    count_pca = pca_count,
    biomass_pca = pca_biomass,
    count_envfit = env_fit_count,
    biomass_envfit = env_fit_biomass,
    count_loadings = count_loadings,
    biomass_loadings = biomass_loadings,
    count_taxa = colnames(count_final),
    biomass_taxa = colnames(biomass_final)
  ))
}

pca_results <- run_leafpack_pca()

# =============================================================================
# 8. LINEAR MODELS
# =============================================================================
cat("\n8. TOTAL BIOMASS AND COUNT ANALYSIS\n")

lm_biomass_cat <- lm(Log_Biomass ~ ERW_factor * WaterType, data = community_analysis)
lm_biomass_num <- lm(Log_Biomass ~ ERW_numeric * WaterType, data = community_analysis)
lm_count_cat <- lm(Log_Count ~ ERW_factor * WaterType, data = community_analysis)
lm_count_num <- lm(Log_Count ~ ERW_numeric * WaterType, data = community_analysis)
lm_richness_num <- lm(Taxa_Richness ~ ERW_numeric * WaterType, data = community_analysis)

lm_biomass_quad <- lm(Log_Biomass ~ poly(ERW_numeric, 2) * WaterType, data = community_analysis)
lm_count_quad <- lm(Log_Count ~ poly(ERW_numeric, 2) * WaterType, data = community_analysis)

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

cat("\n--- MODEL COMPARISON (AIC) ---\n")
cat("Biomass - Linear:", round(AIC(lm_biomass_num), 1), "vs Quadratic:", round(AIC(lm_biomass_quad), 1), "\n")
cat("Count - Linear:", round(AIC(lm_count_num), 1), "vs Quadratic:", round(AIC(lm_count_quad), 1), "\n")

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

