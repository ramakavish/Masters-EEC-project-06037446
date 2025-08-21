# Load required libraries
library(dplyr)
library(ggplot2)
library(emmeans)
library(car)  # For Anova() with Type II/III SS
library(gridExtra)  # For panel plots
library(viridis)  # For colorblind-friendly palettes

# Set working directory if needed
setwd("~/Desktop/ERW PG project/Emergence")

# Load the data
df <- read.csv("Emergence data.csv", header = TRUE, stringsAsFactors = FALSE)

# Optional: Remove first row if it duplicates the header
if (all(names(df) == as.character(unlist(df[1, ])))) {
  df <- df[-1, ]
}

# Clean up data types
df$Water_type <- factor(df$Water_type)
df$Replicate <- as.integer(df$Replicate)
df$Total.individuals <- as.numeric(df$Total.individuals)
df$Treatment <- as.numeric(as.character(df$Treatment))

# Check structure and summary
str(df)
cat("\n=== DATA SUMMARY ===\n")
print(summary(df))

# =================================================================
# COMPREHENSIVE SIGNIFICANCE TESTING
# =================================================================

cat("\n=== COMPREHENSIVE SIGNIFICANCE TESTING ===\n")

# Build all models
model_water <- lm(Total.individuals ~ Water_type, data = df)
model_treatment <- lm(Total.individuals ~ Treatment, data = df)
model_additive <- lm(Total.individuals ~ Water_type + Treatment, data = df)
model_full <- lm(Total.individuals ~ Water_type * Treatment, data = df)

# Type II ANOVA for full model
cat("\n=== TYPE II ANOVA RESULTS (Full Model) ===\n")
anova_full <- Anova(model_full, type = "II")
print(anova_full)

# Individual factor testing
cat("\n=== INDIVIDUAL FACTOR SIGNIFICANCE TESTS ===\n")

# 1. Water Type Effect
cat("\n1. WATER TYPE EFFECT:\n")
anova_water <- anova(model_water)
print(anova_water)
water_p_simple <- anova_water$`Pr(>F)`[1]
cat(sprintf("Simple water type effect: F = %.3f, p = %.4f %s\n", 
            anova_water$`F value`[1], 
            water_p_simple,
            ifelse(water_p_simple < 0.05, "(SIGNIFICANT)", "(not significant)")))

# 2. Treatment Effect
cat("\n2. TREATMENT (ERW) EFFECT:\n")
anova_treatment <- anova(model_treatment)
print(anova_treatment)
treatment_p_simple <- anova_treatment$`Pr(>F)`[1]
cat(sprintf("Simple treatment effect: F = %.3f, p = %.4f %s\n", 
            anova_treatment$`F value`[1], 
            treatment_p_simple,
            ifelse(treatment_p_simple < 0.05, "(SIGNIFICANT)", "(not significant)")))

# Extract p-values from full model
water_p <- anova_full$`Pr(>F)`[rownames(anova_full) == "Water_type"]
treatment_p <- anova_full$`Pr(>F)`[rownames(anova_full) == "Treatment"]
interaction_p <- anova_full$`Pr(>F)`[rownames(anova_full) == "Water_type:Treatment"]

# =================================================================
# VARIANCE DECOMPOSITION ANALYSIS
# =================================================================

cat("\n=== VARIANCE DECOMPOSITION ANALYSIS ===\n")

# Calculate variance explained by each factor
water_ss <- anova_full$`Sum Sq`[rownames(anova_full) == "Water_type"]
treatment_ss <- anova_full$`Sum Sq`[rownames(anova_full) == "Treatment"]
interaction_ss <- anova_full$`Sum Sq`[rownames(anova_full) == "Water_type:Treatment"]
residual_ss <- anova_full$`Sum Sq`[rownames(anova_full) == "Residuals"]

total_ss <- sum(anova_full$`Sum Sq`)

variance_explained <- data.frame(
  Factor = c("Water_type", "Treatment", "Water_type:Treatment", "Residual"),
  Sum_Squares = c(water_ss, treatment_ss, interaction_ss, residual_ss),
  Percent_Variance = round(c(water_ss, treatment_ss, interaction_ss, residual_ss) / total_ss * 100, 2)
)

cat("\n=== VARIANCE EXPLAINED BY EACH FACTOR ===\n")
print(variance_explained)

# Model comparison
cat("\n=== MODEL COMPARISON ===\n")
model_comparison <- data.frame(
  Model = c("Water_type only", "Treatment only", "Additive", "Interaction"),
  AIC = c(AIC(model_water), AIC(model_treatment), AIC(model_additive), AIC(model_full)),
  BIC = c(BIC(model_water), BIC(model_treatment), BIC(model_additive), BIC(model_full)),
  R_squared = round(c(summary(model_water)$r.squared, 
                      summary(model_treatment)$r.squared,
                      summary(model_additive)$r.squared, 
                      summary(model_full)$r.squared), 4),
  Adj_R_squared = round(c(summary(model_water)$adj.r.squared,
                          summary(model_treatment)$adj.r.squared,
                          summary(model_additive)$adj.r.squared,
                          summary(model_full)$adj.r.squared), 4)
)
print(model_comparison)

best_model_idx <- which.min(model_comparison$AIC)
cat(paste("\nBest model by AIC:", model_comparison$Model[best_model_idx], "\n"))

# =================================================================
# DETAILED STATISTICAL SUMMARIES
# =================================================================

cat("\n=== DESCRIPTIVE STATISTICS BY GROUPS ===\n")
group_stats <- df %>%
  group_by(Water_type, Treatment) %>%
  summarise(
    n = n(),
    Mean = round(mean(Total.individuals, na.rm = TRUE), 2),
    SD = round(sd(Total.individuals, na.rm = TRUE), 2),
    SE = round(SD / sqrt(n), 2),
    Min = min(Total.individuals, na.rm = TRUE),
    Max = max(Total.individuals, na.rm = TRUE),
    .groups = 'drop'
  )
print(group_stats)

cat("\n=== STATISTICS BY WATER TYPE ===\n")
water_stats <- df %>%
  group_by(Water_type) %>%
  summarise(
    n = n(),
    Mean = round(mean(Total.individuals, na.rm = TRUE), 2),
    SD = round(sd(Total.individuals, na.rm = TRUE), 2),
    SE = round(SD / sqrt(n), 2),
    .groups = 'drop'
  )
print(water_stats)

cat("\n=== STATISTICS BY TREATMENT ===\n")
treatment_stats <- df %>%
  group_by(Treatment) %>%
  summarise(
    n = n(),
    Mean = round(mean(Total.individuals, na.rm = TRUE), 2),
    SD = round(sd(Total.individuals, na.rm = TRUE), 2),
    SE = round(SD / sqrt(n), 2),
    .groups = 'drop'
  )
print(treatment_stats)

# =================================================================
# PAIRWISE COMPARISONS
# =================================================================

cat("\n=== PAIRWISE COMPARISONS ===\n")

# Always perform comparisons to show effect sizes
cat("\nMarginal means by Water_type:\n")
emm_water <- emmeans(model_full, ~ Water_type)
print(emm_water)
cat("\nPairwise comparisons - Water_type:\n")
water_contrasts <- pairs(emm_water)
print(water_contrasts)

# Treatment comparisons (if more than 2 levels)
if(length(unique(df$Treatment)) > 2) {
  cat("\nMarginal means by Treatment:\n")
  emm_treatment <- emmeans(model_full, ~ Treatment)
  print(emm_treatment)
  cat("\nPairwise comparisons - Treatment:\n")
  treatment_contrasts <- pairs(emm_treatment)
  print(treatment_contrasts)
}

# Interaction contrasts if interaction is significant
if(interaction_p < 0.05) {
  cat("\nInteraction is significant - Simple effects analysis:\n")
  emm_interaction <- emmeans(model_full, ~ Water_type | Treatment)
  cat("\nPairwise comparisons by Water_type at each Treatment level:\n")
  print(pairs(emm_interaction))
}

# =================================================================
# DUAL PANEL VISUALIZATIONS
# =================================================================

cat("\n=== CREATING DUAL PANEL PLOTS ===\n")

# Calculate significance annotations
water_sig_text <- ifelse(water_p_simple < 0.001, "p < 0.001", 
                         ifelse(water_p_simple < 0.01, "p < 0.01",
                                ifelse(water_p_simple < 0.05, "p < 0.05", 
                                       paste("p =", round(water_p_simple, 3)))))

treatment_sig_text <- ifelse(treatment_p_simple < 0.001, "p < 0.001", 
                             ifelse(treatment_p_simple < 0.01, "p < 0.01",
                                    ifelse(treatment_p_simple < 0.05, "p < 0.05", 
                                           paste("p =", round(treatment_p_simple, 3)))))

# Panel 1: Water Type Effect (Modified - No Statistics)
p1 <- ggplot(df, aes(x = Water_type, y = Total.individuals, fill = Water_type)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.6, size = 2) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 4, fill = "white", color = "black") +
  scale_fill_manual(values = c("Ground" = "#FF6B6B", "River" = "#4ECDC4"),
                    name = "Water Type") +
  labs(title = "A)",
       subtitle = NULL,  # REMOVED F and p values
       x = "Water Type",
       y = "Total Emerged Individuals") +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 12, face = "bold"),
    plot.subtitle = element_text(size = 10),
    legend.position = "bottom",
    panel.grid.major.x = element_blank()
  ) +
  scale_y_continuous(breaks = seq(0, max(df$Total.individuals, na.rm = TRUE), 25))

# Panel 2: Treatment Effect (Modified - No Statistics)
p2 <- ggplot(df, aes(x = factor(Treatment), y = Total.individuals, fill = factor(Treatment))) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.6, size = 2) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 4, fill = "white", color = "black") +
  scale_fill_viridis_d(option = "rocket", name = "ERW Concentration") +
  labs(title = "B)",
       subtitle = NULL,  # REMOVED F and p values
       x = "ERW Treatment Concentration",
       y = "Total Emerged Individuals") +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 12, face = "bold"),
    plot.subtitle = element_text(size = 10),
    legend.position = "bottom",
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  scale_y_continuous(breaks = seq(0, max(df$Total.individuals, na.rm = TRUE), 25))
# Combine panels
combined_plot <- grid.arrange(p1, p2, ncol = 2, 
                              top = "Effects of Water Type and ERW Treatment on Insect Emergence")

print(combined_plot)

# Optional: Save the plot
# ggsave("emergence_dual_panel.png", combined_plot, width = 12, height = 6, dpi = 300)

# =================================================================
# INTERACTION PLOT (if significant)
# =================================================================

if(interaction_p < 0.05) {
  p_interaction <- ggplot(df, aes(x = Treatment, y = Total.individuals, color = Water_type)) +
    geom_point(alpha = 0.8, size = 2) +
    geom_smooth(method = "lm", se = TRUE, linewidth = 1) +
    scale_color_manual(values = c("Ground" = "#FF6B6B", "River" = "#4ECDC4")) +
    labs(title = "Interaction Effect: Water Type × ERW Treatment",
         subtitle = paste("Interaction p =", round(interaction_p, 4)),
         x = "Treatment Concentration",
         y = "Total Emerged Individuals",
         color = "Water Type") +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 14, face = "bold"),
      panel.grid.major = element_line(color = "grey90"),
      legend.position = "right"
    )
  
  print(p_interaction)
}

# =================================================================
# FINAL COMPREHENSIVE INTERPRETATION
# =================================================================

cat("\n")
cat(paste(rep("=", 70), collapse = ""))
cat("\n                    COMPREHENSIVE RESULTS SUMMARY\n")
cat(paste(rep("=", 70), collapse = ""))
cat("\n")

cat("\n1. INDIVIDUAL FACTOR SIGNIFICANCE TESTS:\n")
cat(sprintf("   - Water Type (simple): F = %.3f, p = %.4f %s\n", 
            anova_water$`F value`[1], 
            water_p_simple, 
            ifelse(water_p_simple < 0.05, "*** SIGNIFICANT ***", "(not significant)")))
cat(sprintf("   - ERW Treatment (simple): F = %.3f, p = %.4f %s\n", 
            anova_treatment$`F value`[1], 
            treatment_p_simple, 
            ifelse(treatment_p_simple < 0.05, "*** SIGNIFICANT ***", "(not significant)")))

cat("\n2. FULL MODEL EFFECTS:\n")
cat(sprintf("   - Water type: p = %.4f %s\n", 
            water_p, 
            ifelse(water_p < 0.05, "*** SIGNIFICANT ***", "(not significant)")))
cat(sprintf("   - Treatment: p = %.4f %s\n", 
            treatment_p, 
            ifelse(treatment_p < 0.05, "*** SIGNIFICANT ***", "(not significant)")))
cat(sprintf("   - Interaction: p = %.4f %s\n", 
            interaction_p, 
            ifelse(interaction_p < 0.05, "*** SIGNIFICANT ***", "(not significant)")))

cat("\n3. VARIANCE EXPLAINED:\n")
for(i in 1:nrow(variance_explained)) {
  cat(sprintf("   - %s: %.1f%% of total variation\n", 
              variance_explained$Factor[i], 
              variance_explained$Percent_Variance[i]))
}

cat("\n4. EFFECT SIZES AND BIOLOGICAL SIGNIFICANCE:\n")
# Water type effect size
water_means <- water_stats$Mean
if(length(water_means) == 2) {
  water_diff <- abs(diff(water_means))
  cat(sprintf("   - Water type mean difference: %.2f individuals\n", water_diff))
}

# Treatment trend analysis
if(length(unique(df$Treatment)) > 2) {
  treatment_lm <- lm(Mean ~ Treatment, data = treatment_stats)
  slope <- coef(treatment_lm)[2]
  cat(sprintf("   - Treatment trend: %.3f individuals per unit increase\n", slope))
}

cat("\n5. PRACTICAL CONCLUSIONS:\n")
significant_factors <- sum(c(water_p_simple < 0.05, treatment_p_simple < 0.05))

if(significant_factors == 0) {
  cat("   - NEITHER water type NOR ERW treatment significantly affects emergence\n")
  cat("   - Consider investigating other environmental factors\n")
} else if(significant_factors == 1) {
  if(water_p_simple < 0.05) {
    cat("   - ONLY water type significantly affects emergence\n")
    cat("   - ERW treatment shows no significant effect\n")
  } else {
    cat("   - ONLY ERW treatment significantly affects emergence\n")
    cat("   - Water type shows no significant effect\n")
  }
} else {
  cat("   - BOTH water type AND ERW treatment significantly affect emergence\n")
  if(interaction_p < 0.05) {
    cat("   - Significant interaction: effects depend on combination of factors\n")
  } else {
    cat("   - Effects are independent (no significant interaction)\n")
  }
}

cat(sprintf("\n6. OVERALL MODEL PERFORMANCE:\n"))
cat(sprintf("   - Total variation explained: %.1f%%\n", summary(model_full)$r.squared * 100))
cat(sprintf("   - Unexplained variation: %.1f%%\n", (1 - summary(model_full)$r.squared) * 100))

cat("\n")
cat(paste(rep("=", 70), collapse = ""))
cat("\n")