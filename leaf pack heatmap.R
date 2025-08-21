library(tidyverse)
library(ggplot2)
library(patchwork)

# Ensure taxa are in consistent order
taxa_levels <- target_taxa
LP_inv_data$Taxon <- factor(LP_inv_data$Taxon, levels = taxa_levels)

# Function to create count and biomass heatmaps for a given water type with letter labels
plot_heatmaps_letter <- function(water_type, letters = c("a", "b")) {
  
  df_filtered <- LP_inv_data %>% filter(WaterType == water_type)
  
  # Summarize total counts
  count_matrix <- df_filtered %>%
    group_by(ERW_t_ha, Taxon) %>%
    summarise(Total_Count = sum(Count, na.rm = TRUE), .groups = "drop")
  
  # Summarize total biomass
  biomass_matrix <- df_filtered %>%
    group_by(ERW_t_ha, Taxon) %>%
    summarise(Total_Biomass = sum(Total_Biomass_mg, na.rm = TRUE), .groups = "drop")
  
  # Count heatmap
  p_count <- ggplot(count_matrix, aes(x = factor(ERW_t_ha), y = Taxon, fill = Total_Count)) +
    geom_tile(color = "white") +
    scale_fill_gradient(low = "white", high = "steelblue", name = "Count") +
    labs(x = "ERW (t/ha)", y = "Taxon", title = paste0(letters[1], ") ", water_type)) +
    theme_minimal(base_size = 14)
  
  # Biomass heatmap
  p_biomass <- ggplot(biomass_matrix, aes(x = factor(ERW_t_ha), y = Taxon, fill = Total_Biomass)) +
    geom_tile(color = "white") +
    scale_fill_gradient(low = "white", high = "darkgreen", name = "Biomass (mg)") +
    labs(x = "ERW (t/ha)", y = "Taxon", title = paste0(letters[2], ") ", water_type)) +
    theme_minimal(base_size = 14)
  
  # Side by side
  p_count + p_biomass
}

# Ground panel (letters a and b)
ground_panel <- plot_heatmaps_letter("Ground", letters = c("a", "b"))

# River panel (letters c and d)
river_panel <- plot_heatmaps_letter("River", letters = c("c", "d"))

# Stack Ground and River vertically
ground_panel / river_panel



