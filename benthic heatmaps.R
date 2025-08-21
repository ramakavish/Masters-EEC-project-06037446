setwd("~/Desktop/ERW PG project/Benthic inv")

library(tidyverse)
library(ggplot2)
library(patchwork)

plot_benthic_heatmaps <- function(water_type, letters = c("a", "b")) {
  
  df_filtered <- benthic_data %>% filter(WaterType == water_type)
  
  # Summarize total counts by ERW and Taxon
  count_matrix <- df_filtered %>%
    group_by(ERW_t_ha, Taxon) %>%
    summarise(Total_Count = sum(Count, na.rm = TRUE), .groups = "drop")
  
  # Summarize total biomass by ERW and Taxon
  biomass_matrix <- df_filtered %>%
    group_by(ERW_t_ha, Taxon) %>%
    summarise(Total_Biomass = sum(Total_Biomass_mg, na.rm = TRUE), .groups = "drop")
  
  # Find ALL taxa that appear in the filtered data for this water type
  # This includes taxa with 0 values - we want to show everything present
  taxa_present <- df_filtered %>% 
    pull(Taxon) %>% 
    unique() %>% 
    na.omit()  # remove any NA taxa
  
  # Create complete count matrix with all taxa and ERW levels
  count_matrix_complete <- expand_grid(
    ERW_t_ha = sort(unique(df_filtered$ERW_t_ha)),
    Taxon = taxa_present
  ) %>%
    left_join(count_matrix, by = c("ERW_t_ha", "Taxon")) %>%
    mutate(Total_Count = replace_na(Total_Count, 0))
  
  # Create complete biomass matrix with all taxa and ERW levels
  biomass_matrix_complete <- expand_grid(
    ERW_t_ha = sort(unique(df_filtered$ERW_t_ha)),
    Taxon = taxa_present
  ) %>%
    left_join(biomass_matrix, by = c("ERW_t_ha", "Taxon")) %>%
    mutate(Total_Biomass = replace_na(Total_Biomass, 0))
  
  # Count heatmap
  p_count <- ggplot(count_matrix_complete, aes(x = factor(ERW_t_ha), y = Taxon, fill = Total_Count)) +
    geom_tile(color = "white") +
    scale_fill_gradient(low = "white", high = "steelblue", name = "Count") +
    labs(x = "ERW (t/ha)", y = "Taxon", title = paste0(letters[1], ") ", water_type)) +
    theme_minimal(base_size = 14)
  
  # Biomass heatmap
  p_biomass <- ggplot(biomass_matrix_complete, aes(x = factor(ERW_t_ha), y = Taxon, fill = Total_Biomass)) +
    geom_tile(color = "white") +
    scale_fill_gradient(low = "white", high = "darkgreen", name = "Biomass (mg)") +
    labs(x = "ERW (t/ha)", y = "Taxon", title = paste0(letters[2], ") ", water_type)) +
    theme_minimal(base_size = 14)
  
  p_count + p_biomass
}

# Ground panel (letters a and b)
ground_panel <- plot_benthic_heatmaps("Ground", letters = c("a", "b"))
# River panel (letters c and d)
river_panel <- plot_benthic_heatmaps("River", letters = c("c", "d"))
# Stack Ground and River vertically
ground_panel / river_panel

