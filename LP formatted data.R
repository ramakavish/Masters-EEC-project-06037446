# Set working directory
setwd("~/Desktop/ERW PG project/Leaf pack inv")

# Install/load required packages
required_pkgs <- c("readxl", "tidyverse", "writexl")
installed_pkgs <- installed.packages()
for (pkg in required_pkgs) {
  if (!(pkg %in% installed_pkgs[, "Package"])) {
    install.packages(pkg)
  }
}
library(readxl)
library(tidyverse)
library(writexl)

# Define file and sheet names
file_path <- "leaf pack inv.xls"
sheet_names <- paste0("LP-inv M", 1:36)

# Length classes and midpoints
length_classes <- c("1 - 2mm", "2 - 3mm", "3 - 4mm", "4 - 5mm", 
                    "5 - 6mm", "6 - 7mm", "7 - 8mm", "8+")
midpoints <- c("1 - 2mm" = 1.5,
               "2 - 3mm" = 2.5,
               "3 - 4mm" = 3.5,
               "4 - 5mm" = 4.5,
               "5 - 6mm" = 5.5,
               "6 - 7mm" = 6.5,
               "7 - 8mm" = 7.5,
               "8+"      = 8)

# Target taxa (including Asellus aquaticus renamed later)
target_taxa <- c("Chironomidae", "Ceratopogonidae", "Ephemeroptera", 
                 "Asellus aquaticus", "Oligochaeta", "Acari", "Lymnaeidae")

# Biomass coefficients by taxon
biomass_coeffs <- tibble(
  Taxon = c("Chironomidae", "Ceratopogonidae", "Ephemeroptera", 
            "Acari", "Oligochaeta", "Lymnaeidae", "Asellus aquaticus"),
  a = c(0.0058, 0.0045, 0.0111, 0.0040, 0.0425, 0.0140, 0.142),
  b = c(2.62, 2.45, 2.71, 2.50, 2.56, 2.30, 2.12)
)

# Mesocosm metadata: Mesocosm ID, Block, WaterType, ERW treatment
mesocosm_meta <- tibble(
  Mesocosm = paste0("M", 1:36),
  Block = rep(1:6, each = 6),
  WaterType = c(
    rep("Ground", 6), rep("River", 6), rep("River", 6),
    rep("Ground", 6), rep("Ground", 6), rep("River", 6)
  ),
  ERW_t_ha = c(
    5, 50, 10, 0, 20, 100,
    10, 20, 0, 100, 50, 5,
    100, 0, 5, 20, 10, 50,
    20, 100, 5, 0, 10, 50,
    0, 50, 10, 100, 20, 5,
    20, 100, 5, 50, 0, 10
  )
)

# Process each sheet
processed_sheets <- map(sheet_names, function(sheet) {
  # Read raw data from sheet
  df <- read_excel(file_path, sheet = sheet, col_names = FALSE)
  
  # Keep first 9 columns: Taxon + 8 length bins
  df <- df[, 1:9]
  
  # Assign column names
  colnames(df) <- c("Taxon", length_classes)
  
  # Rename Serratella ignita to Ephemeroptera
  df <- df %>%
    mutate(Taxon = if_else(Taxon == "Serratella ignita", "Ephemeroptera", Taxon))
  
  # Filter and reshape to long format, filter target taxa, convert counts to numeric
  df_long <- df %>%
    pivot_longer(cols = all_of(length_classes),
                 names_to = "LengthClass",
                 values_to = "Count") %>%
    mutate(Count = as.numeric(Count)) %>%
    filter(Taxon %in% target_taxa, !is.na(Count)) %>%
    mutate(
      Mesocosm = str_remove(sheet, "LP-inv "),  # e.g. "M1"
      Midpoint_mm = midpoints[LengthClass]
    ) %>%
    left_join(biomass_coeffs, by = "Taxon") %>%
    mutate(
      Biomass_per_ind_mg = ifelse(!is.na(a),
                                  a * (Midpoint_mm ^ b),
                                  NA_real_),
      Total_Biomass_mg = Biomass_per_ind_mg * Count
    ) %>%
    left_join(mesocosm_meta, by = "Mesocosm") %>%
    select(Mesocosm, Block, WaterType, ERW_t_ha, Taxon, LengthClass, Midpoint_mm,
           Count, Biomass_per_ind_mg, Total_Biomass_mg)
  
  return(df_long)
})

# Combine all sheets into one dataframe
LP_inv_data <- bind_rows(processed_sheets)

# Preview
print(head(LP_inv_data))

# Export processed data
write_xlsx(LP_inv_data, "filtered_leaf_pack_data_with_biomass_and_metadata.xlsx")
write_csv(LP_inv_data, "filtered_leaf_pack_data_with_biomass_and_metadata.csv")
