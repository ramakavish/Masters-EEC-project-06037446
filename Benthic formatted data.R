# Set working directory
setwd("~/Desktop/ERW PG project/Benthic inv")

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
file_path <- "Benthic inv data.xlsx"

# Mesocosm metadata for 24 mesocosms (treatments 0, 20, 50, 100)
mesocosm_meta <- tibble(
  Mesocosm = c("M4", "M5", "M2", "M6",     # Block 1
               "M9", "M8", "M11", "M10",   # Block 2
               "M14", "M16", "M18", "M13", # Block 3
               "M22", "M19", "M24", "M20", # Block 4
               "M25", "M29", "M26", "M28", # Block 5
               "M35", "M31", "M34", "M32"  # Block 6
  ),
  Block = rep(1:6, each = 4),
  WaterType = c(rep("Ground", 4),  # Block 1
                rep("River", 4),   # Block 2
                rep("River", 4),   # Block 3
                rep("Ground", 4),  # Block 4
                rep("Ground", 4),  # Block 5
                rep("River", 4)),  # Block 6
  ERW_t_ha = rep(c(0, 20, 50, 100), times = 6)
)

# Generate correct sheet names
sheet_names <- paste0("Ben-inv ", mesocosm_meta$Mesocosm)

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

# Target taxa including additional ones
target_taxa <- c("Chironomidae", "Ceratopogonidae", "Ephemeroptera", 
                 "Asellus aquaticus", "Oligochaeta", "Acari", 
                 "Lymnaeidae", "Gammaridae", "Simuliidae")

# Biomass coefficients
biomass_coeffs <- tibble(
  Taxon = c("Chironomidae", "Ceratopogonidae", "Ephemeroptera", 
            "Acari", "Oligochaeta", "Lymnaeidae", 
            "Asellus aquaticus", "Gammaridae", "Simuliidae"),
  a = c(0.0058, 0.0045, 0.0111,
        0.0040, 0.0425, 0.0140,
        0.142, 0.0037, 0.0027),
  b = c(2.62, 2.45, 2.71,
        2.50, 2.56, 2.30,
        2.12, 3.003, 3.084)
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
  
  # Filter and reshape
  df_long <- df %>%
    pivot_longer(cols = all_of(length_classes),
                 names_to = "LengthClass",
                 values_to = "Count") %>%
    mutate(Count = as.numeric(Count)) %>%
    filter(Taxon %in% target_taxa, !is.na(Count)) %>%
    mutate(
      Mesocosm = str_remove(sheet, "Ben-inv "),  # extract "M2" from sheet name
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

# Combine all sheets
benthic_data <- bind_rows(processed_sheets)

# Preview
print(head(benthic_data))

# Export to Excel and CSV
write_xlsx(benthic_data, "processed_benthic_data_with_biomass_and_metadata.xlsx")
write_csv(benthic_data, "processed_benthic_data_with_biomass_and_metadata.csv")

