
setwd("~/Desktop/ERW PG project")

library(readxl)
library(dplyr)
library(ggplot2)
library(viridis)
library(grid)      # for arrow()
library(patchwork) # for combining plots

# Load and clean data
alk_data <- read_excel("Alkalinity data.xlsx") %>%
  rename(date_col = `date of collection`) %>%
  mutate(
    # Parse multiple possible date formats
    Date = suppressWarnings(as.Date(date_col, format = "%d_%m_%Y")),
    Date = ifelse(is.na(Date), as.Date(date_col, format = "%d/%m/%Y"), Date),
    Date = ifelse(is.na(Date), as.Date(date_col, format = "%d-%m-%Y"), Date),
    Date = as.Date(Date, origin = "1970-01-01"),
    TA = suppressWarnings(as.numeric(TA))
  ) %>%
  filter(!is.na(Date) & !is.na(TA))

# Clean treatment column
alk_data <- alk_data %>%
  mutate(
    ERW_treatment = as.character(ERW_treatment),
    ERW_treatment = trimws(ERW_treatment),
    ERW_numeric = as.numeric(ERW_treatment),
    ERW_treatment = factor(
      ERW_numeric,
      levels = sort(unique(ERW_numeric)),
      labels = paste0(sort(unique(ERW_numeric)))
    )
  ) %>%
  filter(!is.na(ERW_numeric))

# Summarise means + SE for error bars
summ <- alk_data %>%
  group_by(ERW_treatment, Date) %>%
  summarise(
    mean_TA = mean(TA, na.rm = TRUE),
    se_TA = ifelse(n() > 1, sd(TA, na.rm = TRUE)/sqrt(n()), NA_real_),
    .groups = "drop"
  ) %>%
  filter(!is.na(mean_TA))

# Create palette
n_treatments <- length(levels(alk_data$ERW_treatment))
colors <- viridis(n_treatments, option = "rocket", end = 0.95)
names(colors) <- levels(alk_data$ERW_treatment)

# Data for May 14–20 (updated)
summ_may_detailed <- alk_data %>%
  filter(Date >= as.Date("2025-05-14") & Date <= as.Date("2025-05-20")) %>%
  group_by(ERW_treatment, Date, Water_type) %>%
  summarise(
    mean_TA = mean(TA, na.rm = TRUE),
    se_TA = ifelse(n() > 1, sd(TA, na.rm = TRUE)/sqrt(n()), NA_real_),
    .groups = "drop"
  ) %>%
  filter(!is.na(mean_TA))

# Facet labels
water_labels <- c(
  "Ground" = "a) Ground",
  "River"  = "b) River"
)

# --- BASE PLOT (MAY 14-20) ---
p_may <- ggplot(summ_may_detailed, aes(x = Date, y = mean_TA, color = ERW_treatment)) +
  geom_point(size = 2, na.rm = TRUE) +
  geom_errorbar(aes(ymin = pmax(mean_TA - se_TA, 0), ymax = mean_TA + se_TA),
                width = 0.2, alpha = 0.6, na.rm = TRUE) +
  geom_smooth(method = "loess", se = FALSE, span = 0.8, size = 1.2, na.rm = TRUE) +
  scale_color_manual(values = colors, name = "ERW (t/ha)") +
  facet_wrap(~Water_type, scales = "fixed", labeller = as_labeller(water_labels)) +
  labs(
    title = "Total Alkalinity (TA) – May 14th to 20th by Ground and Water Type",
    x = "Date of Collection",
    y = "Total Alkalinity (meq/L)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    strip.text = element_text(size = 11, face = "bold")
  )

# --- ADD ARROWS TO MAY PLOT ---
# ERW Addition
p_may <- p_may +
  annotate("segment",
           x = as.Date("2025-05-15"), xend = as.Date("2025-05-15"),
           y = min(summ_may_detailed$mean_TA) * 0.95,
           yend = min(summ_may_detailed$mean_TA) * 1.05,
           arrow = arrow(length = unit(0.25, "cm")),
           colour = "black") +
  annotate("text",
           x = as.Date("2025-05-15"),
           y = min(summ_may_detailed$mean_TA) * 1.05,
           label = "ERW\naddition", size = 4, colour = "black", lineheight = 0.8, vjust = -0.5)
# Sampling
p_may <- p_may +
  annotate("segment",
           x = as.Date("2025-05-19"), xend = as.Date("2025-05-19"),
           y = min(summ_may_detailed$mean_TA) * 0.95,
           yend = min(summ_may_detailed$mean_TA) * 1.05,
           arrow = arrow(length = unit(0.25, "cm")),
           colour = "black") +
  annotate("text",
           x = as.Date("2025-05-19"),
           y = min(summ_may_detailed$mean_TA) * 1.05,
           label = "Sampling", size = 4, colour = "black", vjust = -0.5)

# Show plot
print(p_may)

# --- FULL EXPERIMENT PERIOD PLOT ---
# Summarise across all available dates
summ_full <- alk_data %>%
  group_by(ERW_treatment, Date, Water_type) %>%
  summarise(
    mean_TA = mean(TA, na.rm = TRUE),
    se_TA = ifelse(n() > 1, sd(TA, na.rm = TRUE)/sqrt(n()), NA_real_),
    .groups = "drop"
  ) %>%
  filter(!is.na(mean_TA))

# Base plot for all dates
p_full <- ggplot(summ_full, aes(x = Date, y = mean_TA, color = ERW_treatment)) +
  geom_point(size = 2, na.rm = TRUE) +
  geom_errorbar(aes(ymin = pmax(mean_TA - se_TA, 0), ymax = mean_TA + se_TA),
                width = 0.2, alpha = 0.6, na.rm = TRUE) +
  geom_smooth(method = "loess", se = FALSE, span = 0.8, size = 1.2, na.rm = TRUE) +
  scale_color_manual(values = colors, name = "ERW (t/ha)") +
  facet_wrap(~Water_type, scales = "fixed", labeller = as_labeller(water_labels)) +
  labs(
    title = "Total Alkalinity (TA) – Full Experimental Period",
    x = "Date of Collection",
    y = "Total Alkalinity (meq/L)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    strip.text = element_text(size = 11, face = "bold")
  )

# --- ADD ARROWS TO FULL PLOT ---
# ERW Addition
p_full <- p_full +
  annotate("segment",
           x = as.Date("2025-05-15"), xend = as.Date("2025-05-15"),
           y = min(summ_full$mean_TA) * 0.95,
           yend = min(summ_full$mean_TA) * 1.05,
           arrow = arrow(length = unit(0.25, "cm")),
           colour = "black") +
  annotate("text",
           x = as.Date("2025-05-15"),
           y = min(summ_full$mean_TA) * 1.05,
           label = "ERW\naddition", size = 4, colour = "black", lineheight = 0.8, vjust = -0.5)
# Sampling
p_full <- p_full +
  annotate("segment",
           x = as.Date("2025-06-12"), xend = as.Date("2025-06-12"),
           y = min(summ_full$mean_TA) * 0.95,
           yend = min(summ_full$mean_TA) * 1.05,
           arrow = arrow(length = unit(0.25, "cm")),
           colour = "black") +
  annotate("text",
           x = as.Date("2025-06-12"),
           y = min(summ_full$mean_TA) * 1.05,
           label = "Sampling", size = 4, colour = "black", vjust = -0.5)

# Show full period plot
print(p_full)

# --- PH PLOTS ---
# Clean and summarise pH values
summ_pH <- alk_data %>%
  mutate(pH = suppressWarnings(as.numeric(initial_pH))) %>%
  filter(!is.na(pH)) %>%
  group_by(ERW_treatment, Date, Water_type) %>%
  summarise(
    mean_pH = mean(pH, na.rm = TRUE),
    se_pH = ifelse(n() > 1, sd(pH, na.rm = TRUE)/sqrt(n()), NA_real_),
    .groups = "drop"
  ) %>%
  filter(!is.na(mean_pH))

# --- SUBSET: May 14–20 for pH (updated) ---
summ_pH_may <- summ_pH %>%
  filter(Date >= as.Date("2025-05-14") & Date <= as.Date("2025-05-20"))

# pH plot (May 14–20)
pH_may <- ggplot(summ_pH_may, aes(x = Date, y = mean_pH, color = ERW_treatment)) +
  geom_point(size = 2, na.rm = TRUE) +
  geom_errorbar(aes(ymin = mean_pH - se_pH, ymax = mean_pH + se_pH),
                width = 0.2, alpha = 0.6, na.rm = TRUE) +
  geom_smooth(method = "loess", se = FALSE, span = 0.8, size = 1.2, na.rm = TRUE) +
  scale_color_manual(values = colors, name = "ERW (t/ha)") +
  facet_wrap(~Water_type, scales = "fixed", labeller = as_labeller(water_labels)) +
  labs(
    title = "pH – May 14th to 20th by Ground and Water Type",
    x = "Date of Collection",
    y = "pH"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    strip.text = element_text(size = 11, face = "bold")
  )

# --- ADD ARROWS TO MAY PH PLOT ---
# ERW Addition
pH_may <- pH_may +
  annotate("segment",
           x = as.Date("2025-05-15"), xend = as.Date("2025-05-15"),
           y = min(summ_pH_may$mean_pH) * 0.98,
           yend = min(summ_pH_may$mean_pH) * 1.02,
           arrow = arrow(length = unit(0.25, "cm")),
           colour = "black") +
  annotate("text",
           x = as.Date("2025-05-15"),
           y = min(summ_pH_may$mean_pH) * 1.02,
           label = "ERW\naddition", size = 4, colour = "black", lineheight = 0.8, vjust = -0.5)
# Sampling
pH_may <- pH_may +
  annotate("segment",
           x = as.Date("2025-05-19"), xend = as.Date("2025-05-19"),
           y = min(summ_pH_may$mean_pH) * 0.98,
           yend = min(summ_pH_may$mean_pH) * 1.02,
           arrow = arrow(length = unit(0.25, "cm")),
           colour = "black") +
  annotate("text",
           x = as.Date("2025-05-19"),
           y = min(summ_pH_may$mean_pH) * 1.02,
           label = "Sampling", size = 4, colour = "black", vjust = -0.5)

# Show pH May plot
print(pH_may)

# --- FULL EXPERIMENT PERIOD FOR pH ---
pH_full <- ggplot(summ_pH, aes(x = Date, y = mean_pH, color = ERW_treatment)) +
  geom_point(size = 2, na.rm = TRUE) +
  geom_errorbar(aes(ymin = mean_pH - se_pH, ymax = mean_pH + se_pH),
                width = 0.2, alpha = 0.6, na.rm = TRUE) +
  geom_smooth(method = "loess", se = FALSE, span = 0.8, size = 1.2, na.rm = TRUE) +
  scale_color_manual(values = colors, name = "ERW (t/ha)") +
  facet_wrap(~Water_type, scales = "fixed", labeller = as_labeller(water_labels)) +
  labs(
    title = "pH – Full Experimental Period",
    x = "Date of Collection",
    y = "pH"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    strip.text = element_text(size = 11, face = "bold")
  )

# --- ADD ARROWS TO FULL PH PLOT ---
# ERW Addition
pH_full <- pH_full +
  annotate("segment",
           x = as.Date("2025-05-15"), xend = as.Date("2025-05-15"),
           y = min(summ_pH$mean_pH) * 0.98,
           yend = min(summ_pH$mean_pH) * 1.02,
           arrow = arrow(length = unit(0.25, "cm")),
           colour = "black") +
  annotate("text",
           x = as.Date("2025-05-15"),
           y = min(summ_pH$mean_pH) * 1.02,
           label = "ERW\naddition", size = 4, colour = "black", lineheight = 0.8, vjust = -0.5)
# Sampling
pH_full <- pH_full +
  annotate("segment",
           x = as.Date("2025-06-12"), xend = as.Date("2025-06-12"),
           y = min(summ_pH$mean_pH) * 0.98,
           yend = min(summ_pH$mean_pH) * 1.02,
           arrow = arrow(length = unit(0.25, "cm")),
           colour = "black") +
  annotate("text",
           x = as.Date("2025-06-12"),
           y = min(summ_pH$mean_pH) * 1.02,
           label = "Sampling", size = 4, colour = "black", vjust = -0.5)

# Show full period pH plot
print(pH_full)

# --- MAY 14–20 PANELS ---
# Ground only TA
p_may_ground_TA <- ggplot(filter(summ_may_detailed, Water_type == "Ground"),
                          aes(x = Date, y = mean_TA, color = ERW_treatment)) +
  geom_point(size = 2, na.rm = TRUE) +
  geom_errorbar(aes(ymin = pmax(mean_TA - se_TA, 0), ymax = mean_TA + se_TA),
                width = 0.2, alpha = 0.6, na.rm = TRUE) +
  geom_smooth(method = "loess", se = FALSE, span = 0.8, size = 1.2) +
  scale_color_manual(values = colors, name = "ERW (t/ha)") +
  labs(title = "a) Ground", x = "Date", y = "TA (meq/L)") +
  theme_minimal() +
  # ERW Addition
  annotate("segment", x = as.Date("2025-05-15"), xend = as.Date("2025-05-15"), y = min(filter(summ_may_detailed, Water_type == "Ground")$mean_TA) * 0.95, yend = min(filter(summ_may_detailed, Water_type == "Ground")$mean_TA) * 1.05, arrow = arrow(length = unit(0.25, "cm")), colour = "black") +
  annotate("text", x = as.Date("2025-05-15"), y = min(filter(summ_may_detailed, Water_type == "Ground")$mean_TA) * 1.05, label = "ERW\naddition", size = 3, colour = "black", lineheight = 0.8, vjust = -0.5) +
  # Sampling
  annotate("segment", x = as.Date("2025-05-19"), xend = as.Date("2025-05-19"), y = min(filter(summ_may_detailed, Water_type == "Ground")$mean_TA) * 0.95, yend = min(filter(summ_may_detailed, Water_type == "Ground")$mean_TA) * 1.05, arrow = arrow(length = unit(0.25, "cm")), colour = "black") +
  annotate("text", x = as.Date("2025-05-19"), y = min(filter(summ_may_detailed, Water_type == "Ground")$mean_TA) * 1.05, label = "Sampling", size = 3, colour = "black", vjust = -0.5)

# River only TA
p_may_river_TA <- ggplot(filter(summ_may_detailed, Water_type == "River"),
                         aes(x = Date, y = mean_TA, color = ERW_treatment)) +
  geom_point(size = 2, na.rm = TRUE) +
  geom_errorbar(aes(ymin = pmax(mean_TA - se_TA, 0), ymax = mean_TA + se_TA),
                width = 0.2, alpha = 0.6, na.rm = TRUE) +
  geom_smooth(method = "loess", se = FALSE, span = 0.8, size = 1.2) +
  scale_color_manual(values = colors, name = "ERW (t/ha)") +
  labs(title = "c) River", x = "Date", y = "TA (meq/L)") +
  theme_minimal() +
  # ERW Addition
  annotate("segment", x = as.Date("2025-05-15"), xend = as.Date("2025-05-15"), y = min(filter(summ_may_detailed, Water_type == "River")$mean_TA) * 0.95, yend = min(filter(summ_may_detailed, Water_type == "River")$mean_TA) * 1.05, arrow = arrow(length = unit(0.25, "cm")), colour = "black") +
  annotate("text", x = as.Date("2025-05-15"), y = min(filter(summ_may_detailed, Water_type == "River")$mean_TA) * 1.05, label = "ERW\naddition", size = 3, colour = "black", lineheight = 0.8, vjust = -0.5) +
  # Sampling
  annotate("segment", x = as.Date("2025-05-19"), xend = as.Date("2025-05-19"), y = min(filter(summ_may_detailed, Water_type == "River")$mean_TA) * 0.95, yend = min(filter(summ_may_detailed, Water_type == "River")$mean_TA) * 1.05, arrow = arrow(length = unit(0.25, "cm")), colour = "black") +
  annotate("text", x = as.Date("2025-05-19"), y = min(filter(summ_may_detailed, Water_type == "River")$mean_TA) * 1.05, label = "Sampling", size = 3, colour = "black", vjust = -0.5)

# Ground only pH
p_may_ground_pH <- ggplot(filter(summ_pH_may, Water_type == "Ground"),
                          aes(x = Date, y = mean_pH, color = ERW_treatment)) +
  geom_point(size = 2, na.rm = TRUE) +
  geom_errorbar(aes(ymin = mean_pH - se_pH, ymax = mean_pH + se_pH),
                width = 0.2, alpha = 0.6, na.rm = TRUE) +
  geom_smooth(method = "loess", se = FALSE, span = 0.8, size = 1.2) +
  scale_color_manual(values = colors, name = "ERW (t/ha)") +
  labs(title = "b) Ground", x = "Date", y = "pH") +
  theme_minimal() +
  # ERW Addition
  annotate("segment", x = as.Date("2025-05-15"), xend = as.Date("2025-05-15"), y = min(filter(summ_pH_may, Water_type == "Ground")$mean_pH) * 0.98, yend = min(filter(summ_pH_may, Water_type == "Ground")$mean_pH) * 1.02, arrow = arrow(length = unit(0.25, "cm")), colour = "black") +
  annotate("text", x = as.Date("2025-05-15"), y = min(filter(summ_pH_may, Water_type == "Ground")$mean_pH) * 1.02, label = "ERW\naddition", size = 3, colour = "black", lineheight = 0.8, vjust = -0.5) +
  # Sampling
  annotate("segment", x = as.Date("2025-05-19"), xend = as.Date("2025-05-19"), y = min(filter(summ_pH_may, Water_type == "Ground")$mean_pH) * 0.98, yend = min(filter(summ_pH_may, Water_type == "Ground")$mean_pH) * 1.02, arrow = arrow(length = unit(0.25, "cm")), colour = "black") +
  annotate("text", x = as.Date("2025-05-19"), y = min(filter(summ_pH_may, Water_type == "Ground")$mean_pH) * 1.02, label = "Sampling", size = 3, colour = "black", vjust = -0.5)

# River only pH
p_may_river_pH <- ggplot(filter(summ_pH_may, Water_type == "River"),
                         aes(x = Date, y = mean_pH, color = ERW_treatment)) +
  geom_point(size = 2, na.rm = TRUE) +
  geom_errorbar(aes(ymin = mean_pH - se_pH, ymax = mean_pH + se_pH),
                width = 0.2, alpha = 0.6, na.rm = TRUE) +
  geom_smooth(method = "loess", se = FALSE, span = 0.8, size = 1.2) +
  scale_color_manual(values = colors, name = "ERW (t/ha)") +
  labs(title = "d) River", x = "Date", y = "pH") +
  theme_minimal() +
  # ERW Addition
  annotate("segment", x = as.Date("2025-05-15"), xend = as.Date("2025-05-15"), y = min(filter(summ_pH_may, Water_type == "River")$mean_pH) * 0.98, yend = min(filter(summ_pH_may, Water_type == "River")$mean_pH) * 1.02, arrow = arrow(length = unit(0.25, "cm")), colour = "black") +
  annotate("text", x = as.Date("2025-05-15"), y = min(filter(summ_pH_may, Water_type == "River")$mean_pH) * 1.02, label = "ERW\naddition", size = 3, colour = "black", lineheight = 0.8, vjust = -0.5) +
  # Sampling
  annotate("segment", x = as.Date("2025-05-19"), xend = as.Date("2025-05-19"), y = min(filter(summ_pH_may, Water_type == "River")$mean_pH) * 0.98, yend = min(filter(summ_pH_may, Water_type == "River")$mean_pH) * 1.02, arrow = arrow(length = unit(0.25, "cm")), colour = "black") +
  annotate("text", x = as.Date("2025-05-19"), y = min(filter(summ_pH_may, Water_type == "River")$mean_pH) * 1.02, label = "Sampling", size = 3, colour = "black", vjust = -0.5)

# Combine into 4-panel May plot
panel_may <- (p_may_ground_TA | p_may_ground_pH) /
  (p_may_river_TA  | p_may_river_pH) +
  plot_annotation(title = "May 14–20: TA and pH by Water Type")

print(panel_may)

# --- FULL EXPERIMENT PANELS ---
# Ground only TA
p_full_ground_TA <- ggplot(filter(summ_full, Water_type == "Ground"),
                           aes(x = Date, y = mean_TA, color = ERW_treatment)) +
  geom_point(size = 2, na.rm = TRUE) +
  geom_errorbar(aes(ymin = pmax(mean_TA - se_TA, 0), ymax = mean_TA + se_TA),
                width = 0.2, alpha = 0.6, na.rm = TRUE) +
  geom_smooth(method = "loess", se = FALSE, span = 0.8, size = 1.2) +
  scale_color_manual(values = colors, name = "ERW (t/ha)") +
  labs(title = "a) Ground", x = "Date", y = "TA (meq/L)") +
  theme_minimal() +
  # ERW Addition
  annotate("segment", x = as.Date("2025-05-15"), xend = as.Date("2025-05-15"), y = min(filter(summ_full, Water_type == "Ground")$mean_TA) * 0.95, yend = min(filter(summ_full, Water_type == "Ground")$mean_TA) * 1.05, arrow = arrow(length = unit(0.25, "cm")), colour = "black") +
  annotate("text", x = as.Date("2025-05-15"), y = min(filter(summ_full, Water_type == "Ground")$mean_TA) * 1.05, label = "ERW\naddition", size = 3, colour = "black", lineheight = 0.8, vjust = -0.5) +
  # Sampling
  annotate("segment", x = as.Date("2025-06-12"), xend = as.Date("2025-06-12"), y = min(filter(summ_full, Water_type == "Ground")$mean_TA) * 0.95, yend = min(filter(summ_full, Water_type == "Ground")$mean_TA) * 1.05, arrow = arrow(length = unit(0.25, "cm")), colour = "black") +
  annotate("text", x = as.Date("2025-06-12"), y = min(filter(summ_full, Water_type == "Ground")$mean_TA) * 1.05, label = "Sampling", size = 3, colour = "black", vjust = -0.5)

# River only TA
p_full_river_TA <- ggplot(filter(summ_full, Water_type == "River"),
                          aes(x = Date, y = mean_TA, color = ERW_treatment)) +
  geom_point(size = 2, na.rm = TRUE) +
  geom_errorbar(aes(ymin = pmax(mean_TA - se_TA, 0), ymax = mean_TA + se_TA),
                width = 0.2, alpha = 0.6, na.rm = TRUE) +
  geom_smooth(method = "loess", se = FALSE, span = 0.8, size = 1.2) +
  scale_color_manual(values = colors, name = "ERW (t/ha)") +
  labs(title = "c) River", x = "Date", y = "TA (meq/L)") +
  theme_minimal() +
  # ERW Addition
  annotate("segment", x = as.Date("2025-05-15"), xend = as.Date("2025-05-15"), y = min(filter(summ_full, Water_type == "River")$mean_TA) * 0.95, yend = min(filter(summ_full, Water_type == "River")$mean_TA) * 1.05, arrow = arrow(length = unit(0.25, "cm")), colour = "black") +
  annotate("text", x = as.Date("2025-05-15"), y = min(filter(summ_full, Water_type == "River")$mean_TA) * 1.05, label = "ERW\naddition", size = 3, colour = "black", lineheight = 0.8, vjust = -0.5) +
  # Sampling
  annotate("segment", x = as.Date("2025-06-12"), xend = as.Date("2025-06-12"), y = min(filter(summ_full, Water_type == "River")$mean_TA) * 0.95, yend = min(filter(summ_full, Water_type == "River")$mean_TA) * 1.05, arrow = arrow(length = unit(0.25, "cm")), colour = "black") +
  annotate("text", x = as.Date("2025-06-12"), y = min(filter(summ_full, Water_type == "River")$mean_TA) * 1.05, label = "Sampling", size = 3, colour = "black", vjust = -0.5)

# Ground only pH
p_full_ground_pH <- ggplot(filter(summ_pH, Water_type == "Ground"),
                           aes(x = Date, y = mean_pH, color = ERW_treatment)) +
  geom_point(size = 2, na.rm = TRUE) +
  geom_errorbar(aes(ymin = mean_pH - se_pH, ymax = mean_pH + se_pH),
                width = 0.2, alpha = 0.6, na.rm = TRUE) +
  geom_smooth(method = "loess", se = FALSE, span = 0.8, size = 1.2) +
  scale_color_manual(values = colors, name = "ERW (t/ha)") +
  labs(title = "b) Ground", x = "Date", y = "pH") +
  theme_minimal() +
  # ERW Addition
  annotate("segment", x = as.Date("2025-05-15"), xend = as.Date("2025-05-15"), y = min(filter(summ_pH, Water_type == "Ground")$mean_pH) * 0.98, yend = min(filter(summ_pH, Water_type == "Ground")$mean_pH) * 1.02, arrow = arrow(length = unit(0.25, "cm")), colour = "black") +
  annotate("text", x = as.Date("2025-05-15"), y = min(filter(summ_pH, Water_type == "Ground")$mean_pH) * 1.02, label = "ERW\naddition", size = 3, colour = "black", lineheight = 0.8, vjust = -0.5) +
  # Sampling
  annotate("segment", x = as.Date("2025-06-12"), xend = as.Date("2025-06-12"), y = min(filter(summ_pH, Water_type == "Ground")$mean_pH) * 0.98, yend = min(filter(summ_pH, Water_type == "Ground")$mean_pH) * 1.02, arrow = arrow(length = unit(0.25, "cm")), colour = "black") +
  annotate("text", x = as.Date("2025-06-12"), y = min(filter(summ_pH, Water_type == "Ground")$mean_pH) * 1.02, label = "Sampling", size = 3, colour = "black", vjust = -0.5)

# River only pH
p_full_river_pH <- ggplot(filter(summ_pH, Water_type == "River"),
                          aes(x = Date, y = mean_pH, color = ERW_treatment)) +
  geom_point(size = 2, na.rm = TRUE) +
  geom_errorbar(aes(ymin = mean_pH - se_pH, ymax = mean_pH + se_pH),
                width = 0.2, alpha = 0.6, na.rm = TRUE) +
  geom_smooth(method = "loess", se = FALSE, span = 0.8, size = 1.2) +
  scale_color_manual(values = colors, name = "ERW (t/ha)") +
  labs(title = "d) River", x = "Date", y = "pH") +
  theme_minimal() +
  # ERW Addition
  annotate("segment", x = as.Date("2025-05-15"), xend = as.Date("2025-05-15"), y = min(filter(summ_pH, Water_type == "River")$mean_pH) * 0.98, yend = min(filter(summ_pH, Water_type == "River")$mean_pH) * 1.02, arrow = arrow(length = unit(0.25, "cm")), colour = "black") +
  annotate("text", x = as.Date("2025-05-15"), y = min(filter(summ_pH, Water_type == "River")$mean_pH) * 1.02, label = "ERW\naddition", size = 3, colour = "black", lineheight = 0.8, vjust = -0.5) +
  # Sampling
  annotate("segment", x = as.Date("2025-06-12"), xend = as.Date("2025-06-12"), y = min(filter(summ_pH, Water_type == "River")$mean_pH) * 0.98, yend = min(filter(summ_pH, Water_type == "River")$mean_pH) * 1.02, arrow = arrow(length = unit(0.25, "cm")), colour = "black") +
  annotate("text", x = as.Date("2025-06-12"), y = min(filter(summ_pH, Water_type == "River")$mean_pH) * 1.02, label = "Sampling", size = 3, colour = "black", vjust = -0.5)

# Combine into 4-panel May plot
panel_may <- (p_may_ground_TA | p_may_ground_pH) /
  (p_may_river_TA  | p_may_river_pH) +
  plot_annotation(title = "May 14–20: TA and pH by Water Type")

print(panel_may)
# Combine into 4-panel Full plot
panel_full <- (p_full_ground_TA | p_full_ground_pH) /
  (p_full_river_TA  | p_full_river_pH) +
  plot_annotation(title = "Full Experimental Period: TA and pH by Water Type")

print(panel_full)
