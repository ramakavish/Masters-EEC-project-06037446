# Load required libraries
library(ggplot2)
library(dplyr)
library(lubridate)

# Create the experimental timeline data
timeline_data <- data.frame(
  date = as.Date(c(
    "2024-04-17", "2024-05-06", "2024-05-15", 
    "2024-05-19", "2024-06-12"
  )),
  activity = c(
    "Collect river water\nFill with ground/river water\nStart pumps (17 Apr)",
    "Add leaf packs and invertebrates (6 May)", 
    "Add ERW reagents,\n72-hour emergence traps installed (15 May)",
    "Emergence traps collected 72 hours post-addition (19 May)",
    "Final sampling of invertebrates, leaf litter (12 Jun)"
  ),
  phase = c(
    "Individual Tasks", "Individual Tasks", "Individual Tasks", 
    "Individual Tasks", "Individual Tasks"
  ),
  duration = c(1, 1, 1, 1, 1)
)

# Add phase blocks
phase_data <- data.frame(
  date = as.Date(c("2024-04-17", "2024-05-15")),
  end_date = as.Date(c("2024-05-14", "2024-06-12")),
  activity = c("Colonisation Phase (17 Apr - 14 May)", "Manipulation Phase (15 May - 12 Jun)"),
  phase = c("Colonisation Phase", "Manipulation Phase")
)

# Combine individual tasks and phases
timeline_data$end_date <- timeline_data$date + timeline_data$duration - 1

# Create color palette
task_colors <- c(
  "Individual Tasks" = "black",
  "Colonisation Phase" = "#87CEEB",  # Sky blue
  "Manipulation Phase" = "#F08080"   # Light coral
)

# Define the order of activities (descending order of completion as shown in image)
activity_order <- c(
  "Final sampling of invertebrates, leaf litter (12 Jun)",
  "Manipulation Phase (15 May - 12 Jun)", 
  "Emergence traps collected 72 hours post-addition (19 May)",
  "Add ERW reagents,\n72-hour emergence traps installed (15 May)",
  "Colonisation Phase (17 Apr - 14 May)",
  "Add leaf packs and invertebrates (6 May)",
  "Collect river water\nFill with ground/river water\nStart pumps (17 Apr)"
)

# Create the Gantt chart
gantt_plot <- ggplot() +
  # Add phase blocks first (background)
  geom_rect(data = phase_data, 
            aes(xmin = date, xmax = end_date, 
                ymin = match(activity, activity_order) - 0.4, 
                ymax = match(activity, activity_order) + 0.4,
                fill = phase), 
            alpha = 0.7) +
  # Add individual task points
  geom_segment(data = timeline_data, 
               aes(x = date, xend = end_date, 
                   y = match(activity, activity_order), 
                   yend = match(activity, activity_order)),
               color = "black", linewidth = 4) +
  geom_point(data = timeline_data,
             aes(x = date, y = match(activity, activity_order)), 
             color = "black", size = 3) +
  scale_fill_manual(values = task_colors) +
  scale_y_continuous(breaks = 1:length(activity_order), 
                     labels = activity_order) +
  scale_x_date(date_labels = "%d %b", date_breaks = "1 week",
               limits = as.Date(c("2024-04-15", "2024-06-15"))) +
  labs(
    title = "Experimental Timeline",
    x = "",
    y = "Task",
    fill = "Phase"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.text.y = element_text(size = 10, hjust = 0),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.title.y = element_text(face = "bold"),
    legend.position = "none",  # Remove legend as colors are self-explanatory
    panel.grid.major.y = element_line(color = "grey90", linetype = "dashed", linewidth = 0.3),
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
  )

# Display the plot
print(gantt_plot)

# Optional: Create a summary table of the timeline
timeline_summary <- timeline_data %>%
  select(date, phase, activity) %>%
  arrange(date)

print("Timeline Summary:")
print(timeline_summary)

# Optional: Save the plot
# ggsave("experimental_timeline_gantt.png", gantt_plot, 
#        width = 12, height = 8, dpi = 300, bg = "white")