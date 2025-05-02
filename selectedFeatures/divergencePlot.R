library(dplyr)
library(ggplot2)

# Divergence bar chart for selected biomarker coefficients (from L1 regularisation)
data <- data.frame(
  Protein = c("ALAD", "S100A7", "ALAD", "CD226", "ALAD", "LGALS1", "CD226", "KRT78", "APOC1"),
  s1 = c(-2.67E-05, -5.08E-06, -4.899E-06, -1.58E-06, -9.959E-06,8.39E-06, -6.49E-06, -2.29E-05, 1.93E-07),
  Class = c("General MM", "General MM", "Active disease", "Active disease", "Initial Diagnosis", "Initial Diagnosis", "Relapse", "MGUS", "MGUS")
)

# Order factors based on class
data <- data %>%
  mutate(Protein = factor(Protein, levels = unique(Protein[order(Class)])))

# Ensure unique Protein names per Class
data <- data %>%
  mutate(Protein_Class = factor(paste(Protein, Class, sep = "_"), levels = rev(unique(paste(Protein, Class, sep = "_")))))

# Divergence plot
ggplot(data, aes(x = Protein_Class, y = s1, fill = s1)) +
  geom_bar(stat = "identity", width = 0.6) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.7) +  # Thick black line at zero
  coord_flip() +  # Flip coordinates for horizontal bars
  scale_fill_gradient2(low = "navy", mid = "darkgrey", high = "firebrick", midpoint = -3.72E-06) +
  scale_y_continuous(limits = c(-2.7E-05, 8.4E-06)) +
  labs(x = NULL,
       y = "Coefficient (s1)",
       fill = "s1 Value") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
        axis.title.x = element_text(size = 13, face = "bold"),
        axis.text.y = element_text(size = 14),  
        axis.text.x = element_text(size = 12),  # Rotate x-axis labels
        panel.grid = element_blank(),  # Remove grid lines
        panel.border = element_blank(),  # Remove all borders first
        axis.line.x = element_line(color = "black", size = 0.7),  # Bottom border
        axis.line.y = element_line(color = "black", size = 0.7),  # Left border
        axis.ticks = element_line(color = "black", size = 0.5),  # Add ticks to axes
        axis.ticks.length = unit(-0.1, "cm")  # Adjust tick length
        ) 





# Try plot in log scale
library(scales)

data <- data.frame(
  Protein = c("ALAD", "S100A7", "ALAD", "CD226", "ALAD", "LGALS1", "CD226", "KRT78", "APOC1"),
  s1 = c(-2.67E-05, -5.08E-06, -4.899E-06, -1.58E-06, -9.959E-06,8.39E-06, -6.49E-06, -2.29E-05, 1.93E-07),
  Class = c("General MM", "General MM", "Active disease", "Active disease", "Initial Diagnosis", "Initial Diagnosis", "Relapse", "MGUS", "MGUS")
)

# Add a constant to shift all values to positive (using the minimum s1 value to only make the smallest shift)
min_value <- min(data$s1)
shift_value <- abs(min_value) + 1E-07

# Apply the shift to the s1 values
data <- data %>%
  mutate(s1_shifted = s1 + shift_value)  # Shift the values to be positive

# Order factors based on class 
data <- data %>%
  mutate(Protein = factor(Protein, levels = unique(Protein[order(Class)])))

# Ensure unique Protein names per Class
data <- data %>%
  mutate(Protein_Class = factor(paste(Protein, Class, sep = "_"), levels = rev(unique(paste(Protein, Class, sep = "_")))))

# Divergence plot in log scale
ggplot(data, aes(x = Protein_Class, y = s1_shifted, fill = s1_shifted)) +
  geom_bar(stat = "identity", width = 0.6) +
  coord_flip() +  # Flip coordinates for horizontal bars
  scale_fill_gradient2(low = "navy", mid = "darkgrey", high = "firebrick", midpoint = median(data$s1_shifted)) +
  scale_y_continuous(trans = "log2", labels = label_scientific(accuracy = 0.1)) +  # Format y-axis labels in scientific notation with 2 decimal places
  labs(x = NULL,
       y = "Log2-transformed Coefficient (s1)",
       fill = "s1 Value") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
        axis.title.x = element_text(size = 13, face = "bold"),
        axis.text.y = element_text(size = 14),  
        axis.text.x = element_text(size = 12),  # Rotate x-axis labels
        panel.grid = element_blank(),  # Remove grid lines
        panel.border = element_blank(),  # Remove all borders first
        axis.line.x = element_line(color = "black", size = 0.7),  # Bottom border
        axis.line.y = element_line(color = "black", size = 0.7),  # Left border
        axis.ticks = element_line(color = "black", size = 0.5),  # Add ticks to axes
        axis.ticks.length = unit(-0.1, "cm")  # Adjust tick length
        )

