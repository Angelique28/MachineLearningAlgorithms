#' Plot Divergence Bar Chart of Biomarker Coefficients
#'
#' Creates a horizontal bar chart showing divergence of selected biomarker coefficients 
#' (from L1-regularized models) across different disease classes. The chart visualizes 
#' signed coefficient values (`s1`) grouped by disease class and protein.
#'
#' @return A `ggplot` object showing the divergence bar chart. The plot is also printed to the graphics device.
#'
#' @details 
#' - The plot is based on hardcoded coefficient data (`s1`) and protein names across four disease categories.
#' - Bars are colored based on the magnitude and sign of the coefficient using a diverging color scale.
#' - Coordinates are flipped to display horizontal bars for clarity.
divergence_plot <- function() {
  # selected biomarker coefficients (from L1 regularisation)
  # data <- data.frame(
  #   Protein = c("ALAD", "S100A7", "ALAD", "CD226", "ALAD", "LGALS1", "CD226", "KRT78", "APOC1"),
  #   s1 = c(-2.67E-05, -5.08E-06, -4.899E-06, -1.58E-06, -9.959E-06,8.39E-06, -6.49E-06, -2.29E-05, 1.93E-07),
  #   Class = c("General MM", "General MM", "Active disease", "Active disease", "Initial Diagnosis", "Initial Diagnosis", "Relapse", "MGUS", "MGUS")
  # )
  
  # For updated binary models divergence plot
  data <- data.frame(
    Protein = c("APOC1", "KRT78", "ALAD", "LGALS1", "CD226"),
    s1 = c(1.93E-07, -2.29E-05, -9.959E-06, 8.39E-06, -6.49E-06),
    Class = c("MGUS", "MGUS", "Initial Diagnosis", "Initial Diagnosis", "Relapse") 
  )
  
  # Order factors based on class
  data <- data %>%
    mutate(Protein = factor(Protein, levels = unique(Protein[order(Class)])))
  
  # Ensure unique protein names per Class
  data <- data %>%
    mutate(Protein_Class = factor(paste(Protein, Class, sep = "_"), levels = rev(unique(paste(Protein, Class, sep = "_")))))
  
  plot <- ggplot(data, aes(x = Protein_Class, y = s1, fill = s1)) +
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
  print(plot)
  return(plot)
}
