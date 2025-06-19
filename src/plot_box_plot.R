#' Plot Boxplot with Threshold Line and Significance Test
#'
#' Generates a boxplot with jittered individual data points for a given predictor variable,
#'
#' @param predictor A character string specifying the name of the predictor variable to be plotted.
#' @param threshold_LFQ Numeric. The LFQ intensity threshold to be shown as a horizontal dashed line.
#' @param custom_labels A named character vector to override the x-axis labels. Should have names 
#' corresponding to levels in the `Class` column of the dataset.
#'
#' @return A `ggplot` object displaying the boxplot with optional jitter, threshold line, and statistical annotation.
plot_boxplot <- function(predictor, threshold_LFQ, custom_labels) {
  plot <- ggplot(dataset, aes(x = Class, y = .data[[predictor]], fill = Class)) +
    geom_boxplot(alpha = 0.6, width = 0.5, outlier.shape = NA, linewidth = 0.7) +
    geom_jitter(width = 0.15, aes(color = Class), size = 2, alpha = 0.6) +
    geom_signif(comparisons = list(c("N", "MM")), 
                map_signif_level = TRUE,
                test = "t.test") +
    scale_fill_manual(values = c("N" = "#377EB8", "MM" = "#E41A1C")) +  
    scale_color_manual(values = c("N" = "black", "MM" = "darkred")) +
    geom_hline(yintercept = threshold_LFQ, linetype = "dashed", color = "black", linewidth = 1.2) + # Threshold reference line
    labs(title = NULL,  
         y = paste(predictor, "LFQ Intensity"),  
         x = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.1, 0.1))) +
    scale_x_discrete(labels = custom_labels) + # Override x-axis labels with custom_labels
    theme_classic(base_size = 14) + 
    theme(
      axis.line = element_line(linewidth = 1, color = "black"),  
      panel.border = element_blank(), 
      panel.grid = element_blank(),  
      legend.position = "none",
      axis.ticks.length = unit(0.2, "cm"),  
      axis.text = element_text(size = 11, color = "black"),  
      axis.title = element_text(size = 12),
      text = element_text(family = "Arial")
    )
  print(plot)
  return(plot)
}



