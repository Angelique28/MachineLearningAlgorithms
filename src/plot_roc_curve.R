#' Plot ROC Curve with Confidence Intervals for Train and Test Sets
#'
#' This function plots the ROC (Receiver Operating Characteristic) curves for both 
#' training and testing sets using the average true positive rates (TPR) and confidence intervals
#' computed at fixed false positive rates (FPR).
#' It also includes shaded ribbons representing 95% confidence intervals, as well as annotated AUC values.
#'
#' @param fixed_fpr Numeric vector of fixed false positive rates at which TPRs and confidence intervals were interpolated.
#' @param mean_tpr_train Numeric vector of mean true positive rates for the training set.
#' @param mean_tpr_test Numeric vector of mean true positive rates for the testing set.
#' @param ci_train A 2-row numeric matrix where the first row contains lower bounds and the second row contains upper bounds of the 95% confidence interval for the training TPR.
#' @param ci_test A 2-row numeric matrix where the first row contains lower bounds and the second row contains upper bounds of the 95% confidence interval for the testing TPR.
plot_roc_curve <- function(
    fixed_fpr, 
    mean_tpr_train, mean_tpr_test,
    ci_train, ci_test
) {
  # Convert to data frames for ggplot
  roc_train_df <- data.frame(
    fpr = fixed_fpr,
    tpr = mean_tpr_train,
    lower = ci_train[1, ],
    upper = ci_train[2, ],
    set = "Train"
  )
  
  roc_test_df <- data.frame(
    fpr = fixed_fpr,
    tpr = mean_tpr_test,
    lower = ci_test[1, ],
    upper = ci_test[2, ],
    set = "Test"
  )
  
  roc_combined_df <- rbind(roc_train_df, roc_test_df)
  
  # Plot ROC curve for both Train and Test sets
  loadfonts(device = "win")
  plot <- ggplot() +
    geom_line(data = roc_train_df, aes(x = fpr, y = tpr, color = "Train"), linewidth = 1) +  
    geom_ribbon(data = roc_train_df, aes(x = fpr, ymin = lower, ymax = upper, fill = "Train"), alpha = 0.2) +
    
    geom_line(data = roc_test_df, aes(x = fpr, y = tpr, color = "Test"), linewidth = 1) +  
    geom_ribbon(data = roc_test_df, aes(x = fpr, ymin = lower, ymax = upper, fill = "Test"), alpha = 0.2) +
    labs(x = "False Positive Rate (1 - Specificity)", y = "True Positive Rate (Sensitivity)") +
    
    scale_color_manual(values = c("Train" = "blue", "Test" = "red")) +
    scale_fill_manual(values = c("Train" = "blue", "Test" = "red")) +
    geom_segment(aes(x = 0.3, y = 0.17, xend = 0.4, yend = 0.17), color = "blue", linewidth = 1) +  # Train line adjusted next to text
    geom_segment(aes(x = 0.3, y = 0.06, xend = 0.4, yend = 0.06), color = "red", linewidth = 1) +   # Test line adjusted next to text
    annotate("text", x = 0.41, y = 0.17, label = paste0("Asymptomatic MM PB Train AUC: ", round(results$auc_train$mean, 2)), size = 4, hjust = 0) + 
    annotate("text", x = 0.41, y = 0.06, label = paste0("Asymptomatic MM PB Test AUC: ", round(results$auc_test$mean, 2)), size = 4, hjust = 0) +
    geom_abline(linetype = "dashed") +
    expand_limits(y = c(0, 1)) +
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
