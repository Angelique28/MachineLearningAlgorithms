#' Print Classification Metrics and AUC Summary
#'
#' @param confusion_matrix_list A list of confusion matrices from multiple iterations
#' @param accuracy_train A vector of training accuracy values
#' @param accuracy_test A vector of test accuracy values
#' @param sensitivity_train A vector of training sensitivity values
#' @param sensitivity_test A vector of test sensitivity values
#' @param specificity_train A vector of training specificity values
#' @param specificity_test A vector of test specificity values
#' @param ppv_train A vector of training positive predictive values
#' @param ppv_test A vector of test positive predictive values
#' @param npv_train A vector of training negative predictive values
#' @param npv_test A vector of test negative predictive values
#' @param roc_train_list A list of training ROC values 
#' @param roc_test_list A list of test ROC values 
#' @param auc_train_values A vector of training AUC values 
#' @param auc_test_values A vector of test AUC values 
#'
#' @return None. Prints metrics and AUC summaries.
#' @export
print_binary_model_results <- function(
    confusion_matrix_list,
    accuracy_train, accuracy_test,
    sensitivity_train, sensitivity_test,
    specificity_train, specificity_test,
    ppv_train, ppv_test,
    npv_train, npv_test,
    roc_train_list, roc_test_list,
    auc_train_values, auc_test_values
) {
  # Compute mean and 95% confidence interval for TPR at each FPR for both sets
  mean_tpr_train <- apply(do.call(rbind, roc_train_list), 2, mean)
  mean_tpr_test <- apply(do.call(rbind, roc_test_list), 2, mean)
  ci_train <- apply(do.call(rbind, roc_train_list), 2, function(x) quantile(x, probs = c(0.025, 0.975)))
  ci_test <- apply(do.call(rbind, roc_test_list), 2, function(x) quantile(x, probs = c(0.025, 0.975)))
  
  # Compute mean and 95% CI for AUC 
  mean_auc_train <- mean(auc_train_values)
  mean_auc_test <- mean(auc_test_values)
  ci_auc_train <- quantile(auc_train_values, probs = c(0.025, 0.975))
  ci_auc_test <- quantile(auc_test_values, probs = c(0.025, 0.975))
  
  # Summary table
  metrics_summary <- data.frame(
    Metric = c("Accuracy", "Sensitivity", "Specificity", "PPV", "NPV"),
    Mean_Train = c(
      mean(accuracy_train, na.rm = TRUE),
      mean(sensitivity_train, na.rm = TRUE),
      mean(specificity_train, na.rm = TRUE),
      mean(ppv_train, na.rm = TRUE),
      mean(npv_train, na.rm = TRUE)
    ),
    Mean_Test = c(
      mean(accuracy_test, na.rm = TRUE),
      mean(sensitivity_test, na.rm = TRUE),
      mean(specificity_test, na.rm = TRUE),
      mean(ppv_test, na.rm = TRUE),
      mean(npv_test, na.rm = TRUE)
    )
  )
  
  # Print results
  print(metrics_summary)
  cat("\n--- AUC Summary ---\n")
  cat("Mean AUC (Train):", mean_auc_train, "with 95% CI:", ci_auc_train[1], "-", ci_auc_train[2], "\n")
  cat("Mean AUC (Test) :", mean_auc_test, "with 95% CI:", ci_auc_test[1], "-", ci_auc_test[2], "\n")
  
  # Return a list containing the summary and AUC info
  return(list(
    metrics_summary = metrics_summary,
    auc_train = list(mean = mean_auc_train, ci = ci_auc_train),
    auc_test = list(mean = mean_auc_test, ci = ci_auc_test),
    mean_tpr_train = mean_tpr_train,
    ci_train = ci_train,
    mean_tpr_test = mean_tpr_test,
    ci_test = ci_test
  ))
}


