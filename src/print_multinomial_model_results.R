#' Print Multinomial Logistic Regression Summary Metrics
#'
#' This function prints the average classification performance metrics from a multinomial logistic regression model run over multiple iterations.
#' It includes accuracy, class-wise sensitivity, specificity, PPV, NPV, and AUC metrics. The function sources the `average_metric_multinom()` utility
#' from a specified external script to compute average class-wise metrics.
#'
#' @param source Character. The file path to the R script containing the `average_metric_multinom()` function.
#' @param metrics A list object containing evaluation metrics generated from multiple iterations of multinomial logistic regression. 
#' Should include:
#' \describe{
#'   \item{accuracy_test}{A numeric vector of overall test accuracy values.}
#'   \item{sensitivity_test_list}{A list of sensitivity values for each class, per iteration.}
#'   \item{specificity_test_list}{A list of specificity values for each class, per iteration.}
#'   \item{ppv_test_list}{A list of positive predictive value (PPV) values per class, per iteration.}
#'   \item{npv_test_list}{A list of negative predictive value (NPV) values per class, per iteration.}
#'   \item{auc_train_values}{A numeric vector of AUC values for the training set.}
#'   \item{auc_test_values}{A numeric vector of AUC values for the test set.}
#' }
#'
#' @return No return value. Prints average performance metrics to the console.
print_multinomial_model_results <- function(source, metrics) {
  # source("R/average_metric_multinom.R")
  source("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\MachineLearningAlgorithms\\R\\average_metric_multinom.R")
  cat("Average Overall Accuracy over 100 iterations:", mean(metrics$accuracy_test), "\n\n")
  cat("Average Class-wise Metrics:\n")
  print(data.frame(
    Sensitivity = average_metric_multinom(metrics$sensitivity_test_list),
    Specificity = average_metric_multinom(metrics$specificity_test_list),
    PPV = average_metric_multinom(metrics$ppv_test_list),
    NPV = average_metric_multinom(metrics$npv_test_list),
    row.names = levels(dataset$Class)
  ))
  cat("\nMean AUC (Train):", mean(metrics$auc_train_values), "±", sd(metrics$auc_train_values), "\n")
  cat("Mean AUC (Test):", mean(metrics$auc_test_values), "±", sd(metrics$auc_test_values), "\n")
}