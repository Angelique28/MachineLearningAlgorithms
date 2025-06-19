#' Initialize performance metric storage
#'
#' @return A list of empty vectors and lists to store performance metrics
store_performance_metrics <- function() {
  list(
    roc_train_list = list(),
    roc_test_list = list(),
    auc_train_values = c(),
    auc_test_values = c(),
    confusion_matrix_list = list(),
    accuracy_train = c(),
    accuracy_test = c(),
    sensitivity_train = c(),
    sensitivity_test = c(),
    specificity_train = c(),
    specificity_test = c(),
    ppv_train = c(),
    ppv_test = c(),
    npv_train = c(),
    npv_test = c(),
    # Below are lists for storing multinomial model performance metrics
    sensitivity_train_list = list(),
    sensitivity_test_list = list(),
    specificity_train_list = list(),
    specificity_test_list = list(),
    ppv_train_list = list(),
    ppv_test_list = list(),
    npv_train_list = list(),
    npv_test_list = list()
  )
}

