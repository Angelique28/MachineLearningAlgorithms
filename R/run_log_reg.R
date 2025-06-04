#' Run Logistic Regression with Metrics Evaluation
#'
#' This function trains and evaluates a logistic regression using repeated stratified sampling. 
#' It computes various performance metrics including accuracy, AUC, sensitivity, specificity, and predictive values 
#' across multiple iterations.
#'
#' @param dataset A data frame containing the dataset. Must include a `Class` column with two factor levels: "N" (negative) and "MM" (positive).
#' @param selected_predictors A character vector of column names in `dataset` to be used as predictor variables.
#' @param metrics A list containing initialized empty containers (e.g., vectors, lists) for storing performance metrics across iterations. 
#'        Expected components: `auc_train_values`, `auc_test_values`, `roc_train_list`, `roc_test_list`, 
#'        `confusion_matrix_list`, `accuracy_train`, `accuracy_test`, `sensitivity_train`, `sensitivity_test`, 
#'        `specificity_train`, `specificity_test`, `ppv_train`, `ppv_test`, `npv_train`, `npv_test`.
#' @param n_iterations Integer. Number of iterations to run the training and evaluation loop. Set to 100.
#' @param seed Integer. Random seed for reproducibility. Set to 123.
#'
#' @return A list containing updated metric vectors and confusion matrices for all iterations.
#'         Each metric will contain one entry per iteration.
run_log_reg <- function(dataset, selected_predictors, metrics, n_iterations = 100, seed = 123) {
  set.seed(seed)
  
  for (i in 1:n_iterations) {
    
    # Split the dataset (70% training; 30% test)
    trainIndex <- createDataPartition(dataset$Class, p = 0.7, list = FALSE)
    trainData <- dataset[trainIndex, ]
    testData <- dataset[-trainIndex, ]
    
    # Subset to selected predictors 
    train_df <- trainData[, c("Class", selected_predictors)]
    test_df <- testData[, c("Class", selected_predictors)]
    train_df$Class <- factor(train_df$Class, levels = c("N", "MM"))
    test_df$Class <- factor(test_df$Class, levels = c("N", "MM"))
    
    # Fit logistic regression model
    log_reg_model <- glm(Class ~ ., data = train_df, family = binomial(), control = glm.control(maxit = 100))
    
    # Predict probabilities
    train_df$prob <- predict(log_reg_model, newdata = train_df, type = "response")
    test_df$prob <- predict(log_reg_model, newdata = test_df, type = "response")
    
    # ROC & AUC computation
    roc_train <- roc(train_df$Class, train_df$prob, levels = c("N", "MM"), plot = FALSE)
    roc_test <- roc(test_df$Class, test_df$prob, levels = c("N", "MM"), plot = FALSE)
    metrics$auc_train_values <- c(metrics$auc_train_values, auc(roc_train))
    metrics$auc_test_values <- c(metrics$auc_test_values, auc(roc_test))
    
    # Interpolate true positive rates at fixed false positive rates
    fixed_fpr <- seq(0, 1, length.out = 100)
    interp_train_tpr <- approx(1 - roc_train$specificities, roc_train$sensitivities, xout = fixed_fpr)$y
    interp_test_tpr <- approx(1 - roc_test$specificities, roc_test$sensitivities, xout = fixed_fpr)$y
    metrics$roc_train_list[[i]] <- interp_train_tpr
    metrics$roc_test_list[[i]] <- interp_test_tpr
    
    # Class prediction based on threshold
    train_df$predicted_class <- ifelse(train_df$prob > 0.5, "MM", "N")
    test_df$predicted_class <- ifelse(test_df$prob > 0.5, "MM", "N")
    train_df$predicted_class <- factor(train_df$predicted_class, levels = c("N", "MM"))
    test_df$predicted_class <- factor(test_df$predicted_class, levels = c("N", "MM"))
    
    # Confusion matrix & metrics
    cm_train <- confusionMatrix(train_df$predicted_class, train_df$Class, positive = "MM")
    cm_test <- confusionMatrix(test_df$predicted_class, test_df$Class, positive = "MM")
    metrics$confusion_matrix_list[[i]] <- list(train = cm_train, test = cm_test)
    metrics$accuracy_train <- c(metrics$accuracy_train, cm_train$overall["Accuracy"])
    metrics$accuracy_test <- c(metrics$accuracy_test, cm_test$overall["Accuracy"])
    metrics$sensitivity_train <- c(metrics$sensitivity_train, cm_train$byClass["Sensitivity"])
    metrics$sensitivity_test <- c(metrics$sensitivity_test, cm_test$byClass["Sensitivity"])
    metrics$specificity_train <- c(metrics$specificity_train, cm_train$byClass["Specificity"])
    metrics$specificity_test <- c(metrics$specificity_test, cm_test$byClass["Specificity"])
    metrics$ppv_train <- c(metrics$ppv_train, cm_train$byClass["Pos Pred Value"])
    metrics$ppv_test <- c(metrics$ppv_test, cm_test$byClass["Pos Pred Value"])
    metrics$npv_train <- c(metrics$npv_train, cm_train$byClass["Neg Pred Value"])
    metrics$npv_test <- c(metrics$npv_test, cm_test$byClass["Neg Pred Value"])
    
    cat("Iteration:", i, "\n")
  }
  return(metrics)
}
