#' Run Repeated Multinomial Logistic Regression and Collect Performance Metrics
#'
#' Fits a multinomial logistic regression model repeatedly on random train-test splits 
#' of the dataset and collects classification metrics such as accuracy, sensitivity, 
#' specificity, PPV, NPV, and AUC across iterations.
#'
#' @param dataset A data frame containing the predictor variables and a target column named `Class`. 
#'   The `Class` variable should be a factor with at least two levels.
#' @param selected_predictors Character vector specifying the names of predictors to include in the model.
#' @param metrics A named list for accumulating results. This list should include empty numeric vectors and lists 
#'   for `accuracy_train`, `accuracy_test`, `sensitivity_train_list`, `sensitivity_test_list`, 
#'   `specificity_train_list`, `specificity_test_list`, `ppv_train_list`, `ppv_test_list`, 
#'   `npv_train_list`, `npv_test_list`, `auc_train_values`, `auc_test_values`, `roc_train_list`, and `roc_test_list`.
#' @param n_iterations Integer. Number of repeated train-test splits and model runs. Set to 100.
#' @param seed Integer. Random seed for reproducibility. Set to 123.
#'
#' @return A list (`metrics`) containing updated classification performance metrics over all iterations. The list includes:
#' \describe{
#'   \item{accuracy_train, accuracy_test}{Numeric vectors of accuracy scores across iterations.}
#'   \item{sensitivity_train_list, sensitivity_test_list}{Lists of sensitivity values per class for each iteration.}
#'   \item{specificity_train_list, specificity_test_list}{Lists of specificity values per class for each iteration.}
#'   \item{ppv_train_list, ppv_test_list}{Lists of positive predictive value (PPV) for each iteration.}
#'   \item{npv_train_list, npv_test_list}{Lists of negative predictive value (NPV) for each iteration.}
#'   \item{auc_train_values, auc_test_values}{Numeric vectors of micro-averaged AUC values across iterations.}
#'   \item{roc_train_list, roc_test_list}{Lists of data frames with sensitivity and 1 - specificity points for each iteration.}
#' }
#'
#' @details
#' Each iteration randomly splits the dataset into training (70%) and test (30%) sets. 
#' A multinomial logistic regression model is trained on the training set and used to make predictions on both sets.
#' Performance metrics are computed using `caret::confusionMatrix()` and `pROC::roc()` functions.
run_multinomial_log_reg <- function(dataset, selected_predictors, metrics, n_iterations = 100, seed = 123) {
  set.seed(seed)
  for (i in 1:n_iterations) {
    
    # Split the dataset (70% training; 30% test)
    trainIndex <- createDataPartition(dataset$Class, p = 0.7, list = FALSE)
    trainData <- dataset[trainIndex, ]
    testData <- dataset[-trainIndex, ]
    
    # Subset to selected predictors 
    train_df <- trainData[, c("Class", selected_predictors)]
    test_df <- testData[, c("Class", selected_predictors)]
    
    # Fit multinomial logistic regression model
    multinom_log_reg_model <- multinom(Class ~ ., data = train_df, maxit = 100, trace = FALSE)
    
    # Predict probabilities
    pred_test <- predict(multinom_log_reg_model, newdata = test_df, type = "class")
    prob_test <- predict(multinom_log_reg_model, newdata = test_df, type = "probs")
    pred_train <- predict(multinom_log_reg_model, newdata = train_df, type = "class")
    prob_train <- predict(multinom_log_reg_model, newdata = train_df, type = "probs")
    
    # Confusion matrix & metrics
    cm_train <- confusionMatrix(pred_train, train_df$Class)
    cm_test <- confusionMatrix(pred_test, test_df$Class)
    metrics$accuracy_train <- c(metrics$accuracy_train, cm_train$overall["Accuracy"])
    metrics$accuracy_test <- c(metrics$accuracy_test, cm_test$overall["Accuracy"])
    metrics$sensitivity_train_list[[i]] <- cm_train$byClass[, "Sensitivity"]
    metrics$sensitivity_test_list[[i]] <- cm_test$byClass[, "Sensitivity"]
    metrics$specificity_train_list[[i]] <- cm_train$byClass[, "Specificity"]
    metrics$specificity_test_list[[i]] <- cm_test$byClass[, "Specificity"]
    metrics$ppv_train_list[[i]] <- cm_train$byClass[, "Pos Pred Value"]
    metrics$ppv_test_list[[i]] <- cm_test$byClass[, "Pos Pred Value"]
    metrics$npv_train_list[[i]] <- cm_train$byClass[, "Neg Pred Value"]
    metrics$npv_test_list[[i]] <- cm_test$byClass[, "Neg Pred Value"]
    
    cat("Iteration:", i, "\n")
    
    # Micro-averaged ROC (flattened labels and probs)
    true_train_bin <- model.matrix(~ Class - 1, data = train_df)
    true_test_bin <- model.matrix(~ Class - 1, data = test_df)
    roc_train <- roc(c(true_train_bin), c(prob_train), quiet = TRUE)
    roc_test <- roc(c(true_test_bin), c(prob_test), quiet = TRUE)
    auc_train <- auc(roc_train)
    auc_test <- auc(roc_test)
    metrics$auc_train_values <- c(metrics$auc_train_values, auc_train)
    metrics$auc_test_values <- c(metrics$auc_test_values, auc_test)
    
    # Store ROC points
    metrics$roc_train_list[[i]] <- data.frame(
      specificity = rev(1 - roc_train$specificities),
      sensitivity = rev(roc_train$sensitivities)
    )
    metrics$roc_test_list[[i]] <- data.frame(
      specificity = rev(1 - roc_test$specificities),
      sensitivity = rev(roc_test$sensitivities)
    )
  }
  return(metrics)
}
