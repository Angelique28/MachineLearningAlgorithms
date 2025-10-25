#' Perform L1-regularized feature selection using glmnet
#'
#' @param dataset A data frame containing features and a 'Class' column.
#' @param class_levels A character vector of class levels, default is c("N", "MM").
#' @param seed Random seed for reproducibility (default: 122).
#' @return A character vector of selected predictor names with non-zero coefficients.
feature_selection <- function(dataset, class_levels = c("N", "MM"), seed = 122) {
  # Extract feature matrix and class vector
  x_dataset <- as.matrix(dataset[, 3:ncol(dataset)])
  y_dataset <- factor(dataset$Class, levels = class_levels)
  
  # Run L1-regularisation
  set.seed(seed)
  selected_predictor_model <- cv.glmnet(x_dataset, y_dataset, family = "binomial", alpha = 1, type.measure = "class")
  best_lambda <- selected_predictor_model$lambda.min
  
  # Extract non-zero coefficients
  coef_values <- coef(selected_predictor_model, s = best_lambda)
  coef_values <- as.matrix(coef_values)
  selected_predictors <- rownames(coef_values)[coef_values[, 1] != 0]
  selected_predictors <- selected_predictors[selected_predictors != "(Intercept)"]
  
  message("Selected predictors from glmnet model:")
  print(selected_predictors)
  
  return(selected_predictors)
}
