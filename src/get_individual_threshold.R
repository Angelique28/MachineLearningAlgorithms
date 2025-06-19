#' Determine Optimal LFQ Threshold for a Single Predictor
#'
#' Fits a univariate logistic regression model using a selected predictor, computes the ROC curve,
#' identifies the optimal probability threshold using the Youden Index, and converts it to a threshold 
#' on the original LFQ (label-free quantification) scale.
#'
#' @param dataset A data frame containing the outcome variable `Class` (with levels `"N"` and `"MM"`)
#' and the specified predictor.
#' @param predictor A character string naming the predictor variable to use in the logistic regression model.
#'
#' @return A named list containing:
#' \describe{
#'   \item{threshold_LFQ}{Numeric. The optimal threshold on the predictor (LFQ) scale.}
#'   \item{threshold_prob}{Numeric. The corresponding optimal probability threshold.}
#'   \item{predictor}{Character. The name of the predictor used.}
#' }
#'
#' @details 
#' - A logistic regression model is fit using the specified predictor.
#' - The ROC curve is computed and the threshold with the highest Youden Index is selected.
#' - The probability threshold is then back-transformed to the LFQ scale using the model coefficients.
get_individual_threshold <- function(dataset, predictor){
  
  # Fit logistic regression
  log_reg_model <- glm(Class ~ ., data = dataset[, c("Class", predictor)], family = binomial())
  
  # Predict probabilities
  dataset$prob <- predict(log_reg_model, newdata = dataset, type = "response")
  
  # Compute ROC
  roc_obj <- roc(dataset$Class, dataset$prob, levels = c("N", "MM"), plot = FALSE)
  
  # Youden Index
  youden_index <- roc_obj$sensitivities + roc_obj$specificities - 1
  best_idx <- which.max(youden_index)
  best_threshold_prob <- roc_obj$thresholds[best_idx]
  
  # Extract coefficients
  beta_0 <- coef(log_reg_model)[1]
  beta_1 <- coef(log_reg_model)[2]
  
  # Convert prob threshold to LFQ threshold
  best_threshold_LFQ <- (log(best_threshold_prob / (1 - best_threshold_prob)) - beta_0) / beta_1
  
  return(list(
    threshold_LFQ = best_threshold_LFQ,
    threshold_prob = best_threshold_prob,
    predictor = predictor
  ))
}