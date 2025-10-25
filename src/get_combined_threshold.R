#' Compute Combined LFQ Threshold from Two Predictors Using Logistic Regression
#'
#' Fits a logistic regression model using two predictors to classify samples, and computes
#' an optimal threshold based on Youden’s Index from the ROC curve. The probability threshold
#' is then converted into an approximate combined LFQ threshold.
#'
#' @param dataset A data frame containing at least the columns `Class`, `predictor_1`, and `predictor_2`.
#'                The `Class` column should be a binary factor with levels `"N"` (negative) and `"MM"` (positive).
#' @param predictor_1 A character string specifying the name of the first predictor variable.
#' @param predictor_2 A character string specifying the name of the second predictor variable.
#'
#' @return A list containing:
#' \describe{
#'   \item{threshold_LFQ}{Numeric. Estimated combined LFQ threshold on the logit scale.}
#'   \item{threshold_prob}{Numeric. Optimal predicted probability threshold from ROC analysis.}
#'   \item{beta_0}{Intercept coefficient from the logistic regression model.}
#'   \item{beta_1}{Coefficient for `predictor_1`.}
#'   \item{beta_2}{Coefficient for `predictor_2`.}
#' }
#'
#' @details
#' The function:
#' \itemize{
#'   \item Fits a logistic regression model using the two predictors.
#'   \item Predicts probabilities for each observation.
#'   \item Computes the ROC curve and finds the best threshold using Youden’s Index.
#'   \item Converts the probability threshold to an LFQ value based on the model's coefficients.
#' }
get_combined_threshold <- function(dataset, predictor_1, predictor_2){
  formula_str <- reformulate(c(predictor_1, predictor_2), response = "Class")
  log_reg_model <- glm(formula_str, data = dataset, family = binomial(), control = glm.control(maxit = 100))
  dataset$prob <- predict(log_reg_model, newdata = dataset, type = "response")
  
  # Compute ROC curve
  roc_obj <- roc(dataset$Class, dataset$prob, levels = c("N", "MM"), plot = FALSE)
  
  # Best threshold using Youden's Index
  youden_index <- roc_obj$sensitivities + roc_obj$specificities - 1
  best_idx <- which.max(youden_index)
  best_threshold_prob <- roc_obj$thresholds[best_idx]
  
  # Extract model coefficients
  beta_0 <- coef(log_reg_model)[1]  # Intercept
  beta_1 <- coef(log_reg_model)[predictor_1]  
  beta_2 <- coef(log_reg_model)[predictor_2]  
  
  # Convert probability threshold to logit scale
  best_threshold_LFQ <- (log(best_threshold_prob / (1 - best_threshold_prob)) - beta_0) / (beta_1 + beta_2)  
  
  return(list(threshold_LFQ = best_threshold_LFQ, 
              threshold_prob = best_threshold_prob,
              beta_0 = beta_0,
              beta_1 = beta_1,
              beta_2 = beta_2))
}
