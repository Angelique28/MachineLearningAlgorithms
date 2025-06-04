#' Compute Logistic Regression Probability and Classification from Coefficients and Predictors
#'
#' Computes the predicted probability and classification based on a logistic regression equation 
#' given model coefficients and values for two protein predictors. It also returns the 
#' formatted logistic regression equation.
#'
#' @param beta_0 Numeric. Intercept term from the logistic regression model.
#' @param beta_1 Numeric. Coefficient for the first predictor (`protein1`).
#' @param beta_2 Numeric. Coefficient for the second predictor (`protein2`).
#' @param protein1 Numeric. Expression or LFQ value for the first protein.
#' @param protein2 Numeric. Expression or LFQ value for the second protein.
#' @param threshold Numeric. Probability threshold for classification (e.g., 0.5).
#'
#' @return A list with the following elements:
#' \describe{
#'   \item{probability}{Numeric. Predicted probability of class `"MM"` based on the logistic regression model.}
#'   \item{predicted_class}{Character. Predicted class label: either `"MM"` or `"N"`, based on the threshold.}
#'   \item{equation}{Character. A string representation of the logistic regression equation.}
#' }
#'
#' @details
#' This function uses the standard logistic regression formula:
#' \deqn{logit(P) = \beta_0 + \beta_1 \cdot protein1 + \beta_2 \cdot protein2}
#' It then converts the linear predictor (`logit(P)`) to probability using the logistic function,
#' and applies a defined threshold (computed by the function get_combined_threshold to determine the predicted class.
get_log_reg_equation <- function(beta_0, beta_1, beta_2, protein1, protein2, threshold) {
  
  # Compute logit (linear predictor)
  logit_P <- beta_0 + beta_1 * protein1 + beta_2 * protein2
  
  # Convert logit to probability
  P <- 1 / (1 + exp(-logit_P))
  
  # Classify based on threshold
  predicted_class <- ifelse(P >= threshold, "MM", "N")
  
  # Construct the equation
  equation <- paste0("logit(P) = ", round(beta_0, 4),
                     " + ", round(beta_1, 6), " * protein1",
                     " + ", round(beta_2, 6), " * protein2")
  
  print(paste("Logistic Regression Equation:", equation))
  print(paste("Predicted Probability:", round(P, 4)))
  print(paste("Predicted Class:", predicted_class))
  
  # Return probability, classification, and equation
  return(list(
    probability = P,
    predicted_class = predicted_class,
    equation = equation
  ))
}


