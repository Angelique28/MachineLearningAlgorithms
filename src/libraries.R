#' Load Required Libraries for statistical modeling, machine learning, and data visualization
#'
#'
#' @details This function loads the following packages:
#' - **glmnet**: For regularized regression models (LASSO, Ridge).
#' - **caret**: For model training and evaluation workflows.
#' - **pROC**: For ROC curve analysis and AUC calculations.
#' - **ggplot2**: For creating high-quality graphics.
#' - **ggsignif**: For adding significance brackets to ggplot2 plots.
#' - **extrafont**: For font management in plots.
#' - **rpart**: For decision tree modeling.
#' - **dplyr**: For data manipulation.
#' - **nnet**: For multinomial logistic regression.
#' - **Matrix**: For efficient matrix operations.
#'
#' @return Invisibly returns `NULL`. Libraries are loaded into the global environment.
libraries <- function() {
  library(glmnet)
  library(caret)
  library(pROC)  
  library(ggplot2) 
  library(ggsignif)
  library(extrafont)
  library(rpart)
  library(dplyr)
  library(nnet)
  library(Matrix)
}