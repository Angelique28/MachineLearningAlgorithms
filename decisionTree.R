library(caret)
library(glmnet)   
library(rpart)    
library(rpart.plot)  
library(pROC)   

# Dataset MM PB 50% filtering across all groups
dataset <- read.csv("****insert file path accordingly****")  
dataset$Class <- as.factor(dataset$Class)

# Monte Carlo Cross Validation with 100 iterations
set.seed(123)
n_iterations <- 100 

# Lists to store results
roc_train_list <- list()
roc_test_list <- list()
auc_train_values <- c()
auc_test_values <- c()
accuracy_values <- c()
sensitivity_values <- c()
specificity_values <- c()
ppv_values <- c()
npv_values <- c()

for (i in 1:n_iterations) {
  trainIndex <- createDataPartition(dataset$Class, p = 0.7, list = FALSE)
  trainData <- dataset[trainIndex, ]
  testData <- dataset[-trainIndex, ]
  
  # Use manually selected predictors
  selected_predictors <- c("ALAD", "S100A7")  
  train_selected <- trainData[, c(selected_predictors, "Class")]
  test_selected <- testData[, c(selected_predictors, "Class")]
  
  # Train Decision Tree model
  tree_model <- rpart(Class ~ ., data = train_selected, method = "class", control = rpart.control(minsplit = 5, minbucket = 3, cp = 0.001))
  
  # Get predicted probabilities
  train_selected$prob <- predict(tree_model, newdata = train_selected, type = "prob")[, 2]  
  test_selected$prob <- predict(tree_model, newdata = test_selected, type = "prob")[, 2]
  predicted_classes <- predict(tree_model, newdata = test_selected, type = "class")
  
  # Compute confusion matrix
  cm <- confusionMatrix(predicted_classes, test_selected$Class, positive = "MM")
  
  # Store metrics
  accuracy_values <- c(accuracy_values, cm$overall["Accuracy"])
  sensitivity_values <- c(sensitivity_values, cm$byClass["Sensitivity"])
  specificity_values <- c(specificity_values, cm$byClass["Specificity"])
  ppv_values <- c(ppv_values, cm$byClass["Pos Pred Value"])
  npv_values <- c(npv_values, cm$byClass["Neg Pred Value"])
  
  # Compute ROC curves
  roc_train <- roc(train_selected$Class, train_selected$prob, levels = c("N", "MM"), plot = FALSE)
  roc_test <- roc(test_selected$Class, test_selected$prob, levels = c("N", "MM"), plot = FALSE)
  
  # Store AUC values
  auc_train_values <- c(auc_train_values, auc(roc_train))
  auc_test_values <- c(auc_test_values, auc(roc_test))
  
  # Standardise number of points in each ROC curve
  fixed_fpr <- seq(0, 1, length.out = 100)  
  
  # Use 1 - specificity for correct FPR
  interp_train_tpr <- approx(1 - roc_train$specificities, roc_train$sensitivities, xout = fixed_fpr, ties = mean)$y
  interp_test_tpr <- approx(1 - roc_test$specificities, roc_test$sensitivities, xout = fixed_fpr, ties = mean)$y
  
  roc_train_list[[i]] <- interp_train_tpr
  roc_test_list[[i]] <- interp_test_tpr
}

# Compute mean and and 95% confidence interval for ROC curve
mean_tpr_train <- apply(do.call(rbind, roc_train_list), 2, mean)
mean_tpr_test <- apply(do.call(rbind, roc_test_list), 2, mean)
ci_train <- apply(do.call(rbind, roc_train_list), 2, function(x) quantile(x, probs = c(0.025, 0.975)))
ci_test <- apply(do.call(rbind, roc_test_list), 2, function(x) quantile(x, probs = c(0.025, 0.975)))

# Compute mean AUC and 95% CI
mean_auc_train <- mean(auc_train_values)
mean_auc_test <- mean(auc_test_values)
ci_auc_train <- quantile(auc_train_values, probs = c(0.025, 0.975))
ci_auc_test <- quantile(auc_test_values, probs = c(0.025, 0.975))

# Plot ROC Curves
roc_train_df <- data.frame(fpr = fixed_fpr, tpr = mean_tpr_train, lower = ci_train[1, ], upper = ci_train[2, ], set = "Train")
roc_test_df <- data.frame(fpr = fixed_fpr, tpr = mean_tpr_test, lower = ci_test[1, ], upper = ci_test[2, ], set = "Test")
roc_combined_df <- rbind(roc_train_df, roc_test_df)

loadfonts(device = "win")
ggplot() +
  geom_line(data = roc_train_df, aes(x = fpr, y = tpr, color = "Train"), linewidth = 1) +  
  geom_ribbon(data = roc_train_df, aes(x = fpr, ymin = lower, ymax = upper, fill = "Train"), alpha = 0.2) +
  
  geom_line(data = roc_test_df, aes(x = fpr, y = tpr, color = "Test"), linewidth = 1) +  
  geom_ribbon(data = roc_test_df, aes(x = fpr, ymin = lower, ymax = upper, fill = "Test"), alpha = 0.2) +
  labs(x = "False Positive Rate (1 - Specificity)", y = "True Positive Rate (Sensitivity)") +
  
  scale_color_manual(values = c("Train" = "blue", "Test" = "red")) +
  scale_fill_manual(values = c("Train" = "blue", "Test" = "red")) +
  geom_segment(aes(x = 0.3, y = 0.17, xend = 0.4, yend = 0.17), color = "blue", linewidth = 1) +  # Train line adjusted next to text
  geom_segment(aes(x = 0.3, y = 0.06, xend = 0.4, yend = 0.06), color = "red", linewidth = 1) +   # Test line adjusted next to text
  annotate("text", x = 0.41, y = 0.17, label = paste0("General asymptomatic and symptomatic MM PB Train AUC: ", round(mean_auc_train, 2)), size = 4, hjust = 0) + 
  annotate("text", x = 0.41, y = 0.06, label = paste0("General asymptomatic and symptomatic MM PB Test AUC: ", round(mean_auc_test, 2)), size = 4, hjust = 0) +
  geom_abline(linetype = "dashed") +
  expand_limits(y = c(0, 1)) +
  theme_classic(base_size = 14) + 
  theme(
    axis.line = element_line(linewidth = 1, color = "black"),  
    panel.border = element_blank(), 
    panel.grid = element_blank(),  
    legend.position = "none",
    axis.ticks.length = unit(0.2, "cm"),  
    axis.text = element_text(size = 11, color = "black"),  
    axis.title = element_text(size = 12),
    text = element_text(family = "Arial")
  )
ggsave("ROC.png", plot = last_plot(), dpi = 300, height = 2.8, width = 5, units = "in")

# Compute mean and standard deviation of metrics
mean_accuracy <- mean(accuracy_values, na.rm = TRUE)
mean_sensitivity <- mean(sensitivity_values, na.rm = TRUE)
mean_specificity <- mean(specificity_values, na.rm = TRUE)
mean_ppv <- mean(ppv_values, na.rm = TRUE)
mean_npv <- mean(npv_values, na.rm = TRUE)

# Print mean confusion matrix results
cat("\nMean Confusion Matrix Metrics over 100 Iterations:\n")
cat("--------------------------------------------------\n")
cat("Mean Accuracy:", round(mean_accuracy, 3), "\n")
cat("Mean Sensitivity (Recall):", round(mean_sensitivity, 3), "\n")
cat("Mean Specificity:", round(mean_specificity, 3), "\n")
cat("Mean PPV (Precision):", round(mean_ppv, 3), "\n")
cat("Mean NPV:", round(mean_npv, 3), "\n")




