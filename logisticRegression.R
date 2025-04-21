library(dplyr)
library(caret) 
library(glmnet)
library(pROC)    
library(ggplot2) 
library(ggsignif)
library(extrafont)

# Dataset MM PB 50% filtering across all groups
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\NvsMGUS,ID,REL,REM.csv") 
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\NvsID,REL.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\N,MGUSvsID,REL.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\N,MGUS,REMvsID,REL.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\NvsID.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\N,MGUSvsID.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\NvsREL.csv")
dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\N,REMvsREL.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\NvsMGUS.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\IDvsMGUS.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\ID,RELvsMGUS.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\protein_miRNA_combined Markers\\protein_miRNA_combined\\General_MM_combined.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\protein_miRNA_combined Markers\\protein_miRNA_combined\\active_disease_combined.csv")

dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\AsymptomaticvsSymptomaticvsREM.csv")
dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\MultinomialGeneral_NvsMGUSvsIDvsREL.csv")

# Dataset MM PB 50% filtering per subgroup
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\50%_persubgroup\\NvsMGUS,ID,REL,REM.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\50%_persubgroup\\N,MGUS,REMvsID,REL.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\50%_persubgroup\\N,MGUSvsID.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\50%_persubgroup\\N,REMvsREL.csv")

# Dataset MM PB 50% filtering one-to-many
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\50%_one-to-many\\Cleaned\\NvsMGUS,ID,REL,REM_cleaned.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\50%_one-to-many\\Cleaned\\N,MGUS,REMvsID,REL_cleaned.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\50%_one-to-many\\Cleaned\\N,MGUSvsID_cleaned.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\50%_one-to-many\\Cleaned\\N,REMvsREL_cleaned.csv")

# Dataset MM BM
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers MMBM\\GEN_MMBM_NvsMGUS,AD,REM_50%.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers MMBM\\AD_MMBM_NvsAD.csv")
dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers MMBM\\AD_MMBM_N,MGUSvsAD_50%.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers MMBM\\AD_MMBM_N,MGUS,REMvsAD_50%.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers MMBM\\MGUS_MMBM_NvsMGUS.csv")


dataset$Class <- as.factor(dataset$Class)  
x_dataset <- as.matrix(dataset[, 3:ncol(dataset)]) 
y_dataset <- factor(dataset$Class, levels = c("N", "MM"))

# Plot Coefficients
set.seed(122)
y_dataset <- ifelse(dataset$Class == "MM", 1, 0)
fit = glmnet(x_dataset, y_dataset)
plot(fit, label=TRUE)
colnames(x_dataset)[32] # Change index accordingly

# Select predictors using L1 regularisation: binomial
set.seed(122)
selected_predictor_model <- cv.glmnet(x_dataset, y_dataset, family = "binomial", alpha = 1, type.measure = "class")
best_lambda <- selected_predictor_model$lambda.min
print(best_lambda)
coef_values <- coef(selected_predictor_model, s = best_lambda)  # sparse matrix
coef_values <- as.matrix(coef_values)  # Convert sparse matrix to a regular matrix
selected_predictors <- rownames(coef_values)[coef_values[, 1] != 0]  # Get predictors with non-zero coefficients
selected_predictors <- selected_predictors[selected_predictors != "(Intercept)"]
print("Selected predictors from glmnet model:")
print(selected_predictors)


# Manually selected predictors
selected_predictors <- c("CD226") 

set.seed(123) 
n_iterations <- 100

# Lists to store results
roc_train_list <- list()
roc_test_list <- list()
auc_train_values <- c()
auc_test_values <- c()
confusion_matrix_list <- list()

for (i in 1:n_iterations) {
  # Stratified train-test split (70% train, 30% test)
  trainIndex <- createDataPartition(dataset$Class, p = 0.7, list = FALSE)
  trainData <- dataset[trainIndex, ]
  testData <- dataset[-trainIndex, ]
  
  # Use selected predictors
  train_df <- trainData[, c("Class", selected_predictors)]
  train_df$Class <- factor(train_df$Class, levels = c("N", "MM")) # Ensure correct order of levels
  test_df <- testData[, c("Class", selected_predictors)]
  test_df$Class <- factor(test_df$Class, levels = c("N", "MM"))
  
  # Train logistic regression model
  log_reg_model <- glm(Class ~ ., data = train_df, family = binomial(), control = glm.control(maxit = 100))
  
  # Compute predicted probabilities
  train_df$prob <- predict(log_reg_model, newdata = train_df, type = "response")
  test_df$prob <- predict(log_reg_model, newdata = test_df, type = "response")
  
  # Compute ROC curves
  roc_train <- roc(train_df$Class, train_df$prob, levels = c("N", "MM"), plot = FALSE)
  roc_test <- roc(test_df$Class, test_df$prob, levels = c("N", "MM"), plot = FALSE)
  
  # Store AUC values
  auc_train_values <- c(auc_train_values, auc(roc_train))
  auc_test_values <- c(auc_test_values, auc(roc_test))
  
  # Standardise the number of points in each ROC curve
  fixed_fpr <- seq(0, 1, length.out = 100)  # Define fixed FPR values
  
  # linear interpolation to compute TPR values at the predefined fixed_fpr points
  interp_train_tpr <- approx(1 - roc_train$specificities, roc_train$sensitivities, xout = fixed_fpr, ties = mean)$y
  interp_test_tpr <- approx(1 - roc_test$specificities, roc_test$sensitivities, xout = fixed_fpr, ties = mean)$y

  # Store results in separate lists
  roc_train_list[[i]] <- interp_train_tpr
  roc_test_list[[i]] <- interp_test_tpr
  
  # Convert probabilities to class labels using best threshold
  train_df$predicted_class <- ifelse(train_df$prob > 0.5, "MM", "N")
  test_df$predicted_class <- ifelse(test_df$prob > 0.5, "MM", "N")

  # Convert to factors with correct levels
  train_df$predicted_class <- factor(train_df$predicted_class, levels = c("N", "MM"))
  test_df$predicted_class <- factor(test_df$predicted_class, levels = c("N", "MM"))

  # Compute confusion matrix
  cm_train <- confusionMatrix(as.factor(train_df$predicted_class), as.factor(train_df$Class), positive = "MM")
  cm_test <- confusionMatrix(as.factor(test_df$predicted_class), as.factor(test_df$Class), positive = "MM")
  confusion_matrix_list[[i]] <- list(train = cm_train, test = cm_test)
}

# Compute mean and confidence intervals for TPR at each FPR for both sets
mean_tpr_train <- apply(do.call(rbind, roc_train_list), 2, mean)
mean_tpr_test <- apply(do.call(rbind, roc_test_list), 2, mean)

ci_train <- apply(do.call(rbind, roc_train_list), 2, function(x) quantile(x, probs = c(0.025, 0.975)))
ci_test <- apply(do.call(rbind, roc_test_list), 2, function(x) quantile(x, probs = c(0.025, 0.975)))

# Compute mean AUC and 95% CI
mean_auc_train <- mean(auc_train_values)
mean_auc_test <- mean(auc_test_values)

ci_auc_train <- quantile(auc_train_values, probs = c(0.025, 0.975))
ci_auc_test <- quantile(auc_test_values, probs = c(0.025, 0.975))

# Convert to data frames for ggplot
roc_train_df <- data.frame(
  fpr = fixed_fpr,
  tpr = mean_tpr_train,
  lower = ci_train[1, ],
  upper = ci_train[2, ],
  set = "Train"
)

roc_test_df <- data.frame(
  fpr = fixed_fpr,
  tpr = mean_tpr_test,
  lower = ci_test[1, ],
  upper = ci_test[2, ],
  set = "Test"
)

roc_combined_df <- rbind(roc_train_df, roc_test_df)

# Plot ROC curves for both Train and Test sets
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
  annotate("text", x = 0.41, y = 0.17, label = paste0("Active symptomatic MM BM Train AUC: ", round(mean_auc_train, 2)), size = 4, hjust = 0) + 
  annotate("text", x = 0.41, y = 0.06, label = paste0("Active symptomatic MM BM Test AUC: ", round(mean_auc_test, 2)), size = 4, hjust = 0) +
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
ggsave("ROC.png", plot = last_plot(), dpi = 300, height = 2.8, width = 6.5, units = "in")


# Mean of performance metrics
accuracy_train <- c()
sensitivity_train <- c()
specificity_train <- c()
ppv_train <- c()
npv_train <- c()

accuracy_test <- c()
sensitivity_test <- c()
specificity_test <- c()
ppv_test <- c()
npv_test <- c()

for (i in 1:length(confusion_matrix_list)) {
  cm_train <- confusion_matrix_list[[i]]$train
  cm_test <- confusion_matrix_list[[i]]$test
  
  # Store training metrics
  accuracy_train <- c(accuracy_train, cm_train$overall["Accuracy"])
  sensitivity_train <- c(sensitivity_train, cm_train$byClass["Sensitivity"])
  specificity_train <- c(specificity_train, cm_train$byClass["Specificity"])
  ppv_train <- c(ppv_train, cm_train$byClass["Pos Pred Value"])
  npv_train <- c(npv_train, cm_train$byClass["Neg Pred Value"])
  
  # Store testing metrics
  accuracy_test <- c(accuracy_test, cm_test$overall["Accuracy"])
  sensitivity_test <- c(sensitivity_test, cm_test$byClass["Sensitivity"])
  specificity_test <- c(specificity_test, cm_test$byClass["Specificity"])
  ppv_test <- c(ppv_test, cm_test$byClass["Pos Pred Value"])
  npv_test <- c(npv_test, cm_test$byClass["Neg Pred Value"])
}

# Compute means and confidence intervals
metrics_summary <- data.frame(
  Metric = c("Accuracy", "Sensitivity", "Specificity", "PPV", "NPV"),
  Mean_Train = c(mean(accuracy_train, na.rm = TRUE), mean(sensitivity_train, na.rm = TRUE), mean(specificity_train, na.rm = TRUE), mean(ppv_train, na.rm = TRUE), mean(npv_train, na.rm = TRUE)),
  Mean_Test = c(mean(accuracy_test, na.rm = TRUE), mean(sensitivity_test, na.rm = TRUE), mean(specificity_test, na.rm = TRUE), mean(ppv_test, na.rm = TRUE), mean(npv_test, na.rm = TRUE))
)

print(metrics_summary)
cat("The mean_auc_train is:\n", mean_auc_train, "with a 95% CI of", ci_auc_train, "\n The mean_auc_test is :\n", mean_auc_test, "with a 95% CI of", ci_auc_test)








# Box plot and threshold  based on Youden Index for individual proteins (All dataset included, not separated into training and test sets)
compute_youden_threshold <- function(predictor, dataset) {
  log_reg_model <- glm(Class ~ ., data = dataset[, c("Class", predictor)], family = binomial())
  
  # Predict probabilities
  dataset$prob <- predict(log_reg_model, newdata = dataset, type = "response")
  
  # Compute ROC
  roc_obj <- roc(dataset$Class, dataset$prob, levels = c("N", "MM"), plot = FALSE)
  
  # Best threshold using Youden's Index
  youden_index <- roc_obj$sensitivities + roc_obj$specificities - 1
  best_idx <- which.max(youden_index)
  best_threshold_prob <- roc_obj$thresholds[best_idx]
  
  # Extract model coefficients
  beta_0 <- coef(log_reg_model)[1]  # Intercept
  beta_1 <- coef(log_reg_model)[2]  # Slope for predictor
  
  # Convert probability threshold to LFQ value
  best_threshold_LFQ <- (log(best_threshold_prob / (1 - best_threshold_prob)) - beta_0) / beta_1
  
  return(list(threshold_LFQ = best_threshold_LFQ, 
              threshold_prob = best_threshold_prob))
}

# Compute LFQ thresholds for each predictor
threshold_1 <- compute_youden_threshold("ALAD", dataset)
threshold_2 <- compute_youden_threshold("CD226", dataset)

cat("ALAD - Threshold (LFQ):", threshold_1$threshold_LFQ, "\n")
cat("CD226 - Threshold (LFQ):", threshold_2$threshold_LFQ, "\n")

# t-test, return p-value and fold-change
compute_ttest_pvalue_and_fold_change <- function(predictor, dataset) {
  # Perform t-test
  t_test_result <- t.test(dataset[[predictor]] ~ dataset$Class)
  p_value <- t_test_result$p.value
  
  # Compute fold change (mean of "MM" / mean of "Normal")
  mean_N <- mean(dataset[[predictor]][dataset$Class == "N"], na.rm = TRUE)
  mean_MM <- mean(dataset[[predictor]][dataset$Class == "MM"], na.rm = TRUE)
  fold_change <- log2(mean_MM / mean_N)
  
  # Return both p-value and fold change as a list
  return(list(p_value = p_value, fold_change = fold_change))
}

# Get p-values for all selected predictors
results <- lapply(selected_predictors, compute_ttest_pvalue_and_fold_change, dataset = dataset)
p_values <- sapply(results, function(x) x$p_value)
fold_changes <- sapply(results, function(x) x$fold_change)
stat_results <- data.frame(
  Predictor = selected_predictors,
  P_value = p_values,
  Fold_Change = fold_changes
)
print(stat_results)

# Define custom labels for x-axis
# custom_labels <- c("N" = "N", "MM" = "MGUS,ID,REL,REM") # General MM
# custom_labels <- c("N" = "N,MGUS,REM", "MM" = "ID,REL") # Active Disease
custom_labels <- c("N" = "N,MGUS", "MM" = "AD") # Active Symptomatic MM
# custom_labels <- c("N" = "N,MGUS", "MM" = "ID") # Initial Diagnosis
# custom_labels <- c("N" = "N,REM", "MM" = "REL") # Relapse
custom_labels <- c("N" = "N", "MM" = "MGUS") # MGUS

# Plots
plot_boxplot <- function(predictor, threshold_LFQ) {
  ggplot(dataset, aes(x = Class, y = .data[[predictor]], fill = Class)) +
    geom_boxplot(alpha = 0.6, width = 0.5, outlier.shape = NA, linewidth = 0.7) +
    geom_jitter(width = 0.15, aes(color = Class), size = 2, alpha = 0.6) +
    geom_signif(comparisons = list(c("N", "MM")), 
                map_signif_level = TRUE,
                test = "t.test") +
    scale_fill_manual(values = c("N" = "#377EB8", "MM" = "#E41A1C")) +  
    scale_color_manual(values = c("N" = "black", "MM" = "darkred")) +
    geom_hline(yintercept = threshold_LFQ, linetype = "dashed", color = "black", linewidth = 1.2) + # Threshold reference line
    labs(title = NULL,  
         y = paste(predictor, "LFQ Intensity"),  
         x = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.1, 0.1))) +
    scale_x_discrete(labels = custom_labels) + # Override x-axis labels with custom_labels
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
}

# Generate boxplots with corrected LFQ thresholds
plot_boxplot("ALAD", threshold_1$threshold_LFQ)
ggsave("boxplot_with_significance.png", plot = last_plot(), dpi = 300, height = 2.8, width = 3, units = "in")
plot_boxplot("CD226", threshold_2$threshold_LFQ)
ggsave("boxplot_with_significance.png", plot = last_plot(), dpi = 300, height = 2.8, width = 3, units = "in")




# Single threshold for combination of proteins based on Youden index
compute_youden_threshold_combined <- function(dataset) {
  log_reg_model <- glm(Class ~ ALAD + CD226, data = dataset, family = binomial(), control = glm.control(maxit = 100))
  dataset$prob <- predict(log_reg_model, newdata = dataset, type = "response")
  
  # Compute ROC curve
  roc_obj <- roc(dataset$Class, dataset$prob, levels = c("N", "MM"), plot = FALSE)
  
  # Best threshold using Youden's Index
  youden_index <- roc_obj$sensitivities + roc_obj$specificities - 1
  best_idx <- which.max(youden_index)
  best_threshold_prob <- roc_obj$thresholds[best_idx]
  
  # Extract model coefficients
  beta_0 <- coef(log_reg_model)[1]  # Intercept
  beta_1 <- coef(log_reg_model)["CD226"]  
  beta_2 <- coef(log_reg_model)["CD226"]  
  
  # Convert probability threshold to logit scale
  best_threshold_LFQ <- (log(best_threshold_prob / (1 - best_threshold_prob)) - beta_0) / (beta_1 + beta_2)  
  
  return(list(threshold_LFQ = best_threshold_LFQ, 
              threshold_prob = best_threshold_prob))
}


combined_threshold <- compute_youden_threshold_combined(dataset)

cat("Combined Model - Threshold (LFQ):", combined_threshold$threshold_LFQ, "\n")
cat("Combined Model - Threshold (Probability):", combined_threshold$threshold_prob, "\n")







# Compute equation for logistic regression models
predict_probability <- function(proteinX, proteinY, model, threshold) { #  proteinY, 
  beta_0 <- coef(model)[1]  # Intercept
  beta_1 <- coef(model)["CD226"]  
  beta_2 <- coef(model)["CD226"]  
  
  # Compute logit (linear predictor)
  logit_P <- beta_0 + beta_1 * proteinX + beta_2 * proteinY
  
  # Convert logit to probability
  P <- 1 / (1 + exp(-logit_P))
  
  # Classify based on threshold
  predicted_class <- ifelse(P >= threshold, "MM", "N")
  
  # Construct the equation 
  equation <- paste0("logit(P) = ", round(beta_0, 4), 
                     " + ", round(beta_1, 6), " * proteinX",
                     " + ", round(beta_2, 6), " * proteinY")
  
  # Return probability, classification, and equation
  return(list(
    probability = P, 
    predicted_class = predicted_class,
    equation = equation
  ))
}

# Example use case:
proteinX_value <- 19359 # Replace with actual value
proteinY_value <- 49728  # Replace with actual value

result <- predict_probability(proteinX_value, proteinY_value, log_reg_model, combined_threshold$threshold_prob)
print(paste("Logistic Regression Equation:", result$equation))
print(paste("Predicted Probability:", result$probability))
print(paste("Predicted Class:", result$predicted_class))

# RESULT FOR RELPASE MODEL
result <- predict_probability(proteinX_value, log_reg_model, combined_threshold$threshold_prob)
print(paste("Logistic Regression Equation:", result$equation))
print(paste("Predicted Probability:", result$probability))
print(paste("Predicted Class:", result$predicted_class))
  
