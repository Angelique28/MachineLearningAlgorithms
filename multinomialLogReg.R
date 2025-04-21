library(nnet)
library(caret) 
library(pROC)  
library(Matrix)
library(ggplot2) 
library(ggsignif)
library(dplyr)
library(extrafont)

# 100 iterations of multinom


dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\MultinomialGeneral_NvsMGUSvsIDvsREL.csv")
dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\MultinomialGeneral_NvsMGUSvsID,REL,REM.csv")
dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers MMBM\\GENMultinomial_MMBM_NvsMGUSvsAD,REM_50%.csv")

# Make sure class is factor
dataset$Class <- factor(dataset$Class, levels = c("N", "Asymptomatic", "Symptomatic"))

# Select predictors
selected_predictors <- c("ALAD", "S100A7", "LGALS1", "APOC1", "KRT78", "CD226") # PB
selected_predictors <- c("C8G", "GLIPR2", "FGG", "ENO1") # BM

# Initialize storage
accuracy_vec <- c()
sensitivity_list <- list()
specificity_list <- list()
ppv_list <- list()
npv_list <- list()
roc_train_list <- list()
roc_test_list <- list()
auc_train_values <- c()
auc_test_values <- c()

set.seed(123)

for (i in 1:100) {
  # Data split
  trainIndex <- createDataPartition(dataset$Class, p = 0.7, list = FALSE)
  trainData <- dataset[trainIndex, ]
  testData <- dataset[-trainIndex, ]
  
  train_df <- trainData[, c("Class", selected_predictors)]
  test_df <- testData[, c("Class", selected_predictors)]
  
  # Train model
  model <- multinom(Class ~ ., data = train_df, maxit = 100, trace = FALSE)
  
  # Predictions
  pred_test <- predict(model, newdata = test_df, type = "class")
  prob_test <- predict(model, newdata = test_df, type = "probs")
  
  pred_train <- predict(model, newdata = train_df, type = "class")
  prob_train <- predict(model, newdata = train_df, type = "probs")
  
  # Confusion Matrix and Metrics
  cm <- confusionMatrix(pred_test, test_df$Class)
  accuracy_vec <- c(accuracy_vec, cm$overall["Accuracy"])
  sensitivity_list[[i]] <- cm$byClass[, "Sensitivity"]
  specificity_list[[i]] <- cm$byClass[, "Specificity"]
  ppv_list[[i]] <- cm$byClass[, "Pos Pred Value"]
  npv_list[[i]] <- cm$byClass[, "Neg Pred Value"]
  
  # Micro-averaged ROC (flattened labels and probs)
  true_train_bin <- model.matrix(~ Class - 1, data = train_df)
  true_test_bin <- model.matrix(~ Class - 1, data = test_df)
  
  roc_train <- roc(c(true_train_bin), c(prob_train), quiet = TRUE)
  roc_test <- roc(c(true_test_bin), c(prob_test), quiet = TRUE)
  
  auc_train <- auc(roc_train)
  auc_test <- auc(roc_test)
  
  auc_train_values <- c(auc_train_values, auc_train)
  auc_test_values <- c(auc_test_values, auc_test)
  
  # Store ROC points
  roc_train_list[[i]] <- data.frame(
    specificity = rev(1 - roc_train$specificities),
    sensitivity = rev(roc_train$sensitivities)
  )
  roc_test_list[[i]] <- data.frame(
    specificity = rev(1 - roc_test$specificities),
    sensitivity = rev(roc_test$sensitivities)
  )
}

# Averaging helper
average_metric <- function(metric_list) {
  do.call(rbind, metric_list) |> colMeans(na.rm = TRUE)
}

# Results
cat("Average Overall Accuracy over 100 iterations:", mean(accuracy_vec), "\n\n")
cat("Average Class-wise Metrics:\n")
print(data.frame(
  Sensitivity = average_metric(sensitivity_list),
  Specificity = average_metric(specificity_list),
  PPV = average_metric(ppv_list),
  NPV = average_metric(npv_list),
  row.names = levels(dataset$Class)
))
cat("\nMean AUC (Train):", mean(auc_train_values), "±", sd(auc_train_values), "\n")
cat("Mean AUC (Test):", mean(auc_test_values), "±", sd(auc_test_values), "\n")

# Combine and average ROC curves
combine_roc_curves <- function(roc_list) {
  all_rocs <- bind_rows(lapply(seq_along(roc_list), function(i) {
    df <- roc_list[[i]]
    df$iter <- i
    return(df)
  }))
  all_rocs %>%
    group_by(specificity) %>%
    summarise(
      mean_sens = mean(sensitivity, na.rm = TRUE),
      lower_ci = quantile(sensitivity, 0.025, na.rm = TRUE),
      upper_ci = quantile(sensitivity, 0.975, na.rm = TRUE),
      .groups = 'drop'
    )
}

avg_roc_train <- combine_roc_curves(roc_train_list)
avg_roc_test <- combine_roc_curves(roc_test_list)

# Plot average ROC with 95% CI
loadfonts(device = "win")
ggplot() +
  geom_ribbon(data = avg_roc_train, aes(x = specificity, ymin = lower_ci, ymax = upper_ci), fill = "blue", alpha = 0.2) +
  geom_line(data = avg_roc_train, aes(x = specificity, y = mean_sens), color = "blue", linewidth = 1) +
  geom_ribbon(data = avg_roc_test, aes(x = specificity, ymin = lower_ci, ymax = upper_ci), fill = "red", alpha = 0.2) +
  geom_line(data = avg_roc_test, aes(x = specificity, y = mean_sens), color = "red", linewidth = 1) +
  labs(x = "False Positive Rate (1 - Specificity)", y = "True Positive Rate (Sensitivity)") +
  geom_segment(aes(x = 0.09, y = 0.17, xend = 0.19, yend = 0.17), color = "blue", linewidth = 1) +  # Train line adjusted next to text
  geom_segment(aes(x = 0.09, y = 0.06, xend = 0.19, yend = 0.06), color = "red", linewidth = 1) +   # Test line adjusted next to text
  annotate("text", x = 0.20, y = 0.17, label = paste0("General symptomatic & asymptomatic MM BM Train AUC: ", round(mean(auc_train_values), 2)), size = 4, hjust = 0) + 
  annotate("text", x = 0.20, y = 0.06, label = paste0("General symptomatic & asymptomatic MM BM Test AUC: ", round(mean(auc_test_values), 2)), size = 4, hjust = 0) +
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

ggsave("ROC.png", plot = last_plot(), dpi = 300, height = 2.8, width = 6.6, units = "in")

# Predict New Patient (Example Values)
new_patient <- data.frame(
  ALAD = 32000,# Replace with actual values
  S100A7 = 3000,
  APOC1 = 100000,  # Replace with actual values
  KRT78 = 30000,
  LGALS1 = 6.8,   # Replace with actual values
  CD226 = 59000   # Replace with actual values
)

# Get predicted probabilities
patient_probs <- predict(model, newdata = new_patient, type = "probs")
print("Predicted Probabilities:")
print(round(patient_probs, 3))  # Rounded to 3 decimal places

# Get final classification
patient_class <- predict(model, newdata = new_patient, type = "class")
cat("\nPredicted Class:", as.character(patient_class), "\n")


# # example code for predicting results
# # Load required packages
# library(nnet)  
# library(caret) 
# 
# # 1. Data Preparation 
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\MultinomialGeneral_NvsMGUSvsIDvsREL.csv")
# dataset <- read.csv("C:\\Users\\angel\\Documents\\UCD\\MM EV\\AC_project\\ROC\\Protein Markers\\All_proteins_filtered\\50%_cutoff\\MultinomialGeneral_NvsMGUSvsID,REL,REM.csv")
# 
# 
# # For multiple levels comparison
# dataset$Class <- as.factor(dataset$Class)
# x_dataset <- as.matrix(dataset[, 3:ncol(dataset)])
# y_dataset <- factor(dataset$Class, levels = c("N", "Asymptomatic", "Symptomatic"))
# 
# selected_predictors <- c("ALAD", "S100A7", "LGALS1", "APOC1", "KRT78", "CD226") 
# set.seed(123)
# trainIndex <- createDataPartition(dataset$Class, p = 0.7, list = FALSE)
# trainData <- dataset[trainIndex, ]
# testData <- dataset[-trainIndex, ]
# 
# # Train multinomial logistic regression model with selected predictors
# train_df <- trainData[, c("Class", selected_predictors)]  # Selected predictors
# test_df <- testData[, c("Class", selected_predictors)]
# 
# multinom_model <- multinom(Class ~ ., data = train_df, maxit = 100, trace = FALSE)
# 
# 
# # 4. Model Summary
# summary(multinom_model)
# 
# # 5. Predictions
# test_predictions <- predict(multinom_model, newdata = test_df, type = "class")
# test_probabilities <- predict(multinom_model, newdata = test_df, type = "probs")
# 
# # 6. Evaluation
# conf_matrix <- confusionMatrix(test_predictions, test_df$Class)
# print(conf_matrix$table)
# cat("Overall Accuracy:", conf_matrix$overall['Accuracy'], "\n")
# 
# 
# # 7. Class-Specific Performance
# print(conf_matrix$byClass[, c("Sensitivity", "Specificity", "Pos Pred Value", "Neg Pred Value")])
# 
# 
# # 8. Predict New Patient (Example Values)
# new_patient <- data.frame(
#   ALAD = 50000,# Replace with actual values
#   S100A7 = 3000,
#   APOC1 = 100000,  # Replace with actual values
#   KRT78 = 30000,
#   LGALS1 = 6.8,   # Replace with actual values
#   CD226 = 25000   # Replace with actual values
# )
# 
# # Get predicted probabilities
# patient_probs <- predict(multinom_model, newdata = new_patient, type = "probs")
# print("Predicted Probabilities:")
# print(round(patient_probs, 3))  # Rounded to 3 decimal places
# 
# # Get final classification
# patient_class <- predict(multinom_model, newdata = new_patient, type = "class")
# cat("\nPredicted Class:", as.character(patient_class), "\n")






# Plots for multiple groups
custom_labels <- c("N" = "N", "Asymptomatic" = "MGUS", "Symptomatic" = "ID,REL,REM") # N, Asymptomatic, symptomatic PB
custom_labels <- c("N" = "N", "Asymptomatic" = "MGUS", "Symptomatic" = "AD,REM") # N, Asymptomatic, symptomatic BM

# Plots
plot_boxplot <- function(predictor) {
  dataset$Class <- factor(dataset$Class, levels = c("N", "Asymptomatic", "Symptomatic"))
  max_y <- max(dataset[[predictor]], na.rm = TRUE)
  min_y <- min(dataset[[predictor]], na.rm = TRUE)
  spacing <- (max_y - min_y) * 0.1
  ggplot(dataset, aes(x = Class, y = .data[[predictor]], fill = Class)) +
    geom_boxplot(alpha = 0.6, width = 0.5, outlier.shape = NA, linewidth = 0.7) +
    geom_jitter(width = 0.15, aes(color = Class), size = 2, alpha = 0.6) +
    geom_signif(
      comparisons = list(
        c("N", "Asymptomatic"),
        c("N", "Symptomatic"),
        c("Asymptomatic", "Symptomatic")
      ),
      test = "t.test",
      map_signif_level = TRUE,
      y_position = c(max_y + spacing, max_y + 2.5 * spacing, max_y + 4 * spacing)
    ) +
    scale_fill_manual(values = c("N" = "#377EB8", "Asymptomatic" = "#E41A1C", "Symptomatic" = "darkgreen")) +  
    scale_color_manual(values = c("N" = "black", "Asymptomatic" = "darkred", "Symptomatic" = "darkgreen")) +
    #geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 1.2) + # Threshold reference line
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

# Generate boxplots with corrected LFQ thresholds -- PB
plot_boxplot("ALAD")
ggsave("GenMultinom_ALAD_PB_boxplot.png", plot = last_plot(), dpi = 300, height = 2.8, width = 3.5, units = "in")
plot_boxplot("S100A7")
ggsave("GenMultinom_S100A7_PB_boxplot.png", plot = last_plot(), dpi = 300, height = 2.8, width = 3.5, units = "in")
plot_boxplot("KRT78")
ggsave("GenMultinom_KRT78_PB_boxplot.png", plot = last_plot(), dpi = 300, height = 2.8, width = 3.5, units = "in")
plot_boxplot("APOC1")
ggsave("GenMultinom_APOC1_PB_boxplot.png", plot = last_plot(), dpi = 300, height = 2.8, width = 3.5, units = "in")
plot_boxplot("LGALS1")
ggsave("GenMultinom_LGALS1_PB_boxplot.png", plot = last_plot(), dpi = 300, height = 2.8, width = 3.5, units = "in")
plot_boxplot("CD226")
ggsave("GenMultinom_CD226_PB_boxplot.png", plot = last_plot(), dpi = 300, height = 2.8, width = 3.5, units = "in")


# Generate boxplots with corrected LFQ thresholds -- BM
plot_boxplot("C8G")
ggsave("GenMultinom_C8G_BM_boxplot.png", plot = last_plot(), dpi = 300, height = 2.8, width = 3, units = "in")
plot_boxplot("GLIPR2")
ggsave("GenMultinom_GLIPR2_BM_boxplot.png", plot = last_plot(), dpi = 300, height = 2.8, width = 3, units = "in")
plot_boxplot("FGG")
ggsave("GenMultinom_FGG_BM_boxplot.png", plot = last_plot(), dpi = 300, height = 2.8, width = 3, units = "in")
plot_boxplot("ENO1")
ggsave("GenMultinom_ENO1_BM_boxplot.png", plot = last_plot(), dpi = 300, height = 2.8, width = 3, units = "in")


