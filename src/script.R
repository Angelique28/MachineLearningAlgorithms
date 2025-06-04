# Set working directory to project root
setwd("..")  

# Load Source Files (Functions) 
source("R/libraries.R")
source("R/feature_selection.R")
source("R/store_performance_metrics.R")
source("R/predictors.R")
source("R/run_log_reg.R")
source("R/print_binary_model_results.R")
source("R/plot_roc_curve.R")
source("R/run_dec_tree.R")
source("R/divergence_plot.R")
source("R/get_individual_threshold.R")
source("R/plot_box_plot.R")
source("R/get_combined_threshold.R")
source("R/get_log_reg_equation.R")
source("R/run_multinomial_log_reg.R")
source("R/average_metric_multinom.R")
source("R/print_multinomial_model_results.R")

# Load Libraries
load_libraries <- libraries()

# Load dataset accordingly by changing the file name
# To run PB Asymptomatic MM model: insert the file name "N_vs_MGUS_PBMMEV.csv"
# To run PB initial diagnosis MM model: insert the file name "N,MGUS_vs_ID_PBMMEV.csv"
# To run PB relapse MM model: insert the file name "N,REM_vs_REL_PBMMEV.csv"
# To run BM active symptomatic MM model: insert the file name "N,MGUS_vs_AD_BMMMEV.csv"
dataset <- read.csv("data/N_vs_MGUS_PBMMEV.csv") 

dataset$Class <- as.factor(dataset$Class)

# Feature selection via L1 regularization
selected <- feature_selection(dataset)

# Initialize empty vectors and lists to store performance metrics
metrics <- store_performance_metrics()

# Assign predefined optimal selected predictors, change function input to "asymptomatic", "ID", "rel", or "active_symptomatic_BM" accordingly
selected_predictors <- predictors("asymptomatic") 

# Run logistic regression and store results in metrics
metrics <- run_log_reg(dataset, selected_predictors, metrics, n_iterations = 100, seed = 123) 

# Print results
results <- print_binary_model_results(confusion_matrix_list = metrics$confusion_matrix_list,
                                      accuracy_train = metrics$accuracy_train,
                                      accuracy_test = metrics$accuracy_test,
                                      sensitivity_train = metrics$sensitivity_train,
                                      sensitivity_test = metrics$sensitivity_test,
                                      specificity_train = metrics$specificity_train,
                                      specificity_test = metrics$specificity_test,
                                      ppv_train = metrics$ppv_train,
                                      ppv_test = metrics$ppv_test,
                                      npv_train = metrics$npv_train,
                                      npv_test = metrics$npv_test,
                                      roc_train_list = metrics$roc_train_list,
                                      roc_test_list = metrics$roc_test_list,
                                      auc_train_values = metrics$auc_train_values,
                                      auc_test_values = metrics$auc_test_values)

# Display ROC curve 
roc <- plot_roc_curve(fixed_fpr <- seq(0, 1, length.out = 100), 
                      mean_tpr_train = results$mean_tpr_train, 
                      mean_tpr_test = results$mean_tpr_test,
                      ci_train = results$ci_train,
                      ci_test = results$ci_test)

# Test the selected predictors' performance on decision tree: Re-initialise empty metrics, re-populate metrics with results from decision tree, and print results 
metrics <- store_performance_metrics()
metrics <- run_dec_tree(dataset, selected_predictors, metrics, n_iterations = 100, seed = 123)
results <- print_binary_model_results(confusion_matrix_list = metrics$confusion_matrix_list,
                                      accuracy_train = metrics$accuracy_train,
                                      accuracy_test = metrics$accuracy_test,
                                      sensitivity_train = metrics$sensitivity_train,
                                      sensitivity_test = metrics$sensitivity_test,
                                      specificity_train = metrics$specificity_train,
                                      specificity_test = metrics$specificity_test,
                                      ppv_train = metrics$ppv_train,
                                      ppv_test = metrics$ppv_test,
                                      npv_train = metrics$npv_train,
                                      npv_test = metrics$npv_test,
                                      roc_train_list = metrics$roc_train_list,
                                      roc_test_list = metrics$roc_test_list,
                                      auc_train_values = metrics$auc_train_values,
                                      auc_test_values = metrics$auc_test_values)

# Generate Visualizations of optimal model (logistic regression) and biomarkers
# Differential expression analysis: Box Plots of selected markers
dataset <- read.csv("data/N_vs_MGUS_PBMMEV.csv") # Change file name accordingly
dataset$Class <- factor(dataset$Class)
individual_threshold <- get_individual_threshold(dataset, "KRT78") # change the input biomarker accordingly
# Define input of custom labels for x-axis accordingly:
# custom_labels <- c("N" = "N", "MM" = "MGUS") # for asymptomatic MM
# custom_labels <- c("N" = "N,MGUS", "MM" = "ID,REL") # for active symptomatic MM
# custom_labels <- c("N" = "N,MGUS", "MM" = "ID") # for Initial Diagnosis
# custom_labels <- c("N" = "N,REM", "MM" = "REL") # for Relapse
box_plot <- plot_boxplot("KRT78", individual_threshold$threshold_LFQ, custom_labels = c("N" = "N", "MM" = "MGUS"))

# Divergence bar chart of biomarker coefficients (s1 values)
divergence_plot <- divergence_plot()

# Generate logistic regression model equation with example use case
combined_threshold <- get_combined_threshold(dataset, "APOC1", "KRT78") # change input accordingly; For asymptomatic MM:"APOC1", "KRT78"; For initial diagnosis: "ALAD", "LGALS1"; For relapse: "CD226"
protein1_value <- 2500 # Replace with actual protein level of patient
protein2_value <- 150000  # Replace with actual protein level of patient
log_reg_equation <- get_log_reg_equation(combined_threshold$beta_0, combined_threshold$beta_1, combined_threshold$beta_2, protein1_value, protein2_value, combined_threshold$threshold_LFQ)

# Multinomial Logistic Regression for general asymptomatic and symptomatic MM models 
# Load dataset accordingly by changing the file name
# To run general asymptomatic and symptomatic MM PB model: insert the file name "N_vs_MGUS_vs_ID,REM,REL_PBMMEV.csv"
# To run general asymptomatic and symptomatic MM BM model: insert the file name "N_vs_MGUS_vs_AD,REM_BMMMEV.csv"
dataset <- read.csv("data/N_vs_MGUS_vs_ID,REM,REL_PBMMEV.csv") 
dataset$Class <- factor(dataset$Class, levels = c("N", "Asymptomatic", "Symptomatic"))
selected_predictors <- predictors("general_PB") # Assign predefined optimal selected predictors, change function input to "general_PB", or "general_BM" accordingly
metrics <- store_performance_metrics()

# Run multinomial logistic regression, store results in metrics, and print results
metrics <- run_multinomial_log_reg(dataset, selected_predictors, metrics, n_iterations = 100, seed = 123)
results <- print_multinomial_model_results(source, metrics)
