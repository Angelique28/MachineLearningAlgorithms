# Averaging helper
average_metric_multinom <- function(metrics_test) {
  do.call(rbind, metrics_test) |> colMeans(na.rm = TRUE)
}