#' Return predefined biomarker sets based on disease status
#'
#' @param type Character string. One of "general_PB", "general_BM", "asymptomatic", "ID", "rel", or "active_symptomatic_BM".
#' @return A character vector of selected predictor names.
predictors <- function(type = c("general_PB", "general_BM", "asymptomatic", "ID", "REL", "active_symptomatic_BM")) {
  type <- match.arg(type)
  
  switch(
    type,
    general_PB = c("ALAD", "S100A7", "LGALS1", "APOC1", "KRT78", "CD226"),
    general_BM = c("C8G", "GLIPR2", "FGG", "ENO1"),
    asymptomatic = c("APOC1", "KRT78"),
    ID = c("ALAD", "LGALS1"),
    REL = c("CD226"),
    active_symptomatic_BM = c("FGG", "ENO1")
  )
}