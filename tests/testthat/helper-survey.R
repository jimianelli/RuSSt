ss3_survey_data <- function() {
  d <- ss3_recruitment_data()
  d$index_timing <- .25
  d$index_selectivity <- as.numeric(0:40 >= 5)
  d
}
