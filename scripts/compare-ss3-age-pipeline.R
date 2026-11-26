library(RuSSt)
source("tests/testthat/helper-ss3-fished.R")
source("tests/testthat/helper-ss3-tenyear.R")
source("tests/testthat/helper-age-pipeline.R")
source("scripts/ss3-report.R")
model <- annual_model(c(7, -1), ss3_tenyear_data(), likelihood = "ss3")
summaries <- list()
for (name in names(ss3_age_pipeline_specs())) {
  run <- file.path(".local/ss3/AgePipeline", name)
  stopifnot(any(grepl(
    "Run has completed",
    readLines(file.path(run, "run.log")),
    fixed = TRUE
  )))
  report <- readLines(file.path(run, "Report.sso"), warn = FALSE)
  stopifnot(grepl("#V3.30.26.00;", report[1], fixed = TRUE))
  fit <- ss3_section(report, "FIT_AGE_COMPS report:28", "Fleet Fleet_Name")
  lines <- readLines(file.path(run, "CompReport.sso"), warn = FALSE)
  pos <- match("Composition_Database", lines)
  bins <- utils::read.table(
    text = paste(lines[(pos + 1):(pos + 5)], collapse = "\n"),
    header = TRUE,
    check.names = FALSE
  )
  stopifnot(
    nrow(fit) == 1,
    fit$Yr == 2000,
    all(bins$Yr == 2000),
    all(bins$Fleet == 1),
    all(bins$Kind == "AGE"),
    identical(bins$Bin, c(1L, 3L, 6L, 10L)),
    all(bins$Nsamp_adj == fit$Nsamp_adj)
  )
  key_pos <- match("AGE_AGE_KEY report:51", report)
  key <- as.matrix(utils::read.table(
    text = paste(report[key_pos + (4:7)], collapse = "\n")
  ))
  key <- key[order(key[, 1]), -1, drop = FALSE]
  stopifnot(identical(dim(key), c(4L, 41L)))
  summary <- readLines(file.path(run, "ss_summary.sso"))
  scalar <- function(label) {
    line <- grep(paste0("^", label, " "), summary, value = TRUE)
    stopifnot(length(line) == 1L)
    as.numeric(strsplit(line, "[[:space:]]+")[[1]][2])
  }
  spec <- ss3_age_pipeline_specs()[[name]]
  inputs <- age_pipeline_input(spec)
  inputs$true_numbers <- model$catch_age[1, ]
  actual <- do.call(age_composition, inputs)
  expected <- list(
    observed = bins$Obs,
    predicted = bins$Exp,
    terms = bins$Like,
    effective_n = fit$Nsamp_adj,
    nll = fit$Like,
    weighted_nll = scalar("Age_comp"),
    binned_error = key
  )
  values <- age_pipeline_metrics(actual, inputs$bin_starts, model$objective)
  reference <- age_pipeline_metrics(expected, inputs$bin_starts, 0)
  reference$value[reference$metric == "objective"] <- scalar("TOTAL_LogL")
  diff <- ss3_fished_difference(values, reference)
  utils::write.csv(diff, file.path(run, "difference.csv"), row.names = FALSE)
  stopifnot(all(diff$within_print_bound))
  target <- file.path("inst/extdata/ss3-age-pipeline", name, "reference.csv")
  if (identical(commandArgs(trailingOnly = TRUE), "--record")) {
    utils::write.csv(reference, target, row.names = FALSE)
    # Preserve the raw bin, age-key and fitted-likelihood rows used for extraction.
    fit_pos <- match("FIT_AGE_COMPS report:28", report)
    excerpt <- c(
      report[1],
      report[fit_pos + (0:2)],
      report[key_pos + (0:7)],
      lines[pos + (0:5)],
      grep("^(TOTAL_LogL|Age_comp) ", summary, value = TRUE)
    )
    writeLines(excerpt, file.path(dirname(target), "reference-report.txt"))
  } else {
    stopifnot(isTRUE(all.equal(
      reference,
      utils::read.csv(target),
      tolerance = 0
    )))
  }
  summaries[[name]] <- data.frame(
    fixture = name,
    values = nrow(diff),
    n = actual$effective_n,
    unweighted = actual$nll,
    weighted = actual$weighted_nll,
    max_print_fraction = max(abs(diff$difference) / diff$bound)
  )
}
summaries <- do.call(rbind, summaries)
print(summaries, row.names = FALSE, digits = 10)
utils::write.csv(
  summaries,
  ".local/ss3/AgePipeline/summary.csv",
  row.names = FALSE
)
