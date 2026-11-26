library(RuSSt)
source("tests/testthat/helper-ss3-fished.R")
run <- ".local/ss3/Fished"
stopifnot(any(grepl(
  "Run has completed",
  readLines(file.path(run, "run.log")),
  fixed = TRUE
)))
lines <- readLines(file.path(run, "Report.sso"), warn = FALSE)
stopifnot(grepl("#V3.30.26.00;", lines[1], fixed = TRUE))
section <- function(marker, header_start) {
  pos <- which(lines == marker)
  stopifnot(length(pos) == 1L)
  rest <- lines[seq.int(pos + 1L, length(lines))]
  header <- which(startsWith(rest, header_start))[1]
  stopifnot(!is.na(header))
  rest <- rest[seq.int(header, length(rest))]
  end <- which(!nzchar(trimws(rest)))[1]
  stopifnot(!is.na(end), end > 2L)
  utils::read.table(
    text = paste(rest[seq_len(end - 1L)], collapse = "\n"),
    header = TRUE,
    check.names = FALSE,
    comment.char = "",
    stringsAsFactors = FALSE
  )
}
n <- section("NUMBERS_AT_AGE report:35", "Area Bio_Pattern Sex")
f <- section("F_AT_AGE report:39", "Area Fleet Sex")
z <- section(
  "Report_Z_by_area_morph_platoon_2 With_fishery",
  "Area Bio_Pattern Sex"
)
c <- section("CATCH_AT_AGE report:40", "Area Fleet Sex")
catch <- section("CATCH report:15", "Fleet Fleet_Name")
i <- section("INDEX_2 report:22 annual", "Fleet Fleet_name")
s <- section("TIME_SERIES report:16  BioSmry_age:_1  Continuous_F", "Area Yr")
age_row <- function(metric, year, row) {
  stopifnot(nrow(row) == 1L)
  data.frame(
    metric = metric,
    year = year,
    age = 0:40,
    value = as.numeric(row[1, as.character(0:40)])
  )
}
scalar <- function(metric, value) {
  stopifnot(length(value) == 1L, is.finite(value))
  data.frame(metric = metric, year = 2000L, age = NA_integer_, value = value)
}
# No VIRG/INIT rows may masquerade as the true fishing year.
stopifnot(
  all(n$Sex == 1),
  all(n$Area == 1),
  all(f$Fleet == 1),
  all(c$Fleet == 1),
  all(c$Type == "dead"),
  all(i$Fleet == 2),
  all(i$Month == 7),
  all(i$Time == i$Yr + 0.5)
)
expected <- rbind(
  age_row(
    "start_numbers",
    2000,
    n[n$Yr == 2000 & n[["Beg/Mid"]] == "B" & n$Era == "TIME", ]
  ),
  age_row(
    "next_start_numbers",
    2001,
    n[n$Yr == 2001 & n[["Beg/Mid"]] == "B" & n$Era == "TIME", ]
  ),
  age_row(
    "mid_numbers",
    2000,
    n[n$Yr == 2000 & n[["Beg/Mid"]] == "M" & n$Era == "TIME", ]
  ),
  age_row("fishing_mortality", 2000, f[f$Yr == 2000 & f$Era == "TIME", ]),
  age_row("total_mortality", 2000, z[z$Yr == 2000 & z$Era == "TIME", ]),
  age_row("catch_age", 2000, c[c$Yr == 2000 & c$Era == "TIME", ]),
  scalar("catch_biomass", catch$dead_bio[catch$Yr == "2000"]),
  scalar("catch_numbers", catch$dead_num[catch$Yr == "2000"]),
  scalar("index", i$Exp[i$Yr == 2000]),
  scalar("spawning", s$SpawnBio[s$Yr == 2000])
)
d <- ss3_fished_data()
o <- annual_model(c(7, -1), d)
diff <- ss3_fished_difference(ss3_fished_metrics(o, d), expected)
utils::write.csv(diff, file.path(run, "difference.csv"), row.names = FALSE)
summary <- do.call(
  rbind,
  lapply(split(diff, diff$metric), function(x) {
    data.frame(
      metric = x$metric[1],
      max_absolute = max(abs(x$difference)),
      max_relative = max(x$relative_error),
      max_print_bound_fraction = max(abs(x$difference) / x$bound),
      pass = all(x$within_print_bound)
    )
  })
)
print(summary, row.names = FALSE, digits = 8)
utils::write.csv(summary, file.path(run, "summary.csv"), row.names = FALSE)
stopifnot(all(diff$within_print_bound))
reference <- "inst/extdata/ss3-fished/reference.csv"
if (identical(commandArgs(trailingOnly = TRUE), "--record")) {
  utils::write.csv(expected, reference, row.names = FALSE)
} else {
  stopifnot(isTRUE(all.equal(
    expected,
    utils::read.csv(reference),
    tolerance = 0
  )))
}
cat("Year 2000 fixed-F dynamics agree within SS3 printed precision.\n")
cat(
  "2001 numbers are next-year beginning numbers, not same-age year-end survivors.\n"
)
cat("No SS3 objective/gradient/general-model parity claim.\n")
