library(RuSSt)
source("tests/testthat/helper-ss3-fished.R")
source("tests/testthat/helper-ss3-tenyear.R")
source("tests/testthat/helper-bh.R")
run <- ".local/ss3/BH"
stopifnot(any(grepl(
  "Run has completed",
  readLines(file.path(run, "run.log")),
  fixed = TRUE
)))
lines <- readLines(file.path(run, "Report.sso"), warn = FALSE)
stopifnot(grepl("#V3.30.26.00;", lines[1], fixed = TRUE))
source("scripts/ss3-report.R")
section <- function(marker, header_start) {
  ss3_section(lines, marker, header_start)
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
scalar <- function(metric, value, year) {
  stopifnot(length(value) == 1L, is.finite(value))
  data.frame(metric = metric, year = year, age = NA_integer_, value = value)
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
expected <- do.call(
  rbind,
  lapply(2000:2009, function(year) {
    rbind(
      age_row(
        "start_numbers",
        year,
        n[n$Yr == year & n[["Beg/Mid"]] == "B" & n$Era == "TIME", ]
      ),
      age_row(
        "next_start_numbers",
        (year + 1L),
        n[n$Yr == (year + 1L) & n[["Beg/Mid"]] == "B" & n$Era == "TIME", ]
      ),
      age_row(
        "mid_numbers",
        year,
        n[n$Yr == year & n[["Beg/Mid"]] == "M" & n$Era == "TIME", ]
      ),
      age_row("fishing_mortality", year, f[f$Yr == year & f$Era == "TIME", ]),
      age_row("total_mortality", year, z[z$Yr == year & z$Era == "TIME", ]),
      age_row("catch_age", year, c[c$Yr == year & c$Era == "TIME", ]),
      scalar("catch_biomass", catch$dead_bio[catch$Yr == year], year),
      scalar("catch_numbers", catch$dead_num[catch$Yr == year], year),
      scalar("index", i$Exp[i$Yr == year], year),
      scalar("spawning", s$SpawnBio[s$Yr == year], year)
    )
  })
)
# Init_age rows omit one trailing field; select only full Virgin/current rows.
header <- grep("^Yr SpawnBio ", lines)
stopifnot(length(header) == 1L)
block <- lines[seq.int(header, length(lines))]
end <- which(!nzchar(trimws(block)))[1]
block <- block[seq_len(end - 1L)]
sr <- utils::read.table(
  text = paste(
    c(block[1], grep("^(Virg|200[0-9]|2010) ", block, value = TRUE)),
    collapse = "\n"
  ),
  header = TRUE,
  check.names = FALSE
)
stopifnot(nrow(sr) == 12L, all(sr$biasadjuster %in% c("0", "_")))
row <- function(metric, year, value, age = NA_integer_) {
  data.frame(metric = metric, year = year, age = age, value = value)
}
expected <- rbind(
  expected,
  row("realized_recruitment", 2000:2010, s$Recruit_0[s$Yr %in% 2000:2010], 0L),
  row(
    "produced_recruitment",
    2000:2010,
    sr$pred_recr[sr$Yr %in% 2000:2010],
    0L
  ),
  row("unfished_spawning", 1998, sr$SpawnBio[sr$Yr == "Virg"]),
  row("spawning", 2010, s$SpawnBio[s$Yr == 2010])
)
d <- ss3_bh_data()
o <- annual_model(c(7, -1), d)
diff <- ss3_fished_difference(ss3_bh_metrics(o, d), expected)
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
reference <- "inst/extdata/ss3-bh/reference.csv"
if (identical(commandArgs(trailingOnly = TRUE), "--record")) {
  utils::write.csv(expected, reference, row.names = FALSE)
} else {
  stopifnot(isTRUE(all.equal(
    expected,
    utils::read.csv(reference),
    tolerance = 0
  )))
}
cat(
  "Bounded BH replay agrees at report precision; spawning year and settlement year remain distinct.\n"
)
