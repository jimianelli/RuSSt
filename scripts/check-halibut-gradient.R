library(RuSSt)
source('scripts/halibut-parameter-file.R')
root <- '.local/external/iphc-2019-cw-long'
m <- read_halibut(file.path(root, 'original'))
rows <- list()
for (point in c('initial', 'ss3_fitted')) {
  p <- if (point == 'initial') {
    m$start
  } else {
    halibut_parameter_file(file.path(root, 'fit-full-ss3/ss3.par'))
  }
  g <- halibut_gradient(m, p)
  for (j in setdiff(which(m$phase > 0), 596L)) {
    d <- numeric(606)
    d[j] <- if (j %in% c(1, 13)) .01 else .1
    if (j %in% 508:595) {
      d[596] <- -d[j]
    }
    analytic <- sum(g$gradient * d)
    for (h in c(1e-4, 3e-5, 1e-5)) {
      up <- p + h * d
      down <- p - h * d
      if (
        any(up > m$upper) ||
          any(down < m$lower) ||
          any(up < m$lower) ||
          any(down > m$upper)
      ) {
        next
      }
      numeric <- (halibut_objective(m, up)$value -
        halibut_objective(m, down)$value) /
        (2 * h)
      tolerance <- 1e-5 * (1 + abs(analytic))
      rows[[length(rows) + 1L]] <- data.frame(
        point,
        index = j,
        parameter = names(m$start)[j],
        step = h,
        ad = analytic,
        centered = numeric,
        absolute = abs(analytic - numeric),
        tolerance
      )
    }
  }
  cat(
    point,
    'value',
    format(g$value, digits = 16),
    'tape nodes',
    g$tape_nodes,
    '\n'
  )
}
x <- do.call(rbind, rows)
write.csv(x, file.path(root, 'ad-gradient-checks.csv'), row.names = FALSE)
print(aggregate(cbind(absolute, tolerance) ~ point, x, max))
print(table(x$point))
finest <- x[x$step == 1e-5, ]
cat('Failed finest-step checks:', sum(finest$absolute > finest$tolerance), '\n')
stopifnot(nrow(finest) == 1116, all(finest$absolute <= finest$tolerance))
