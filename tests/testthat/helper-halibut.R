# Fully synthetic, redistributable fixture. No private assessment inputs.
halibut_synthetic <- function() {
  p <- rep(0, 606)
  p[c(1, 13, 22:28)] <- c(.16, .11, .5, log(1000), .75, .54, 0, 0, 0)
  p[29:30] <- log(c(.02, .03))
  base <- c(10, -4, 2, 8, -1002, -999, 1, .2, 0, 0, .6)
  p[143:153] <- base
  p[154:164] <- base
  p[158] <- -1002
  p[165:170] <- c(4, -2, 1, 4, -1002, -999)
  p[171:176] <- c(8, -2, 2, 3, -1002, -999)
  p[177:187] <- base
  p[181:182] <- -999
  waa <- array(rep(.2 + .1 * (0:30), each = 2), c(2, 31, 6, 132))
  fec <- matrix((.2 + .1 * (0:30)) * as.numeric(0:30 >= 3), 31, 132)
  catch <- matrix(rep(c(5, 2, 1, 1, .5), 132), 5)
  bias <- rep(0, 165)
  env <- sin(seq_len(132) / 10)
  error <- array(0, c(24, 31, 2))
  for (a in 0:30) {
    error[, a + 1, 1] <- diff(c(0, stats::pnorm(((3:25) - a - .5) / .6), 1))
  }
  error[,, 2] <- error[,, 1]
  index <- as.matrix(expand.grid(year = c(0, 62, 131), fleet = c(0, 5)))
  index <- cbind(index, .5, rep(c(1, 0), each = 3), 1, .1)
  age <- cbind(
    c(0, 62, 131),
    c(0, 5, 0),
    c(0, 3, 3),
    0,
    .5,
    100,
    matrix(rep(1 / 48, 3 * 48), 3)
  )
  prior <- matrix(0, 441, 2)
  pack <- function() {
    as.double(c(
      132,
      nrow(index),
      nrow(age),
      0,
      waa,
      fec,
      catch,
      env,
      bias,
      error,
      t(index),
      t(age),
      t(prior)
    ))
  }
  model <- structure(
    list(
      packet = pack(),
      start = p,
      lower = rep(-2000, 606),
      upper = rep(2000, 606),
      phase = integer(606),
      years = 1888:2019,
      index = data.frame(row = 1:6),
      age = data.frame(row = 1:3),
      output_length = as.integer(9 + 132 * (62 + 372 + 310 + 2) + 6 + 3 * 97)
    ),
    class = 'russt_halibut'
  )
  model$lower[c(1, 13)] <- .05
  model$upper[c(1, 13)] <- .3
  model$lower[23] <- log(500)
  model$upper[23] <- log(2000)
  reference <- halibut_reference(
    p,
    waa,
    fec,
    catch,
    env,
    bias,
    error,
    index,
    age
  )
  index[, 5] <- reference$index
  # Raw expected bins, before the native observation transformation.
  age[, 7:54] <- reference$raw_age
  model$packet <- pack()
  reference <- halibut_reference(
    p,
    waa,
    fec,
    catch,
    env,
    bias,
    error,
    index,
    age
  )
  list(
    model = model,
    reference = reference,
    p = p,
    reference_args = list(
      p = p,
      waa = waa,
      fec = fec,
      catch = catch,
      env = env,
      bias = bias,
      error = error,
      index = index,
      age = age
    )
  )
}

halibut_reference <- function(
  p,
  waa,
  fec,
  catch,
  env,
  bias,
  error,
  index,
  age,
  recruitment_lag = FALSE,
  reference_scale = 1
) {
  select <- function(sp, sex, mode) {
    off <- (mode == 3 && sex == 2) || (mode == 4 && sex == 1)
    peak <- sp[1] + if (off) sp[7] else 0
    up <- exp(sp[3] + if (off) sp[8] else 0)
    down <- exp(sp[4] + if (off) sp[9] else 0)
    apical <- if (off) sp[11] else 1
    age <- 0:30
    peak2 <- peak + 1 + (29.7 - peak - 1) * plogis(sp[2])
    asc <- apical * exp(-(age - peak)^2 / up)
    dsc <- apical * exp(-(age - peak2)^2 / down)
    j1 <- plogis(20 * (age - peak) / (1 + abs(age - peak)))
    j2 <- plogis(20 * (age - peak2) / (1 + abs(age - peak2)))
    out <- asc * (1 - j1) + j1 * (apical * (1 - j2) + dsc * j2)
    if (sp[5] < -1000) {
      out[age <= (-1001 - as.integer(sp[5]))] <- 1e-6
    }
    out
  }
  s <- array(0, c(2, 31, 6))
  starts <- c(143, 154, 165, 171, 171, 177)
  modes <- c(3, 4, 0, 0, 0, 3)
  for (f in 1:6) {
    for (sex in 1:2) {
      s[sex, , f] <- select(p[starts[f] + 0:10], sex, modes[f])
    }
  }
  m <- matrix(p[c(1, 13)], 2, 31)
  n <- exp(-sweep(matrix(0:30, 2, 31, byrow = TRUE), 1, p[c(1, 13)], '*')) *
    exp(p[23]) *
    c(p[22], 1 - p[22])
  n[, 31] <- n[, 31] / (1 - exp(-p[c(1, 13)]))
  b0 <- sum(n[1, ] * fec[, 1]) * reference_scale
  for (a in 1:29) {
    n[, a + 1] <- n[, a + 1] * exp(p[441 + 30 - a] - bias[30 - a] * p[25]^2 / 2)
  }
  numbers <- array(0, c(2, 31, 132))
  zs <- numbers
  catchnum <- array(0, c(2, 31, 5, 132))
  ssb <- recruitment <- numeric(132)
  for (y in 1:132) {
    ssb[y] <- sum(n[1, ] * fec[, y])
    b <- (if (recruitment_lag) {
      if (y == 1) b0 else ssb[y - 1]
    } else {
      ssb[y]
    }) +
      .1
    recruitment[y] <- 4 *
      p[24] *
      exp(p[23]) *
      b /
      (b0 * (1 - p[24]) + (5 * p[24] - 1) * b) *
      exp(p[26] + p[28] * env[y] + p[441 + 29 + y] - bias[29 + y] * p[25]^2 / 2)
    n[, 1] <- recruitment[y] * c(p[22], 1 - p[22])
    numbers[,, y] <- n
    mid <- n * exp(-m / 2)
    d <- n * 0
    for (f in 1:5) {
      h <- catch[f, y] / (sum(mid * s[,, f] * waa[,, f, y]) + 1e-7)
      stopifnot(h < .79)
      ca <- h * mid * s[,, f]
      d <- d + ca
      catchnum[,, f, y] <- ca
    }
    stopifnot(max(d / (mid + 1e-7)) < .79)
    d <- d / (mid + 1e-7) * mid
    survivor <- n * exp(-m) - d * exp(-m / 2)
    zs[,, y] <- -log(survivor / n)
    n <- cbind(0, survivor[, -31])
    n[, 31] <- n[, 31] + survivor[, 31]
  }
  idx <- numeric(nrow(index))
  for (i in seq_len(nrow(index))) {
    x <- index[i, ]
    y <- x[1] + 1
    f <- x[2] + 1
    w <- if (x[4] == 1) waa[,, f, y] else 1
    idx[i] <- exp(p[if (f == 1) 29 else 30]) *
      (sum(numbers[,, y] * exp(-zs[,, y] * x[3]) * s[,, f] * w) + 1e-6)
  }
  raw <- pred <- obs <- matrix(0, nrow(age), 48)
  loss <- numeric(nrow(age))
  for (i in seq_len(nrow(age))) {
    x <- age[i, ]
    y <- x[1] + 1
    f <- x[2] + 1
    e <- x[4] + 1
    selected <- numbers[,, y] * exp(-zs[,, y] * x[5]) * s[,, f]
    v <- as.vector(t(selected %*% t(error[,, e])))
    if (x[3] == 0) {
      v[1:24] <- v[1:24] + v[25:48]
      v[25:48] <- 0
    }
    raw[i, ] <- v / sum(v)
    o <- x[7:54]
    if (x[3] == 0) {
      o[25:48] <- 0
    }
    o <- o / sum(o)
    v <- v / (sum(v) + 1e-15)
    for (sex in if (x[3] == 0) 1 else 1:2) {
      bins <- (sex - 1) * 24 + 1:24
      lo <- 1
      hi <- 24
      if (sum(o[bins] > 0) > 1) {
        while (lo < 24 && o[bins[lo]] <= .001) {
          o[bins[lo + 1]] <- sum(o[bins[c(lo, lo + 1)]])
          o[bins[lo]] <- 0
          lo <- lo + 1
        }
        while (hi > lo && o[bins[hi]] <= .001) {
          o[bins[hi - 1]] <- sum(o[bins[c(hi - 1, hi)]])
          o[bins[hi]] <- 0
          hi <- hi - 1
        }
      }
      v[bins[lo]] <- sum(v[bins[seq_len(lo)]])
      if (lo > 1) {
        v[bins[seq_len(lo - 1)]] <- 0
      }
      v[bins[hi]] <- sum(v[bins[hi:24]])
      if (hi < 24) {
        v[bins[(hi + 1):24]] <- 0
      }
      v[bins[lo:hi]] <- v[bins[lo:hi]] + 1e-4
      o[bins[lo:hi]] <- o[bins[lo:hi]] + 1e-4
    }
    pred[i, ] <- v / (sum(v) + 1e-15)
    obs[i, ] <- o / sum(o)
    use <- obs[i, ] > 0
    loss[i] <- x[6] * sum(obs[i, use] * log(obs[i, use] / pred[i, use]))
  }
  list(
    numbers = numbers,
    selectivity = s,
    catch_numbers = catchnum,
    spawning_biomass = ssb,
    recruitment = recruitment,
    index = idx,
    raw_age = raw,
    age_prediction = pred,
    age_observed = obs,
    age_nll = loss,
    B0 = b0,
    index_nll = sum(
      .5 * (log(idx / index[, 5]) / index[, 6])^2 + log(index[, 6])
    )
  )
}
