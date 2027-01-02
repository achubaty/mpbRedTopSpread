## simulated suppression in forecasts, from the module file (no simInit)
modFile <- test_path("..", "..", "mpbRedTopSpread.R")
for (e in parse(modFile, keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]]) %in% c("treatLargest", "treatShare", "controlShares"))
    eval(e, environment())
library(data.table)

test_that("treatLargest controls a share of the attacks in the most-attacked cells only", {
  dt <- data.table(pixel = 1:5, ATKTREES = c(5, 50, 1, 20, 10))
  out <- treatLargest(dt, nTreat = 2, propTreat = 0.9)
  expect_equal(out$CONTROLLED, c(0, 45, 0, 18, 0))
  expect_equal(treatLargest(dt, nTreat = 0, propTreat = 0.9)$CONTROLLED, rep(0, 5))
  expect_equal(treatLargest(dt, nTreat = 10, propTreat = 1)$CONTROLLED, dt$ATKTREES) # more cells than infested
})

test_that("treatShare controls the most-attacked cells until a share of all attacks is controlled", {
  dt <- data.table(pixel = 1:5, ATKTREES = c(5, 50, 1, 20, 10)) # 86 attacks
  out <- treatShare(copy(dt), shareTreat = 0.5, propTreat = 0.9)
  expect_equal(sum(out$CONTROLLED), 43)
  expect_equal(out$CONTROLLED, c(0, 43, 0, 0, 0)) # 50 x 0.9 = 45 covers 43
  out <- treatShare(copy(dt), shareTreat = 0.6, propTreat = 0.5) # want 51.6: 25 + 10 + 5 + 2.5 + 0.5 = 43 max
  expect_equal(out$CONTROLLED, dt$ATKTREES * 0.5)
  out <- treatShare(copy(dt), shareTreat = 0.4, propTreat = 0.5) # want 34.4: 25, then 9.4 of 10
  expect_equal(out$CONTROLLED, c(0, 25, 0, 9.4, 0))
  expect_equal(treatShare(copy(dt), 0, 0.9)$CONTROLLED, rep(0, 5))
  ## the number of treated cells follows the outbreak
  big <- data.table(pixel = 1:100, ATKTREES = rep(10, 100))
  expect_equal(sum(treatShare(big, 0.45, 0.9)$CONTROLLED > 0), 50)
})
## appended to test-suppression.R
test_that("treatLearned treats large, persistent cells most, from the window's own records", {
  for (e in parse(test_path("..", "..", "mpbRedTopSpread.R"), keep.source = FALSE))
    if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]]) %in% c("learnControl", "treatLearned"))
      eval(e, environment())
  set.seed(1)
  tr <- data.table::data.table(inf = rep(c(1, 5, 50, 300), each = 50), prevInf = rep(c(0, 10), 100))
  tr[, ctl := ifelse(runif(.N) < plogis(-4 + log1p(inf) + 0.5 * log1p(prevInf)), inf * 0.8, 0)]
  m <- learnControl(tr)
  expect_equal(m$propTreat, 0.8)
  dt <- data.table::data.table(pixel = 1:3, ATKTREES = c(2, 200, 200))
  out <- treatLearned(data.table::copy(dt), data.table::data.table(pixel = 3L, ATKTREES = 50), m)
  share <- out$CONTROLLED / out$ATKTREES
  expect_true(share[2] > share[1])                       # bigger cells more likely treated
  expect_true(share[3] > share[2])                       # attacked last year: more likely treated
  expect_true(all(out$CONTROLLED <= 0.8 * out$ATKTREES))
  ## treatLearnedLastShare: the same pattern, scaled to a given share of all attacks
  for (sh in c(0.1, 0.5, 0.7)) {
    o2 <- treatLearned(data.table::copy(dt), data.table::data.table(pixel = 3L, ATKTREES = 50), c(m, shareTreat = sh))
    expect_equal(sum(o2$CONTROLLED), sh * sum(dt$ATKTREES), tolerance = 1e-5)
    expect_false(is.unsorted(o2$CONTROLLED / o2$ATKTREES))
  }
  all3 <- treatLearned(data.table::copy(dt), dt[0], c(m, shareTreat = 0.95))  # more than every cell treated at 0.8
  expect_equal(all3$CONTROLLED, 0.8 * dt$ATKTREES)
  expect_equal(treatLearned(data.table::copy(dt), dt[0], c(m, shareTreat = 0))$CONTROLLED, c(0, 0, 0))
  ## no attacked cells left: nothing controlled, no error
  for (mm in list(m, c(m, shareTreat = 0.5)))
    expect_identical(treatLearned(data.table::copy(dt)[0], dt, mm)$CONTROLLED, numeric(0))
  none <- learnControl(transform(tr, ctl = 0))
  expect_equal(treatLearned(data.table::copy(dt), dt[0], none)$CONTROLLED, c(0, 0, 0))
})

test_that("controlShares: a window's pooled control effort, or its last year's alone (treatLastShare)", {
  k <- data.table(year = 2009:2012, treatedCells = c(1, 2, 4, 9), sumProp = c(0.5, 1.6, 3.6, 0),
                  sumControlled = c(10, 40, 60, 999), sumInfestations = c(100, 100, 100, 999))
  expect_equal(controlShares(k, 2009, 2011), list(shareTreat = 110 / 300, propTreat = 5.7 / 7)) # 2012 is not used
  expect_equal(controlShares(k, 2011, 2011), list(shareTreat = 0.6, propTreat = 0.9))
})

test_that("forecastControlShares: last, actual or drawn yearly shares, the draws only from the window's own years", {
  for (e in parse(modFile, keep.source = FALSE))
    if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]])[1] %in% c("forecastControlShares", "controlShares"))
      eval(e, environment())
  kc <- data.table(year = 2008:2013, treatedCells = 1, sumProp = 1, sumInfestations = 100,
                   sumControlled = c(90, 10, 20, 60, 70, 80))
  f <- function(rule, draw = FALSE, years = 2012:2013) forecastControlShares(rule, kc, 2009, 2011, years, draw)
  expect_equal(f("treatLearnedLastShare"), c(0.6, 0.6))
  expect_equal(f("treatLearnedActualShare"), c(0.7, 0.8))
  expect_equal(f("treatLearnedDrawnShare"), c(0.3, 0.3)) # the mean of 0.1, 0.2 and 0.6
  set.seed(1)
  d <- f("treatLearnedDrawnShare", draw = TRUE, years = 2012:2311)
  expect_setequal(d, c(0.1, 0.2, 0.6))                   # never 2008's 0.9, nor a later year's
  expect_gt(min(table(d)), 60)
})
