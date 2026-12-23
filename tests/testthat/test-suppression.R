## simulated suppression in forecasts, from the module file (no simInit)
modFile <- test_path("..", "..", "mpbRedTopSpread.R")
for (e in parse(modFile, keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]]) %in% c("treatLargest", "treatShare"))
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
  none <- learnControl(transform(tr, ctl = 0))
  expect_equal(treatLearned(data.table::copy(dt), dt[0], none)$CONTROLLED, c(0, 0, 0))
})
