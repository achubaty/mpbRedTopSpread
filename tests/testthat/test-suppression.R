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
