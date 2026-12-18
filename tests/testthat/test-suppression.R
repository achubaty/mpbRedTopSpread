## simulated suppression in forecasts, from the module file (no simInit)
modFile <- test_path("..", "..", "mpbRedTopSpread.R")
for (e in parse(modFile, keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(as.character(e[[2]]), "treatLargest"))
    eval(e, environment())
library(data.table)

test_that("treatLargest controls a share of the attacks in the most-attacked cells only", {
  dt <- data.table(pixel = 1:5, ATKTREES = c(5, 50, 1, 20, 10))
  out <- treatLargest(dt, nTreat = 2, propTreat = 0.9)
  expect_equal(out$CONTROLLED, c(0, 45, 0, 18, 0))
  expect_equal(treatLargest(dt, nTreat = 0, propTreat = 0.9)$CONTROLLED, rep(0, 5))
  expect_equal(treatLargest(dt, nTreat = 10, propTreat = 1)$CONTROLLED, dt$ATKTREES) # more cells than infested
})
