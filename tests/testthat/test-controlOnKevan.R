## controlOnKevan = "yearShare": control spread evenly over the attacked cells (functions from the module file, no simInit)
for (e in parse(test_path("..", "..", "mpbRedTopSpread.R"), keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]])[1] %in% c("spreadControlByYear", "uniformControlRule", "treatShare"))
    eval(e, environment())
library(data.table)

test_that("each year's control keeps its total and is the same share of every attacked cell", {
  dt <- data.table(layerName = rep(c("X2008", "X2009"), c(3, 2)), ATKTREES = c(10, 30, 60, 5, 15), CONTROLLED = c(0, 0, 50, 0, 0))
  spreadControlByYear(dt)
  expect_equal(dt$CONTROLLED, c(5, 15, 30, 0, 0))
})

test_that("forecast control with propTreat = shareTreat is the same share of every cell", {
  dt <- data.table(pixel = 1:4, ATKTREES = c(1, 50, 3, 20))
  expect_equal(treatShare(dt, 0.3, 0.3)$CONTROLLED, 0.3 * c(1, 50, 3, 20))
})

test_that("the learned scenarios keep their share and drop the learned cells", {
  expect_equal(uniformControlRule("treatLearnedLastShare"), "treatLastShare")
  expect_equal(uniformControlRule("treatLearned"), "treatShare")
  expect_equal(uniformControlRule("none"), "none")
  expect_error(uniformControlRule("treatLargest"), "not available")
})
