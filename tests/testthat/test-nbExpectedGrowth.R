## forecastExpectedGrowth: nbExpectedGrowth(), from the module file (no simInit)
modFile <- test_path("..", "..", "mpbRedTopSpread.R")
for (e in parse(modFile, keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]]) %in% c("nbExpectedGrowth"))
    eval(e, environment())
library(data.table)

## an Allee step: fewer than 2 trees die out, 2 or more double
allee <- function(d) { d[, greenTreesYr_t := fifelse(ATKTREES - (if ("CONTROLLED" %in% names(d)) CONTROLLED else 0) >= 2,
                                                     2 * (ATKTREES - (if ("CONTROLLED" %in% names(d)) CONTROLLED else 0)), 0)]; d }

test_that("nbExpectedGrowth() is the growth averaged over the negative binomial count, not the growth of the mean", {
  dt <- data.table(pixel = 1:3, ATKTREES = c(0.3, 5, 40))
  size <- 0.2
  out <- nbExpectedGrowth(dt, size, allee, kMax = 400L)
  k <- 0:5000
  want <- sapply(dt$ATKTREES, function(m) sum(dnbinom(k, mu = m, size = size) * fifelse(k >= 2, 2 * k, 0)))
  expect_equal(out$greenTreesYr_t, want, tolerance = 1e-6)
  expect_gt(out$greenTreesYr_t[1], 0) # the mean (0.3 trees) alone would die out
  expect_equal(out$pixel, dt$pixel)
})

test_that("nbExpectedGrowth() takes the tail above kMax at kMax's growth per tree, and chunks give the same answer", {
  dt <- data.table(pixel = 1:5, ATKTREES = c(0.01, 1, 10, 100, 1000))
  a <- nbExpectedGrowth(dt, 0.2, allee, kMax = 50L)
  b <- nbExpectedGrowth(dt, 0.2, allee, kMax = 50L, chunk = 2L)
  expect_equal(a$greenTreesYr_t, b$greenTreesYr_t)
  k <- 0:2e5
  want <- sapply(dt$ATKTREES, function(m) sum(dnbinom(k, mu = m, size = 0.2) * fifelse(k >= 2, 2 * k, 0)))
  expect_equal(a$greenTreesYr_t, want, tolerance = 1e-6) # growth per tree is flat (2) above 2 trees
})

test_that("nbExpectedGrowth() keeps a cell's controlled share in every count", {
  dt <- data.table(pixel = 1L, ATKTREES = 10, CONTROLLED = 5)
  out <- nbExpectedGrowth(dt, 0.5, allee, kMax = 400L)
  k <- 0:5000
  want <- sum(dnbinom(k, mu = 10, size = 0.5) * fifelse(k / 2 >= 2, k, 0))
  expect_equal(out$greenTreesYr_t, want, tolerance = 1e-6)
})

test_that("nbExpectedGrowth() returns an empty table when no cell has attacks", {
  dt <- data.table(pixel = integer(), ATKTREES = numeric())
  out <- nbExpectedGrowth(dt, 0.2, allee)
  expect_equal(NROW(out), 0L)
  expect_true("greenTreesYr_t" %in% names(out))
})
