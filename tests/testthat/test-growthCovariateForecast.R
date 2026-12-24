## growthCovariateCentring and growthCovariateForecast: the helpers, from the module file (no simInit)
modFile <- test_path("..", "..", "mpbRedTopSpread.R")
for (e in parse(modFile, keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]]) %in% c("centreGrowthCovariatesByYear", "meanGrowthCovariates", "addGrowthCovariates"))
    eval(e, environment())
library(data.table)

## 3 pixels, source layers X2008-X2011; year levels differ a lot, the pixel differences are small
cov <- CJ(pixel = 1:3, layerName = paste0("X", 2008:2011))
cov[, COV_a := c(X2008 = -2, X2009 = 0, X2010 = 1, X2011 = 3)[layerName] + c(-0.1, 0, 0.1)[pixel]]

test_that("yearMean centring leaves only each year's differences between pixels", {
  out <- centreGrowthCovariatesByYear(cov)
  expect_equal(out[, mean(COV_a), by = layerName]$V1, rep(0, 4))
  expect_equal(out[order(layerName, pixel)]$COV_a, rep(c(-0.1, 0, 0.1), 4))
  expect_equal(cov$COV_a[1], -2.1) # the input is not changed
})

test_that("meanToEnd uses only the window's source years, so no forecast year's own value", {
  m <- meanGrowthCovariates(cov, 2008, 2010) # transitions 2008-09, 2009-10: source layers X2008, X2009
  expect_equal(m[order(pixel)]$COV_a, c(-1.1, -1, -0.9))
  expect_false("layerName" %in% names(m))
  ## every forecast year, whatever its layerName, gets the same per-pixel mean; a pixel without one gets 0
  dt <- data.table(pixel = c(1L, 3L, 9L), layerName = c("X2010", "X2012", "X2010"), ATKTREES = 1)
  out <- addGrowthCovariates(copy(dt), m)
  expect_equal(out$COV_a, c(-1.1, -0.9, 0))
  ## "observed" still matches by pixel and layerName
  obs <- addGrowthCovariates(copy(dt), cov)
  expect_equal(obs$COV_a, c(0.9, 0, 0))
})
