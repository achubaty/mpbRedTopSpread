## maxGrowthRate, from the module file (no simInit)
modFile <- test_path("..", "..", "mpbRedTopSpread.R")
for (e in parse(modFile, keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]]) %in% c("grow", "rickerGrowth", "paramIndex", "kernelParamCount"))
    eval(e, environment())
library(data.table)

test_that("grow() caps a cell's growth at maxGrowthRate, after the covariates", {
  dt <- data.table::data.table(pixel = 1:3, ATKTREES = c(10, 100, 0), CLIMATE = 0, COV_a = c(0, 1, 0))
  p <- c(p_growthCov_a = 1, p_growthR0 = log(2), p_growthClimate = 0, p_growthK = 1e9) # R = 2, then x e for COV_a = 1
  pIdx <- list(cov = c(COV_a = 1L))
  un <- grow(data.table::copy(dt), "Ricker", 1, NULL, p, pIdx)
  expect_equal(un$greenTreesYr_t, c(20, 200 * exp(1), 0), tolerance = 1e-6)
  capped <- grow(data.table::copy(dt), "Ricker", 1, NULL, p, c(pIdx, maxGrowthRate = 5))
  expect_equal(capped$greenTreesYr_t, c(20, 500, 0), tolerance = 1e-6)
})

test_that("paramIndex() carries a finite maxGrowthRate and leaves the parameter count alone", {
  a <- paramIndex("Weibull3", list(maxGrowthRate = Inf))
  b <- paramIndex("Weibull3", list(maxGrowthRate = 5))
  expect_null(a$maxGrowthRate)
  expect_equal(b$maxGrowthRate, 5)
  expect_equal(a$nKernelAndExtra, b$nKernelAndExtra)
})
