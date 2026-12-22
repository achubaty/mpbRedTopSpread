## booneClimateInput: Boone's s is winter survival ("survival", earlier fits) or 1 - survival ("mortality")
modFile <- test_path("..", "..", "mpbRedTopSpread.R")
for (e in parse(modFile, keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]]) %in% c("grow", "booneS", "paramIndex", "kernelParamCount"))
    eval(e, environment())
library(data.table)
## stand-in for the Boone curve: returns the s it was given, so the test sees what grow() passes it
booneFitGrowth <- function(dispersers, climate, HaPerPixel, growthData, p, density, ...) climate

test_that("grow() gives Boone 1 - survival only with booneClimateInput = 'mortality'", {
  dt <- data.table(pixel = 1:2, ATKTREES = c(5, 5), CLIMATE = c(0.1, 0.8))
  sv <- grow(copy(dt), "Boone2011fit", 1, NULL, p = c(0, 0),
             pIdx = paramIndex("Weibull3", list(booneClimateInput = "survival")))
  mo <- grow(copy(dt), "Boone2011fit", 1, NULL, p = c(0, 0),
             pIdx = paramIndex("Weibull3", list(booneClimateInput = "mortality")))
  expect_equal(sv$greenTreesYr_t, c(0.1, 0.8))
  expect_equal(mo$greenTreesYr_t, c(0.9, 0.2))
  no <- grow(copy(dt), "Boone2011fit", 1, NULL, p = c(0, 0),
             pIdx = paramIndex("Weibull3", list(booneClimateInput = "none")))
  expect_equal(no$greenTreesYr_t, c(0, 0))
})
