## hostDepletion: forecasts deplete pine stems ("stems", stemsPerHaAvg), not the ~6 attacks per ha of "fixed"
modFile <- test_path("..", "..", "mpbRedTopSpread.R")
for (e in parse(modFile, keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]]) %in% c("forecastHostPerHa", "pinePropDecrease", "pixelName", "pinePropNewName"))
    eval(e, environment())
library(data.table)
library(terra) # pinePropDecrease() calls res() and values(), attached in the module

test_that("forecastHostPerHa takes the stems by default and evaluates the run calibration only for 'fixed'", {
  expect_equal(suppressMessages(forecastHostPerHa("stems", 1125, stop("not evaluated"))), 1125)
  expect_equal(forecastHostPerHa("fixed", 1125, 6.19), 6.19)
  expect_null(forecastHostPerHa("fit", 1125, stop("not evaluated")))
  expect_error(forecastHostPerHa("other", 1125, 6), "hostDepletion")
})

test_that("a hot cell keeps most of its pine with stems as host, and loses all of it with 6 attacks per ha", {
  r <- terra::rast(nrows = 1, ncols = 1, xmin = 0, xmax = 500, ymin = 0, ymax = 500, vals = 0.6) # 25 ha
  hot <- function(host) pinePropDecrease(host, r, data.table(pixel = 1L, ATKTREES = 160), "ATKTREES")[[pinePropNewName]]
  expect_equal(hot(1125), 0.6 * (1 - 160 / (0.6 * 1125 * 25)))
  expect_equal(hot(6.19), 0)
})
