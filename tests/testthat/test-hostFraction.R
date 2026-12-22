## hostDepletion = "fitFraction": attacks scale with each cell's share of susceptible pine still standing
modFile <- test_path("..", "..", "mpbRedTopSpread.R")
for (e in parse(modFile, keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]]) %in% c("paramIndex", "kernelParamCount", "forecastHostPerHa"))
    eval(e, environment())
source(test_path("..", "..", "R", "objectiveFunctions.R"), local = environment())
library(data.table)

test_that("hostLeftFraction: 1 - attacks so far / the cell's susceptible host, floored at 0; no pine: 1", {
  pine <- c(0.5, 1, 0, NA, 0.2)
  cum <- data.table(pixel = c(1L, 2L, 3L, 5L), cum = c(25, 10, 7, 1000))
  expect_equal(hostLeftFraction(pine, cum, hostPerCell = 100), c(0.5, 0.9, 1, 1, 0))
})

test_that("fitFraction fits the host and turns the fraction on; the other host options do not", {
  pf <- paramIndex("Weibull3", list(hostDepletion = "fitFraction"))
  expect_false(is.null(pf$host))
  expect_true(pf$hostFraction)
  pfit <- paramIndex("Weibull3", list(hostDepletion = "fit"))
  expect_false(is.null(pfit$host))
  expect_null(pfit$hostFraction)
  expect_null(paramIndex("Weibull3", list(hostDepletion = "stems"))$host)
  expect_null(forecastHostPerHa("fitFraction", 1125, stop("not evaluated")))
})
