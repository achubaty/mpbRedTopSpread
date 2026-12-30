## forecastTypicalGrowth, from the module file (no simInit)
modFile <- test_path("..", "..", "mpbRedTopSpread.R")
for (e in parse(modFile, keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]])[1] %in% c("grow", "rickerGrowth", "growPredict", "typicalGrowth", "cellsThatCanBeAttacked"))
    eval(e, environment())
library(data.table)
values <- terra::values

test_that("the window's factor acts after the growth cap, and the cap still holds", {
  dt <- data.table(pixel = 1:2, ATKTREES = c(10, 100), CLIMATE = 0)
  p <- c(p_growthR0 = log(50), p_growthClimate = 0, p_growthK = 1e9) # far above the cap of 5
  g <- function(...) grow(copy(dt), "Ricker", 1, NULL, p, list(maxGrowthRate = 5, ...))$greenTreesYr_t
  expect_equal(g(), c(50, 500), tolerance = 1e-6)
  expect_equal(g(typicalGrowth = 0.2), c(10, 100), tolerance = 1e-6)
  expect_equal(g(typicalGrowth = 3), c(50, 500), tolerance = 1e-6)
})

test_that("typicalGrowth() makes the median year right, without immigrants", {
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 2000, ymin = 0, ymax = 2000, crs = "EPSG:3400")
  one <- terra::setValues(r, 1)
  obs <- c(X2001 = 10, X2002 = 40, X2003 = 40, X2004 = 800) # x 4, x 1, x 20: the median year is x 4
  dt <- data.table(pixel = 6L, ATKTREES = unname(obs), layerName = names(obs), CLIMATE = 0, greenTreesYr_t = NA_real_)
  stk <- c(one, one, one, one); names(stk) <- names(obs)
  p <- c(p_immigrants = 5, p_growthR0 = log(2), p_growthClimate = 0, p_growthK = 1e9) # the fit doubles every year
  spread <- function(quotedSpread, toCells, massAttacksDT, p, ...) { # every beetle lands; immigrants would add 10^5
    out <- numeric(length(toCells)); out[1] <- sum(massAttacksDT$greenTreesYr_t) + 10^p[["p_immigrants"]] - 1; out
  }
  f <- function(yrs) suppressMessages(typicalGrowth(yrs, dt, p, list(immigrants = 1L), "Ricker", NULL, 1, stk, one, 0.1, one, one, NULL,
                                   "Weibull3", 5000, "allPine", "ATKTREES", 1L, spread))
  expect_equal(f(names(obs)), 2, tolerance = 1e-6)     # median of 4/2, 1/2, 20/2
  expect_equal(f(names(obs)[2:3]), 0.5, tolerance = 1e-6)
})
