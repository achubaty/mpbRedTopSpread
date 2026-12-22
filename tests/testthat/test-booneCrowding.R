## fitBooneCrowding: Boone's crowding coefficient (0.03) is fitted as p_booneLog10Crowding, the last Boone parameter
modFile <- test_path("..", "..", "mpbRedTopSpread.R")
for (e in parse(modFile, keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]]) %in% c("grow", "booneS", "booneFitGrowth", "paramIndex", "kernelParamCount"))
    eval(e, environment())
library(data.table)
growthData <- read.csv(test_path("..", "..", "data", "BooneCurveData2.csv"))
growthData$Year <- c(2000:2005, 2000:2005, 2001:2005, 2002:2005, 2002:2005, 2003:2005)
dt <- data.table(pixel = 1:3, ATKTREES = c(5, 100, 300), CLIMATE = 0)

test_that("fitBooneCrowding is only set for Boone2011fit", {
  expect_true(paramIndex("Weibull3", list(dataset = "Boone2011fit", fitBooneCrowding = TRUE))$booneCrowding)
  expect_null(paramIndex("Weibull3", list(dataset = "Boone2011fit"))$booneCrowding)
  expect_null(paramIndex("Weibull3", list(dataset = "Ricker", fitBooneCrowding = TRUE))$booneCrowding)
})

test_that("p_booneLog10Crowding = log10(0.03) gives Boone's curve; lower crowding lifts dense cells only", {
  pi0 <- paramIndex("Weibull3", list(dataset = "Boone2011fit", booneClimateInput = "none"))
  pi1 <- paramIndex("Weibull3", list(dataset = "Boone2011fit", booneClimateInput = "none", fitBooneCrowding = TRUE))
  g0 <- grow(copy(dt), "Boone2011fit", 25, growthData, p = c(1.5, 0.5), pIdx = pi0)$greenTreesYr_t
  g1 <- grow(copy(dt), "Boone2011fit", 25, growthData, p = c(1.5, 0.5, log10(0.03)), pIdx = pi1)$greenTreesYr_t
  expect_equal(g1, g0)
  g2 <- grow(copy(dt), "Boone2011fit", 25, growthData, p = c(1.5, 0.5, -4), pIdx = pi1)$greenTreesYr_t
  expect_true(all(g2 > g0))
  N <- 10^1.5 * dt$ATKTREES / 25 # the curve's trees/ha
  expect_equal(g2 / g0, exp((0.03 - 1e-4) * N^0.85)) # only the crowding term changes
  expect_gt(g2[3] / g0[3], 10)    # 300 trees in 25 ha: Boone's crowding nearly empties it
})

test_that("booneCrowding fixes the coefficient when it is not fitted; 0 removes the fall at high density", {
  expect_null(paramIndex("Weibull3", list(dataset = "Boone2011fit", booneCrowding = 0.03))$booneCrowdingFixed)
  expect_equal(paramIndex("Weibull3", list(dataset = "Boone2011fit", booneCrowding = 0))$booneCrowdingFixed, 0)
  expect_null(paramIndex("Weibull3", list(dataset = "Boone2011fit", booneCrowding = 0,
                                          fitBooneCrowding = TRUE))$booneCrowdingFixed)
  pi0 <- paramIndex("Weibull3", list(dataset = "Boone2011fit", booneClimateInput = "none"))
  piZ <- paramIndex("Weibull3", list(dataset = "Boone2011fit", booneClimateInput = "none", booneCrowding = 0))
  pi1 <- paramIndex("Weibull3", list(dataset = "Boone2011fit", booneClimateInput = "none", fitBooneCrowding = TRUE))
  gZ <- grow(copy(dt), "Boone2011fit", 25, growthData, p = c(1.5, 0.5), pIdx = piZ)$greenTreesYr_t
  g0 <- grow(copy(dt), "Boone2011fit", 25, growthData, p = c(1.5, 0.5), pIdx = pi0)$greenTreesYr_t
  N <- 10^1.5 * dt$ATKTREES / 25
  expect_equal(gZ / g0, exp(0.03 * N^0.85))
  expect_true(all(diff(gZ / dt$ATKTREES) >= 0)) # per-tree growth never falls with density
})
