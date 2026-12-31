## fitHorizon, from the module files (no simInit)
for (f in test_path("..", "..", c("mpbRedTopSpread.R", "R/objectiveFunctions.R")))
  for (e in parse(f, keep.source = FALSE))
    if (is.call(e) && identical(e[[1]], as.name("<-")) &&
        as.character(e[[2]])[1] %in% c("grow", "rickerGrowth", "nbExpectedGrowth", "treatShare", "paramIndex", "kernelParamCount",
                                       "sequencePredict", "sequenceLogLik", "fitMetrics", "predObsMetrics"))
      eval(e, environment())
library(data.table)

yrs <- paste0("X", 2001:2004)
years <- data.frame(t0 = yrs[-4], tEnd = yrs[-1], tFlight = yrs[-1])
obs <- c(10, 40, 40, 800)
dt <- data.table(pixel = 6L, ATKTREES = obs, layerName = yrs, CLIMATE = 0, greenTreesYr_t = NA_real_)
p <- c(p_log10NBsize = 2, p_growthR0 = log(2), p_growthClimate = 0, p_growthK = 1e9) # doubles every year
seqData <- list(cells = 5:6, climate = lapply(setNames(yrs, yrs), function(x) rep(0, 16)), control = NULL)
stay <- function(quotedSpread, toCells, massAttacksDT, imm = 0, ...) # every beetle lands where it started, plus immigrants
  c(imm, sum(massAttacksDT$greenTreesYr_t))
run <- function(h, sd = seqData, d = dt, ...)
  sequencePredict(p, years, d, NULL, sd, list(nbSize = 1L, fitHorizon = h), "Ricker", NULL, 1, stay, quotedSpread = NULL, ...)

test_that("a sequence runs on its own predictions; one-year sequences restart from the data", {
  s3 <- run(3)[pixel == 6]
  expect_equal(s3$start, rep("X2001", 3))
  expect_equal(s3$pred, c(20, 40, 80), tolerance = 1e-3)
  expect_equal(s3$obs, obs[-1])
  expect_equal(run(1)[pixel == 6]$pred, 2 * obs[-4], tolerance = 1e-6)
})

test_that("every start is used, and a window shorter than the horizon uses all of its years", {
  s2 <- run(2)[pixel == 6]
  expect_equal(s2$start, rep(c("X2001", "X2002"), each = 2))
  expect_equal(s2$pred, c(20, 40, 80, 160), tolerance = 1e-3)
  expect_equal(run(5), run(3))
})

test_that("each year's control and the immigrants act on the predicted attacks", {
  sd <- modifyList(seqData, list(control = data.table(layerName = "X2002", shareTreat = 0.5, propTreat = 1)))
  expect_equal(run(3, sd)[pixel == 6]$pred, c(20, 20, 40), tolerance = 1e-3)
  expect_equal(run(3, imm = 7)[pixel == 5]$pred, rep(7, 3))
  expect_gt(run(3, imm = 7)[pixel == 6]$pred[3], run(3)[pixel == 6]$pred[3]) # last year's immigrants grow too
})

test_that("the likelihood is best at the observed total, and penalizes too high as much as too low", {
  o <- c(0, 0, 3, 200, 0); pr <- c(1, 1, 4, 100, 1)
  ll <- function(k) sequenceLogLik(o, pr * k * sum(o) / sum(pr), 0.05)
  expect_gt(ll(1), ll(3)); expect_gt(ll(1), ll(1 / 3))
  expect_equal(ll(3), ll(1 / 3), tolerance = 0.01)
  expect_equal(sequenceLogLik(o, 0 * pr, 0.05), -Inf)
  expect_true(is.finite(sequenceLogLik(0 * o, pr, 0.05)))
})

test_that("fitHorizon is off by default, and the metrics are by sequence", {
  expect_null(paramIndex("Weibull3", list(fitHorizon = NA_integer_))$fitHorizon)
  expect_equal(paramIndex("Weibull3", list(fitHorizon = 5L))$fitHorizon, 5L)
  expect_equal(NROW(fitMetrics(run(2))), 4)
})
