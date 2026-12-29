## controlOffKevan = "kevanYear": the data hold the attacks left by control (functions from the module files, no simInit)
modDir <- test_path("..", "..")
for (f in c("mpbRedTopSpread.R", "R/objectiveFunctions.R")) for (e in parse(file.path(modDir, f), keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]])[1] %in% c("kevanControlByYear", "uncontrolledFromKevan", "scenarioUncontrolled", "controlShares",
                                     "salyControlFactor", "objFunInner", "windLayer", "immigrantLogLik"))
    eval(e, environment())
library(data.table)

k <- data.table(year = rep(2008:2010, each = 2), infestations = c(10, 10, 40, 60, 50, 150),
                controlled = c(10, 0, 0, 25, 100, 30)) # 2010, cell 1: more controlled than attacked, counted as 50
ctl <- kevanControlByYear(k)

test_that("each layer's share left is 1 - Kevan's share of that year; 1 without a record", {
  left <- suppressMessages(uncontrolledFromKevan(ctl, paste0("X", 2007:2010)))
  expect_equal(left, c(X2007 = 1, X2008 = 0.5, X2009 = 0.75, X2010 = 0.6))
  expect_error(uncontrolledFromKevan(ctl, "X1999"), "no control records")
})

test_that("forecast years use the scenario's share", {
  f <- function(s) unname(scenarioUncontrolled(s, ctl, 2008, 2009, 2010:2011))
  expect_equal(f("none"), c(1, 1))
  expect_equal(f("treatLearnedLastShare"), c(0.75, 0.75))
  expect_equal(f("treatLearned"), rep(1 - 35 / 120, 2))
  expect_equal(f("actualShare"), c(0.6, 1))
  expect_error(f("treatLargest"), "not available")
})

test_that("SALY + control from the trees left: x growth of all attacks per tree left x the share left", {
  left <- c(100, 90, 120); u <- c(0.5, 0.75, 0.6)
  a <- data.table(year = 2008:2010, sumInfestations = left / u)[, sumControlled := sumInfestations * (1 - u)]
  expect_equal(salyControlFactor(a, 2008, 2010, 2), (0.6 * median(c(120 / 100, 200 / 90)))^2)
})

test_that("objFunInner's expected attacks, immigrants included, are multiplied by the target year's share left", {
  r <- terra::rast(nrows = 1, ncols = 3, xmin = 0, xmax = 1500, ymin = 0, ymax = 500, crs = "EPSG:3400", vals = 1)
  names(r) <- "X2009"
  dt <- data.table(layerName = c("X2008", "X2009"), pixel = 1L, ATKTREES = c(4, 3), greenTreesYr_t = c(8, 0))
  run <- function(mode, u = NULL, imm = 1) objFunInner(
    quotedSpread = quote(data.frame(val = c(4, 3, 1))), t0 = "X2008", tEnd = "X2009", tFlight = "X2009",
    rasterTemplate = r, massAttacksDT = dt, p = c(imm, 0), toCells = 1:3, windDirStack = r, windSpeedStack = r,
    omitPastPines = FALSE, mode = mode, likelihoodCells = "allPine",
    pIdx = c(list(immigrants = 1, immigrantDecay = 2), if (!is.null(u)) list(uncontrolled = u)))
  u <- c(X2008 = 0.1, X2009 = 0.6)
  expect_equal(run("predict", u), 0.6 * run("predict"))
  expect_equal(run("fit", u), -round(sum(dnbinom(c(3, 0, 0), mu = 0.6 * (c(4, 3, 1) + 3), size = 0.2, log = TRUE)), 3))
})
