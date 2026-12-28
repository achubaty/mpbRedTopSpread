## the scoring functions alone, from the module file (no simInit)
modFile <- test_path("..", "..", "mpbRedTopSpread.R")
exprs <- parse(modFile, keep.source = FALSE)
wanted <- c("pixelName", "predObsMetrics", "forecastWindowCols", "scoreForecasts", "averagePrecision", "kevanForecastObs",
            "wholeAreaScores", "captureArea", "neighbourTieBreak", "neighbourTieBreakXY",
            "salyControlFactor", "meanRank")
for (e in exprs)
  if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]]) %in% wanted)
    eval(e, environment())
library(data.table)

win <- data.table(NYearsTraining = 2L, StartTrainingYear = 2009L, EndTrainingYear = 2010L,
                  PredictedYear = 2011L, ForecastHorizon = 1L)

test_that("scoreForecasts gives the AUC and Kevan's top-N capture", {
  dt <- cbind(win[rep(1, 4)], pred = c(4, 3, 2, 1), obs = c(10, 0, 5, 0))
  s <- scoreForecasts(dt, topN = c(1, 2, 3))
  expect_equal(s$AUC, 0.75)                 # attacked cells rank 4 and 2 of 4
  expect_equal(s$top1Pct, 100 * 10 / 15)
  expect_equal(s$top2Pct, 100 * 10 / 15)    # the second cell has no attack
  expect_equal(s$top3Pct, 100)
  expect_equal(s$nCells, 4L)
  expect_equal(s$obsTotal, 15)
})

test_that("kevanForecastObs joins his observed infestations of the predicted year", {
  pts <- data.frame(cellID = rep(1:3, 2), year = rep(c(2010L, 2011L), each = 3),
                    infestations = c(9, 9, 9, 1, 0, 2), x = 0, y = 0)
  pts <- sf::st_as_sf(pts, coords = c("x", "y"), crs = 4326)
  fk <- rbind(cbind(win[rep(1, 3)], CellID = 1:3, CCM = c(0.5, 0, 3)),
              cbind(transform(win, PredictedYear = 2012L)[rep(1, 3)], CellID = 1:3, CCM = 1)) # no 2012 data
  out <- kevanForecastObs(fk, pts)
  expect_equal(NROW(out), 3L)
  expect_equal(out[order(CellID)]$obs, c(1, 0, 2))
  expect_equal(out[order(CellID)]$pred, c(0.5, 0, 3))
})

test_that("wholeAreaScores scores every study-area cell of the fit's grid, 0 where no forecast", {
  rtm <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4, crs = "EPSG:3400", vals = 1)
  rtm[c(1, 2, 5, 6)] <- NA                               # the top-left coarse cell is outside the study area
  mas <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 4, ymin = 0, ymax = 4, crs = "EPSG:3400",
                     vals = c(0, 7, 0, 3))
  names(mas) <- "X2011"
  forK <- data.table(StartTrainingYear = 2009L, EndTrainingYear = 2010L, PredictedYear = 2011L,
                     pixel = c(1L, 2L, 4L), CCM = c(100, 5, 1))  # pixel 1 is outside: not scored
  s <- wholeAreaScores(forK, win, mas, rtm, topN = 1)
  expect_equal(s$nCells, 3L)                             # coarse cells 2, 3, 4
  expect_equal(s$obsTotal, 10)
  expect_equal(s$predTotal, 6)
  expect_equal(s$top1Pct, 70)                            # pixel 2 (pred 5) holds 7 of 10
  expect_equal(s$AUC, 1)
  ## a predicted year with no attack layer is dropped
  expect_equal(NROW(wholeAreaScores(forK, transform(win, PredictedYear = 2015L), mas, rtm, 1)), 0L)
})

test_that("captureArea is the area under the capture curve, with ties taken as their expected order", {
  expect_equal(captureArea(c(4, 3, 2, 1), c(10, 0, 5, 0)),
               0.25 * (0 + 2/3) / 2 + 0.25 * (2/3 + 2/3) / 2 + 0.25 * (2/3 + 1) / 2 + 0.25)
  expect_equal(captureArea(rep(0, 10), c(5, rep(0, 9))), 0.5)       # all tied: no skill
  expect_equal(captureArea(c(1, 0, 0, 0), c(0, 3, 0, 0)), 0.75 * (0 + 1) / 2) # a tie of 3 after a miss: a straight line
  expect_true(is.na(captureArea(1:3, c(0, 0, 0))))
  dt <- cbind(win[rep(1, 4)], pred = c(4, 3, 2, 1), obs = c(10, 0, 5, 0))
  expect_equal(scoreForecasts(dt, 1)$captureAUC, captureArea(dt$pred, dt$obs))
})

test_that("neighbourTieBreak keeps last year's order and ranks empty cells by nearby attacks", {
  vals <- rep(0, 49); vals[22] <- 5; vals[28] <- 4      # row 4: a 5 at the west edge, a 4 at the east edge
  r <- terra::rast(nrows = 7, ncols = 7, xmin = 0, xmax = 3500, ymin = 0, ymax = 3500, crs = "EPSG:3400",
                   vals = vals)
  v <- neighbourTieBreak(r, sigma = 1000)
  expect_true(all(v[c(22, 28)] > max(v[-c(22, 28)])))   # attacked cells stay on top
  expect_true(v[22] > v[28])                             # 5 > 4 still
  expect_true(v[23] > v[24] && v[24] > v[25])            # empty cells nearer the 5 rank higher
  expect_true(all(v[-c(22, 28)] > 0))                    # every empty cell gets a tie break
  expect_true(all(abs(v - vals) <= 1e-6 + 1e-12))
  vals[1] <- 300; expect_true(neighbourTieBreak(terra::setValues(r, vals))[1] > 300) # breaks ties at any size
  z <- terra::rast(r); z[] <- 0
  expect_equal(neighbourTieBreak(z), rep(0, 49))
})

test_that("neighbourTieBreakXY matches the raster version on a grid, and works off a grid", {
  vals <- rep(0, 49); vals[22] <- 5; vals[28] <- 4
  r <- terra::rast(nrows = 7, ncols = 7, xmin = 0, xmax = 3500, ymin = 0, ymax = 3500, crs = "EPSG:3400",
                   vals = vals)
  xy <- terra::xyFromCell(r, 1:49)
  v <- neighbourTieBreakXY(xy[, 1], xy[, 2], vals, chunk = 10)
  expect_equal(order(v), order(neighbourTieBreak(r)))  # the raster version cuts the kernel at 3 sd
  expect_true(all(abs(v - vals) <= 1e-6 + 1e-12))
  v2 <- neighbourTieBreakXY(xy[, 1] + runif(49, -0.3, 0.3), xy[, 2], vals) # not an exact grid
  expect_equal(order(v2)[47:49], order(v)[47:49])
  expect_equal(neighbourTieBreakXY(1:3, 1:3, c(0, 0, 0)), c(0, 0, 0))
})

test_that("averagePrecision: 1 when perfect, the share attacked when all tied, ties enter together", {
  expect_equal(averagePrecision(10:1, c(3, 1, rep(0, 8))), 1)
  expect_equal(averagePrecision(rep(0, 10), c(1, rep(0, 9))), 0.1)
  expect_equal(averagePrecision(3:1, c(0, 1, 1)), (1 / 2 + 2 / 3) / 2)
  expect_equal(averagePrecision(c(2, 2, 1), c(0, 1, 0)), 1 / 2)
  expect_true(is.na(averagePrecision(3:1, c(0, 0, 0))))
  dt <- data.table::data.table(NYearsTraining = 1, StartTrainingYear = 2009, EndTrainingYear = 2010, PredictedYear = 2011,
                               ForecastHorizon = 1, pred = 3:1, obs = c(0, 1, 1))
  expect_equal(scoreForecasts(dt, 1)$AUCPR, averagePrecision(dt$pred, dt$obs))
})

test_that("salyControlFactor: uncontrolled share x the window's median growth per uncontrolled tree, each year", {
  ctl <- data.table(year = 2012:2009, sumInfestations = c(60, 100, 120, 100), sumControlled = c(45, 70, 80, 40))
  ## growth per uncontrolled tree: 120/60, 100/40, 60/30 = 2, 2.5, 2; a quarter of the last year's trees are left
  expect_equal(salyControlFactor(ctl, 2009, 2012, 1), 0.25 * 2)
  expect_equal(salyControlFactor(ctl, 2009, 2012, 3), (0.25 * 2)^3)
  expect_equal(salyControlFactor(ctl, 2010, 2011, 1), 0.3 * 2.5) # only the window's own years
  expect_true(is.na(salyControlFactor(ctl, 2008, 2012, 1)))      # no record for 2008
})

test_that("two forecasts together are scored on the mean of their ranks", {
  expect_equal(meanRank(c(0, 0, 5), c(1, 2, 3)), c(1.25, 1.75, 3))
  expect_equal(meanRank(c(1, 2, 3), c(10, 200, 3000)), 1:3) # the size of a forecast does not matter
  rtm <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 4, ymin = 0, ymax = 4, crs = "EPSG:3400", vals = 1)
  mas <- terra::setValues(rtm, c(0, 7, 0, 3)); names(mas) <- "X2011"
  f <- function(pixel, CCM) data.table(StartTrainingYear = 2009L, EndTrainingYear = 2010L, PredictedYear = 2011L,
                                       pixel = pixel, CCM = CCM)
  a <- f(c(1L, 2L), c(2, 1)); b <- f(c(2L, 4L), c(9, 8)) # cells 1-4: ranks 4, 3, 1.5, 1.5 and 1.5, 4, 1.5, 3
  s <- wholeAreaScores(a, win, mas, rtm, topN = 1, forKOther = b)
  expect_equal(s$AUC, predObsMetrics(c(2.75, 3.5, 1.5, 2.25), c(0, 7, 0, 3))$AUC)
  expect_equal(s$top1Pct, 70)
})
