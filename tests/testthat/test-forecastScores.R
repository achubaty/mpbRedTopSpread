## the scoring functions alone, from the module file (no simInit)
modFile <- test_path("..", "..", "mpbRedTopSpread.R")
exprs <- parse(modFile, keep.source = FALSE)
wanted <- c("pixelName", "predObsMetrics", "forecastWindowCols", "scoreForecasts", "kevanForecastObs",
            "wholeAreaScores")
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
