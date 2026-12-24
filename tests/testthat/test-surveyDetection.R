## surveyDetection = "kevanYear": surveyDetectionCorrect(), from the module file (no simInit)
modFile <- test_path("..", "..", "mpbRedTopSpread.R")
for (e in parse(modFile, keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]]) %in% "surveyDetectionCorrect")
    eval(e, environment())
library(data.table)

test_that("each year's layer is divided by the survey's share of Kevan's trees that year", {
  st <- terra::rast(nrows = 2, ncols = 2, nlyrs = 3, xmin = 0, xmax = 1000, ymin = 0, ymax = 1000,
                    crs = "EPSG:3400", vals = 0)
  names(st) <- c("X2008", "X2009", "X2010")
  st[[1]][1] <- 5; st[[1]][4] <- 7   # cell 4 is outside Kevan's cells
  st[[2]][1] <- 2; st[[2]][2] <- 4
  st[[3]][2] <- 9                    # no Kevan data in 2010
  ## Kevan's cells: 1 and 2; 2008: 10 trees (survey 5 -> 0.5); 2009: 24 trees (survey 6 -> 0.25)
  xy <- terra::xyFromCell(st, c(1, 2))
  k <- sf::st_as_sf(data.frame(year = rep(2008:2009, each = 2), infestations = c(8, 2, 12, 12),
                               x = rep(xy[, 1], 2), y = rep(xy[, 2], 2)), coords = c("x", "y"), crs = "EPSG:3400")
  out <- surveyDetectionCorrect(st, k)
  expect_equal(names(out), names(st))
  expect_equal(terra::values(out[[1]], mat = FALSE), c(10, 0, 0, 14))
  expect_equal(terra::values(out[[2]], mat = FALSE), c(8, 16, 0, 0))
  expect_equal(terra::values(out[[3]], mat = FALSE), c(0, 9 / 0.375, 0, 0)) # the mean share
})

test_that("it stops when no Kevan cell is in the study area", {
  st <- terra::rast(nrows = 1, ncols = 1, xmin = 0, xmax = 500, ymin = 0, ymax = 500, crs = "EPSG:3400", vals = 1)
  names(st) <- "X2008"
  k <- sf::st_as_sf(data.frame(year = 2008, infestations = 1, x = 9e5, y = 9e5), coords = c("x", "y"), crs = "EPSG:3400")
  expect_error(surveyDetectionCorrect(st, k), "none of Kevan's cells")
})
