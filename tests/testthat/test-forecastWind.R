modFile <- test_path("..", "..", "mpbRedTopSpread.R")
for (e in parse(modFile, keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]]) %in% "meanWind")
    eval(e, environment())

test_that("meanWind averages the wind vector of the flight years up to the end year only", {
  tm <- terra::rast(nrows = 1, ncols = 2, xmin = 0, xmax = 2, ymin = 0, ymax = 1)
  dir <- c(terra::setValues(tm, c(0, 90)), terra::setValues(tm, c(90, 90)), terra::setValues(tm, c(180, 270)))
  sp <- c(terra::setValues(tm, c(2, 1)), terra::setValues(tm, c(2, 3)), terra::setValues(tm, c(100, 100)))
  names(dir) <- names(sp) <- c("X2009", "X2010", "X2011")
  mw <- meanWind(dir, sp, 2010)                       # 2011 is the future: left out
  expect_equal(mw$years, "2009-2010")
  ## cell 1: north 2 and east 2 -> mean (1, 1): 45 degrees, length sqrt(2)
  expect_equal(terra::values(mw$dir, mat = FALSE)[1], 45)
  expect_equal(terra::values(mw$speed, mat = FALSE)[1], sqrt(2))
  ## cell 2: east 1 and east 3 -> east 2
  expect_equal(terra::values(mw$dir, mat = FALSE)[2], 90)
  expect_equal(terra::values(mw$speed, mat = FALSE)[2], 2)
  expect_error(meanWind(dir, sp, 2005), "no wind layer")
})

test_that("objFunInner uses the wind it is given (they fell into ... before), by flight year or as one layer", {
  e <- new.env()
  sys.source(test_path("..", "..", "R", "objectiveFunctions.R"), envir = e)
  expect_true(all(c("windDirStack", "windSpeedStack") %in% names(formals(e$objFunInner))))
  tm <- terra::rast(nrows = 1, ncols = 1, xmin = 0, xmax = 1, ymin = 0, ymax = 1)
  st <- c(terra::setValues(tm, 10), terra::setValues(tm, 20)); names(st) <- c("X2010", "X2011")
  expect_equal(terra::values(e$windLayer(st, "X2011"))[1], 20)
  one <- terra::setValues(tm, 99); names(one) <- "X2000"
  expect_equal(terra::values(e$windLayer(one, "X2011"))[1], 99)
  expect_error(e$windLayer(st, "X2015"), "0 wind layers")
})
