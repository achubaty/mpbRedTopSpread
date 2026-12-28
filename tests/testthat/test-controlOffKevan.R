## controlOffKevan = "kevanYear": controlFromKevan(), from the module file (no simInit)
modFile <- test_path("..", "..", "mpbRedTopSpread.R")
for (e in parse(modFile, keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]])[1] %in% c("controlFromKevan", "kevanControlCells", "learnControl", "treatLearned"))
    eval(e, environment())
library(data.table)

st <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 5000, ymin = 0, ymax = 5000, crs = "EPSG:3400")
set.seed(1)
## Kevan's cells: 1 to 50, records of 2008 and 2009; bigger cells controlled more often
k <- CJ(cellID = 1:50, year = 2008:2009)
k[, infestations := rpois(.N, 8)]
k[, controlled := ifelse(runif(.N) < plogis(infestations - 8 + (year == 2009)), round(infestations * 0.8), 0)]
k[cellID == 1, `:=`(infestations = 10, controlled = 4)]
k[cellID == 2, `:=`(infestations = 0, controlled = 0)]
pts <- function(k) sf::st_as_sf(cbind(k, terra::xyFromCell(st, k$cellID)), coords = c("x", "y"), crs = "EPSG:3400")
dt <- CJ(layerName = c("X2008", "X2009", "X2010"), pixel = c(1:3, 51:100))
dt[, ATKTREES := rep_len(1:20, .N)]
out <- suppressMessages(controlFromKevan(dt, st, pts(k)))

test_that("his cells get his controlled share of the cell", {
  expect_equal(out[pixel == 1 & layerName != "X2010", CONTROLLED / ATKTREES], c(0.4, 0.4))
  expect_equal(out[pixel == 2, CONTROLLED], c(0, 0, 0)) # he recorded no attack there
})

test_that("the other cells together get his share of that year, larger cells more", {
  for (yr in 2008:2009) {
    share <- k[year == yr, sum(controlled) / sum(infestations)]
    o <- out[pixel > 50 & layerName == paste0("X", yr)]
    expect_equal(o[, sum(CONTROLLED) / sum(ATKTREES)], share, tolerance = 1e-4)
    expect_gt(o[ATKTREES > 10, mean(CONTROLLED / ATKTREES)], o[ATKTREES <= 10, mean(CONTROLLED / ATKTREES)])
  }
  expect_true(all(out$CONTROLLED >= 0 & out$CONTROLLED <= out$ATKTREES))
})

test_that("a year uses that year's records only, and a year without records has no control", {
  k2 <- copy(k)[year == 2009, controlled := 0]
  out2 <- suppressMessages(controlFromKevan(dt, st, pts(k2)))
  expect_equal(out2[layerName == "X2008"], out[layerName == "X2008"])
  expect_true(all(out2[layerName == "X2009", CONTROLLED] == 0))
  expect_true(all(out[layerName == "X2010", CONTROLLED] == 0))
  expect_false("CONTROLLED" %in% names(dt)) # the input is not changed
})
