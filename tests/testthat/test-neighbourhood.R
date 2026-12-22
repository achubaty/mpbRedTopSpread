## growthNeighbourhood's density, from the module file (no simInit)
modFile <- test_path("..", "..", "mpbRedTopSpread.R")
for (e in parse(modFile, keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]]) %in% c("neighbourhoodDispersers", "booneFitGrowth"))
    eval(e, environment())
library(data.table)

test_that("neighbourhoodDispersers is the 3 x 3 mean of attacks less controlled, per layer", {
  r <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 5)
  centre <- terra::cellFromRowCol(r, 3, 3)
  nbr <- terra::cellFromRowCol(r, 3, 4)
  corner <- terra::cellFromRowCol(r, 1, 1)
  dt <- data.table(pixel = c(centre, nbr, corner, centre), ATKTREES = c(9, 18, 4, 1),
                   CONTROLLED = c(0, 9, 0, 0), layerName = c("X2010", "X2010", "X2010", "X2011"))
  out <- neighbourhoodDispersers(copy(dt), r, 3)
  expect_equal(out$NBDISP[1], (9 + 9) / 9)       # itself and the neighbour's 18 - 9 controlled
  expect_equal(out$NBDISP[2], (9 + 9) / 9)
  expect_equal(out$NBDISP[3], 4 / 4)             # a corner has 4 cells in its window
  expect_equal(out$NBDISP[4], 1 / 9)             # another year: only its own layer
})

test_that("booneFitGrowth uses the density for the rate and the cell's own dispersers as the multiplier", {
  skip_if_not_installed("mpbutils")
  gd <- data.frame(year = 1, x = 1)
  local_mocked_bindings(growthFunction = function(logN, climate, dataset, growthData, ...) -0.1 * logN,
                        .package = "mpbutils")
  p <- c(0, 0)
  expect_equal(booneFitGrowth(10, 0, 25, gd, p, density = 50), 10 * exp(-0.1 * log(50 / 25)))
  expect_equal(booneFitGrowth(10, 0, 25, gd, p), 10 * exp(-0.1 * log(10 / 25)))
})
