## Year alignment: layers are green-attack years T; trees attacked in T overwinter to T+1 and fly in T+1
modFile <- test_path("..", "..", "mpbRedTopSpread.R")
for (e in parse(modFile, keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]]) %in% c("yearsCreateDT", "overwinterLayerName", "greenAttackLayerNames"))
    eval(e, environment())
library(data.table)

yn <- function(yrs) data.table(years = yrs, nams = paste0("X", yrs))

test_that("each window's first flight is t0 + 1, and its wind years end at tEnd", {
  w <- data.table(StartTrainingYear = c(2007, 2008, 2009), EndTrainingYear = c(2008, 2010, 2021))
  ## wind for Kevan's years only (2007-2020), as on his data
  out <- yearsCreateDT(w, yearsAndNams = yn(2007:2021), yearsAndNamesForClimate = yn(2007:2020))
  expect_equal(out$t0, c("X2007", "X2008"))       # 2007-2008 no longer needs 2006 wind
  expect_equal(out$tEnd, c("X2008", "X2010"))
  expect_equal(out$tFlight, c("X2008", "X2009"))  # the window ending in 2021 has no 2021 wind: dropped
})

test_that("sources overwinter into the next year's climate layer", {
  expect_equal(overwinterLayerName(c("X2008", "X2020")), c("X2009", "X2021"))
})

test_that("the aerial survey's red-attack year T+1 becomes green-attack year T", {
  expect_equal(greenAttackLayerNames(c("X2010", "X2014")), c("X2009", "X2013"))
})
