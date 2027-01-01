## predictSims(): the seeds of the simulated forecasts
fns <- new.env()
for (e in parse(test_path("..", "..", "mpbRedTopSpread.R"), keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]])[1] %in% c("predictSims", "windowsToSimulate")) eval(e, fns)
fns$rbindlist <- data.table::rbindlist
fns$data.table <- data.table::data.table

test_that("each window has its own seeds, the same in every suppression scenario", {
  fns$predictInner <- function(StartTrainingYear, EndTrainingYear, suppression, colNameForPrediction, simSeed) {
    stopifnot(simSeed <= .Machine$integer.max)
    list(X2017 = data.frame(ATKTREES = simSeed))
  }
  seeds <- function(start, end, suppression = "none")
    fns$predictSims(100, StartTrainingYear = start, EndTrainingYear = end, suppression = suppression,
                    colNameForPrediction = "ATKTREES")$total
  wins <- subset(expand.grid(start = 2007:2019, end = 2008:2020), end > start)
  all <- unlist(Map(seeds, wins$start, wins$end))
  expect_length(all, 100 * nrow(wins))
  expect_false(anyDuplicated(all) > 0)
  expect_identical(seeds(2010, 2016), seeds(2010, 2016, "treatLearnedLastShare"))
})

test_that("with immigration by year, windows with one transition are left out of the simulations", {
  expect_message(rows <- fns$windowsToSimulate(c(2010, 2010, 2012), c(2011, 2012, 2013), TRUE), "2 window")
  expect_identical(rows, 2L)
  expect_silent(all3 <- fns$windowsToSimulate(c(2010, 2010, 2012), c(2011, 2012, 2013), FALSE))
  expect_identical(all3, 1:3)
})
