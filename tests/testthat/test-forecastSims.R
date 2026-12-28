## predictSims(): the seeds of the simulated forecasts
fns <- new.env()
for (e in parse(test_path("..", "..", "mpbRedTopSpread.R"), keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("predictSims"))) eval(e, fns)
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
