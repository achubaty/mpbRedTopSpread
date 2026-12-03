## The module's metadata is its public contract: a project using this module binds to these
## object names and classes. These are CHARACTERIZATION tests -- they pin today's contract
## so that a change to it has to be deliberate. When a change is intended, update this file
## in the same commit and bump the module version to match.

test_that("module metadata parses", {
  md <- SpaDES.core::moduleMetadata(module = moduleName, path = modulePath)
  expect_type(md, "list")
  expect_identical(md$name, moduleName)
})

test_that("inputs are the expected names and classes", {
  md <- SpaDES.core::moduleMetadata(module = moduleName, path = modulePath)
  inputs <- stats::setNames(md$inputObjects$objectClass, md$inputObjects$objectName)
  expect_identical(
    inputs[order(names(inputs))],
    c(absk                   = "SpatialPolygonsDataFrame",
      climateSuitabilityMaps = "SpatRaster",
      columnsForPixelGroups  = "character",
      massAttacksStack       = "SpatRaster",
      pineMap                = "RasterLayer",
      rasterToMatch          = "RasterLayer",
      windDirStack           = "SpatRaster")
  )
})

test_that("outputs are the expected names and classes", {
  md <- SpaDES.core::moduleMetadata(module = moduleName, path = modulePath)
  outputs <- stats::setNames(md$outputObjects$objectClass, md$outputObjects$objectName)
  expect_identical(
    outputs[order(names(outputs))],
    c(climateSuitabilityMaps            = "RasterStack",
      cohortPixelDataMPBLost            = "data.table",
      fit_mpbSpreadOptimizer            = "list",
      massAttacksDT                     = "data.table",
      massAttacksStack                  = "SpatRaster",
      predictedDT                       = "data.table",
      propPineRas                       = "RasterLayer",
      ROCList                           = "list",
      thresholdAttackTreesMinDetectable = "numeric",
      validationExperiment              = "data.table",
      windDirStack                      = "RasterStack",
      windSpeedStack                    = "RasterStack",
      yearsAndLayerNames                = "data.table")
  )
})

test_that("parameters are the expected names", {
  md <- SpaDES.core::moduleMetadata(module = moduleName, path = modulePath)
  expect_identical(
    sort(md$parameters$paramName),
    c(".plotInitialTime", ".plotInterval", ".plots", ".runName", ".saveInitialTime",
      ".saveInterval", ".useCache", "cachePredict", "colNameForPrediction",
      "coresForPrediction", "coresListForFitting", "dataset",
      "dispersalKernel", "growthInterval", "maxDistance", "minAgeForMPB",
      "p_advectionMag", "p_meanDist", "p_nu", "p_sdDist", "pineSpToUse",
      "quotedSpread", "stemsPerHaAvg", "thresholdPineProportion", "type")
  )
})

test_that("parameters have the expected classes and defaults", {
  md <- SpaDES.core::moduleMetadata(module = moduleName, path = modulePath)
  p <- md$parameters
  classes <- stats::setNames(vapply(p$paramClass, paste, "", collapse = "/"), p$paramName)
  expect_identical(
    classes[order(names(classes))],
    c(`.plotInitialTime` = "numeric",
      `.plotInterval` = "numeric",
      `.plots` = "character",
      `.runName` = "character",
      `.saveInitialTime` = "numeric",
      `.saveInterval` = "numeric",
      `.useCache` = "logical",
      `cachePredict` = "logical",
      `colNameForPrediction` = "character",
      `coresForPrediction` = "integer",
      `coresListForFitting` = "list",
      `dataset` = "character",
      `dispersalKernel` = "character",
      `growthInterval` = "numeric",
      `maxDistance` = "numeric",
      `minAgeForMPB` = "numeric",
      `p_advectionMag` = "numeric",
      `p_meanDist` = "numeric",
      `p_nu` = "numeric",
      `p_sdDist` = "numeric",
      `pineSpToUse` = "character",
      `quotedSpread` = "language",
      `stemsPerHaAvg` = "integer",
      `thresholdPineProportion` = "numeric",
      `type` = "character")
  )

  default <- function(name) p$default[[match(name, p$paramName)]]
  expect_identical(as.vector(default(".plotInitialTime")), 0)
  expect_identical(default(".plotInterval"), 1)
  expect_identical(default(".plots"), "screen")
  expect_null(default(".runName"))
  expect_true(is.na(default(".saveInitialTime")))
  expect_true(is.na(default(".saveInterval")))
  expect_identical(default(".useCache"), FALSE)
  expect_identical(default("cachePredict"), TRUE)
  expect_identical(default("colNameForPrediction"), "ATKTREES")
  expect_identical(default("coresForPrediction"), 10L)
  expect_identical(default("dataset"), "Boone2011")
  expect_identical(default("dispersalKernel"), "Weibull3")
  expect_identical(default("growthInterval"), 1)
  expect_identical(default("maxDistance"), 540000)
  expect_identical(default("minAgeForMPB"), 40)
  expect_identical(default("p_advectionMag"), 5000)
  expect_identical(default("p_meanDist"), 10000)
  expect_identical(default("p_nu"), 1)
  expect_identical(default("p_sdDist"), 1.2)
  expect_identical(default("pineSpToUse"), c("Pinu_con", "Pinu_ban"))
  expect_null(default("quotedSpread"))
  expect_identical(default("stemsPerHaAvg"), 1125L)
  expect_identical(default("thresholdPineProportion"), 0)
  expect_identical(default("type"), "DEoptim")
  ## not pinned (not a short atomic value): coresListForFitting
})
