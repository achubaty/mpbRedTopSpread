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
