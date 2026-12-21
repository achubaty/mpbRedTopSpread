## conserveDispersers: one source's dispersers sum to 1 over the kernel's reach (mpbutils >= 0.1.3.9006)
modFile <- test_path("..", "..", "mpbRedTopSpread.R")
for (e in parse(modFile, keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]]) %in% c("paramIndex", "kernelParamCount", "weibullShapeScale"))
    eval(e, environment())
sys.source(test_path("..", "..", "R", "quotedSpread.R"), environment())

test_that("conserveDispersers = TRUE: a source's shares sum to 1 over the reach (mixWeibull, wind)", {
  skip_if_not(requireNamespace("mpbutils", quietly = TRUE) && packageVersion("mpbutils") >= "0.1.3.9006")
  r <- terra::rast(nrows = 41, ncols = 41, xmin = 0, xmax = 20500, ymin = 0, ymax = 20500, crs = "EPSG:3400")
  land <- terra::setValues(r, 0); mid <- terra::cellFromRowCol(r, 21, 21); land[mid] <- 1
  xyI <- function(cells) {
    m <- terra::xyFromCell(r, cells)
    matrix(as.integer(floor(m + 0.5)), ncol = 2, dimnames = list(NULL, c("x", "y")))
  }
  args <- list(to = xyI(seq_len(terra::ncell(r))), from = xyI(mid), landscape = land, propPineRas = r,
               dispersalKernel = "mixWeibull", p_advectionMag = 0.2, windSpeed = rep(8, terra::ncell(r)),
               windDir = rep(250, terra::ncell(r)), p_meanDist = 500, p_sdDist = 1.1, p_meanDistLong = 9000,
               p_sdDistLong = 1.2, p_mixShort = 0.4, maxDistance = 5000, perCellShare = TRUE, cellArea = 500^2)
  total <- function(conserve) {
    pIdx <- paramIndex("mixWeibull", list(conserveDispersers = conserve)) # spreadFromArgs() reads it from here
    sum(spreadFromArgs(args)[, "val"])
  }
  expect_lt(total(FALSE), 0.6) # the long part (mean 9 km) cut at 5 km
  expect_equal(total(TRUE), 1, tolerance = 1e-12)
})

test_that("conserveDispersers: other kernels are not corrected, and say so", {
  expect_warning(out <- paramIndex("Exponential", list(conserveDispersers = TRUE)), "only the Weibull kernels")
  expect_null(out$conserveDispersers)
})
