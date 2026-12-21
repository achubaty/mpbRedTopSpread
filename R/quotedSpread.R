quotedSpreadWeibull3 <- quote({
  # to <- terra::xyFromCell(massAttacksRas, toCells)
  # from <- terra::xyFromCell(massAttacksRas, starts)
  to <- xyFromCellAsInteger(massAttackRasStart, toCells)
  from <- xyFromCellAsInteger(massAttackRasStart, starts)
  args <- argsSetup(to, from, toCells = toCells,
                    fromCell = starts, distanceFunction, landscape = massAttackRasStart,
                    propPineRas, dispersalKernel, p, clNumber,
                    windSpeedRas, windDirRas, maxDistance)
  args$p_sdDist <- p[3]
  out33 <- spreadFromArgs(args)
  # out33 <- SpaDES.tools::distanceFromEachPoint(
  #   to = to,
  #   from = from,
  #   angles = TRUE,
  #   cumulativeFn = "+",
  #   distFn = distanceFunction,
  #   massAttackRasStart = massAttacksRas,
  #   propPineRas = propPineRas,
  #   dispersalKernel = dispersalKernel,
  #   p_advectionMag = p[2],
  #   p_sdDist = p[3],# p[4], # when there was estimation for p_advectionDir == needed p[4]
  #   cl = clNumber,
  #   windSpeed = windSpeedRas[],
  #   windDir = windDirRas[],
  #   p_meanDist = p[1],# rlnorm(1, log(p[[1]]), log(p[4])),#p_meanDist = rlnorm(1, log(p[[1]]), log(p[[5]])), with estimating p_advectionDir
  #   maxDistance = maxDistance)
  return(out33)
})

quotedSpreadMixWeibull <- quote({
  to <- xyFromCellAsInteger(massAttackRasStart, toCells)
  from <- xyFromCellAsInteger(massAttackRasStart, starts)
  args <- argsSetup(to, from, toCells = toCells,
                    fromCell = starts, distanceFunction, landscape = massAttackRasStart,
                    propPineRas, dispersalKernel, p, clNumber,
                    windSpeedRas, windDirRas, maxDistance)
  args$p_sdDist <- p[3]
  args$p_meanDistLong <- p[1] * 10^p[4]
  args$p_sdDistLong <- p[5]
  args$p_mixShort <- p[6]
  out33 <- spreadFromArgs(args)
  return(out33)
})

quotedSpreadExponential <- quote({
  # to <- terra::xyFromCell(massAttacksRas, toCells)
  # from <- terra::xyFromCell(massAttacksRas, starts)
  to <- xyFromCellAsInteger(massAttackRasStart, toCells)
  from <- xyFromCellAsInteger(massAttackRasStart, starts)
  args <- argsSetup(to, from, toCells = toCells,
                    fromCell = starts,
                    distanceFunction, landscape = massAttackRasStart,
                    propPineRas, dispersalKernel, p, clNumber,
                    windSpeedRas, windDirRas, maxDistance)
  out33 <- do.call(SpaDES.tools::distanceFromEachPoint, args)
  # out33 <- SpaDES.tools::distanceFromEachPoint(
  #   to = to,
  #   from = from,
  #   angles = TRUE,
  #   cumulativeFn = "+",
  #   distFn = distanceFunction,
  #   massAttackRasStart = massAttacksRas,
  #   propPineRas = propPineRas,
  #   dispersalKernel = dispersalKernel,
  #   p_advectionMag = p[2],
  #   cl = clNumber,
  #   windSpeed = windSpeedRas[],
  #   windDir = windDirRas[],
  #   p_meanDist = p[1],# rlnorm(1, log(p[[1]]), log(p[4])),#p_meanDist = rlnorm(1, log(p[[1]]), log(p[[5]])), with estimating p_advectionDir
  #   maxDistance = maxDistance)
  return(out33)
})

quotedSpreadGeneralGamma <- quote({
  # to <- terra::xyFromCell(massAttacksRas, toCells)
  # from <- terra::xyFromCell(massAttacksRas, starts)
  to <- xyFromCellAsInteger(massAttackRasStart, toCells)
  from <- xyFromCellAsInteger(massAttackRasStart, starts)
  args <- argsSetup(to, from, toCells = toCells,
                    fromCell = starts, distanceFunction, landscape = massAttackRasStart,
                    propPineRas, dispersalKernel, p, clNumber,
                    windSpeedRas, windDirRas, maxDistance)
  args$p_sdDist <- p[3]
  args$p_nu = p[4]
  out33 <- do.call(SpaDES.tools::distanceFromEachPoint, args)
  # out33 <- SpaDES.tools::distanceFromEachPoint(
  #   to = to,
  #   from = from,
  #   angles = TRUE,
  #   cumulativeFn = "+",
  #   distFn = distanceFunction,
  #   massAttackRasStart = massAttacksRas,
  #   propPineRas = propPineRas,
  #   dispersalKernel = dispersalKernel,
  #   p_advectionMag = p[2],
  #   p_sdDist = p[3],# p[4], # when there was estimation for p_advectionDir == needed p[4]
  #   cl = clNumber,
  #   windSpeed = windSpeedRas[],
  #   windDir = windDirRas[],
  #   p_meanDist = p[1],# rlnorm(1, log(p[[1]]), log(p[4])),#p_meanDist = rlnorm(1, log(p[[1]]), log(p[[5]])), with estimating p_advectionDir
  #   p_nu = p[4],
  #   maxDistance = maxDistance)
  return(out33)
})


#' @param massAttacksStack A rasterStack object with maps of number of attacked trees per pixel.
predictQuotedSpread <- function(massAttacksDT,
                                dispersalKernel = "Weibull3", colNameForPrediction = "ATKTREES",
                                propPineRas, thresholdPineProportion = 0.0, maxDistance,
                                quotedSpread, p,
                                windDirStack, windSpeedStack, clNumber = NULL, ...) {
  browser()
  if (!compareGeom(# massAttacksStack,
    propPineRas,
    windDirStack,
    windSpeedStack))
    stop("The coarser resolution files need to be all the same resolution")

  nams <- intersect(unique(massAttacksDT$layerName), names(windDirStack))
  names(nams) <- nams
  windDirStk <- windDirStack[[nams]]
  windDirList <- if (nlayers(windDirStk) > 1) raster::unstack(windDirStk) else list(windDirStk)
  windSpeedStk <- windSpeedStack[[nams]]
  windSpeedList <- if (nlayers(windSpeedStk) > 1) raster::unstack(windSpeedStk) else list(windSpeedStk)
  propPineRas <- propPineRas

  # When we are in "predict mode", we don't know the attacks next year ...
  #   so we supply a map of pine
  whTos <- which(propPineRas[] >= thresholdPineProportion)
  atksKnownNextYr <- data.table::data.table(pixels = whTos)

  browser()
  prediction <- mcMap(nam = nams,
                      # massAttacksRas = massAttacksList,
                      windSpeedRas = windSpeedList,
                      windDirRas = windDirList,
                      MoreArgs = list(massAttacksDT),
                      mc.cores = length(nams),
                      function(nam, massAttacksDT, windDirRas, windSpeedRas) {
                        layerName1 <- names(windDirRas)
                        massAttacksDTThisYr <- massAttacksDT[layerName %in% layerName1]

                        massAttacksRas <- raster(windDirRas)
                        massAttacksRas[massAttacksDTThisYr$pixel] <- massAttacksDTThisYr$greenTreesYr_t # note green trees
                        starts <- which(massAttacksRas[] > 0)

                        if (length(starts) && length(whTos)) {
                          message("Predicting ", nam, if (isTRUE(clNumber > 1)) paste0(" with ", clNumber, " cores."))
                          out <- as.data.table(eval(quotedSpread, envir = environment()))
                        } else {
                          out <- list()
                        }
                        return(out)
                      }
  )
  prediction <- rbindlist(prediction, idcol = "layerName")
  save(prediction, file = "before cbind.rda")
  prediction[, `:=`(pixel = cellFromXY(propPineRas, cbind(x, y)))]
  prediction[, predYear := yrNamesPlus1(layerName)]
  setnames(prediction, "val", colNameForPrediction)
  prediction
}



xyFromCellAsInteger <- function(massAttackRasStart, pixels) {
  out <- terra::xyFromCell(massAttackRasStart, pixels)
  cn <- colnames(out)
  out <- matrix(as.integer(floor(out + 0.5)), ncol = 2)
  colnames(out) <- cn
  out
}


## The Weibull kernels' spread in C++, mpbutils::kernelSpreadCpp(): the values of
## SpaDES.tools::distanceFromEachPoint(cumulativeFn = "+") with distanceFunction(), without R work on each
## source's pairs (2026-12-14 profile: 83% of one 343 s ecoregions evaluation was distanceFunction()).
## options(mpbRedTopSpread.kernelCpp = FALSE), or other kernels, use distanceFromEachPoint().
spreadFromArgs <- function(args) {
  ## conserveDispersers (paramIndex()), from objFunInner's pIdx: each source's shares sum to 1 over the reach
  normalize <- isTRUE(get0("pIdx", envir = parent.frame())$conserveDispersers)
  if (!isTRUE(getOption("mpbRedTopSpread.kernelCpp", TRUE)) || !grepl("weib", tolower(args$dispersalKernel))) {
    if (normalize) stop("conserveDispersers = TRUE needs options(mpbRedTopSpread.kernelCpp = TRUE)")
    return(do.call(SpaDES.tools::distanceFromEachPoint, args))
  }
  mix <- !is.null(args$p_mixShort)
  stayHome <- if (is.null(args$p_stayHome)) 0 else as.numeric(args$p_stayHome)
  perCellShare <- isTRUE(args$perCellShare)
  if (!mix && !perCellShare && stayHome > 0) stop("p_stayHome needs perCellShare (likelihoodCells = 'allPine')")
  land <- args$landscape
  xy <- c("x", "y")
  ## as distanceFromEachPoint(): cells from the given coordinates; as distanceFunction(): cell centres for the wind
  fromCell <- terra::cellFromXY(land, args$from[, xy, drop = FALSE])
  toCells <- terra::cellFromXY(land, args$to[, xy, drop = FALSE])
  fromXYc <- terra::xyFromCell(args$propPineRas, fromCell)
  toXYc <- terra::xyFromCell(args$propPineRas, toCells)
  windDir <- args$windDir; windSpeed <- args$windSpeed
  if (length(windDir) > 1) {
    windDir <- windDir[fromCell]
    windSpeed <- windSpeed[fromCell]
  }
  advMag <- as.numeric(args$p_advectionMag)
  pAdvecMagTimesWindSpeed <- advMag * windSpeed
  radWindDir <- (windDir * pi) / 180 # CircStats::rad()
  long <- if (mix) weibullShapeScale(args$p_meanDistLong, args$p_sdDistLong) else
    weibullShapeScale(args$p_meanDist, args$p_sdDist)
  short <- if (mix) weibullShapeScale(args$p_meanDist, args$p_sdDist) else list(shape = NA_real_, scale = NA_real_)
  val <- mpbutils::kernelSpreadCpp(
    fromX = as.numeric(args$from[, "x"]), fromY = as.numeric(args$from[, "y"]),
    toX = as.numeric(args$to[, "x"]), toY = as.numeric(args$to[, "y"]),
    fromXc = fromXYc[, "x"], fromYc = fromXYc[, "y"], toXc = toXYc[, "x"], toYc = toXYc[, "y"],
    fromCell = as.integer(fromCell), toCell = as.integer(toCells),
    fromWeight = as.numeric(terra::values(land, mat = FALSE)[fromCell]),
    advX = rep_len(as.numeric(sin(radWindDir) * pAdvecMagTimesWindSpeed), length(fromCell)),
    advY = rep_len(as.numeric(cos(radWindDir) * pAdvecMagTimesWindSpeed), length(fromCell)),
    advect = advMag > 0, maxDistance = as.numeric(args$maxDistance),
    shape = as.numeric(long$shape), scale = as.numeric(long$scale),
    mixShort = if (mix) as.numeric(args$p_mixShort) else NA_real_,
    shapeShort = as.numeric(short$shape), scaleShort = as.numeric(short$scale),
    perCellShare = perCellShare, cellArea = as.numeric(args$cellArea), stayHome = stayHome,
    normalize = normalize)
  cbind(args$to, val = val)
}

argsSetup <- function(to, from, toCells, fromCell, distanceFunction,
                      landscape, propPineRas, dispersalKernel,
                      p, clNumber, windSpeedRas, windDirRas, maxDistance) {
  list(
    to = to,
    from = from,
    ## no toCells/fromCell: distanceFromEachPoint() gives distFn those itself, per source cell;
    ## passing them here too made distFn get fromCell twice
    angles = TRUE,
    cumulativeFn = "+",
    distFn = distanceFunction,
    landscape = landscape,
    propPineRas = propPineRas,
    dispersalKernel = dispersalKernel,
    p_advectionMag = p[2],
    # p_sdDist = p[3],# p[4], # when there was estimation for p_advectionDir == needed p[4]
    cl = clNumber,
    windSpeed = values(windSpeedRas, mat = FALSE),
    windDir = values(windDirRas, mat = FALSE),
    p_meanDist = p[1],# rlnorm(1, log(p[[1]]), log(p[4])),#p_meanDist = rlnorm(1, log(p[[1]]), log(p[[5]])), with estimating p_advectionDir
    ## pairs beyond the kernel's reach are skipped: see kernelCutoff()
    maxDistance = kernelCutoff(p, dispersalKernel, range(values(windSpeedRas, mat = FALSE), na.rm = TRUE),
                               maxDistance),
    ## objFunInner's likelihoodCells, seen from the quotedSpread being evaluated
    perCellShare = identical(get0("likelihoodCells", envir = parent.frame(), ifnotfound = "attacked"), "allPine"),
    ## objFunInner's pIdx (paramIndex()): the stay-home share, when fitted
    p_stayHome = {pIdx <- get0("pIdx", envir = parent.frame()); if (is.null(pIdx$stayHome)) 0 else p[[pIdx$stayHome]]},
    cellArea = prod(terra::res(landscape)))
}

## The distance beyond which a source contributes nothing that matters: the kernel's 1 - 1e-6 quantile q
## (a tight quantile, because the cells at distance r grow with r: summed over cells, the tail weighs more).
## Wind moves the target point by a*d (a = p_advectionMag * wind speed, d the distance; distanceFunction()),
## so a pair d apart is at least d * |1 - a| apart after advection; beyond q / |1 - a| it is beyond q
## (|1 - a| at its smallest over the sources' wind speeds).
## Never more than `maxDistance`. Weibull and exponential only; other kernels keep `maxDistance`.
kernelCutoff <- function(p, dispersalKernel, windSpeedRange, maxDistance, prob = 1 - 1e-6) {
  k <- tolower(dispersalKernel)
  if (grepl("^mixweib", k)) return(maxDistance)
  q <- if (grepl("weib", k)) {
    ss <- weibullShapeScale(p[1], p[3])
    stats::qweibull(prob, shape = ss$shape, scale = ss$scale)
  } else if (!grepl("twodt|generalgamma", k)) {
    stats::qexp(prob, rate = 1 / p[1])
  } else {
    return(maxDistance)
  }
  a <- p[2] * windSpeedRange # the smallest |1 - a| over the sources' winds
  shrink <- if (a[1] <= 1 && a[2] >= 1) 0 else min(abs(1 - a))
  if (!is.finite(q) || shrink < q / maxDistance) return(maxDistance)
  min(maxDistance, q / shrink)
}
