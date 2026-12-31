
#' Objective function to minimize for mpbRedTopSpread
objFun <- function(p, propPineRas,
                   massAttacksStack, massAttacksDT,
                   quotedSpread,
                   omitPastPines, # p_sdDist,
                   dispersalKernel,
                   maxDistance, windDirStack, windSpeedStack,
                   likelihoodCells, toCellsForFit, HaPerPixel, growDataset, growthData, objFunInner,
                   hostCumDT, pIdx, hostHaPerPixel, seqData, mode = "fit") {

  # DEoptim, when used across a network, inefficiently moves large objects every time
  #   it calls makes an objFun call. Better to move the objects to each node's disk,
  #   then read them in locally from disk --> faster when bandwidth is slow
  if (missing(propPineRas))
    propPineRas <- get("propPineRas", envir = .GlobalEnv)
  if (missing(massAttacksStack))
    massAttacksStack <- get("massAttacksStack", envir = .GlobalEnv)
  if (missing(massAttacksDT))
    massAttacksDT <- get("massAttacksDT", envir = .GlobalEnv)
  if (missing(omitPastPines))
    omitPastPines <- get("omitPastPines", envir = .GlobalEnv)
  # if (missing(p_sdDist))
  #   p_sdDist <- get("p_sdDist", envir = .GlobalEnv)
  if (missing(dispersalKernel))
    dispersalKernel <- get("dispersalKernel", envir = .GlobalEnv)
  if (missing(maxDistance))
    maxDistance <- get("maxDistance", envir = .GlobalEnv)
  if (missing(windDirStack))
    windDirStack <- get("windDirStack", envir = .GlobalEnv)
  if (missing(windSpeedStack))
    windSpeedStack <- get("windSpeedStack", envir = .GlobalEnv)
  if (missing(likelihoodCells))
    likelihoodCells <- get("likelihoodCells", envir = .GlobalEnv)
  if (missing(toCellsForFit))
    toCellsForFit <- get("toCellsForFit", envir = .GlobalEnv)
  if (missing(HaPerPixel))
    HaPerPixel <- get("HaPerPixel", envir = .GlobalEnv)
  if (missing(growDataset))
    growDataset <- get("growDataset", envir = .GlobalEnv)
  if (missing(growthData))
    growthData <- get("growthData", envir = .GlobalEnv)
  if (missing(hostCumDT))
    hostCumDT <- get0("hostCumDT", envir = .GlobalEnv)
  if (missing(pIdx))
    pIdx <- get0("pIdx", envir = .GlobalEnv)
  if (missing(hostHaPerPixel))
    hostHaPerPixel <- get0("hostHaPerPixel", envir = .GlobalEnv)
  if (missing(seqData))
    seqData <- get0("seqData", envir = .GlobalEnv)

  p[1] <- 10^p[1] # DEoptim searches log10(mean distance); see dispersalFitIndiv
  allYears <- names(massAttacksStack)
  ## windDirStack has one layer per transition, its flight year (tEnd: see yearsCreateDT)
  if (terra::nlyr(windDirStack) != length(allYears) - 1)
    stop("windDirStack needs one layer per transition (", length(allYears) - 1, "), not ", terra::nlyr(windDirStack))
  years <- data.frame(
    t0 = allYears[-length(allYears)],
    tEnd = allYears[-1],
    tFlight = names(windDirStack))
  if (!is.null(toCellsForFit)) # likelihoodCells = "allPine": each year's cells, computed once by the caller
    years$toCells <- unname(toCellsForFit[years$tEnd])

  if (!is.null(pIdx$fitHorizon)) { # whole sequences of years, not one transition at a time
    out <- sequencePredict(p, years = years, massAttacksDT = massAttacksDT, rasterTemplate = terra::rast(massAttacksStack[[1]]),
                           seqData = seqData, pIdx = pIdx, growDataset = growDataset, growthData = growthData,
                           HaPerPixel = HaPerPixel, objFunInner = objFunInner, quotedSpread = quotedSpread,
                           propPineRas = propPineRas, windDirStack = windDirStack, windSpeedStack = windSpeedStack,
                           dispersalKernel = dispersalKernel, maxDistance = maxDistance, likelihoodCells = likelihoodCells,
                           omitPastPines = omitPastPines)
    if (identical(mode, "predict")) return(out)
    size <- if (is.null(pIdx$nbSize)) 0.2 else 10^p[[pIdx$nbSize]]
    return(-round(sum(out[, .(ll = sequenceLogLik(obs, pred, size)), by = c("start", "tEnd")]$ll), 3))
  }

  # sampleSizes <- massAttacksDT[, .N, by = "layerName"]
  # keepLayers <- sampleSizes$layerName[sampleSizes$N > 1]
  # years <- years[years$t0 %in% keepLayers & years$tEnd %in% keepLayers,]
  # years$t0
  # years <- years[years$t0 != "X2004", ] # has 1 origin pixel
  maxObjFunValIndiv <- -Inf

  outBig <- purrr::pmap(
    .l = years, # this creates t0 and tEnd because it is a data.frame
    rasterTemplate = terra::rast(massAttacksStack[[1]]),
    # massAttacksStack = massAttacksStack,
    massAttacksDT = massAttacksDT,
    maxDistance = maxDistance,
    p = p, # reps = reps,
    propPineRas = propPineRas,
    quotedSpread = quotedSpread,
    omitPastPines = omitPastPines,
    windDirStack = windDirStack,
    windSpeedStack = windSpeedStack,
    dispersalKernel = dispersalKernel,
    likelihoodCells = likelihoodCells,
    HaPerPixel = HaPerPixel,
    growDataset = growDataset,
    growthData = growthData,
    hostCumDT = hostCumDT, pIdx = pIdx, hostHaPerPixel = hostHaPerPixel,
    mode = mode,
    objFunInner # the function
  )

  if (identical(mode, "predict")) {
    ## each scored cell's expected and observed attacked trees, by tEnd (likelihoodCells = "allPine")
    return(rbindlist(Map(tEnd = years$tEnd, toCells = years$toCells, pred = outBig, function(tEnd, toCells, pred) {
      madt <- massAttacksDT[layerName == tEnd]
      obs <- madt$ATKTREES[match(toCells, madt$pixel)]
      data.table(tEnd = tEnd, pixel = toCells, obs = fifelse(is.na(obs), 0, obs), pred = pred)
    })))
  }
  sum(unlist(outBig), na.rm = TRUE)

}

#' @param ... Any arguments that are used only in the quotedSpread
objFunInner <- function(
  quotedSpread,
  t0, tEnd, tFlight,
  rasterTemplate,
  # massAttacksStack,
  massAttacksDT,
  clNumber = NULL,
  p, toCells,
  windDirStack, windSpeedStack, # the flight year's layers are taken by name; a single layer is used as given
  ...,
  # objFunValOnFail = 1e3,
  omitPastPines,
  mode = c("fit", "predict"),
  likelihoodCells = "attacked",
  HaPerPixel = NULL, # non-NULL: the growth is fitted ("Ricker", "Boone2011fit"), so regrow from p
  growDataset = "Ricker",
  growthData = NULL,
  hostCumDT = NULL, pIdx = NULL, hostHaPerPixel = NULL, # pIdx: paramIndex(); hostCumDT: hostDepletion = "fit"
  hostLeft = NULL # hostDepletion = "fitFraction", predict: each cell's share of its susceptible pine still standing
) {

  mode <- mode[1]
  layerNames <- unique(massAttacksDT$layerName)
  t0LayerNam <- grep(t0, layerNames, value = TRUE)

  massAttacksDTThisYr <- massAttacksDT[layerName %in% t0LayerNam]
  if (!is.null(HaPerPixel))
    massAttacksDTThisYr <- grow(massAttacksDTThisYr, growDataset, HaPerPixel, growthData, p, pIdx)
  # rasterTemplate <- rast(massAttacksStack[[t0]])
  massAttackRasStart <- rasterTemplate
  massAttackRasStart[massAttacksDTThisYr$pixel] <- massAttacksDTThisYr$greenTreesYr_t # note green trees
  totalPropaguleNumber <- sum(massAttacksDTThisYr$greenTreesYr_t)
  starts <- which(massAttackRasStart[] > 0)
  windDirRas <- windLayer(windDirStack, tFlight)
  windSpeedRas <- windLayer(windSpeedStack, tFlight)

  # tEnd
  madtTend <- massAttacksDT[layerName %in% tEnd]# $ATKTREES
  if (missing(toCells)) {
    toCells <- madtTend$pixel
  }
  ## cells not attacked in tEnd score 0 (likelihoodCells = "allPine" passes them in toCells)
  ATKTREESNextYear <- madtTend$ATKTREES[match(toCells, madtTend$pixel)]
  ATKTREESNextYear[is.na(ATKTREESNextYear)] <- 0
  # atksRasNextYr <- massAttacksStack[[tEnd]]
  # }
  # wh <- which(atksRasNextYr[] > 0)
  # atksKnownNextYr <- setDT(list(pixels = whPixelsNextYear, ATKTREES = ATKTREESNextYear))

  # this env has all the list(...), plus inherits the environment(), meaning all the objs & args above

  dots <- list(...)
  if (isTRUE(pIdx$hostFraction) && is.null(hostLeft) && !is.null(hostCumDT))
    hostLeft <- hostLeftFraction(terra::values(dots$propPineRas, mat = FALSE), hostCumDT[layerName == t0],
                                 10^p[[pIdx$host]] * hostHaPerPixel)
  if (!is.null(hostCumDT) && !isTRUE(pIdx$hostFraction)) {
    ## the host left at t0: each cell's pine less its observed attacks so far, at the fitted host per ha
    cum <- hostCumDT[layerName == t0]
    pine <- terra::values(dots$propPineRas, mat = FALSE)
    pine[cum$pixel] <- pmax(0, pine[cum$pixel] - cum$cum / (10^p[[pIdx$host]] * hostHaPerPixel))
    dots$propPineRas <- terra::setValues(terra::rast(dots$propPineRas), pine)
  }
  ll <- list2env(dots)
  out <- as.data.table(eval(quotedSpread, envir = ll))#)

  if (omitPastPines) {

    # layerNames <- names(massAttacksStack)

    namesToStartYears <- layerNames[seq(which(layerNames %in% t0))]
    # unlist them
    mam <- if (length(namesToStartYears) == 1)
      list(massAttacksStack[[namesToStartYears]])
    else
      as.list(massAttacksStack[[namesToStartYears]])
    names(mam) <- namesToStartYears
    massAttacksDTYearsToPres <- lapply(mam, function(x) {
      pixels = which(x[] > 0)
      setDT(list(pixels = pixels, ATKTREES = x[][pixels]))
    })
    massAttacksDTYearsToPres <- rbindlist(massAttacksDTYearsToPres, idcol = "layerName")
  }

  expectedNum <- out$val # * 1125 * prod(res(massAttackRasStart))/1e4
  ## controlOffKevan: the attacks in the data are those left by control, immigrants' included
  left <- if (is.null(pIdx$uncontrolled)) 1 else pIdx$uncontrolled[[paste0("X", sub("^X", "", tEnd))]]
  if (!is.null(pIdx$immigrants)) {
    ## immigrants from outside the study area, on top of the dispersers from inside it: 10^p - 1 trees,
    ##   spread over the scored cells, declining exponentially eastward from the study area's west edge
    xKm <- (terra::xFromCell(rasterTemplate, toCells) - terra::xmin(rasterTemplate)) / 1000
    w <- exp(-p[[pIdx$immigrantDecay]] * xKm)
    ## immigrationByYear: the number differs between years, lognormal (10^p is its median, or a forecast year's draw);
    ##   the fit integrates over each year's unknown number (immigrantLogLik())
    byYear <- !is.null(pIdx$immigrantSd)
    immShare <- w / sum(w)
    if (byYear && identical(mode, "fit")) {
      hl <- left * (if (is.null(hostLeft)) 1 else hostLeft[toCells])
      args <- list(round(ATKTREESNextYear), expectedNum * hl, immShare * hl,
                   if (is.null(pIdx$nbSize)) 0.2 else 10^p[[pIdx$nbSize]],
                   p[[pIdx$immigrants]], p[[pIdx$immigrantSd]])
      return(-round(if (is.null(pIdx$growthSd)) do.call(immigrantLogLik, args) else
        do.call(yearLogLik, c(args, p[[pIdx$growthSd]])), 3))
    }
    expectedNum <- expectedNum + (10^p[[pIdx$immigrants]] - if (byYear) 0 else 1) * immShare
  }
  ## hostDepletion = "fitFraction": a cell's attacks scale with the share of its susceptible pine still standing
  if (!is.null(hostLeft)) expectedNum <- expectedNum * hostLeft[toCells]
  expectedNum <- expectedNum * left

  # Rescale -- we are interested in the distribution, not the absolute values -- maybe?: TODO
  ## "allPine": the post-growth dispersers are distributed by each cell's share, and no more (no multiplier)
  p_rescaler <- if (identical(likelihoodCells, "allPine")) 1 else
    if (mode == "fit") sum(ATKTREESNextYear)/totalPropaguleNumber else 18

  # p_rescaler <- sum(ATKTREESNextYear)/sum(expectedNum)
  # p_rescaler <- p["p_rescaler"]
  # if (is.na(p_rescaler))
  #   p_rescaler <- 1 # 2.2 # was best in one case
  # if (is.na(p_rescaler)) p_rescaler <- 1

  # likelihood
  if (identical(mode, "fit")) {
    nbSize <- if (is.null(pIdx$nbSize)) 0.2 else 10^p[[pIdx$nbSize]]
    ## an attacked cell the model gives no beetles has likelihood 0: the sum is -Inf and the objective Inf,
    ##   which DEoptimIterative refuses (failValue = Inf). Replacing those -Inf with the lowest finite value
    ##   let fits predict 0 for nearly every attacked cell at little cost.
    lll <- dnbinom(round(ATKTREESNextYear), mu = expectedNum*p_rescaler, size = nbSize, log = TRUE)
    objFunVal <- lll

    out <- -round(sum(objFunVal, na.rm = TRUE), 3) # negative so optimizer does minimize
  } else {
    out <- expectedNum*p_rescaler
    # out <- rnbinom(n = length(expectedNum), mu = expectedNum*p_rescaler, size = 0.2)
  }
  return(out)
}

## immigrationByYear: one transition's log likelihood, integrated over its unknown number of immigrants I, where
## log10(I) ~ Normal(m, s). obs: the cells' attacked trees; local: those expected from beetles inside the area; share:
## each cell's share of the immigrants; size: the negative binomial size. The integrand's peak is found first (a coarse
## grid, then optimize()), then 11 points one curvature-sd apart are summed (trapezoid).
immigrantLogLik <- function(obs, local, share, size, m, s) {
  att <- obs > 0
  ll <- function(x) {
    mu <- local + 10^x * share
    sum(dnbinom(obs[att], mu = mu[att], size = size, log = TRUE)) - size * sum(log1p(mu[!att] / size)) +
      dnorm(x, m, s, log = TRUE)
  }
  grid <- sort(c(m, seq(min(m - 4 * s, -2), max(m + 4 * s, 7), length.out = 14)))
  v <- vapply(grid, ll, numeric(1))
  if (!any(is.finite(v))) return(-Inf)
  i <- which.max(v)
  pk <- optimize(ll, grid[c(max(i - 1, 1), min(i + 1, length(grid)))], maximum = TRUE, tol = 1e-3)
  h <- 0.01
  curv <- -(ll(pk$maximum + h) - 2 * pk$objective + ll(pk$maximum - h)) / h^2
  step <- if (is.finite(curv) && curv > 1 / (4 * s^2)) 1 / sqrt(curv) else 2 * s
  l <- vapply(pk$maximum + step * (-5:5), ll, numeric(1))
  max(l) + log(sum(exp(l - max(l)))) + log(step)
}

## growthByYear: as immigrantLogLik(), integrated also over the year's growth: local is multiplied by exp(g), g ~ Normal(0, sg).
## The peak over (g, log10(I)) is found first (a coarse grid, then optim()); then a grid of points one sd apart, along the
## axes of the curvature at the peak, is summed.
yearLogLik <- function(obs, local, share, size, m, s, sg) {
  att <- obs > 0
  oa <- obs[att]; la <- local[att]; sa <- share[att]; l0 <- local[!att]; s0 <- share[!att]
  k <- sum(lgamma(oa + size) - lgamma(oa + 1)) + length(oa) * (size * log(size) - lgamma(size))
  ll <- function(z) { # z: g / sg and (log10(I) - m) / s, standard normal
    G <- exp(z[1] * sg); I <- 10^(m + z[2] * s)
    mu <- G * la + I * sa
    k + sum(oa * log(mu) - (oa + size) * log(mu + size)) - size * sum(log1p((G * l0 + I * s0) / size)) - sum(z^2) / 2 - log(2 * pi)
  }
  ## the immigrants' range reaches the data's, however far the fitted distribution is from it
  grid <- as.matrix(expand.grid(c(-1.5, 0, 1.5), sort(c(0, seq(min(-4, (-2 - m) / s), max(4, (7 - m) / s), length.out = 14)))))
  v <- apply(grid, 1, ll)
  if (!any(is.finite(v))) return(-Inf)
  pk <- optim(grid[which.max(v), ], function(z) { x <- -ll(z); if (is.finite(x)) x else 1e10 }, method = "BFGS", hessian = TRUE)
  e <- eigen(pk$hessian, symmetric = TRUE)
  step <- 1 / sqrt(pmax(e$values, 0.25)) # the prior alone has curvature 1
  u <- as.matrix(expand.grid(-4:4, -4:4)) %*% (step * t(e$vectors))
  l <- apply(sweep(u, 2, pk$par, "+"), 1, ll)
  max(l) + log(sum(exp(l - max(l)))) + sum(log(step))
}

## Forecasts: nYears draws of a yearly random effect. The fitted median and sd come from only nTransitions years, so each
## simulation first draws a sd and a median from their sampling distributions, then the years.
drawYears <- function(nYears, m, s, nTransitions) {
  if (nTransitions < 2) stop("a window with one transition has no year-to-year variation to draw from")
  df <- nTransitions - 1
  sdSim <- s * sqrt(nTransitions / rchisq(1, df)) # s is the maximum likelihood sd (divisor n)
  rnorm(nYears, rnorm(1, m, sdSim / sqrt(nTransitions)), sdSim)
}

## hostDepletion = "fitFraction": each cell's share of its susceptible pine still standing at t0. pine: the cells'
## pine shares (full grid); cum: the cells' observed attacks up to and including t0 (pixel, cum; controlled trees
## count, as they are cut); hostPerCell: the susceptible trees in a cell of full pine (fitted host per ha x ha).
## Cells with no pine in the map have no host to deplete: share 1.
hostLeftFraction <- function(pine, cum, hostPerCell) {
  out <- rep(1, length(pine))
  i <- cum$pixel[is.finite(pine[cum$pixel]) & pine[cum$pixel] > 0]
  c0 <- cum$cum[match(i, cum$pixel)]
  out[i] <- pmax(0, 1 - c0 / (pine[i] * hostPerCell))
  out
}

## The wind of flight year tFlight: the layer named for it, or a single layer as given (validate's forecastWind =
## "meanToEnd" passes one mean layer). windDirStack and windSpeedStack are objFunInner's arguments: before
## 2026-12-23 they fell into `...` and the global stacks were used, whatever the caller passed.
windLayer <- function(stack, tFlight) {
  if (terra::nlyr(stack) == 1) return(stack)
  nam <- grep(tFlight, names(stack), value = TRUE)
  if (length(nam) != 1) stop("windLayer: ", length(nam), " wind layers match flight year ", tFlight)
  stack[[nam]]
}

## fitHorizon: the window's sequences of fitHorizon years (all of its years, if it has fewer), one from each possible start.
## Each begins at a year's observed attacks and runs on the model's own expected attacks, as a forecast does; nothing is
## reset to the data on the way. seqData: cells, the scored cells; climate, each layer's CLIMATE by cell; control, each
## year's share of attacks controlled and mean share in a treated cell (NULL: none in the data). Pine is not depleted, as in
## the one-year fit. Returns start, step, tEnd, pixel, obs and pred.
sequencePredict <- function(p, years, massAttacksDT, rasterTemplate, seqData, pIdx, growDataset, growthData, HaPerPixel,
                            objFunInner, ...) {
  len <- min(pIdx$fitHorizon, NROW(years))
  size <- if (is.null(pIdx$nbSize)) 0.2 else 10^p[[pIdx$nbSize]]
  cells <- seqData$cells
  growFun <- function(d) grow(d, growDataset, HaPerPixel, growthData, p, pIdx)
  out <- list()
  for (s in seq_len(NROW(years) - len + 1)) {
    dt <- data.table::copy(massAttacksDT[layerName == years$t0[s]])
    for (step in seq_len(len)) {
      i <- s + step - 1
      ## the first year grows whole observed trees; after it, expected ones (forecastExpectedGrowth)
      dt <- if (step == 1) growFun(dt) else nbExpectedGrowth(dt, size, growFun)
      pred <- objFunInner(t0 = years$t0[i], tEnd = years$tEnd[i], tFlight = years$tFlight[i], toCells = cells,
                          rasterTemplate = rasterTemplate, massAttacksDT = dt, p = p, pIdx = pIdx, mode = "predict", ...)
      madt <- massAttacksDT[layerName == years$tEnd[i]]
      obs <- madt$ATKTREES[match(cells, madt$pixel)]
      out[[length(out) + 1]] <- data.table(start = years$t0[s], step = step, tEnd = years$tEnd[i], pixel = cells,
                                           obs = fifelse(is.na(obs), 0, obs), pred = pred)
      if (step == len) break
      has <- which(pred > 0)
      dt <- data.table(pixel = cells[has], CLIMATE = seqData$climate[[years$tEnd[i]]][cells[has]], ATKTREES = pred[has],
                       layerName = years$tEnd[i])
      if (!is.null(seqData$control)) {
        ctl <- seqData$control[layerName == years$tEnd[i]]
        if (NROW(ctl)) dt <- treatShare(dt, ctl$shareTreat, ctl$propTreat)
      }
    }
  }
  rbindlist(out)
}

## One predicted year's log likelihood, in two parts. Where the attacks are: negative binomial by cell, with the
## predictions scaled to the observed total. How many: the log ratio of the totals, Laplace, so the sum over years is least
## when the typical (median) error is, and one jump year does not pull every other year up. By cell alone, a small size
## barely penalizes totals that are too high.
sequenceLogLik <- function(obs, pred, size, totalScale = 0.1) {
  tot <- sum(obs)
  if (tot > 0 && sum(pred) == 0) return(-Inf)
  cells <- if (tot > 0) sum(dnbinom(round(obs), mu = pred * tot / sum(pred), size = size, log = TRUE)) else 0
  cells - abs(log1p(sum(pred)) - log1p(tot)) / totalScale - log(2 * totalScale)
}
