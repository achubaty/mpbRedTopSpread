## package BioSIM not available on CRAN nor GitHub; needs to be installed as follows:
## install.packages("https://sourceforge.net/projects/repiceasource/files/latest", repos = NULL,  type = "source")
## install.packages("https://sourceforge.net/projects/biosimclient.mrnfforesttools.p/files/latest", repos = NULL,  type = "source")

defineModule(sim, list(
  name = "mpbRedTopSpread",
  description = "Mountain Pine Beetle Red Top Growth Model: Short-run Potential for Establishment, Eruption, and Spread",
  keywords = c("mountain pine beetle, outbreak dynamics, eruptive potential, spread, climate change, twitch response"),
  authors = c(
    person(c("Alex", "M"), "Chubaty", email = "achubaty@for-cast.ca", role = c("aut", "cre")),
    person(c("Eliot", "J B"), "McIntire", email = "eliot.mcintire@canada.ca", role = c("aut")),
    person(c("Barry", "J"), "Cooke", email = "barry.cooke@canada.ca", role = c("aut"))
  ),
  childModules = character(),
  version = numeric_version("0.0.1"),
  spatialExtent = raster::extent(rep(NA_real_, 4)),
  timeframe = as.POSIXlt(c(NA, NA)),
  timeunit = "year",
  citation = list(),
  reqdPkgs = list("achubaty/amc@development",
                  "BioSIM", ##  ## not on CRAN/GitHub; see install info at top of this file
                  "CircStats", "data.table", "DEoptim", "EnvStats",
                  "gamlss", "ggplot2", "gt",
                  "KevanRastello/MPBforecasting@main",
                  "PredictiveEcology/clusters@development (>= 0.0.101)",
                  "PredictiveEcology/SpaDES.core@box (>= 2.1.8.9010)",
                  "PredictiveEcology/forestInputs@development",
                  "PredictiveEcology/LandR@development (>= 1.0.7.9007)",
                  "parallelly",
                  "PredictiveEcology/pemisc@development (>= 0.0.3.9001)",
                  "PredictiveEcology/mpbutils@development (>= 0.1.3.9008)",
                 "PredictiveEcology/spreadEmulator@development (>= 0.0.1.9000)", "optimParallel", "purrr",
                  "quickPlot", "raster", "RColorBrewer",
                  "PredictiveEcology/reproducible@development (>= 3.3.0.9006)", # 9004: no leaked lock fds (#729); 9006: url folder not doubled (#735)
                  "PredictiveEcology/SpaDES.tools@development (>= 2.2.0.9013)",
                  "terra", "tmap"),
  parameters = rbind(
    defineParameter("cachePredict", "logical", TRUE, NA, NA,
                    "The function predictQuotedSpread can be Cached or not; default is TRUE"),
    defineParameter("coarseFactor", "numeric", 4, 1, NA,
                    "Factor by which the rasterToMatch-resolution inputs are aggregated before fitting and predicting; 1: none"),
    defineParameter("colNameForPrediction", "character", "ATKTREES", NA, NA,
                    "The column name in massAttacksDT that contains the values to predict from"),
    defineParameter("coresForPrediction", "integer", 10L, NA, NA,
                    "The number of cores to use for `predictQuotedSpread`. These will be fork cluster cores."),
    defineParameter("dataset", "character", "Boone2011", NA, NA,
                    paste0("Which dataset to use for stand dynamic model fitting.",
                    " One of 'Boone2011' (default), 'Berryman1979_fit', or 'Berryman1979_forced'; or 'Ricker', a",
                    " growth curve fitted with the dispersal kernel: log(R) = p_growthR0 + p_growthClimate * CLIMATE",
                    " - (dispersers per ha) / p_growthK; or 'Boone2011fit', the 'Boone2011' curve calibrated with",
                    " the kernel: its density is 10^p_booneLog10Scale * (dispersers per ha), and p_booneShift is added",
                    " to its log(R).")),
    defineParameter("growthInterval", "numeric", 1, NA, NA, "This describes the interval time between growth events"),
    # defineParameter("p_advectionDir", "numeric", 90, 0, 359.9999,
    #                 "The direction of the spread bias, in degrees from north"),
    # defineParameter("bgSettlingProp", "numeric", 0.1, 0, 1,
    #                 "The proportion of beetles that settle from those that could potentially settle, even if no pine"),
    defineParameter("dispersalKernel", "character", "Weibull3", NA, NA,
                    paste("One of 'Weibull3', 'GeneralizedGamma', 'twodt', 'Exponential', or 'mixWeibull':",
                          "a short Weibull without wind plus a longer one with wind (p_log10LongRatio,",
                          "p_sdDistLong, p_mixShort).")),
    defineParameter("thresholdPineProportion", "numeric", 0.0, 0, 1,
                    paste("The threshold of proportion cover of pine in the pine layer that",
                          "is available to be attacked during predict mode.")),
    defineParameter("minAgeForMPB", "numeric", 40, NA, NA,
                    "The minimum age of tree that a MPB will attack a tree during epidemic phase."),
    defineParameter("maxDistance", "numeric", 1e5, NA, NA,
                    paste("The maximum distance (m) of a source-target dispersal pair, and the upper bound of the fitted",
                          "mean distance. Arrivals from further away are left to immigration. Was 540 km (2025).")),
    defineParameter("quotedSpread", c("language"), NULL, NA, NA,
                    paste("A spread function that is contained within a `quote()`.",
                          "If left at NULL or NA, it will use the module version.")),
    defineParameter("p_advectionMag", "numeric", 5e3, NA, NA,
                    paste("The magnitude of the wind effect on spread.",
                          "This number is multiplied by the wind speed",
                          "(which averages 9.6 km/h in the historical dataset)")),
    defineParameter("p_meanDist", "numeric", 1e4, NA, NA,
                    "Expected dispersal distance (m); ~63% go less than this distance."),
    defineParameter("p_nu", "numeric", 1, NA, NA,
                    "Third parameter in the generalized gamma"),
    # defineParameter("p_rescaler", "numeric", 1, NA, NA,
    #                 "Single scalar that rescales the predicted abundances that result from growMultiYear ",
    #                 "& dispersalFit, so that they match the observed data"),
    defineParameter("p_sdDist", "numeric", 1.2, NA, NA,
                    paste("The dispersion term for the Weibull dispersal kernel:",
                          "contributes to shape and scale parameters;",
                          "sqrt(variance(of the Weibull distribution))")),
    defineParameter("pineAgeSource", "character", "SCANFI", NA, NA,
                    paste("Stand age for pineMinAge on Kevan's data: 'SCANFI' (the map for pineAgeYear) or 'kevan'",
                          "(his data's age column, each year's own; the pine map is their mean over years).")),
    defineParameter("pineAgeYear", "integer", 2010L, 1985L, 2025L,
                    "SCANFI (version 2) year of the stand age map for pineMinAge: 1985 to 2025, every 5 years."),
    defineParameter("pineMinAge", "numeric", 0, 0, NA,
                    paste("On Kevan's data (useKevan NULL): pine in stands younger than this (years, SCANFI stand",
                          "age for pineAgeYear) is no host. 0 uses no age map. Elsewhere mpbPine's pineMinAge does it.")),
    defineParameter("pineSpToUse", "character", c("Pinu_con" , "Pinu_ban"), NA, NA,
                    paste("The 1 or 2 or 3 pine species to use as possible host for MPB.",
                          "There are currently no differentiation by species")),
    defineParameter("scoreTopN", "numeric", 1000, 1, NA,
                    paste("validate: Kevan Rastello's management score (MPBforecasting::get_custom_metric), the",
                          "percent of a forecast year's observed infestations in the scoreTopN cells with the",
                          "highest forecast. Several values give one column each.")),
    defineParameter("suppressionScenarios", "character", c("none", "treatLargest", "treatShare", "treatLearned"), NA, NA,
                    paste("validate: each fitted window is forecast once per scenario (column Suppression in its",
                          "outputs). 'none': no control in forecast years. 'treatLargest': each forecast year the",
                          "most-attacked cells have part of their attacks controlled (no beetles from them): the",
                          "number of cells is the mean of Kevan's treated cells per year in the window's own years,",
                          "scaled by study area; the part is the mean controlled share of his treated cells in",
                          "those years. 'treatShare': each forecast year the same controlled share of a treated",
                          "cell, applied to the most-attacked cells until the controlled attacks reach the share of",
                          "all attacks Kevan controlled in the window's own years; the number of cells grows and",
                          "shrinks with the outbreak. Kevan's area keeps its observed control in the forecast start",
                          "year. Not in the default: 'treatLastShare': as treatShare, with the shares of the forecast start",
                          "year only (the control effort stays as it last was); 'treatLearnedLastShare': that same share of all",
                          "attacks, spread over the cells as 'treatLearned' does, not most-attacked first. 'treatLearnedDrawnShare':",
                          "the same spread, but each later forecast year's share is drawn from the yearly shares of the window's own",
                          "years (in the nForecastSims simulations; the forecast itself uses their mean), so the spread of the",
                          "simulations includes not knowing future control. 'treatLearnedActualShare': the same spread with each",
                          "forecast year's recorded share, to see what knowing it is worth. Counterfactual: 'noControl': no control at all, the forecast",
                          "start year's observed control removed too; 'actualShare': each forecast year Kevan's own",
                          "share for that year (as treatShare, with that year's controlled share of all attacks and",
                          "of a treated cell). Yearly totals of each scenario go to outbreakSize_<run>.csv.")),
    defineParameter("stemsPerHaAvg", "integer", 1125L, NA, NA,
                    paste("The average number of pine stems per ha in the study area.",
                          "Taken from Whitehead & Russo (2005), Cooke & Carroll (2017).")),
    defineParameter("likelihoodCells", "character", "attacked", NA, NA,
                    paste("'attacked': the fit scores only cells attacked the next year, the kernel is a density",
                          "per metre, and attacks are scaled to the observed total in the fit and by 18 in",
                          "prediction. 'allPine': the fit also scores the pine cells that stayed unattacked (as",
                          "0), the same cells prediction scores; the kernel gives each cell's share of a source's",
                          "dispersers; and only the post-growth dispersers (greenTreesYr_t) are distributed,",
                          "with no multiplier.")),
    defineParameter("yearsToExhaustHost", "numeric", c(5, 6), 1, NA,
                    paste("Prediction removes attacked trees from a pixel's host. The host, in the attack data's",
                          "units, is calibrated so a pixel attacked this many years in a row has none left: the",
                          "median of (total attacks / pine share) over the observed runs of that many years.")),
    defineParameter("growthNeighbourhood", "integer", 1L, 1L, NA,
                    paste("Boone2011fit growth: the per-capita rate (Allee effect, crowding) is set by the mean",
                          "dispersers over the n x n cells around each cell (odd n; 3 is the 8 neighbours and itself),",
                          "not by the cell's own; the cell's own dispersers multiply it. 1: the cell's own.")),
    defineParameter("forecastHostDepletion", "logical", TRUE, NA, NA,
                    paste("validate: FALSE forecasts with no pine removed by attacks, neither the observed years up",
                          "to the forecast start nor the forecast years (outputs end in _noDepletion). The fit is",
                          "unchanged.")),
    defineParameter("maxGrowthRate", "numeric", Inf, 1, NA,
                    paste("Boone2011fit / Ricker: the most a cell's beetles can multiply in a year (next year's attacked",
                          "trees per disperser tree, after the shift and the growth covariates), in the fit and in",
                          "forecasts. Boone's own curve peaks at about 1.7; the fitted shift and covariates are not",
                          "bounded. With growthByYear only the forecasts are capped (the year's growth included).",
                          "Inf: no cap.")),
    defineParameter("fitBooneShift", "logical", TRUE, NA, NA,
                    paste("Boone2011fit: FALSE fixes p_booneShift at 0, so growth is Boone's own curve on the fitted",
                          "density scale (p_booneLog10Scale): growth beyond it is left to immigration.")),
    defineParameter("fitBooneCrowding", "logical", FALSE, NA, NA,
                    paste("Boone2011fit: TRUE fits the strength of Boone's crowding term (p_booneLog10Crowding, the",
                          "log10 of its coefficient, Boone's 0.03; -4 to 0), so the collapse at high density is not",
                          "tied to the density scale that sets the Allee rise. FALSE: booneCrowding.")),
    defineParameter("booneCrowding", "numeric", 0.03, 0, NA,
                    paste("Boone2011fit with fitBooneCrowding FALSE: the fixed crowding coefficient. 0.03 is Boone's",
                          "curve, which falls at high density; 0 removes the fall, so growth rises with density and",
                          "levels off (Kevan's data show no fall).")),
    defineParameter("booneClimateInput", "character", "mortality", NA, NA,
                    paste("Boone2011 / Boone2011fit: what Boone's climate term s gets. Boone's curve lowers growth as s",
                          "rises (mpbutils growthFunction(): emigration mortality s * exp(1 - d r)), but CLIMATE is",
                          "BioSIM's winter survival. 'mortality' (the correction): s = 1 - CLIMATE, so harsh winters",
                          "lower growth. 'survival' (the fits before 2026-12-20): s = CLIMATE, so mild winters lowered growth.",
                          "'none': s = 0, no climate effect (Boone's highest curve).")),
    defineParameter("conserveDispersers", "logical", TRUE, NA, NA,
                    paste("TRUE: each source's dispersers sum to 1 over the kernel's reach (maxDistance), with",
                          "mpbutils::kernelSpreadCpp(normalize = TRUE); without it a source sent out 0.2 to 3 times its",
                          "dispersers. Weibull kernels only (the others are not corrected). FALSE: the uncorrected kernel",
                          "of the fits before 2026-12-20.")),
    defineParameter("fitRickerClimate", "logical", TRUE, NA, NA,
                    paste("dataset = 'Ricker': FALSE fixes p_growthClimate at 0 (bounds 0 to 0, as fitBooneShift = FALSE",
                          "does), so the growth has no climate term. With one, forecasts would read the observed",
                          "overwinter climate of the forecast years, which a real forecast cannot know.")),
    defineParameter("forecastWind", "character", "meanToEnd", NA, NA,
                    paste("validate: the wind each forecast year disperses with. 'meanToEnd' (default): the mean",
                          "wind vector (speed x direction) of the flight years up to the window's last year, the",
                          "weather known when the forecast is made. 'observed': each forecast year's own observed",
                          "wind (perfect weather foresight; the forecasts before 2026-12-23).")),
    defineParameter("forecastExpectedGrowth", "logical", TRUE, NA, NA,
                    paste("validate: TRUE (default) grows each cell in forecast years after the first by its",
                          "expected growth over the model's own negative binomial count (mean = the expected attacks,",
                          "size = p_log10NBsize, or 0.2), as the fit grows whole observed trees. FALSE: the forecasts",
                          "before 2026-12-23, which grew the expected attacks themselves, so a cell expected at a",
                          "fraction of a tree fell into the Allee effect and the outbreak's edge died out (Jensen).",
                          "Outputs end in _meanGrowth.")),
    defineParameter("fitHorizon", "integer", NA_integer_, NA, NA,
                    paste("NA: the fit predicts each year from the observed attacks the year before. A number: the fit runs",
                          "sequences of this many years (all of the window's, if it has fewer) from observed attacks on the",
                          "model's own predictions, as the forecasts do, and scores every year of them, by cell and by the",
                          "year's total (sequencePredict(), sequenceLogLik()). likelihoodCells = 'allPine' and a fitted",
                          "growth only.")),
    defineParameter("forecastTypicalGrowth", "logical", FALSE, NA, NA,
                    paste("validate: TRUE multiplies every forecast year's growth by one factor per window: the median, over",
                          "the window's own years, of the observed total / the total the fit predicts for that year from the",
                          "attacks before it, with no immigrants (typicalGrowth()). The fit's likelihood is by cell and barely",
                          "holds the yearly totals. maxGrowthRate still caps the growth. Outputs end in _typicalGrowth.")),
    defineParameter("forecastRounding", "logical", FALSE, NA, NA,
                    paste("validate: FALSE (default) forecasts the expected attacks, as the fit's likelihood uses them,",
                          "and grows every cell with any. TRUE: the forecasts before 2026-12-23, each year's expected",
                          "attacks rounded to whole trees and cells with thresholdAttackTreesMinDetectable (1.4) or fewer",
                          "dropped before growing, so a cell expected below half a tree became 0 and the next year",
                          "started without it. Outputs end in _rounded.")),
    defineParameter("forecastImmigration", "logical", TRUE, NA, NA,
                    paste("validate: FALSE forecasts with no immigrants (p_log10ImmigrantsPlus1 set to 0), a 'no further",
                          "immigration' scenario: a window's fitted immigrants may be a one-off pulse (BC into Kevan's",
                          "area, 2009). Outputs end in _noImmigration. The fit is unchanged.")),
    defineParameter("hostDepletion", "character", "stems", NA, NA,
                    paste("'fitFraction': as 'fit', and a cell's expected attacks are multiplied by the share of",
                          "its susceptible pine still standing (1 - its attacks so far / (pine share x fitted host x",
                          "ha)), in the fit and in forecasts, so the fit learns the host from how attacked cells",
                          "respond. 'stems': the host per ha of full pine is stemsPerHaAvg, the pine stems (the correction,",
                          "2026-12-21). 'fixed' (forecasts before then; outputs end in _hostRuns): it comes from",
                          "yearsToExhaustHost, about 6 attacks per ha in Kevan's area, which emptied the most-attacked",
                          "cells in one forecast year. 'fit': it is fitted with the",
                          "kernel (p_log10HostPerHa, attacks per ha of full pine in the attack data's units): the",
                          "fit removes each cell's observed attacks up to a transition's first year from its pine",
                          "before dispersing, and prediction uses the fitted value. The upper bound means no",
                          "depletion within the data's span.")),
    defineParameter("fitNBsize", "logical", FALSE, NA, NA,
                    paste("TRUE: fit the negative binomial size (p_log10NBsize) with the kernel; FALSE: size 0.2.")),
    defineParameter("stayHome", "logical", FALSE, NA, NA,
                    paste("TRUE: fit the share of a cell's dispersers that stay in it (p_stayHome, 0 to 1), the rest",
                          "spread by the kernel. likelihoodCells = 'allPine' only.")),
    defineParameter("growthCovariates", "character", NA_character_, NA, NA,
                    paste("Columns of Kevan's data (sim$pointsA), e.g. c('cold_tolerance', 'smi'). Each, rescaled by",
                          "growthCovariateScaling, is added to log growth times a fitted coefficient",
                          "(p_growthCov_<name>, -3 to 3), using its value at the source cell in the year the brood",
                          "flies (the next year). NA in the data counts as the centre. Elsewhere than Kevan's data,",
                          "from sim$growthCovariateStacks (mpbClimateData's BioSIM 'cold_tolerance' and 'smi').")),
    defineParameter("growthCovariateScaling", "list",
                    list(cold_tolerance = c(centre = 30, scale = 20), smi = c(centre = 85, scale = 10)), NA, NA,
                    paste("Fixed rescaling of each growthCovariates value, (x - centre) / scale, the same in every",
                          "fit, study area and forecast year, so a fitted coefficient applies to new data. The",
                          "defaults are near the mean and SD of Kevan's data (cold_tolerance: % of larvae surviving",
                          "the winter, mean 29, SD 21; smi: mean 87, SD 12).")),
    defineParameter("controlOnKevan", "character", "cells", NA, NA,
                    paste("On Kevan's data (useKevan NULL): 'cells' (default) takes each cell's controlled trees from his",
                          "records. 'yearShare' spreads them: every attacked cell has his controlled share of that year,",
                          "in the fit and the forecasts (a test of what knowing the controlled cells is worth).")),
    defineParameter("pineOnKevan", "character", "kevan", NA, NA,
                    paste("On Kevan's data (useKevan NULL): 'kevan' (default) uses his pine density; 'pineMap' uses",
                          "sim$pineMap (mpbPine), as off his data.")),
    defineParameter("controlOffKevan", "character", "none", NA, NA,
                    paste("Off Kevan's data (useKevan = FALSE) the attacks are the aerial survey's red trees: those left by",
                          "control, since the crews cut trees before they turn red. They all produce beetles. 'none': control",
                          "is ignored. 'kevanYear': Kevan's controlled share of each year stands in for the area's own; each",
                          "year's expected attacks, in the fit and the forecast, are multiplied by 1 - that year's share.",
                          "Forecast years use the share of the suppression scenario. Needs likelihoodCells = 'allPine'.")),
    defineParameter("surveyDetection", "character", "none", NA, NA,
                    paste("Off Kevan's data (useKevan FALSE): 'kevanYear' divides each year's survey layer by the",
                          "share of Kevan's trees the survey records in his cells that year (his ground counts",
                          "include the survey's points; the survey records 37-98% of his trees a year), so every",
                          "year is on the scale of his counts. Years without his data use the mean share.",
                          "'none' (default): the survey as it is.")),
    defineParameter("growthCovariateCentring", "character", "yearMean", NA, NA,
                    paste("growthCovariates: 'yearMean' (default) subtracts each year's study-area mean from every",
                          "cell's rescaled value, so a coefficient measures only where in the area growth is higher",
                          "or lower; the year-to-year level is left to the growth curve's own terms (booneShift).",
                          "'fixed': growthCovariateScaling's centre only (before 2026-12-24), so a short window's",
                          "coefficient, set by small spatial differences, is applied to large yearly swings.")),
    defineParameter("growthCovariateForecast", "character", "meanToEnd", NA, NA,
                    paste("validate, growthCovariates: the value each forecast year uses. 'meanToEnd' (default): each",
                          "cell's mean over the window's own source years, the climate known when the forecast is",
                          "made. 'observed': each forecast year's own observed value (climate foresight; the",
                          "forecasts before 2026-12-24).")),
    defineParameter("immigration", "logical", FALSE, NA, NA,
                    paste("TRUE: fit immigrants from outside the study area, added to the kernel's dispersers from",
                          "inside it: a number of attacked trees (p_log10ImmigrantsPlus1 = log10(1 + trees); 0 is none)",
                          "spread over the scored cells, declining exponentially eastward from the study area's west",
                          "edge (p_immigrantDecayPerKm; 0 is even). likelihoodCells = 'allPine' only.")),
    defineParameter("immigrationByYear", "logical", FALSE, NA, NA,
                    paste("immigration = TRUE: the number of immigrants is a random effect of the year, lognormal, with",
                          "its median (p_log10ImmigrantsMedian) and sd (p_log10ImmigrantsSd) fitted in each window from",
                          "its own years; FALSE: one number, the same every year. Forecasts use the median; nForecastSims",
                          "draws a number for each forecast year. Needs several transitions to estimate the sd.")),
    defineParameter("growthByYear", "logical", FALSE, NA, NA,
                    paste("TRUE: growth is a random effect of the year too: the attacks from beetles inside the area are",
                          "multiplied by exp(g), g normal with mean 0 and sd p_growthYearSd, fitted in each window from its",
                          "own years. Forecasts use the typical year (g = 0); nForecastSims draws a g for each forecast",
                          "year. Needs immigrationByYear = TRUE.")),
    defineParameter("nForecastSims", "integer", 0L, 0L, NA,
                    paste("validate: this many simulations of each forecast, each year's attacks drawn as negative binomial",
                          "counts and (immigrationByYear, growthByYear) its immigrants and growth from their fitted distributions. The total",
                          "attacked trees per year go to forecastSims_*.csv; 0: none.")),
    defineParameter("seedFits", "character", NA, NA, NA,
                    paste("Run names (folders under the outputs folder) whose best fit for the same window starts",
                          "DEoptim's population, mapped onto this model (no immigrants; a single Weibull as",
                          "mixWeibull's long part alone), so a nested model's optimum is in it from the start.",
                          "Only the same window, never another: each window is fitted independently, to learn how",
                          "window length (data and forecast horizon) affects forecast quality.")),
    defineParameter("initialPopMethod", "character", "random", NA, NA,
                    paste("Where DEoptim's starting population comes from (after any seedFits members): 'random',",
                          "uniform draws between lower and upper; 'emulator', good, spread-out sets found by a",
                          "Gaussian-process emulator search of the objective (spreadEmulator::emulateObjective(), as",
                          "fireSense_spreadFit's), on the fit's cluster: about 1,000-1,600 evaluations.")),
    defineParameter("emulatorControl", "list", list(replicates = FALSE), NA, NA,
                    paste("Settings of the emulator search (initialPopMethod = 'emulator'); what is missing comes",
                          "from spreadEmulator::emulatorDefaults(). replicates = FALSE: the objective has no random",
                          "draws, so a set is never evaluated twice.")),
    defineParameter("fitSeed", "integer", NA, NA, NA,
                    "Random seed for each window's starting population and DEoptim; NA: not set."),
    defineParameter("nCoresNeeded", "integer", 30L, 4L, NA,
                    paste("Workers each fit asks clusters::clusterSetup() for. DEoptim's population size, NP, is",
                          "the number of workers the cluster gets (fewer when cores or memory are short).")),
    defineParameter("itermax", "numeric", 1000, 1, NA,
                    "The most DEoptim generations per fit; deoptimConvergence usually stops it sooner."),
    defineParameter("deoptimConvergence", "list", NULL, NA, NA,
                    paste("Early stop for each fit, as clusters::DEoptimIterative's `convergence` (a list with any of",
                          "`window`, `minGenerations`, `se`, `sdChange`; see clusters::deoptimConvergence()). NULL,",
                          "as in fireSense_spreadFit: the clusters.deoptimConvergence* options, else clusters' defaults",
                          "(window 300, minGenerations 350, se 1, sdChange 0.1).")),
    defineParameter("windowsToFit", "character", NA_character_, NA, NA,
                    "Training windows to fit, e.g. 'X2009_X2010'; NA fits them all."),
    defineParameter("omitTransitions", "character", NA_character_, NA, NA,
                    paste("Year-to-year transitions whose cause is not in the data, e.g. 'X2008_X2009' (immigration",
                          "from outside the study area). Training windows that contain one are neither fitted nor",
                          "forecast.")),
    defineParameter("type", "character", "DEoptim", NA, NA,
                    paste("One of several modes of running this module:",
                          "'DEoptim', 'optim', 'runOnce', 'validate', 'predict' or 'nofit'.")),
    defineParameter(".plots", "character", "screen", NA, NA,
                    "Zero or more of 'screen', 'png', 'pdf', 'raw'. See `?Plots`."),
    defineParameter(".plotInitialTime", "numeric", start(sim), NA, NA,
                    "This describes the simulation time at which the first plot event should occur."),
    defineParameter(".plotInterval", "numeric", 1, NA, NA,
                    "This describes the interval between plot events."),
    defineParameter(".runName", "character", NULL, NA, NA,
                    "An optional name for a specific run."),
    defineParameter("coresListForFitting", "list", list(rep("localhost", parallel::detectCores()/2)), NA, NA,
                    "A list of cores for fitting such as `list(rep('localhost', 30), rep('n181', 30)`",
                    "Each element in the list should be 10x the number of parameters being estimated ",
                    "so, 30 for the kernels with 3 parameters. If the list is length >1, then it ",
                    "will run fittings in parallel, with mc.cores = length(coresListForFitting)"),
    defineParameter(".saveInitialTime", "numeric", NA, NA, NA,
                    "This describes the simulation time at which the first save event should occur"),
    defineParameter(".saveInterval", "numeric", NA, NA, NA,
                    "This describes the interval between save events"),
    defineParameter(".useCache", "logical", FALSE, NA, NA,
                    "Should this entire module be run with caching activated?")
  ),
  inputObjects = bindrows(
    expectsInput("absk", "SpatialPolygonsDataFrame",
                 "Alberta and Saskatchewan provincial boundaries.", sourceURL = NA),
    expectsInput("columnsForPixelGroups", "character",
                 paste("The names of the columns in cohortData that define unique pixelGroups.",
                       "Default is c('ecoregionGroup', 'speciesCode', 'age', 'B')."), sourceURL = NA),
    expectsInput("climateSuitabilityMaps", "SpatRaster",
                 paste("A time series of climatic suitablity RasterLayers,",
                       "each with prefix 'X' and the year, e.g., 'X2010'"), sourceURL = NA),
    expectsInput("growthCovariateStacks", "list",
                 paste("From mpbClimateData: a SpatRaster per growthCovariates value, layers X<year>. Used for",
                       "growthCovariates when not fitting on Kevan's data."),
                 sourceURL = NA),
    expectsInput("massAttacksStack", "SpatRaster",
                 paste("Historical MPB attack maps (number of red attacked trees), layers X<survey year>. Init relabels",
                       "them by green-attack year (survey year - 1)."), sourceURL = NA),
    expectsInput("pineMap", "RasterLayer",
                 "Percent cover maps by species (lodgepole and jack pine).", sourceURL = NA),
    expectsInput("rasterToMatch", "RasterLayer",
                 "template raster for GIS operations.", sourceURL = NA),
    # expectsInput("standAgeMap", "RasterLayer",
    #              "stand age map in study area, default is Canada national stand age map",
    #              sourceURL = paste0("http://ftp.maps.canada.ca/pub/nrcan_rncan/Forests_Foret/",
    #                                 "canada-forests-attributes_attributs-forests-canada/",
    #                                 "2001-attributes_attributs-2001/",
    #                                 "NFI_MODIS250m_2001_kNN_Structure_Stand_Age_v1.tif")),
    expectsInput("windDirStack", "SpatRaster",
                 "SpatRaster of wind maps for every location in the study area",
                 sourceURL = NA)
  ),
  outputObjects = bindrows(
    createsOutput("climateSuitabilityMaps", "RasterStack", "A time series of climatic suitablity RasterLayers, each with previx 'X' and the year, e.g., 'X2010'"),
    createsOutput("cohortPixelDataMPBLost", "data.table",
                    paste("A `cohortPixelData`-like object, but with extra columns: ",
                          "numStems (the estimated number of stems of Pine), ",
                          "BafterMPBKills (the new value for the B for the cohort after MPB attacks are removed), ",
                          "Bloss (the estimated B lost in that cohort after MPB attacks are removed)")),
    createsOutput("massAttacksDT", "data.table", paste("MPB attacked trees, layerName X<green-attack year>, the",
                                                        "year the trees were attacked (the flight year).")),
    createsOutput("massAttacksStack", "SpatRaster",
                  "This will be the same data as the inputted object, but will have a different resolution."),
    createsOutput("windDirStack", "RasterStack",
                  desc = "RasterStack of dominant wind direction maps for every location and year in the study area"),
    createsOutput("windSpeedStack", "RasterStack",
                  desc = "RasterStack of wind speed maps (km/h) for every location and year in the study area"),
    createsOutput("fit_mpbSpreadOptimizer", "list", "The output object from DEoptim"),
    createsOutput("propPineRas", "RasterLayer",
                  paste("Proportion (not percent) cover map of *all* pine. This will",
                        " be the pixel-based sum if there are more than one layer")),
    createsOutput("predictedDT", "data.table",
                  "Similar to massAttacksDT, but with predicted (from the models here) values of ATKTREES"),
    createsOutput("thresholdAttackTreesMinDetectable", "numeric",
                  paste("The number of predicted attacks (post dispersal) per pixel below which ",
                        "it can be considered 'no attack'")),
    createsOutput("validationExperiment", "data.table", "The collection of forecasting validation to run"),
    createsOutput("yearsAndLayerNames", "data.table", "Two columns: years, nams, which ",
                  "indicate which years are in the data and their names in the sim$massAttacksStack"),
    createsOutput("forecastScores", "data.table",
                  paste("validate: out-of-sample scores of each forecast (window x predicted year), also written",
                        "to forecastScores_<.runName>.csv. area 'kevan': on Kevan Rastello's grid against his",
                        "observed infestations; 'whole' (not fitting on his data): every study-area cell of the",
                        "run's grid against the attacks it was fitted on. Forecaster: 'model'; the null models",
                        "'sameAsLastYear', 'sameAsLastYearNeighbours' and 'sameAsLastYearControl' (the neighbours",
                        "map, its total from the control records; 'kevan' only); 'modelAndNeighbours', the mean",
                        "rank of the model and sameAsLastYearNeighbours (no totals).")),
    createsOutput("ROCList", "list", "") ## TODO: DESCRIPTION NEEDED
  )
))

## event types
#   - type `init` is required for initilization

doEvent.mpbRedTopSpread <- function(sim, eventTime, eventType, debug = FALSE) {
  switch(eventType,
         "init" = {
           # do stuff for this event
           sim <- Init(sim)

           # schedule future event(s)
           if (isTRUE(any(c("fit", "DEoptim", "runOnce", "optim", "all") %in% P(sim)$type))) {
             sim <- scheduleEvent(sim, time(sim), "mpbRedTopSpread", "growMultiYear", eventPriority = 2.5)
             sim <- scheduleEvent(sim, time(sim), "mpbRedTopSpread", "dispersalFit", eventPriority = 3.5)
           }
           if (isTRUE(any(c("validate", "all") %in% P(sim)$type))) {
             sim <- scheduleEvent(sim, time(sim), "mpbRedTopSpread", "growMultiYear", eventPriority = 2.5)
             sim <- scheduleEvent(sim, time(sim), "mpbRedTopSpread", "validate", 4.5)
           }
           if (isTRUE(any(c("predict", "all") %in% P(sim)$type))) { # will automatically validate
             # sim <- scheduleEvent(sim, time(sim), "mpbRedTopSpread", "dispersalFit", eventPriority = 3.5) # need to run fit or get Cached object
             sim <- scheduleEvent(sim, time(sim), "mpbRedTopSpread", "growPredict", eventPriority = 5.5)
             sim <- scheduleEvent(sim, end(sim), "mpbRedTopSpread", "validate", 7)
           } else if (isTRUE(any(c("validateAll") %in% P(sim)$type))) {
             sim <- scheduleEvent(sim, end(sim), "mpbRedTopSpread", "validate", 7)
           }

           # sim <- scheduleEvent(sim, P(sim)$.plotInitialTime, "mpbRedTopSpread", "plot", 7.5)
           # sim <- scheduleEvent(sim, P(sim)$.saveInitialTime, "mpbRedTopSpread", "save", .last())
         },
         "growMultiYear" = {
           sim$massAttacksDT <- grow(sim$massAttacksDT, P(sim)$dataset,
                                     mod$HaPerPixel, mod$growthData)
         },
         "growPredict" = {
           browser()
           if (is.null(sim$fit_mpbSpreadOptimizer)) {
             message("A fit_mpbSpreadOptimizer object should probably be supplied")
             optimOutFileList <- dir(outputPath(sim), pattern = "DE", recursive = TRUE, full.names = TRUE)
             DEout <- readRDS(optimOutFileList[[3]])
             DEout <- unlist(DEout, recursive = FALSE)
             sim$fit_mpbSpreadOptimizer <- tail(DEout[[1]], 1)$member$bestmemit
           }

           if (!is.null(sim$cohortData)) {
             message("Using sim$cohortData to change/update the sim$propPineRas, because sim$cohortData is present")
             propPineRas <- propPineFromCD(sim$cohortData, sim$sppEquiv, sim$pixelGroupMap, P(sim)$pineSpToUse) # all cohortData stuff is at full resolution
             propPineRas = terra::project(terra::rast(propPineRas), terra::rast(sim$massAttacksStack), method = "bilinear" )
             sim$propPineRas <- raster::raster(propPineRas)
           }

           browser() # TODO the next function growPredict no longer takes sim as an argument; to fix
           sim$massAttacksDT_t0_1Yr <- growPredict(sim)
           message("Estimated ",
                   format(scientific = TRUE, round(sum(sim$massAttacksDT_t0_1Yr$greenTreesYr_t, na.rm = TRUE), 0)),
                   " source trees ", "in year ", time(sim) + 1)

           if (anyPlotting(Par$.plots)) {
             title <- paste0("Predicted Attack vs. Current Attack, prior to dispersal, year ", time(sim))
             Plots(fn = plot_atkYearByYearPlus1, maDT = sim$massAttacksDT_t0_1Yr, title = title, type = "screen", usePlot = FALSE,
                   filename = file.path(outputPath(sim), "figures", paste0(title)))
           }

           ## growth needs to happen after spread:
           sim <- scheduleEvent(sim, time(sim), "mpbRedTopSpread", "dispersalPredict", eventPriority = 5.5)
         },
         "dispersalPredict" = {
           paramCheckOtherMods(sim, "")
           sim$predictedDT <- dispersalPredict(sim) # this object accumulates years over time
           message("Estimated ",
                   format(scientific = TRUE, round(sum(sim$predictedDT[[colNameForPrediction]], na.rm = TRUE), 0)),
                   " trees attacked after dispersal ", "in year ", time(sim) + 1)
           pcd <- cohortData2PixelCohortData(sim$cohortData, sim$pixelGroupMap)
           pineAttackedRas <- raster(sim$massAttacksStack)
           sim$predictedDT <- sim$predictedDT[sim$predictedDT[[colNameForPrediction]] > 0]
           pineAttackedRas[sim$predictedDT$pixel] <- sim$predictedDT[[colNameForPrediction]]
           pineAttackedRasLg <- raster::raster(terra::project(terra::rast(pineAttackedRas), terra::rast(sim$pixelGroupMap)))
           dt <- data.table(numStemsKilled = pineAttackedRasLg[], pixelIndex = seq(ncell(pineAttackedRasLg)))
           dt <- na.omit(dt)
           pinesInCohortData <- equivalentName(P(sim)$pineSpToUse, sim$sppEquiv,
                                               equivalentNameColumn(levels(sim$cohortData$speciesCode), sim$sppEquiv))

           dt1 <- dt[pcd, on = "pixelIndex", nomatch = 0] # assigns to all cohorts in a pixelIndex
           set(dt1, NULL, "pixelGroup", NULL) # they are no longer valid
           # Until here, the numStemsKilled is theoretical -- it is the number of attacked trees, if there are trees to attack
           #    After this, it is converted to real
           dt1[, propB := B/sum(B), by = "pixelIndex"]
           dt1[, numStems := pmax(1, asInteger(propB * Par$stemsPerHaAvg))] # if B is very low, asInteger can round down to 0 stems --> causes failures below
           set(dt1, NULL, "propB", NULL) # this was just to calculate how many stems of pine there are; not needed further
           set(dt1, which(dt1$age < Par$minAgeForMPB), "numStemsKilled", 0)
           onlyAttackablePines <- which(dt1$speciesCode %in% pinesInCohortData & dt1$age >= Par$minAgeForMPB)
           dt1[onlyAttackablePines, BafterMPBKills := asInteger((1 - numStemsKilled / numStems) * B)]
           dt1[onlyAttackablePines, Bloss := B - BafterMPBKills]
           sim$cohortPixelDataMPBLost <- dt1[onlyAttackablePines]
           message("Estimated ",
                   format(scientific = TRUE, round(sum(sim$cohortPixelDataMPBLost$Bloss, na.rm = TRUE), 0)),
                   " Biomass lost after dispersal ", "in year ", time(sim) + 1)
           dt1[onlyAttackablePines, B := BafterMPBKills]
           set(dt1, NULL, c("BafterMPBKills", "numStems", "Bloss"), NULL)

           # Next step need to rebuild the cohortData, but with new B
           # This is an update join! WTF! https://stackoverflow.com/questions/44433451/r-data-table-update-join
           pcd[dt1[speciesCode %in% pinesInCohortData, c("pixelIndex", "speciesCode", "B")],
               on = c("speciesCode", "pixelIndex"), c("B") := .(i.B)]

           whChanged <- pcd$pixelIndex %in% dt1$pixelIndex
           pcdChanged <- pcd[whChanged]
           pcdUnchanged <- pcd[!whChanged]
           if (!("B" %in% sim$columnsForPixelGroups)) {
             co <- capture.output(dput(union(sim$columnsForPixelGroups, "B")))
             stop("sim$columnsForPixelGroups must use Biomass (B column) because of partial mortality; ",
                  "Please set this object e.g., \n",
                  "sim$columnsForPixelGroups = ", co)
           }
           pgs <- LandR::generatePixelGroups(pcdChanged, sim$columnsForPixelGroups,
                                             maxPixelGroup = max(pcdUnchanged$pixelGroup))
           set(pcdChanged, NULL, c("uniqueComboByRow", "uniqueComboByPixelIndex"), NULL)
           pcdNew <- rbindlist(list(pcdUnchanged, pcdChanged))
           pgm <- makePixelGroupMap(pcdNew, rasterToMatch = sim$rasterToMatch)
           sim$cohortData <- unique(pcd[, -"pixelIndex"], by = sim$columnsForPixelGroups) # need B because partial Pine mortality

           sim <- scheduleEvent(sim, time(sim) + 1, "mpbRedTopSpread", "growPredict", eventPriority = 5.5)
         },
         "dispersalFit" = {
           sim <- dispersalFit(sim)
         },
         "validate" = {
           sim <- Validate(sim)
         },
         "plot" = {
           sim <- plotFn(sim)
           sim <- scheduleEvent(sim, time(sim) + 1, "mpbRedTopSpread", "plot", eventPriority = .last() - 1)
         },
         warning(paste("Undefined event type: '", events(sim)[1, "eventType", with = FALSE],
                       "' in module '", events(sim)[1, "moduleName", with = FALSE], "'", sep = ""))
  )
  return(invisible(sim))
}

dispersalFit <- function(sim) {

  # For non-parallel, uncomment this
  # Par$coresListForFitting <- list(localhost = NA)

  quotedSpread <- getQuotedSpread(Par$dispersalKernel) # need this here, in case source code was updated

  namsForClimate <- names(sim$windDirStack)
  # yearsForClimate <- gsub("[[:alpha:]]*", "", namsForClimate) |> as.integer()
  # yearsAndNamesForClimate <- data.table(years = yearsForClimate, nams = namsForClimate)

  # dataForMPBexpt <- data.frame(Year = mod$yearsAndLayerNames$years, Infestations = 1)
  # sim$validationExperiment <- MPBforecasting::generate_NYearsTraining_ForecastingHorizon(
  #   dataForMPBexpt,
  #   NYearsTraining = c(1, 2, 3, 5),
  #   ForecastHorizons = c(1, 2, 5, 10),
  #   AllAvailableHistory = TRUE) |> as.data.table()
  # sim$validationExperiment <- sim$validationExperiment[StartTrainingYear != EndTrainingYear]
  modelsToRun <- sim$validationExperiment[ModelToFit == 1]
  allYears <- yearsCreateDT(modelsToRun,
                            yearsAndNams = mod$yearsAndLayerNames,
                            yearsAndNamesForClimate = mod$yearsAndNamesForClimate)

  # allYears <- modelsToRun[, .(t0Num = StartTrainingYear, t1Num = EndTrainingYear)]
  # allYears[ , t0 := mod$yearsAndLayerNames$nams[match(allYears$t0Num, mod$yearsAndLayerNames$years)], ]
  # allYears[ , tEnd := mod$yearsAndLayerNames$nams[match(allYears$t1Num, mod$yearsAndLayerNames$years)], ]
  # allYears[ , tEnd := mod$yearsAndLayerNames$nams[match(allYears$t1Num, mod$yearsAndLayerNames$years)], ]
  # allYears[ , tminus1 := yearsAndNamesForClimate$nams[match(allYears$t0Num - 1, yearsAndNamesForClimate$years)], ]
  # allYears <- na.omit(allYears)
  # stopifnot(all(allYears$t1Num == as.integer(gsub("X", "", allYears$tEnd))))
  # stopifnot(all(allYears$t0Num == as.integer(gsub("X", "", allYears$t0))))
  # set(allYears, NULL, c("t1Num", "t0Num"), NULL)

  RNGkind("L'Ecuyer-CMRG")
  coresList <- Par$coresListForFitting
  if (!all(is.na(Par$windowsToFit)))
    allYears <- allYears[paste0(t0, "_", tEnd) %in% Par$windowsToFit]
  ## each element of coresListForFitting fits its share of the windows, all elements at once (forked)
  coresForDF <- rep(names(coresList), length.out = NROW(allYears))
  allYears[, coresId := coresForDF]

  parFun <- setupParFun(coresList)

  dig <- CacheDigest(list(sim$windDirStack, sim$propPineRas,
                          sim$windSpeedStack, sim$rasterToMatch,
                          sim$massAttacksStack))

  stHere <- Sys.time()
  set(allYears, NULL, "dirname", file.path(outputPath(sim), currentModule(sim), DEobjsDir))
  allYearsList <- split(allYears, by = "coresId")
  dirPre <- dir(unique(allYears[["dirname"]]))
  dirPreFull <- dir(unique(allYears[["dirname"]]), full.names = TRUE)

  rms <- c(`outputs/mpbRedTopSpread/DEobjs/DE_SmallSA_wKRdata_X2010_X2012_2025-10-31 16:37:50.rds` = TRUE,
    `outputs/mpbRedTopSpread/DEobjs/DE_SmallSA_wKRdata_X2013_X2015_2025-10-31 16:37:50.rds` = TRUE,
    `outputs/mpbRedTopSpread/DEobjs/DE_SmallSA_wKRdata_X2013_X2016_2025-10-31 16:37:50.rds` = TRUE,
    `outputs/mpbRedTopSpread/DEobjs/DE_SmallSA_wKRdata_X2015_X2016_2025-10-31 16:37:50.rds` = TRUE,
    `outputs/mpbRedTopSpread/DEobjs/DE_SmallSA_wKRdata_X2015_X2017_2025-10-31 16:37:50.rds` = TRUE
  )
  rms <- names(rms)
  keeps <- gsub("^.+\\_(X....\\_X....).+$", "\\1", rms)
  fls <- Map(rmv = keeps, function(rmv) grep(rmv, dirPreFull, value = TRUE))
  if (FALSE) {
    Map(fr = fls, function(fr) unlink(fr))
  }

  fitdataRanges <- parFun(
    allYearsList,
    # mc.cores = length(allYearsList),
    # mc.preschedule = FALSE, # Because there are exactly the number as there are elements in list, this is irrelevant
    FUN = function(allYears) { #}, idOuter) {
      outs <- list() # collect outputs
      dfList <- purrr::pmap(allYears, coresList = coresList, # id = seq_along(coresList),
                            function(t0, tEnd, tFlight, coresId, coresList, dirname) {
                              cores <- coresList[[coresId]]
                              # dirname <- coresList[[coresId]]
                              keepLayers <- mod$yearsAndLayerNames$nams[grep(t0, mod$yearsAndLayerNames$nams):grep(tEnd, mod$yearsAndLayerNames$nams)]
                              ## one wind layer per transition: its flight year, t0+1 to tEnd
                              keepLayersClimate <- namsForClimate[grep(tFlight, namsForClimate):grep(tEnd, namsForClimate)]

                              start <- head(keepLayers, 1)
                              end <- tail(keepLayers, 1)
                              doing <- paste0(start, " to ", end)
                              print(paste0("Starting ", doing))
                              ## only the model's parameters: which hosts or windows run does not change a fit's Cache key
                              params <- P(sim)[setdiff(names(P(sim)), c("coresListForFitting", "coresForPrediction",
                                                                        "windowsToFit", "omitTransitions", "nForecastSims"))]
                              params$type <- "fit"
                              params$uncontrolledShare <- mod$uncontrolledShare # controlOffKevan; else NULL
                              for (i in 1:2) {
                                df <- dispersalFitIndiv(quotedSpread = quotedSpread,
                                                        propPineRas = sim$propPineRas, studyArea = sim$studyArea,
                                                        massAttacksDT = sim$massAttacksDT[layerName %in% keepLayers],
                                                        massAttacksStack = sim$massAttacksStack[[keepLayers]],
                                                        growthData = mod$growthData,
                                                        hostCumDT = if (Par$hostDepletion %in% c("fit", "fitFraction"))
                                                          hostCumAttacks(sim$massAttacksDT, Par$colNameForPrediction),
                                                        seedMembers = seedMembersFor(Par$seedFits, dirname(outputPath(sim)),
                                                                                     start, end),
                                                        maxDistance = P(sim)$maxDistance,
                                                        params = params,
                                                        windDirStack = sim$windDirStack[[keepLayersClimate]],
                                                        windSpeedStack = sim$windSpeedStack[[keepLayersClimate]],
                                                        climateSuitabilityMaps = if (!is.na(Par$fitHorizon))
                                                          sim$climateSuitabilityMaps,
                                                        rasterToMatch = sim$rasterToMatch,
                                                        # bgSettlingProp = P(sim)$bgSettlingProp,
                                                        dispersalKernel = P(sim)$dispersalKernel,
                                                        type = params$type,
                                                        paths = paths(sim),
                                                        figurePath = file.path(figurePath(sim), Par$.runName),
                                                        cores = cores,
                                                        .runName = paste0(Par$.runName, "_", head(keepLayers, 1), "_", tail(keepLayers, 1)),
                                                        # currentTime = time(sim),
                                                        reqdPkgs = reqdPkgs(module = currentModule(sim),
                                                                            modulePath = modulePath(sim))[[currentModule(sim)]]
                                ) |> Cache(.cacheExtra = c(list(keepLayers, dig, objFunInner, objFun), if (!is.na(Par$fitHorizon))
                                             list(sequencePredict, sequenceLogLik)), # objective changes refit
                                           omitArgs = c("rasterToMatch", "propPinRas", "massAttacksDT", "hostCumDT",
                                                        "windDirStack", "windSpeedStack", "massAttacksStack",
                                                        "massAttacksDT", "cores", "paths", "climateSuitabilityMaps"))
                                stToEn <- paste0(start, "_", end)
                                if (any(sapply(df, function(DE) DE$member$bestvalit) == 0)) {
                                # if (stToEn %in% keeps) {
                                  cc(ask = FALSE)
                                  clearCache(userTags = paste0("DEoptimForCache_SmallSA_wKRdata_", stToEn), ask = FALSE)
                                  # paste0("DEoptimForCache_SmallSA_wKRdata_", stToEn)
                                  # browser()
                                } else {
                                  break
                                }
                              }

                              uniqueNam <- paste(tFlight, t0, tEnd, sep = "_")
                              outs[[uniqueNam]] <<- df

                              fns <- makeDEoptimFilename(dirname, Par$.runName, start, end, stHere)
                              # DEoutputFilenameNoTime <- file.path(dirname, paste0(paste("DE", Par$.runName, start, end, sep = "_")))
                              # DEoutputFilename <- paste0(paste(DEoutputFilenameNoTime, round(stHere, 0), sep = "_"), ".rds")
                              messageColoured("Saving DE outputs to: ", fns[["filename"]], colour = "yellow")
                              dir.create(dirname(fns[["filename"]]), recursive = TRUE, showWarnings = FALSE)
                              saveRDS(df, file = fns[["filename"]]) |> Cache(useCache = file.exists(fns$filenameNoTime[1]),
                                                                            omitArgs = "file")
                              if (!is.null(fm <- attr(df, "fitMetrics"))) {
                                fm <- cbind(window = stToEn, bestval = df[[length(df)]]$optim$bestval, fm)
                                ## beside DEobjs, not in it: Validate reads every file there that matches the run name
                                fmDir <- file.path(dirname(dirname(fns[["filename"]])), "fitMetrics")
                                dir.create(fmDir, showWarnings = FALSE)
                                fwrite(fm, file.path(fmDir, sub("\\.rds$", ".csv", basename(fns[["filename"]]))))
                                messageColoured("Fit metrics (in-sample) for ", stToEn, ":\n",
                                                paste(capture.output(print(fm, digits = 3)), collapse = "\n"),
                                                colour = "yellow")
                              }
                              print(paste0("Done ", doing))
                              df
                            })
      DEoutputFilenameAll <- file.path(outputPath(sim), currentModule(sim), DEobjsDir,
                                       paste0(paste("DE", Par$.runName, sample(10000, 1), round(Sys.time(), 0), sep = "_"), ".rds"))
      if (grepl("DE_SmallSA_wKRdata_X2010_X2012", DEoutputFilenameAll))
        browser()
      saveRDS(outs, file = DEoutputFilenameAll)
      return(outs)
    })

  dirPost <- dir(unique(allYears[["dirname"]]))
  if (FALSE) {
    files <- file.path(unique(allYears$dirname), setdiff(dirPost, dirPre))
    files <- grep("X", files, value = TRUE)
    ll <- Map(file = files, function(file)  {
      DEout <- readRDS(file)
      sapply(DEout, function(x) x$member$bestvalit)
    })
    rr <- sapply(ll, function(x) any(x == 0))
    rr[rr]
  }
  ## mcmapply returns a forked group's error as a try-error string; stop with it rather than fail on it below
  failed <- vapply(fitdataRanges, inherits, logical(1), "try-error")
  if (any(failed))
    stop("Fitting failed in coresListForFitting group(s) ", paste(names(allYearsList)[failed], collapse = ", "), ":\n",
         paste(unlist(fitdataRanges[failed]), collapse = "\n"))
  dispDist <- lapply(fitdataRanges, function(df) df[[length(df)]]$optim$bestmem[1]) |> do.call(args = _, c)
  try(hist(dispDist)) # will fail if figure window is too small in Rstudio

  sim
}

.inputObjects <- function(sim) {
  cacheTags <- c(currentModule(sim), "function:.inputObjects")
  cPath <- cachePath(sim)
  dPath <- asPath(getOption("reproducible.destinationPath", dataPath(sim)), 1)
  if (getOption("LandR.verbose", TRUE) > 0)
    message(currentModule(sim), ": using dataPath '", dPath, "'.")

  #mod$prj <- paste("+proj=aea +lat_1=47.5 +lat_2=54.5 +lat_0=0 +lon_0=-113",
  #                 "+x_0=0 +y_0=0 +datum=NAD83 +units=m +no_defs +ellps=GRS80 +towgs84=0,0,0")
  mod$prj <- paste("+proj=lcc +lat_1=49 +lat_2=77 +lat_0=0 +lon_0=-95",
                   "+x_0=0 +y_0=0 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs")

  ## load study area
  if (!suppliedElsewhere("studyArea")) {
    sim$studyArea <- mpbStudyArea(ecoregions = c(112, 120, 122, 124, 126), mod$prj,
                                  cPath, dPath)
  }

  ## raster to match
  if (!suppliedElsewhere("rasterToMatch", sim)) {
    sim$rasterToMatch <- Cache(
      LandR::prepInputsLCC,
      year = 2005,
      destinationPath = dPath,
      studyArea = sf::as_Spatial(sim$studyArea)
    )
  }

  ## stand age map
  # if (!suppliedElsewhere("standAgeMap", sim)) {
  #   sim$standAgeMap <- LandR::prepInputsStandAgeMap(
  #     startTime = 2010,
  #     ageUrl = na.omit(extractURL("standAgeMap")),
  #     destinationPath = dPath,
  #     studyArea = sim$studyArea,
  #     rasterToMatch = sim$rasterToMatch,
  #     userTags = c("stable", currentModule(sim)) ## TODO: does this need rasterToMatch? it IS rtm!
  #   )
  #   sim$standAgeMap[] <- asInteger(sim$standAgeMap[])
  # }

  if (!suppliedElsewhere("windDirStack", sim)) {
    stop("Please use mpbClimateData module")
  }

  if (!suppliedElsewhere("columnsForPixelGroups", sim)) {
    sim$columnsForPixelGroups <- LandR::columnsForPixelGroups
  }

  return(invisible(sim))
}

### initilization
Init <- function(sim) {

  if (is.null(sim$thresholdAttackTreesMinDetectable)) {
    sim$thresholdAttackTreesMinDetectable <- 1.4
  }

  cr <- terra::compareGeom(sim$rasterToMatch, sim$massAttacksStack, sim$pineMap)
  if (!isTRUE(cr))
    stop("Rasters sim$rasterToMatch, sim$massAttacksStack, sim$pineMap must all have same metadata; they do not")


  # AGGREGATE FROM HERE
  if (nzchar(Filenames(sim$pineMap)))
    sim$pineMap[] <- sim$pineMap[]

  ## use 1125 trees/ha, per Whitehead & Russo (2005), Cooke & Carroll (2017)
  MAXTREES <- P(sim)$stemsPerHaAvg * prod(res(sim$pineMap)) / 100^2 ## TODO: round this?

  ## asymmetric spread (biased eastward)
  # lodgepole pine and jack pine together
  mv <- maxFn(sim$pineMap)
  propPineRas <- rast(sim$pineMap)
  propPineRas[] <- if (mv > 1) {
    sim$pineMap[] / 100 ## much faster than calc; ## TODO: allow different params per species
  } else {
    sim$pineMap[]
  }

  nas <- is.na(propPineRas[])
  propPineRas[nas] <- 0

  nams <- names(sim$massAttacksStack)
  rasCoarse <- coarseRaster(sim$massAttacksStack, fact = Par$coarseFactor)

  resRatio <- res(rasCoarse)[1]/res(sim$climateSuitabilityMaps)[1]
  sim$massAttacksStack <- Cache(terra::aggregate, sim$massAttacksStack,
                                res(rasCoarse)[1]/res(sim$massAttacksStack)[1],
                                fun = "sum", na.rm = TRUE)
  sim$propPineRas <- Cache(aggregate, propPineRas,
                           res(rasCoarse)[1]/res(propPineRas)[1], fun = "mean",
                           na.rm = TRUE)
  sim$windDirStack <- Cache(aggregate, sim$windDirStack,
                            res(rasCoarse)[1]/res(sim$windDirStack)[1],
                            fun = "mean", na.rm = TRUE)
  sim$windSpeedStack <- Cache(aggregate, sim$windSpeedStack,
                              res(rasCoarse)[1]/res(sim$windSpeedStack)[1],
                              fun = "mean", na.rm = TRUE)
  sim$climateSuitabilityMaps <- Cache(aggregate, sim$climateSuitabilityMaps,
                                      res(rasCoarse)[1]/res(sim$climateSuitabilityMaps)[1],
                                      fun = "mean", na.rm = TRUE)
  terra::compareGeom(sim$massAttacksStack,
                     sim$propPineRas,
                     sim$windDirStack,
                     sim$windSpeedStack,
                     sim$climateSuitabilityMaps)

  mod$HaPerPixel <- prod(res(sim$massAttacksStack)) / 1e4

  # options(opts)
  ## create a data.table consisting of the reduced map of current MPB distribution,
  ## proportion pine, and climatic suitability;
  ## use only the start year's non-zero and non-NA data

  if (is.null(Par$useKevan)) {
    rasTemplate <- terra::rast(sim$windSpeedStack)

    k <- sim$pointsA
    MAXTREES <- P(sim)$stemsPerHaAvg * prod(res(sim$propPineRas)) / 100^2 ## TODO: round this?
    k$propPineRas <- k$pine_density/max(k$pine_density)
    if (P(sim)$pineMinAge > 0 && identical(P(sim)$pineAgeSource, "kevan")) {
      if (is.null(k$age)) stop("pineAgeSource = 'kevan' needs an age column in sim$pointsA")
      k$propPineRas[which(k$age < P(sim)$pineMinAge)] <- 0
    }

    yrs <- sort(unique(k$year))
    rasNames <- paste0("X", yrs)

    objs <- c("windSpeedStack" = "wind_speed",
              "propPineRas" = "propPineRas",
              "massAttacksStack" = "infestations")
    ## Kevan's data record the attacked trees that were controlled (cut and burned); they produce no beetles
    if ("controlled" %in% names(k)) objs <- c(objs, "controlledStack" = "controlled")

    # windspeed
    allRas <- lapply(seq_along(objs), function(x) {
      stk <- lapply(seq_along(yrs), function(x) rasTemplate)
      names(stk) <- rasNames
      stk
    }) |> setNames(names(objs))

    for (yr in yrs) {

      rasName <- paste0("X", yr)
      pts <- k[k$year %in% yr,]
      pts <- terra::project(terra::vect(pts), terra::crs(sim$pineMap))
      ras1 <- rasTemplate


      for (lay in seq_along(objs)) {
        if (objs[[lay]] %in% c("infestations", "controlled"))
          ras1 <- rasterize(pts, ras1, field = objs[[lay]], fun = "sum")
        else
          ras1 <- rasterize(pts, ras1, field = objs[[lay]], fun = "mean")
        allRas[[names(objs)[[lay]]]][[rasName]] <- ras1
      }
    }
    stacks <- lapply(allRas, terra::rast)

    # take the mean propPineRas because it isn't varying
    stacks[[objs[[2]]]] <- terra::mean( stacks[[objs[[2]]]])
    if (P(sim)$pineMinAge > 0 && identical(P(sim)$pineAgeSource, "SCANFI"))
      stacks$propPineRas <- dropYoungPine(stacks$propPineRas, P(sim)$pineMinAge, P(sim)$pineAgeYear,
                                          getOption("reproducible.destinationPath", dataPath(sim)))

    sim$windDirStack <- sim$windDirStack[[names(stacks$windSpeedStack)]]
    mod$controlledStack <- stacks$controlledStack
    stacks$controlledStack <- NULL
    if (identical(P(sim)$pineOnKevan, "pineMap")) {
      message("pineOnKevan: pine from sim$pineMap, not Kevan's data")
      stacks$propPineRas <- NULL # sim$propPineRas stays pineMap's
    }
    list2env(stacks, envir(sim))
    mod$growthCovDT <- growthCovariatesDT(k, P(sim)$growthCovariates, rasTemplate, terra::crs(sim$pineMap),
                                          P(sim)$growthCovariateScaling)

  } else {
    ## The Alberta aerial survey maps in year T+1 the red trees that were attacked (green) in T. Label each layer
    ## by its green-attack year, as Kevan's data are: his green_from_red for T is this survey's T+1.
    names(sim$massAttacksStack) <- greenAttackLayerNames(names(sim$massAttacksStack))
    if (identical(P(sim)$surveyDetection, "kevanYear"))
      sim$massAttacksStack <- surveyDetectionCorrect(sim$massAttacksStack, sim$pointsA)
  }

  ids <- sim$massAttacksStack[]
  ids <- which(ids > 0, arr.ind = TRUE)
  mpb.sp <- terra::xyFromCell(sim$massAttacksStack, cell = ids[, "row"])
  # crs(mpb.sp) <- crs(sim$massAttacksStack)
  sim$massAttacksDT <- as.data.table(ids)
  setnames(sim$massAttacksDT, old = c("row", "col"), new = c("pixel", "layerNum"))
  sim$massAttacksDT <- data.table(sim$massAttacksDT, mpb.sp)

  sim$massAttacksDT[, layerName := names(sim$massAttacksStack)[layerNum]]
  sim$massAttacksDT[, `:=`(c("CLIMATE", "ATKTREES"), {
    bb <- .BY
    CLIMATE = terra::extract(sim$climateSuitabilityMaps[[overwinterLayerName(bb[[1]])]], cbind(x, y))
    ATKTREES = terra::extract(sim$massAttacksStack[[bb[[1]]]], cbind(x, y))#,
    list(CLIMATE = unlist(CLIMATE), ATKTREES = unlist(ATKTREES))
  }
  ),
  by = "layerName"]
  if (!all(is.na(P(sim)$growthCovariates)) && is.null(mod$growthCovDT)) {
    if (is.null(sim$growthCovariateStacks))
      stop("growthCovariates needs Kevan's data (sim$pointsA) or sim$growthCovariateStacks (mpbClimateData's ",
           "growthCovariates parameter)")
    mod$growthCovDT <- growthCovariatesFromStacks(sim$growthCovariateStacks, P(sim)$growthCovariates,
                                                  sim$massAttacksStack, P(sim)$growthCovariateScaling)
  }
  if (!is.null(mod$growthCovDT) && identical(P(sim)$growthCovariateCentring, "yearMean"))
    mod$growthCovDT <- centreGrowthCovariatesByYear(mod$growthCovDT)
  if (!is.null(mod$growthCovDT)) sim$massAttacksDT <- addGrowthCovariates(sim$massAttacksDT, mod$growthCovDT)
  if (!is.null(mod$controlledStack))
    sim$massAttacksDT[, CONTROLLED := {
      v <- unlist(terra::extract(mod$controlledStack[[.BY[[1]]]], cbind(x, y)))
      pmin(ifelse(is.na(v), 0, v), ATKTREES)
    }, by = "layerName"]
  if (!is.null(mod$controlledStack) && identical(P(sim)$controlOnKevan, "yearShare")) {
    message("controlOnKevan: each year's controlled share is the same in every attacked cell")
    spreadControlByYear(sim$massAttacksDT)
  }
  if (isFALSE(Par$useKevan) && identical(P(sim)$controlOffKevan, "kevanYear"))
    mod$uncontrolledShare <- uncontrolledFromKevan(
      kevanControlByYear(as.data.table(sf::st_drop_geometry(sf::st_as_sf(sim$pointsA)))), names(sim$massAttacksStack))

  if (P(sim)$growthNeighbourhood > 1)
    sim$massAttacksDT <- neighbourhoodDispersers(sim$massAttacksDT, sim$massAttacksStack[[1]], P(sim)$growthNeighbourhood)

  sim$predictedDT <- sim$massAttacksDT[0]

  ## growth data
  mod$growthData <-
    switch(P(sim)$dataset,
           "Berryman1979_fit" = {
             ## Berryman1979_forced
             data.frame(
               year = c(1:15),
               log10Xtm1 = c(-3.1, -2.75, -2.7, -2.4, -2.3, -1.2, -1, 0.2, 0.9, 0.65,
                             1.05, 0.95, 1.1, 1.5, 1.85),
               log10Rt = c(0.35, 0.4, 0.1, -0.4, -0.65, 0.3, 1, 0.75, 1.2, -0.7,
                           -0.4, 0.2, 0.45, 0.3, -0.78),
               study = c(rep("Tunnock 1970", 9), rep("Parker 1973", 6)),
               stringsAsFactors = TRUE
             )
           },
           "Berryman1979_forced" = {
             ## same as Berryman1979_fit
             data.frame(
               year = c(1:15),
               log10Xtm1 = c(-3.1, -2.75, -2.7, -2.4, -2.3, -1.2, -1, 0.2, 0.9, 0.65,
                             1.05, 0.95, 1.1, 1.5, 1.85),
               log10Rt = c(0.35, 0.4, 0.1, -0.4, -0.65, 0.3, 1, 0.75, 1.2, -0.7,
                           -0.4, 0.2, 0.45, 0.3, -0.78),
               study = c(rep("Tunnock 1970", 9), rep("Parker 1973", 6)),
               stringsAsFactors = TRUE
             )
           },
           "Boone2011" = ,
           "Boone2011fit" = {
             data <- read.csv(file.path(dataPath(sim), "BooneCurveData2.csv"))
             data$Site <- c(rep("A", 6), rep("B", 6), rep("D", 5), rep("E", 4), rep("F", 4), rep("G", 3))
             data$Year <- c(2000:2005, 2000:2005, 2001:2005, 2002:2005, 2002:2005, 2003:2005)
             data
           }
    )

  mod$yearsAndLayerNames <- yearsAndLayerNames(sim$massAttacksDT)
  mod$yearsAndNamesForClimate <- yearsAndNamesForClimate(sim$windDirStack)


  dataForMPBexpt <- data.frame(year = mod$yearsAndLayerNames$years, Infestations = 1)
  sim$validationExperiment <- MPBforecasting::generate_NYearsTraining_ForecastingHorizon(
    dataForMPBexpt,
    NYearsTraining = c(1, 2, 3, 5),
    ForecastHorizons = c(1, 2, 5, 10),
    AllAvailableHistory = TRUE) |> as.data.table()
  sim$validationExperiment <- sim$validationExperiment[StartTrainingYear != EndTrainingYear]
  for (tr in na.omit(P(sim)$omitTransitions)) {
    yrs <- as.integer(regmatches(tr, gregexpr("[0-9]{4}", tr))[[1]])
    sim$validationExperiment <- sim$validationExperiment[!(StartTrainingYear <= yrs[1] & EndTrainingYear >= yrs[2])]
  }
  set(sim$validationExperiment, NULL, "startEndConcatenate",
      paste0(sim$validationExperiment$StartTrainingYear, "_", sim$validationExperiment$EndTrainingYear))
  # sim$validationExperiment[, , by = "startEndConcatenate"]

  # TODO -- remove redundant combinations

  return(invisible(sim))
}

dispersalPredict <- function(sim, pBest) {
  browser()
  if (missing(pBest))
    pBest <- sim$fit_mpbSpreadOptimizer$optim$bestmem

  if (is.null(sim$thresholdAttackTreesMinDetectable)) {
    sim$thresholdAttackTreesMinDetectable <- 1.4
  }
  quotedSpread <- getQuotedSpread(kernel = Par$dispersalKernel)

  layerNames <- unique(massAttacksDT$layerName)
  layerName1 <- grep(t0, layerNames, value = TRUE)

  massAttacksDTThisYr <- massAttacksDT[layerName %in% layerName1]
  # rasterTemplate <- rast(massAttacksStack[[t0]])
  massAttackRasStart <- rasterTemplate
  massAttackRasStart[massAttacksDTThisYr$pixel] <- massAttacksDTThisYr$greenTreesYr_t # note green trees
  totalPropaguleNumber <- sum(massAttacksDTThisYr$greenTreesYr_t)
  starts <- which(massAttackRasStart[] > 0)
  windDirRas <- windDirStack[[tminus1]]
  windSpeedRas <- windSpeedStack[[tminus1]]

  # tEnd
  madtTend <- massAttacksDT[layerName %in% tEnd]# [[colNameForPrediction]]
  whPixelsNextYear <- madtTend$pixel
  ATKTREESNextYear <- madtTend[[colNameForPrediction]]
  # atksRasNextYr <- massAttacksStack[[tEnd]]
  # }
  # wh <- which(atksRasNextYr[] > 0)
  # atksKnownNextYr <- setDT(list(pixels = whPixelsNextYear, ATKTREES = ATKTREESNextYear))
  toCells <- whPixelsNextYear

  predictedDT <- predictQuotedSpread(
    massAttacksDT = sim$massAttacksDT_t0_1Yr,
    windDirStack = sim$windDirStack,
    windSpeedStack = sim$windSpeedStack,
    propPineRas = sim$propPineRas,
    thresholdPineProportion = P(sim)$thresholdPineProportion,
    dispersalKernel = P(sim)$dispersalKernel,
    clNumber = Par$coresForPrediction,
    #useCache = P(sim)$cachePredict,
    maxDistance = P(sim)$maxDistance,
    quotedSpread = quotedSpread, # doesn't cache correctly
    #.cacheExtra = format(P(sim)$quotedSpread), # cache this instead
    p = pBest,
    colNameForPrediction = P(sim)$colNameForPrediction#,
    #omitArgs = "quotedSpread"
  )

  predictedDT[, CLIMATE := sim$climateSuitabilityMaps[[unique(layerName)]][pixel]]
  return(rbindlist(list(sim$predictedDT, predictedDT), use.names = TRUE, fill = TRUE))
}

#' Validate is expecting many years in the massAttacksDT, so it not appropriate for 1 year at a time
Validate <- function(sim) {
  # message("A fit_mpbSpreadOptimizer object should probably be supplied")

  nams <- names(sim$massAttacksStack)
  namsGrep <- paste(nams, collapse = "|")

  optimOutFileDir <- dir(outputPath(sim), pattern = DEobjsDir, include.dirs = TRUE, recursive = TRUE, full.names = TRUE)
  optimOutFileList <- dir(optimOutFileDir, pattern = paste0(Par$.runName), full.names  = TRUE)
  optimOutFileList <- grep(namsGrep, optimOutFileList, value = TRUE)

  veColnames <- colnames(sim$validationExperiment)
  startNam <- grep("^Start", veColnames, value = TRUE)
  endNam <- grep("^End", veColnames, value = TRUE)

  namLabels <- c("startLabel", "endLabel")
  sty <- "StartTrainingYear"
  ety <- "EndTrainingYear"
  startEndNamRequired <- c(sty, ety)
  startEndNam <- c(startNam, endNam)
  if (!all(startEndNam %in% startEndNamRequired)) {
    setnames(sim$validationExperiment, old = startEndNam, new = startEndNamRequired)
  }

  grepToEndYears <- paste0("^.+(",namsGrep,")\\_(", namsGrep, ")")
  yearRangesSimple <- gsub(paste0(grepToEndYears, "+.+.rds"), "\\1_\\2", optimOutFileList)
  yearRanges <- as.data.table(do.call(rbind, strsplit(yearRangesSimple, split = "_"))) |> setnames(new = namLabels)
  for (namId in seq(startEndNam))
    set(yearRanges, NULL, startEndNam[namId], as.integer(gsub("[[:alpha:]]+", "", yearRanges[[namLabels[namId]]])))
  set(yearRanges, NULL, "file", optimOutFileList)

  timesOfFiles <- gsub(paste0(grepToEndYears, "\\_(.+$)"), "\\3", yearRanges$file)
  set(yearRanges, NULL, "timesOfFiles", as.POSIXct(timesOfFiles))
  setorderv(yearRanges, "timesOfFiles", order = -1L)
  yearRanges <- yearRanges[duplicated(yearRanges, by = startEndNam) %in% FALSE]

  validationExperiment <- yearRanges[sim$validationExperiment, on = startEndNam, nomatch = NA]
  colsToKeep <- c(namLabels, "file", "PredictedYear", startEndNam)
  objsToExport <- formalArgs("objFun")

  quotedSpread <- getQuotedSpread(kernel = Par$dispersalKernel)
  # dt <- list()
  digs <- CacheDigest(list(sim$propPineRas, format(quotedSpread), # tminus1Nam,
                           sim$climateSuitabilityMaps,
                           sim$windDirStack, sim$windSpeedStack, sim$massAttacksDT))$outputHash


  cfp <- if (length(Par$coresForPrediction) == 1)
    rep(Par$coresForPrediction, Par$coresForPrediction) else Par$coresForPrediction
  parFun <- setupParFun(cfp)
  # if (any(!is.na(cfp)) && length(cfp) > 0 && any(lengths(cfp))) {
  #   parFun <- mcmapply
  #   opts <- options("mc.cores" = length(coresList))
  #   on.exit(options(opts), add = TRUE)
  #   # parArgs <- list(# mc.cores = length(coresList),
  #   #   mc.preschedule = FALSE)
  # } else  {
  #   parFun <- mapply
  #   # parArgs <- list()
  # }
  ve <- validationExperiment[, ..colsToKeep]
  ve <- na.omit(ve)
  if (!all(is.na(Par$windowsToFit))) # the forecasts and scores of the same windows only
    ve <- ve[paste0(startLabel, "_", endLabel) %in% Par$windowsToFit]

  setorderv(ve, "PredictedYear", order = -1L)
  veShort <- ve[, .SD[1], by = file]
  hostPerHa <- forecastHostPerHa(Par$hostDepletion, Par$stemsPerHaAvg,
                                 hostAttacksPerHa(sim$massAttacksDT, sim$propPineRas, Par$yearsToExhaustHost,
                                                  colNameForPrediction = Par$colNameForPrediction))

  #if () {
  ## cropTo/maskTo/projectTo, not `to` (which they abbreviate): LandR passes its rasterToMatch as `to`
  ageMap <- LandR::prepInputsStandAgeMap(dataSource = "SCANFI", dataYear = 2020, cropTo = sim$studyArea,
                                         maskTo = sim$studyArea, projectTo = sim$studyArea) |> Cache()
  ppr <- project(sim$propPineRas, ageMap)
  ppr[ageMap < 80] <- 0
  pprCoarse <- project(ppr, sim$propPineRas, method = "bilinear")
  #}

  ## Kevan's control records, for simulated suppression (predictInner): per year, the cells with any control and
  ## the sum of their controlled share. areaRatio converts his treated cells to this run's cells per study area
  ## (his grid is 500 m, 0.25 km2 a cell); 1 on his own data.
  k <- as.data.table(sf::st_drop_geometry(sf::st_as_sf(sim$pointsA)))
  kevanControl <- kevanControlByYear(k)
  ## per cell and year, for "treatLearned": attacks, controlled and the cell's attacks the year before
  kevanCells <- k[, .(cellID, year, inf = fifelse(is.na(infestations), 0, infestations),
                      ctl = fifelse(is.na(controlled), 0, controlled))]
  setkeyv(kevanCells, c("cellID", "year"))
  kevanCells[, prevInf := shift(inf, fill = 0), by = cellID]
  kevanCells <- kevanCells[inf > 0]
  areaRatio <- if (isFALSE(Par$useKevan)) {
    studyKm2 <- sum(!is.na(terra::values(sim$rasterToMatch, mat = FALSE))) * prod(terra::res(sim$rasterToMatch)) / 1e6
    cellKm2 <- prod(terra::res(sim$massAttacksStack)) / 1e6
    studyKm2 / (uniqueN(k$cellID) * 0.25) * 0.25 / cellKm2
  } else 1

  forecastsAll <- list()
  forKAll <- list()
  scoresAll <- list()
  sizesAll <- list()
  simsAll <- list()
  if (!length(Par$suppressionScenarios)) stop("suppressionScenarios is empty: give at least one, e.g. 'none'")
  for (suppression in Par$suppressionScenarios) {
    forecastFun <- function(rownum, FUN, funName, ...) {
               list2env(veShort[rownum,], environment()) # startLabel, endLabel, file, PredictedYear, StartTrainingYear, EndTrainingYear
               # Sys.sleep(runif(1, 0, 10)) # for parallel runs

               # function(startLabel, endLabel, file, PredictedYear, StartTrainingYear, EndTrainingYear) {
               FUN(..., file = file, objsToExport = objsToExport, simLs = ls(sim), simEnvir = envir(sim),
                            EndTrainingYear = EndTrainingYear, PredictedYear = PredictedYear,
                            StartTrainingYear = StartTrainingYear, endLabel = endLabel, startLabel = startLabel,
                            massAttacksDT = sim$massAttacksDT, massAttacksStack = sim$massAttacksStack,
                            quotedSpread = quotedSpread, # windStacksDig = windStacksDig,
                            hostPerHa = hostPerHa,
                            pIdx = paramIndex(Par$dispersalKernel, # uncontrolledShare: controlOffKevan; else NULL
                                              c(as.list(Par), list(uncontrolledShare = mod$uncontrolledShare))),
                            windDirStack = sim$windDirStack, windSpeedStack = sim$windSpeedStack,
                            propPineRas = sim$propPineRas, climateSuitabilityMaps = sim$climateSuitabilityMaps,
                            thresholdAttackTreesMinDetectable = sim$thresholdAttackTreesMinDetectable,
                            colNameForPrediction = Par$colNameForPrediction,
                            growDataset = Par$dataset,
                            growthData = mod$growthData,
                            HaPerPixel = mod$HaPerPixel,
                            .runName = Par$.runName, maxDistance = Par$maxDistance,
                            dispersalKernel = Par$dispersalKernel,
                            thresholdPineProportion = Par$thresholdPineProportion,
                            likelihoodCells = Par$likelihoodCells,
                            dig = digs, outputPath = outputPath(sim),
                            currentModule = currentModule(sim), objFunInner = objFunInner,
                            growthCovDT = mod$growthCovDT, suppression = suppression,
                            kevanControl = kevanControl, areaRatio = areaRatio,
                            controlOffKevan = !is.null(mod$uncontrolledShare),
                            controlUniform = is.null(Par$useKevan) && identical(Par$controlOnKevan, "yearShare"),
                            kevanCells = kevanCells,
                            perKevanCell = 0.25 / (prod(terra::res(sim$massAttacksStack)) / 1e6),
                          hostDepletionOn = Par$forecastHostDepletion,
                          immigrationOn = Par$forecastImmigration,
                          growthNeighbourhood = Par$growthNeighbourhood,
                          forecastRounding = Par$forecastRounding,
                          forecastExpectedGrowth = Par$forecastExpectedGrowth,
                          forecastTypicalGrowth = Par$forecastTypicalGrowth,
                          forecastWind = Par$forecastWind,
                          growthCovariateForecast = Par$growthCovariateForecast) |>
                 Cache(omitArgs = c("quotedSpread", "propPineRas", "massAttacksDT", "massAttacksStack",
                                    "windDirStack", "windSpeedStack", "climateSuitabilityMaps",
                                    "rasTemplate", "simEnvir"),
                       .cacheExtra = digs,
                       .functionName = paste(funName, suppression, StartTrainingYear, EndTrainingYear, PredictedYear, sep = "_"))
               # }
             }
    outs <- parFun(rownum = seq_len(NROW(veShort)),
                   function(rownum) forecastFun(rownum, predictInner, "predictInner"),
                   SIMPLIFY = FALSE) # each element is a list of per-year tables; simplifying drops that level when all have one year
    names(outs) <- veShort$file
    bad <- vapply(outs, inherits, logical(1), "try-error")
    if (any(bad)) # the parallel cores return the error, which rbindlist() below would hide
      stop("predictInner failed for ", sum(bad), " of ", length(outs), " forecasts; the first, ",
           names(outs)[which(bad)[1]], ": ", conditionMessage(attr(outs[[which(bad)[1]]], "condition")))
    if (Par$nForecastSims > 0) {
      simRows <- windowsToSimulate(veShort[[sty]], veShort[[ety]], isTRUE(Par$immigrationByYear))
      sims <- parFun(rownum = simRows,
                     function(rownum) forecastFun(rownum, predictSims, "predictSims", nSims = Par$nForecastSims),
                     SIMPLIFY = FALSE)
      bad <- vapply(sims, inherits, logical(1), "try-error")
      if (any(bad)) stop("predictSims failed for ", sum(bad), " of ", length(sims), " windows; the first: ",
                         conditionMessage(attr(sims[[which(bad)[1]]], "condition")))
      simsAll[[suppression]] <- rbindlist(Map(function(d, i) data.table(veShort[i, c(sty, ety), with = FALSE], d),
                                              sims, simRows))
    }

    res <- rbindlist(lapply(outs, rbindlist, idcol = "predictYear"), idcol = "file")

    # Summary by sequence (file)
    summ <- res[, .(outbreakSize = sum(ATKTREES)), by = c("predictYear", "file")]
    dtAll <- data.table(predictYear = nams)
    dt2 <- data.table(files = unique(summ$file))
    dtAll <- expand.grid(file = dt2$files, predictYear = dtAll$predictYear) |> as.data.table()
    summ <- summ[dtAll, on = c("predictYear", "file")]
    setorderv(summ, "file")
    summ <- summ[summ[, .(firstKeep = min(which(!is.na(outbreakSize)))), by = "file"],
                 on = "file"]
    summ <- summ[, .SD[.I >= firstKeep], by = "file"]
    set(summ, NULL, "firstKeep", NULL)
    set(summ, which(is.na(summ$outbreakSize)), "outbreakSize", 0)
    summ[, PredictedYear := as.integer(gsub("X", "", predictYear))]
    setorderv(summ, "PredictedYear")
    os <- summ[, .(outbreakSize = mean(outbreakSize)), by = "PredictedYear"]
    sizesAll[[suppression]] <- summ[, .(file = basename(file), PredictedYear, outbreakSize)]

    plot(summ$PredictedYear, summ$outbreakSize, type = "n", ylab = "Outbreak size", log = "y")
    for (i in unique(summ$file)) {
      tmp <- summ[file == i]
      lines(tmp$PredictedYear, tmp$outbreakSize)
    }
    lines(os$PredictedYear, os$outbreakSize, col = "red")




    set(ve, NULL, "predictYear", paste0("X", ve$PredictedYear))
    yearRangesSimple2 <- gsub(paste0(grepToEndYears, "+.+.rds"), "\\1_\\2", res[["file"]])
    startYr <- gsub("^X([0-9]{4})\\_.+$", "\\1", yearRangesSimple2)
    endYr <- gsub("^X([0-9]{4})\\_X([0-9]{4})$", "\\2", yearRangesSimple2)
    set(res, NULL, sty, as.integer(startYr))
    set(res, NULL, ety, as.integer(endYr))
    # res2 <- res[ve, on = c("file", "predictYear")]
    res2 <- res[, -"file"][ve[, -"file"], on = c(sty, ety, "predictYear"), nomatch = NULL]
    # res2 <- res[ve, on = c("predictYear"), allow.cartesian = TRUE]

    namesForKevan <-
      c("NYearsTraining",	sty,	ety,	"PredictedYear",	"ForecastHorizon",	"CellID",	"TargetInfest")
    colnames(res2) %in% namesForKevan
    ##TODO "attacked" column may need to be changed to numAttackedTrees
    attackedTreesName <- Par$colNameForPrediction
    set(res2, NULL, "CCM", res2[[attackedTreesName]])
    keepCols <- c(sty, ety, "PredictedYear", pixelName, "CCM")
    forK <- res2[, ..keepCols]

    ## every fitted window x every cell of Kevan Rastello's grid, with his CellID, x and y
    windows <- unique(sim$validationExperiment[ve[, c(sty, ety, "PredictedYear"), with = FALSE],
                                               on = c(sty, ety, "PredictedYear")][
      , c("NYearsTraining", sty, ety, "PredictedYear", "ForecastHorizon"), with = FALSE])
    fk <- forecastsOnKevanGrid(forK, sim$pointsA, sim$massAttacksStack, windows)
    forecastsAll[[suppression]] <- fk
    forKAll[[suppression]] <- forK

    ## out of sample: no forecast year is in its window's fit
    scores <- list(kevan = scoreForecasts(kevanForecastObs(fk, sim$pointsA), Par$scoreTopN))
    if (isFALSE(Par$useKevan))
      scores$whole <- wholeAreaScores(forK, windows, sim$massAttacksStack, sim$rasterToMatch, Par$scoreTopN)
    scoresAll[[suppression]] <- rbindlist(scores, idcol = "area", fill = TRUE)
  }
  sim$forecastsForKevan <- rbindlist(forecastsAll, idcol = "Suppression")
  outSuffix <- paste0(if (isFALSE(Par$forecastHostDepletion)) "_noDepletion", # keeps the default outputs
                      if (isTRUE(Par$forecastHostDepletion) && identical(Par$hostDepletion, "fixed")) "_hostRuns",
                      if (isFALSE(Par$forecastImmigration)) "_noImmigration",
                      if (isTRUE(Par$forecastRounding)) "_rounded",
                      if (isFALSE(Par$forecastExpectedGrowth)) "_meanGrowth",
                      if (isTRUE(Par$forecastTypicalGrowth)) "_typicalGrowth")
  if (!setequal(Par$suppressionScenarios, c("none", "treatLargest", "treatShare", "treatLearned")))
    outSuffix <- paste0(outSuffix, "_", paste(Par$suppressionScenarios, collapse = "_"))
  ## every forecast year (the forecasts below keep horizons 1, 2, 5 and 10 only), with the observed total
  obsSize <- data.table(PredictedYear = as.integer(sub("X", "", names(sim$massAttacksStack))),
                        observed = terra::global(sim$massAttacksStack, "sum", na.rm = TRUE)[[1]])
  sizes <- obsSize[rbindlist(sizesAll, idcol = "Suppression"), on = "PredictedYear"]
  data.table::fwrite(sizes, file.path(outputPath(sim), paste0("outbreakSize_", Par$.runName, outSuffix, ".csv")))
  if (length(simsAll))
    data.table::fwrite(obsSize[rbindlist(simsAll, idcol = "Suppression"), on = "PredictedYear"],
                       file.path(outputPath(sim), paste0("forecastSims_", Par$.runName, outSuffix, ".csv")))
  fn <- file.path(outputPath(sim), paste0("CCM_forecasts_", Par$.runName, outSuffix, ".csv"))
  data.table::fwrite(sim$forecastsForKevan, fn)
  message("Wrote ", NROW(sim$forecastsForKevan), " rows (", NROW(windows), " windows x ",
          length(forecastsAll), " suppression scenarios) to ", fn)
  sim$forecastScores <- rbindlist(scoresAll, idcol = "Suppression")[, Forecaster := "model"]

  ## benchmark: "same as last year", each cell's observed attacks in the window's last year, for every window and
  ## horizon, on the same cells and scores as the model (Forecaster "sameAsLastYear"; no suppression)
  kObs <- k[, .(CCM = sum(infestations, na.rm = TRUE)), by = .(CellID = cellID, EndTrainingYear = year)]
  fkSaly <- kObs[forecastsAll[[1]][, -"CCM"], on = c("CellID", "EndTrainingYear")]
  set(fkSaly, which(is.na(fkSaly$CCM)), "CCM", 0)
  salyScores <- list(kevan = scoreForecasts(kevanForecastObs(fkSaly, sim$pointsA), Par$scoreTopN))
  ## null model "same as last year + neighbours" (neighbourTieBreak), on Kevan's regular grid
  ## distances in metres: pointsA is longitude/latitude (global.R), so project it to the run's CRS first
  kPts <- sf::st_as_sf(sim$pointsA)
  if (isTRUE(sf::st_is_longlat(kPts))) kPts <- sf::st_transform(kPts, terra::crs(sim$massAttacksStack))
  if (isTRUE(sf::st_is_longlat(kPts))) stop("SALY+neighbours needs a projected CRS (metres) for Kevan's points")
  kXY <- unique(cbind(as.data.table(sf::st_drop_geometry(kPts))[, .(CellID = cellID)], sf::st_coordinates(kPts)))
  kNbr <- kXY[kObs, on = "CellID"][, CCM := {
    neighbourTieBreakXY(X, Y, CCM)
  }, by = EndTrainingYear][, .(CellID, EndTrainingYear, CCM)]
  fkNbr <- kNbr[forecastsAll[[1]][, -"CCM"], on = c("CellID", "EndTrainingYear")]
  set(fkNbr, which(is.na(fkNbr$CCM)), "CCM", 0)
  nbrScores <- list(kevan = scoreForecasts(kevanForecastObs(fkNbr, sim$pointsA), Par$scoreTopN))
  ## null model "same as last year + control": the map of SALY+neighbours with its total from the control records
  ## (salyControlFactor). Kevan's cells only: the records cover no other area
  fkCtl <- copy(fkNbr)[, CCM := CCM * salyControlFactor(kevanControl, StartTrainingYear[1], EndTrainingYear[1],
                                                        ForecastHorizon[1]), by = forecastWindowCols][!is.na(CCM)]
  ctlScores <- list(kevan = scoreForecasts(kevanForecastObs(fkCtl, sim$pointsA), Par$scoreTopN))
  ## the model and SALY+neighbours together, per suppression scenario (meanRank)
  bothScores <- lapply(forecastsAll, function(fk) {
    both <- fkNbr[, c(forecastWindowCols, "CellID", "CCM"), with = FALSE][fk, on = c(forecastWindowCols, "CellID")]
    both[, CCM := meanRank(CCM, i.CCM), by = forecastWindowCols]
    list(kevan = scoreForecasts(kevanForecastObs(both, sim$pointsA), Par$scoreTopN))
  })
  if (isFALSE(Par$useKevan)) {
    forKSaly <- rbindlist(lapply(seq_len(NROW(windows)), function(i) {
      w <- windows[i]
      sim$massAttacksDT[layerName == paste0("X", w[[ety]]),
                        .(StartTrainingYear = w[[sty]], EndTrainingYear = w[[ety]], PredictedYear = w$PredictedYear,
                          pixel, CCM = get(Par$colNameForPrediction))]
    }))
    salyScores$whole <- wholeAreaScores(forKSaly, windows, sim$massAttacksStack, sim$rasterToMatch, Par$scoreTopN)
    forKNbr <- rbindlist(lapply(seq_len(NROW(windows)), function(i) {
      w <- windows[i]
      v <- neighbourTieBreak(sim$massAttacksStack[[paste0("X", w[[ety]])]])
      px <- which(v > 0)
      data.table(StartTrainingYear = w[[sty]], EndTrainingYear = w[[ety]], PredictedYear = w$PredictedYear,
                 pixel = px, CCM = v[px])
    }))
    nbrScores$whole <- wholeAreaScores(forKNbr, windows, sim$massAttacksStack, sim$rasterToMatch, Par$scoreTopN)
    if (!is.null(mod$uncontrolledShare)) { # controlOffKevan: the survey's trees are those left; all attacks = left / share left
      areaControl <- sim$massAttacksDT[, .(left = sum(ATKTREES)), by = layerName][
        , .(year = as.integer(sub("X", "", layerName)), sumInfestations = left / mod$uncontrolledShare[layerName])][
          , sumControlled := sumInfestations * (1 - mod$uncontrolledShare[paste0("X", year)])]
      forKCtl <- copy(forKNbr)[, CCM := CCM * salyControlFactor(areaControl, StartTrainingYear[1], EndTrainingYear[1],
                                                                PredictedYear[1] - EndTrainingYear[1]),
                               by = c("StartTrainingYear", "EndTrainingYear", "PredictedYear")][!is.na(CCM)]
      hasCtl <- unique(forKCtl[, .(StartTrainingYear, EndTrainingYear, PredictedYear)]) # the others have no factor
      ctlScores$whole <- wholeAreaScores(forKCtl, windows[hasCtl, on = names(hasCtl)], sim$massAttacksStack,
                                         sim$rasterToMatch, Par$scoreTopN)
    }
    for (s in names(bothScores))
      bothScores[[s]]$whole <- wholeAreaScores(forKAll[[s]], windows, sim$massAttacksStack, sim$rasterToMatch,
                                               Par$scoreTopN, forKOther = forKNbr)
  }
  bothScores <- rbindlist(lapply(bothScores, rbindlist, idcol = "area", fill = TRUE), idcol = "Suppression")
  set(bothScores, NULL, c("predTotal", "predZeroOnAttacked", "R2log1p", "NSElog1p"), NA_real_) # ranks, not trees
  sim$forecastScores <- rbind(sim$forecastScores,
                              rbindlist(salyScores, idcol = "area", fill = TRUE)[, `:=`(Suppression = NA_character_,
                                                                                    Forecaster = "sameAsLastYear")],
                              rbindlist(nbrScores, idcol = "area", fill = TRUE)[, `:=`(Suppression = NA_character_,
                                                                                   Forecaster = "sameAsLastYearNeighbours")],
                              rbindlist(ctlScores, idcol = "area", fill = TRUE)[, `:=`(Suppression = NA_character_,
                                                                                   Forecaster = "sameAsLastYearControl")],
                              bothScores[, Forecaster := "modelAndNeighbours"],
                              use.names = TRUE)
  fn <- file.path(outputPath(sim), paste0("forecastScores_", Par$.runName, outSuffix, ".csv"))
  data.table::fwrite(sim$forecastScores, fn)
  message("Wrote forecast scores (", paste(names(scores), collapse = ", "), ") to ", fn)
  return(invisible(sim))
  # We don't have any ForecastingHorizon of 5 or 10 because all the pine is gone

  template <- terra::rast(sim$propPineRas)





  k <- inSim$pointsA
  yr <- 2010
  pts <- k[k$year %in% yr,]
  pts <- terra::project(terra::vect(pts), terra::crs(sim$pineMap))
  rasTemplate <- terra::rast(sim$windSpeedStack)
  ras1 <- rasTemplate
  objs <- c("windSpeedStack" = "wind_speed",
            "propPineRas" = "propPineRas",
            "massAttacksStack" = "infestations")
  lay <- names(objs)[[3]]
  ras1 <- rasterize(pts, ras1, field = objs[[lay]], fun = "mean")



  predictions <- Map(x = paste0("X", min(res2$PredictedYear):max(res2$PredictedYear)),
         function(x) template[])


  years <- Map(nam = mod$yearsAndLayerNames$nams, function(nam) {
    grep(nam, optimOutFileList, value = TRUE)
  })
  DEout <- Map(files = optimOutFileList, function(files) {
    readRDS(files)
  })

  DEout <- unlist(DEout, recursive = FALSE)
  sim$fit_mpbSpreadOptimizer <- tail(DEout[[1]], 1)$member$bestmemit

  startToEnd <- paste0(start(sim), " to ", end(sim), "_", Sys.time())

  if (is.null(sim$DEout)) {
    DEoutFileList <- dir(paths$outputPath, pattern = "DEout", full.names = TRUE)
    fit_mpbSpreadOptimizer <- readRDS(tail(DEoutFileList, 1)) # 24 was best so far
  }

  DEouts <- list(fit_mpbSpreadOptimizer)

  sim$ROCList <- list()

  for (iii in seq_along(DEouts)) {#seq(DEoutFileList)) { # 22 is good (the 6 parameter generalgamma)
    if (FALSE) {
      optimOut <- readRDS(optimOutFileList[3])
      p <- optimOut$par

      objsToExport <- setdiff(formalArgs("objFun"),
                              # The following are small and passed at the time of the DEoptim call
                              c("p", "quotedSpread", "distanceFunction", "mode"))
      sim$omitPastPines <- FALSE
      # sim$p_sdDist <- p["p_sdDist"]
      sim$dispersalKernel <- P(sim)$dispersalKernel
      sim$maxDistance <- Par$maxDistance
      ss <- do.call(numDeriv::hessian, append(list(func = objFun),
                                              mget(objsToExport, envir = envir(sim))))

    }

    if (length(fit_mpbSpreadOptimizer$optim$bestmem) %in% 3:4 || iii > 20) {
      if (all(grepl("par[[:digit:]]", names(fit_mpbSpreadOptimizer$optim$bestmem))))
        if (length(fit_mpbSpreadOptimizer$optim$bestmem) == 3) {
          fit_mpbSpreadOptimizer <- colnamesToDEout(fit_mpbSpreadOptimizer, c("p_meanDist", "p_advectionMag", "p_sdDist"))
        } else if  (length(fit_mpbSpreadOptimizer$optim$bestmem) == 4) {
          fit_mpbSpreadOptimizer <- colnamesToDEout(fit_mpbSpreadOptimizer, c("p_meanDist", "p_advectionMag", "p_sdDist", "p_rescaler"))
        }

      p <- fit_mpbSpreadOptimizer$optim$bestmem # replace with values from disk object


      DEoutPop <- as.data.table(fit_mpbSpreadOptimizer$member$pop)
      setnames(DEoutPop, new = names(p))
      DEoutPop <- melt(DEoutPop, measure = colnames(DEoutPop), variable.name = "Parameter")

      # Caching a Plots will mean that only if the input dataset it updated will the plot be redone
      Cache(Plots, DEoutPop, plot_HistsOfDEoptimPars, title = "Parameter histograms from DEoptim",
            filename = paste0("Histograms of parameters from DEoptim ", Sys.time()),
            omitArgs = "filename")


      # Way to identify quantiles
      if (FALSE) {
        ll <- weibullShapeScale(p['p_meanDist'], p['p_sdDist']);
        qweibull(0.99, shape = ll$shape, scale = ll$scale)
      }

      #########################################################
      #################### PREDICT MAPS
      #########################################################

      # opts2 <- options(reproducible.cacheSpeed = "fast")
      # on.exit(options(opts2), add = TRUE)

      quotedSpread <- getQuotedSpread(kernel = Par$dispersalKernel)

      if (NROW(sim$predictedDT) == 0) {
        st1 <- system.time(sim$predictedDT <- Cache(predictQuotedSpread,
                                                    massAttacksDT = sim$massAttacksDT, # must have column named greenTreesYr_t
                                                    windDirStack = sim$windDirStack,
                                                    windSpeedStack = sim$windSpeedStack,
                                                    propPineRas = sim$propPineRas,
                                                    thresholdPineProportion = Par$thresholdPineProportion,
                                                    dispersalKernel = P(sim)$dispersalKernel,#  "generalgamma",
                                                    maxDistance = P(sim)$maxDistance,
                                                    # DON'T ADD clNumber here -- it will do it automatically at the "year" level
                                                    quotedSpread = quotedSpread, # doesn't cache correctly
                                                    .cacheExtra = format(quotedSpread), # cache this instead
                                                    p = p,
                                                    omitArgs = "quotedSpread"
        ))
        message("Time for prediction: ", format(base::as.difftime(st1[3], units = "secs"), units = "auto"))
      }
      sim$predictedStack <- Cache(stackFromDT, sim$predictedDT, raster(sim$massAttacksStack))
      #bb <- predictedStack$X2011[][propPineRas[] < 0.3]
      #cc <- massAttacksStack$X2011[][propPineRas[] < 0.1]

      # lapply(seq(nlayers(sim$massAttacksStack)), function(x)
      #   cor.test(sim$predictedStack[][, x], sim$massAttacksStack[][, x], use = "complete.obs"))

      if (length(names(sim$massAttacksStack)) > 1) {
        corByYr <- cor(sim$predictedStack[], sim$massAttacksStack[], use = "complete.obs")
        message("Avg correlation of time series: ", round(corByYrAvg <- mean(diag(corByYr)), 3))
        corLogByYr <- cor(log(sim$predictedStack[] + 1), log(sim$massAttacksStack[] + 1), use = "complete.obs")
        message("Avg correlation of log time series: ", round(corLogByYrAvg <- mean(diag(corLogByYr)), 3))
      }

      # plotStack <- Cache(createStackPredAndObs, sim$massAttacksStack, sim$predictedStack, threshold = 55)

      fnHash <- fastdigest(format(stacksPredVObs))

      availablePine <- rowSums(sim$massAttacksStack[], na.rm = TRUE)
      whAttacked <- which(availablePine > 0)
      availablePineMap <- raster(sim$massAttacksStack)
      availablePineMap[whAttacked] <- 1
      apmBuff <- Cache(raster::buffer, availablePineMap, width = 1e5)
      apmBuff[sim$propPineRas[] == 0] <- NA

      # cumulative maps
      massAttacksStackLog <- cumulativeMap(sim$massAttacksStack, log = TRUE)
      # mam <- sim$massAttacksStack
      # for (lay in names(sim$massAttacksStack)) {
      #   mam[[lay]][is.na(mam[[lay]][])] <- 0
      # }
      # massAttacksStackLog <- if (nlayers(mam) > 1) sum(mam) else mam[[1]]
      # massAttacksStackLog[] <- log(massAttacksStackLog[] + 1)

      # cumulative maps
      predictCumulativeLog <- cumulativeMap(sim$predictedStack, log = TRUE)
      # pred <- sim$predictedStack
      # for (lay in names(pred)) {
      #   pred[[lay]][is.na(pred[[lay]][])] <- 0
      # }
      # predictCumulativeLog <- sum(pred)
      # predictCumulativeLog[] <- log(predictCumulativeLog[] + 1)


      if (tolower(Par$type) == "validate") {
        # Find numAttackTrees minimum threshold that defines detectable
        message("Estimating (using ROC) the predicted attack density minimum threshold ",
                " to be considered detectable")
        system.time(optimAttackTreesMinDetectable <- Cache(optimize, f = estimateMinAttackThresh, interval = c(0.001, 200),
                                                           meanAttackStk = sim$massAttacksStack, .cacheExtra = fnHash,
                                                           predictedStk = sim$predictedStack, propPineRast = sim$propPineRas,
                                                           tol = 0.001
        ))
        sim$thresholdAttackTreesMinDetectable <- optimAttackTreesMinDetectable$minimum
      } else {
        sim$thresholdAttackTreesMinDetectable <- 1.4 # this is best from DEoptim
      }


      # ROC curves
      stackPredVObs <- Cache(stacksPredVObs, sim$massAttacksStack, sim$predictedStack,
                             apmBuff, threshold = sim$thresholdAttackTreesMinDetectable,
                             plot = TRUE)

      obsPredDT <- makeAnnualMeansDT(sim$predictedStack, sim$massAttacksStack)
      obsPredDT[, `:=`(rescaleLog = exp(mean(log(`Observed Mean`)/log(`Predicted Mean`))),
                       rescale = mean(`Observed Mean`/`Predicted Mean`))]
      obsPredDT[, `Predicted Mean` := `Predicted Mean` * rescale]
      set(obsPredDT, NULL, c("rescale", "rescaleLog"), NULL)
      corMeans <- cor(log(obsPredDT$`Predicted Mean`), log(obsPredDT$`Observed Mean`))
      message("Avg correlation of time series of mean annual values: ", round(corMeans, 3))

      Cache(Plots, fn = plot_ObsVPredAbund1, dt = obsPredDT, #types = "screen",
            filename = paste0("Annual Means: Obs v Pred ", startToEnd), omitArgs = "filename")
      Cache(Plots, fn = plot_ObsVPredAbund2, dt = obsPredDT, #types = "screen",
            filename = paste0("Annual Means: Year v Obs and Pred ", startToEnd), omitArgs = "filename")

      print(paste("ROC mean value: ", round(mean(stackPredVObs$ROCs$ROC, na.rm = TRUE), 3)))

      messageDF(stackPredVObs$ROCs)
      sim$ROCList[[iii]] <- stackPredVObs$ROCs
    }
  }
  # current.mode <- tmap_mode("view")

  current.mode <- tmap_mode("plot")
  clearPlot()

  fn1 = file.path(outputPath(sim), "figures", paste0(Par$type, ": stks predicted vs. observed ", startToEnd))

  # tmap doesn't work with Plots yet... do manually
  #Plots(sim$absk, plot_StudyAreaFn,
  #filename = file.path(outputPath(sim), paste0(Par$type, ": stks predicted vs. observed ", startToEnd)),
  #ggsaveArgs = list(width = 8, height = 10, units = "in", dpi = 300),
  tm_stks_predvObs <- plot_StudyAreaFn(
    absk = sim$absk, cols = "darkgreen", sf::st_as_sf(sim$studyArea),
    massAttacksStackLog, pred = predictCumulativeLog,
    propPineMap = sim$propPineRas,
    thresholdAttackTreesMinDetectable = sim$thresholdAttackTreesMinDetectable,
    thresholdPineProportion = Par$thresholdPineProportion)
  if ("screen" %in% Par$.plots) {
    tm_stks_predvObs
  }
  if (any(Par$.plots %in% ggplotClassesCanHandle)) {
    suppressWarnings(
      Cache(tmap_save, tm_stks_predvObs, filename = paste0(fn1, ".", Par$.plots),
              width = 8, height = 10, units = "in", dpi = 300, omitArgs = "filename")
    )
  }

  # ss <- lapply(raster::unstack(stackPredVObs$stk), function(ras) {
  #   freqs <- table(ras[])
  #   sensitivity <- freqs[3]/(sum(freqs[3], freqs[1]))
  #   specificity <- freqs[4]/(sum(freqs[4], freqs[2]))
  #   return(list(sensitivity = sensitivity, specificity = specificity))
  # })


  # Edges
  edgesPredicted <- sim$predictedStack
  edgesPredicted[edgesPredicted < sim$thresholdAttackTreesMinDetectable] <- NA
  edgesPredicted <- raster::stack(edgesPredicted)
  edgesList <- raster::unstack(edgesPredicted)
  names(edgesList) <- names(edgesPredicted)
  quantileForEdge <- 0.9
  edgesCoords <- lapply(edgesList, function(edge) {
    xys <- xyFromCell(edge, which(!is.na(edge[])))
    xEdge <- quantile(xys[, "x"], quantileForEdge)
    yEdge <- quantile(xys[, "y"], quantileForEdge)
    list(EastEdge = xEdge, NorthEdge = yEdge)
  })
  edgesPredDT <- rbindlist(edgesCoords, idcol = "layerName")
  edgesPredDT[, type := "Prediction"]

  edgesData <- sim$massAttacksStack
  # edgesData <- raster::stack(edgesData)
  edgesDataList <- raster::unstack(edgesData)
  names(edgesDataList) <- names(edgesData)
  edgesDataCoords <- lapply(edgesDataList, function(edge) {
    xys <- xyFromCell(edge, which(!is.na(edge[])))
    xEdge <- quantile(xys[, "x"], quantileForEdge)
    yEdge <- quantile(xys[, "y"], quantileForEdge)
    list(EastEdge = xEdge, NorthEdge = yEdge)
  })
  edgesDataDT <- rbindlist(edgesDataCoords, idcol = "layerName")
  edgesDataDT[, type := "Data"]
  setnafill(edgesPredDT, type = "locf", cols = c("EastEdge", "NorthEdge"))

  edgesDT <- rbindlist(list(edgesDataDT, edgesPredDT))

  edgesDTLong <- melt(edgesDT, measure = patterns("Edge"))
  edgesDTLong[, value := c(NA, diff(value))/1e3, by = c("type", "variable")]
  edgesDTLong[, xy := gsub("Edge", "", variable)]
  Cache(Plots, edgesDTLong, plot_CentroidShift,
        title = "Predicted vs. Observed edge displacment each year",
        ggsaveArgs = list(width = 8, height = 10, units = "in", dpi = 300),
        filename = paste0(Par$type, ": Edge Displacement Pred vs Observed ", startToEnd),
        omitArgs = "filename")



  # Centroids
  centroidPredicted <- centroidChange(sim$predictedStack, sim$propPineRas)
  centroidPredicted[, variable := paste0("X", as.numeric(gsub("X", "", variable)) - 1)]
  setnames(centroidPredicted, old = c("yAtMax", "xAtMax"), new = c("yPredicted", "xPredicted"))

  centroidData <- centroidChange(sim$massAttacksStack, sim$propPineRas)
  setnames(centroidData, old = c("yAtMax", "xAtMax"), new = c("yData", "xData"))
  centroids <- centroidData[centroidPredicted]

  setnames(centroids, "variable", "layerName")
  centroidsLong <- melt(centroids, measure = patterns("Data|Pred"))
  centroidsLong[, type := gsub("x|y", "", variable)]
  centroidsLong[, xy := gsub("^(x|y).+", "\\1", variable)]
  centroidsLong[, xy := ifelse(xy == "x", "East", "North")]
  centroidsLong[, UTM := value]
  centroidsLong[, value := c(NA, diff(value))/1e3, by = c("variable")]

  Cache(Plots, centroidsLong, plot_CentroidShift, title = "Predicted vs. Observed centroid displacment each year",
        ggsaveArgs = list(width = 8, height = 10, units = "in", dpi = 300),
        filename = paste0(Par$type, ": Centroid Displacement Pred vs Observed ",
                          startToEnd), omitArgs = "filename")


  # Displacement Table
  centroids[, EastObs := c(NA, diff(xData)/1e3)]
  centroids[, NorthObs := c(NA, diff(yData)/1e3)]
  centroids[, EastPred := c(NA, diff(xPredicted)/1e3)]
  centroids[, NorthPred := c(NA, diff(yPredicted)/1e3)]
  centroids <- na.omit(centroids, cols = "EastPred")
  corEastDisplacement <- cor(centroids$EastObs, centroids$EastPred, method = "spearman")
  corNorthDisplacement <- cor(centroids$NorthObs, centroids$NorthPred, method = "spearman")
  sim$correlationsDisplacement <- c(East = corEastDisplacement, North = corNorthDisplacement)

  if (end(sim) - start(sim) >= 10) {
    centroids[, FiveYrPd := rep(c(paste0(layerName[1],"/",layerName[5]), paste0(layerName[6],"/",layerName[10])), each = 5)]

    centroids5Y <- centroids[, lapply(.SD, function(x) sum(x)), by = FiveYrPd,
                             .SDcols = c("EastObs", "NorthObs", "EastPred", "NorthPred")]
    centroids <- rbindlist(list(centroids, centroids5Y), fill = TRUE)
    centroids[is.na(layerName), layerName := FiveYrPd]
  }

  centroids2 <- as.data.table(t(centroids[, list(NorthObs, NorthPred, EastObs, EastPred)]))
  setnames(centroids2, centroids$layerName)
  centroids2 <- cbind(layerName = c("NorthObs", "NorthPred", "EastObs", "EastPred"), centroids2)


  sim$displacementTable <- centroids2 %>%
    gt() %>%
    tab_spanner(
      label = "Annual displacement (km/y)",
      columns = grep(value = TRUE, "^X.{4,4}$", colnames(centroids2))
    ) %>%
    tab_spanner(
      label = "Net displacement\n(km/5 y)",
      columns = grep(value = TRUE, "^X.+/.+", colnames(centroids2))
    )
  gtsave(sim$displacementTable,
         filename = file.path(outputPath(sim), "figures",
                              paste0(Par$type, ": displacementTable ", startToEnd, ".png")))


  return(invisible(sim))
}

##########################


### plotting
plotFn <- function(sim) {
  pBest <- sim$fit_mpbSpreadOptimizer$optim$bestmem

  plotKernels(pBest)



  ## Histograms showing that there is no relationship between where beetle is and
  #  how much pine there is
  par(mfrow = c(3,4));
  for(i in 1:10/10) {
    cc <- sim$massAttacksStack$X2011[][sim$propPineRas[] < i & sim$propPineRas[] > (i - 0.1)];
    hist(log(cc), xlim = c(-1, 10), breaks = 15,
         main = paste0("Prop pine: ", i - 0.1, " to ", i), xlab = "log number attacked trees")
  }

  return(invisible(sim))
}

### spread
dispersalFitIndiv <- function(quotedSpread, propPineRas, studyArea, massAttacksDT, massAttacksStack,
                         rasterToMatch, maxDistance, # massAttacksRas,
                         params, #currentTime, bgSettlingProp,
                         type, reqdPkgs,
                         windDirStack, windSpeedStack, dispersalKernel, paths, figurePath,
                         cores, .runName, growthData = NULL, hostCumDT = NULL, seedMembers = NULL,
                         climateSuitabilityMaps = NULL) { # fitHorizon only

  if (isTRUE(any(is.na(cores)))) cores <- NULL
  # Make sure propPineRas is indeed a proportion
  mv <- maxFn(propPineRas)
  if (mv > 1)
    propPineRas[] <- propPineRas[] / 100 ## much faster than calc; ## TODO: allow different params per species

  # Set NAs on propPineRas to 0
  nas <- is.na(propPineRas[])
  propPineRas[nas] <- 0

  # Put objects in Global for objFun -- this is only when not using multi-machine cluster
  omitPastPines <- FALSE # was TRUE ... but maybe bad because there are many that have multiple years
  kern <- substr(tolower(dispersalKernel), start = 1, stop = 6)
  ll <- list()
  ## the mean distance is fitted as log10(m): DE then searches 250 m to maxDistance evenly in ratio
  lower_meanDist <- log10(250)
  upper_meanDist <- log10(maxDistance)
  upper_advectionMag <- 2 # 2011, 2012, 2016 are all high
  lower_advectionMag <- 0.000001
  upper_sdDist <- 30
  pars <- switch(kern,
                 weibul = {
                   ll$p <- do.call(c, params[c("p_meanDist", "p_advectionMag", "p_sdDist")])
                   ll$lower <- c(lower_meanDist,  lower_advectionMag,  0.01)
                   ll$upper <- c(upper_meanDist, upper_advectionMag, upper_sdDist) # changed Feb 21, 2025 Eliot: was 105000, 2000, 3.5
                   ll
                 },
                 genera = {
                   ll$p <- do.call(c, params[c("p_meanDist", "p_advectionMag", "p_sdDist", "p_nu")])#, "p_advectionDir")])
                   ll$lower <- c(lower_meanDist,  lower_advectionMag,  0.3, 0.5)
                   ll$upper <- c(upper_meanDist, upper_advectionMag, upper_sdDist, 10)
                   ll
                 },
                 expone = {
                   ll$p <- do.call(c, params[c("p_meanDist", "p_advectionMag")])
                   ll$lower <- c(lower_meanDist,  lower_advectionMag)
                   ll$upper <- c(upper_meanDist, upper_advectionMag)
                   ll
                 },
                 twodt = {
                   ll$p <- do.call(c, params[c("p_meanDist", "p_advectionMag", "p_sdDist")])
                   ll$lower <- c(lower_meanDist,  0.1,  0.01)
                   ll$upper <- c(upper_meanDist, upper_advectionMag, upper_sdDist)
                   ll
                 },
                 mixwei = {
                   ## short part (mean, sd; no wind), wind on the long part only; the long mean is the
                   ## short's times 10^p_log10LongRatio, so it can't fall below it (no label switching)
                   ll$p <- c(do.call(c, params[c("p_meanDist", "p_advectionMag", "p_sdDist")]),
                             p_log10LongRatio = 1, p_sdDistLong = 1, p_mixShort = 0.5)
                   ll$lower <- c(lower_meanDist, lower_advectionMag, 0.01, 0, 0.01, 0)
                   ## the long part's CV up to 30 (capped at 2 in 58c24c5 so it could not stand in for immigration;
                   ## immigration is its own term, and the fits without it sat at 30, 18-51 log-likelihood units better)
                   ll$upper <- c(upper_meanDist, upper_advectionMag, upper_sdDist, 3, 30, 1)
                   ll
                 },
  )

  p <- pars$p
  lower <- pars$lower
  upper <- pars$upper
  p[1] <- log10(p[1])
  ## after the kernel's parameters, before the growth's (which are taken from the end); see paramIndex()
  pIdx <- paramIndex(dispersalKernel, params)
  if (!is.null(pIdx$host)) {
    p <- c(p, p_log10HostPerHa = 2); lower <- c(lower, -1); upper <- c(upper, 4)
  }
  if (!is.null(pIdx$nbSize)) {
    p <- c(p, p_log10NBsize = -0.7); lower <- c(lower, -3); upper <- c(upper, 2)
  }
  if (!is.null(pIdx$stayHome)) {
    if (!identical(params$likelihoodCells, "allPine")) stop("stayHome needs likelihoodCells = 'allPine'")
    p <- c(p, p_stayHome = 0.5); lower <- c(lower, 0); upper <- c(upper, 1)
  }
  if (!is.null(pIdx$immigrants)) {
    if (!identical(params$likelihoodCells, "allPine")) stop("immigration needs likelihoodCells = 'allPine'")
    ## 0 to 1e8 trees; 0 to 0.05 per km (an e-folding distance of 20 km or more; 0 is even)
    if (is.null(pIdx$immigrantSd)) {
      p <- c(p, p_log10ImmigrantsPlus1 = 3, p_immigrantDecayPerKm = 0.005)
      lower <- c(lower, 0, 0); upper <- c(upper, 8, 0.05)
    } else {
      p <- c(p, p_log10ImmigrantsMedian = 3, p_immigrantDecayPerKm = 0.005, p_log10ImmigrantsSd = 1)
      lower <- c(lower, -1, 0, 0.05); upper <- c(upper, 6, 0.05, 3)
    }
    if (!is.null(pIdx$growthSd)) {
      p <- c(p, p_growthYearSd = 0.3); lower <- c(lower, 0.02); upper <- c(upper, 2)
    }
  }
  if (!is.null(pIdx$cov)) {
    p <- c(p, setNames(rep(0, length(pIdx$cov)), sub("^COV_", "p_growthCov_", names(pIdx$cov))))
    lower <- c(lower, rep(-3, length(pIdx$cov))); upper <- c(upper, rep(3, length(pIdx$cov)))
  }
  stopifnot(length(p) == pIdx$nKernelAndExtra)
  HaPerPixel <- NULL # objFunInner regrows each source year from p only when the growth is fitted
  if (identical(params$dataset, "Ricker")) {
    ## appended after the kernel's parameters: rickerGrowth() takes the last 3
    p <- c(p, p_growthR0 = 0, p_growthClimate = 0, p_growthK = 1)
    fitClim <- !isFALSE(params$fitRickerClimate)
    lower <- c(lower, -3, if (fitClim) -5 else 0, 0.05)
    upper <- c(upper, 4, if (fitClim) 5 else 0, 50)
    HaPerPixel <- prod(terra::res(massAttacksStack)) / 1e4
  } else if (identical(params$dataset, "Boone2011fit")) {
    ## appended after the kernel's parameters: booneFitGrowth() takes the last 2 (3 with fitBooneCrowding)
    p <- c(p, p_booneLog10Scale = 0, p_booneShift = 0)
    fitShift <- !isFALSE(params$fitBooneShift)
    lower <- c(lower, -1, if (fitShift) -2 else 0)
    ## booneShift's upper was 2 and the density scale's 3: fits sat on them. From about 10^4 growth is the same at
    ## every density
    upper <- c(upper, 6, if (fitShift) 4 else 0)
    if (isTRUE(pIdx$booneCrowding)) {
      p <- c(p, p_booneLog10Crowding = log10(0.03)) # Boone's own coefficient
      lower <- c(lower, -4); upper <- c(upper, 0)
    }
    HaPerPixel <- prod(terra::res(massAttacksStack)) / 1e4
  }
  growDataset <- params$dataset
  hostHaPerPixel <- prod(terra::res(massAttacksStack)) / 1e4
  likelihoodCells <- params$likelihoodCells
  toCellsForFit <- NULL
  if (identical(likelihoodCells, "allPine")) {
    ## each tEnd's scored cells: its attacked cells plus the cells prediction would score from t0's attacks
    lays <- names(massAttacksStack)
    toCellsForFit <- setNames(lapply(seq_along(lays)[-1], function(i) {
      t0Pix <- massAttacksDT[layerName == lays[i - 1]]$pixel
      union(massAttacksDT[layerName == lays[i]]$pixel,
            cellsThatCanBeAttacked(massAttacksStack[[1]], t0Pix, propPineRas, params$thresholdPineProportion))
    }), lays[-1])
  }

  seqData <- NULL
  if (!is.null(pIdx$fitHorizon)) {
    if (is.null(toCellsForFit) || is.null(HaPerPixel)) stop("fitHorizon needs likelihoodCells = 'allPine' and a fitted growth")
    if (!is.null(pIdx$immigrantSd) || !is.null(pIdx$cov) || !is.null(hostCumDT) || isTRUE(params$growthNeighbourhood > 1))
      stop("fitHorizon is not available with immigrationByYear, growthCovariates, a fitted hostDepletion or growthNeighbourhood")
    seqData <- list(cells = sort(unique(unlist(toCellsForFit))),
                    climate = lapply(setNames(lays, lays), function(l)
                      ## not used in the growth: the same everywhere, so the cells share growth curves (nbExpectedGrowth())
                      if (identical(pIdx$booneClimateInput, "none") && identical(params$dataset, "Boone2011fit"))
                        rep(0, terra::ncell(massAttacksStack)) else
                          terra::values(climateSuitabilityMaps[[overwinterLayerName(l)]], mat = FALSE)),
                    control = if ("CONTROLLED" %in% names(massAttacksDT))
                      massAttacksDT[, .(shareTreat = sum(CONTROLLED) / sum(ATKTREES),
                                        propTreat = sum((CONTROLLED / ATKTREES)[CONTROLLED > 0]) / max(sum(CONTROLLED > 0), 1)),
                                    by = "layerName"])
  }

  # p_sdDist <- p["p_sdDist"] # sqrt(variance(of the Weibull distribution)) --> contributes to shape and scale parameters
  p_advectionMag <- p["p_advectionMag"]
  if (!is.na(params$fitSeed)) set.seed(params$fitSeed)
  p[] <- sapply(seq_along(p), function(x) runif(1, lower[x], upper[x]))
  names(lower) <- names(p)
  names(upper) <- names(p)
  initialpop <- NULL
  ## With fitSeed, the population is drawn here even with no seed members: clusters' per-generation cache
  ## key holds the starting population, not the seed, so a population left for DEoptim to draw (NULL) gave
  ## every seed the same key, and seed 2 replayed seed 1's fit (2010-2011, which no seedFits run has).
  if (length(seedMembers) || !is.na(params$fitSeed)) {
    ## the seeded members first, then random ones: clusterSetup keeps the first NP rows (one per worker)
    seeds <- if (length(seedMembers))
      do.call(rbind, lapply(seedMembers, nestedMember, target = names(p), lower = lower, upper = upper))
    initialpop <- rbind(seeds, t(replicate(max(200, params$nCoresNeeded), runif(length(p), lower, upper))))
    colnames(initialpop) <- names(p)
  }

  libPaths <- .libPaths()

  # Identify the objsToExport -- needs to be ALL the formalArgs of the objFun
  #   however, don't pass ones that are passed manually at the DEoptim call
  #   Generally, only pass "very small" objects in the DEoptim call. Large ones do this way (i.e.,
  #   export them first.
  objFunInner <- objFunInner
  objsToExport <- setdiff(formalArgs("objFun"),
                          # The following are small and passed at the time of the DEoptim call
                          c("p", "quotedSpread", "distanceFunction", "mode"))
  # need both the objsToExport vector, and the object called "objsToExport"
  objsToExport <- c(objsToExport, "reqdPkgs", "objsToExport", "libPaths")

  if (any(type %in% c("DEoptim", "fit", "predict"))) {

      # ips <- c(rep("localhost", 6), # rep("n54", 8), rep("n14", 8), rep("n105", 8),
      #          rep("n181", 22),
      #          rep("n179", 22),
      #          rep("n169", 50))
      # ips <- rep("n169", 30)
      numCoresNeeded <- length(cores) # This is one per true core on 4 machines, 56, 56, 28, 28 cores each

      # c("rgdal", "rgeos", "sf", "sp", "raster", "terra", "lwgeom")
      reqdPkgs <- unique(c("SpaDES.tools", # names only: the workers library() each; reqdPkgs installs it. "raster",
                           "CircStats",
                           "data.table",
                           "purrr", "mpbutils", "gamlss",
                           # "rgdal", "rgeos",
                           "sf",
                           #"sp", "raster",
                           "terra", "lwgeom"))#,
      #reqdPkgs))
      # browser() # do a dryRun of final DEOptim
      control <- clusterSetup(messagePrefix = .runName,
                              strategy = 3, itermax = params$itermax, cores = cores, # logPath = file.path(dataPath(sim)),
                              libPath = libPaths[1],
                              logPath = file.path(paths$outputPath, "log"),
                              objsNeeded = objsToExport,
                              pkgsNeeded = reqdPkgs, nCoresNeeded = params$nCoresNeeded, initialpop = initialpop)
      on.exit(try(parallel::stopCluster(control$cl)), add = TRUE)
      # put objsToExport into .GlobalEnv -- the DEoptim function gets all arguments from .GlobalEnv
      if (FALSE) { # all brought into clusterSetup
        list2env(mget(objsToExport), envir = .GlobalEnv)
        on.exit(rm(list = objsToExport, envir = .GlobalEnv), add = TRUE)

        # 213 appears slower than rest
        # ipsNum <- c(189, 184, 217, 97, 106, 220, 213)
        # ips <- paste0("10.20.0.", ipsNum)
        # ips <- rep(ips, c(33, 16, 13, 23, 20, 5, 0))
        # ips <- rep("localhost", 10)
        # adjustments = 1#c(0.8, 1, 1, 1, 1, 1, 1)

      }

      stPre <- Sys.time()
      stFileName <- gsub(":", "-", format(stPre))

      # This series of functions including the first "if" block below is to try to determine if
      #   the DEoptim needs rerunning. If it doesn't, then don't bother setting up cluster.
      # cacheID <- "34814d19554e3e4b" # This is manual override the DEoptim cache. Set to NULL if need to rerun.
      cacheID <- NULL

      # This is customized to work on both Linux and Windows
      control <- clusters:::controlSet(control)
      if (identical(params$initialPopMethod, "emulator"))
        control$initialpop <- emulatorInitialpop(control$cl, lower, upper, seeds = if (length(seedMembers)) seeds,
                                                 params = params, quotedSpread = quotedSpread,
                                                 objFunInner = objFunInner)
      else if (!identical(params$initialPopMethod, "random"))
        stop("initialPopMethod must be 'random' or 'emulator'; got ", params$initialPopMethod, call. = FALSE)

      # send objects to .GlobalEnv where the objFun will look for them
      list2env(mget(objsToExport), envir = .GlobalEnv)
      on.exit(rm(list = objsToExport, envir = .GlobalEnv), add = TRUE)

      if (FALSE) {
        (stMem <- system.time(
          DEout <- objFun(p = c(100000, 0.1, 2), quotedSpread = quotedSpread, objFunInner = objFunInner)
        ))
        print(stMem)
      } else {
        DEout <- clusters::DEoptimIterative(fn = objFun,
                                              lower = lower,
                                              upper = upper,
                                              # itersToDo = seq(objsForDEoptim$control$itermax),
                                              control = control,
                                              quotedSpread = quotedSpread,
                                              objFunInner = objFunInner,
                                              # iterStep,
                                              # itermax = objsForDEoptim$control$itermax,
                                              # .c, #objsForDEoptim$control$c,
                                              # FS_formula, covMinMax, tests, maxFireSpread, mutuallyExclusive,
                                              # doObjFunAssertions, Nreps, objFunCoresInternal, thresh, rep,
                                              .verbose = 1, .plots = Par$.plots,
                                              runName = .runName,
                                              figurePath = figurePath, cachePath = paths$cachePath,
                                              ## objFun is a summed -log-likelihood: real values pass 1e6 at 250 m;
                                              ## it refuses with Inf (PredictiveEcology/clusters#75)
                                              failValue = Inf,
                                              convergence = params$deoptimConvergence)
      }
      if (identical(likelihoodCells, "allPine")) {
        ## in-sample fit on an absolute scale, at the best parameters, on the cells the likelihood scored
        best <- DEout[[length(DEout)]]$member$bestmemit
        predDT <- objFun(p = best, quotedSpread = quotedSpread, objFunInner = objFunInner, mode = "predict")
        attr(DEout, "fitMetrics") <- fitMetrics(predDT)
      }
  }
  return(DEout)
}

#' DEoptim's starting population from the emulator search
#'
#' `spreadEmulator::emulateObjective()` on the fit's cluster: each batch is one evaluation per worker, load-balanced
#' (an evaluation takes seconds to minutes, depending on the parameters). A set the objective cannot evaluate (an
#' error) is `NA`, which the emulator treats as its worst value; a refused set is `Inf`, the same.
#'
#' @param cl the fit's cluster.
#' @param lower,upper the bounds, named.
#' @param seeds matrix or `NULL`; the seedFits members, kept first.
#' @param params the module's parameters (`initialPopMethod`, `emulatorControl`, `fitSeed`).
#' @param quotedSpread,objFunInner as for `objFun()`.
#' @return a matrix: the seeds, then the emulator's points, `length(cl)` rows (columns `names(lower)`).
emulatorInitialpop <- function(cl, lower, upper, seeds, params, quotedSpread, objFunInner) {
  NP <- length(cl)
  evaluate <- function(P, seed) {
    out <- parallel::clusterApplyLB(cl, asplit(P, 1L), function(p, fn, quotedSpread, objFunInner)
      tryCatch(fn(p = p, quotedSpread = quotedSpread, objFunInner = objFunInner), error = function(e) NA_real_),
      fn = objFun, quotedSpread = quotedSpread, objFunInner = objFunInner)
    as.numeric(unlist(out))
  }
  ctl <- utils::modifyList(params$emulatorControl, list(batchSize = NP))
  message("mpbRedTopSpread: emulator search for the starting population (", length(lower), " parameters, ", NP,
          " workers)")
  emu <- spreadEmulator::emulateObjective(evaluate, lower, upper, NP = NP, control = ctl,
                                          seed = if (is.na(params$fitSeed)) 1L else params$fitSeed)
  message("mpbRedTopSpread: emulator done: ", nrow(emu$evals), " evaluations; best ", signif(min(emu$objFunVal), 8),
          " (", emu$stopReason, ")")
  pop <- rbind(seeds, emu$pop)[seq_len(NP), , drop = FALSE]
  colnames(pop) <- names(lower)
  pop
}

#' Each `runs`' best parameters for the window `start`_`end` (its latest DE file), named
seedMembersFor <- function(runs, outputsDir, start, end) {
  if (all(is.na(runs))) return(NULL)
  ## a run without this window is skipped: a nested model may have no fit there (ecoregions' Dv4, without
  ## immigrants, refused every parameter set in 4 of its 6 windows)
  out <- lapply(runs, function(r) {
    fs <- dir(file.path(outputsDir, r, "mpbRedTopSpread", DEobjsDir), pattern = paste0("_", start, "_", end, "_"),
              full.names = TRUE)
    if (!length(fs)) {
      message("seedFits: no ", start, "_", end, " fit in ", r, "; not used for this window")
      return(NULL)
    }
    DE <- readRDS(tail(sort(fs), 1))
    last <- DE[[length(DE)]]
    setNames(last$member$bestmemit, names(last$member$lower))
  })
  Filter(Negate(is.null), out)
}

#' A fit's parameters `src` as a member of the model with parameters `target` that nests it: immigrants 0;
#' a single Weibull (with wind) is mixWeibull's long part alone (p_mixShort 0, the long mean the same)
nestedMember <- function(src, target, lower, upper) {
  out <- setNames(rep(NA_real_, length(target)), target)
  common <- intersect(names(src), target)
  out[common] <- src[common]
  if ("p_mixShort" %in% target && !"p_mixShort" %in% names(src))
    out[c("p_mixShort", "p_log10LongRatio", "p_sdDistLong")] <- c(0, 0, src[["p_sdDist"]])
  if ("p_log10ImmigrantsPlus1" %in% target && !"p_log10ImmigrantsPlus1" %in% names(src))
    out[c("p_log10ImmigrantsPlus1", "p_immigrantDecayPerKm")] <- 0
  out[setdiff(grep("^p_growthCov_", target, value = TRUE), names(src))] <- 0
  if (anyNA(out)) stop("seedFits: no value for ", paste(target[is.na(out)], collapse = ", "))
  if (any(out < lower | out > upper))
    message("seedFits: ", paste(target[out < lower | out > upper], collapse = ", "), " clamped to the bounds")
  pmin(pmax(out, lower), upper)
}

#' Absolute-scale fit metrics per tEnd from `objFun(mode = "predict")`: AUC of the predicted attacked trees
#' for attacked vs not attacked cells, Spearman correlation, and R2 of log1p(predicted) vs log1p(observed)
#' (squared correlation, and 1 - SSE/SST, which also penalizes bias)
fitMetrics <- function(predDT) {
  predDT[, predObsMetrics(pred, obs), by = c(intersect(c("start", "step"), names(predDT)), "tEnd")] # start, step: fitHorizon
}

predObsMetrics <- function(pred, obs) {
  att <- obs > 0
  r <- rank(pred); n1 <- as.numeric(sum(att)); n0 <- as.numeric(sum(!att))
  lp <- log1p(pred); lo <- log1p(obs)
  list(nCells = length(pred), nAttacked = sum(att), obsTotal = sum(obs), predTotal = sum(pred),
       predZeroOnAttacked = sum(pred[att] == 0),
       AUC = (sum(r[att]) - n1 * (n1 + 1) / 2) / (n1 * n0),
       spearman = suppressWarnings(cor(pred, obs, method = "spearman")),
       R2log1p = suppressWarnings(cor(lp, lo))^2,
       NSElog1p = 1 - sum((lo - lp)^2) / sum((lo - mean(lo))^2))
}

forecastWindowCols <- c("NYearsTraining", "StartTrainingYear", "EndTrainingYear", "PredictedYear", "ForecastHorizon")

#' Out-of-sample scores per forecast (window x predicted year): `dt` has forecastWindowCols, `pred` and `obs`
#' for every cell of the area scored (0 where none). fitMetrics()'s measures, plus Kevan Rastello's
#' management score (MPBforecasting::get_custom_metric): the percent of the observed infestations that are
#' in the `topN` cells with the highest forecast (ties in the order given), one column per value
scoreForecasts <- function(dt, topN) {
  dt[, {
    o <- order(pred, decreasing = TRUE)
    c(predObsMetrics(pred, obs), list(AUCPR = averagePrecision(pred, obs), captureAUC = captureArea(pred, obs)),
      setNames(lapply(topN, function(n) 100 * sum(obs[head(o, n)]) / sum(obs)), paste0("top", topN, "Pct")))
  }, by = forecastWindowCols]
}

#' Area under the precision-recall curve (average precision): the precision (share of the cells called attacked that
#' are) averaged over the attacked cells, highest forecast first. Unlike the AUC it gives no credit for the many
#' unattacked cells far from any attack. Tied forecasts enter together. No skill: the share of cells attacked.
averagePrecision <- function(pred, obs) {
  att <- obs > 0
  if (!any(att)) return(NA_real_)
  g <- rowsum(cbind(1, att), -pred) # rows sorted by -pred: the highest forecast first
  sum(g[, 2] * cumsum(g[, 2]) / cumsum(g[, 1])) / sum(att)
}

#' Area under the capture curve: the share of the observed infestations in the n cells with the highest
#' forecast, against n / all cells, for every n (topN is one point of it). Tied forecasts take the expected
#' curve over their orders (a straight line across the tie), so ties neither help nor hurt. 0.5: no skill;
#' 1: all infestations in a vanishing share of the cells.
captureArea <- function(pred, obs) {
  if (!sum(obs) > 0) return(NA_real_)
  g <- rowsum(cbind(1, obs), -pred) # rows sorted by -pred: the highest forecast first
  x <- c(0, cumsum(g[, 1])) / length(pred)
  y <- c(0, cumsum(g[, 2])) / sum(obs)
  sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
}

#' Null model "same as last year + neighbours": last year's attacks `v`, with ties (mostly the cells with
#' none) broken by a Gaussian-weighted sum of last year's attacks around each cell (sd `sigma` m). The tie
#' break is scaled below 1e-6, so it never reorders cells whose attacks differ. `r` is a SpatRaster of `v`;
#' returns the values of every cell (doubles: a raster's 32-bit floats would lose the tie break).
neighbourTieBreak <- function(r, sigma = 1000) {
  v <- terra::values(r, mat = FALSE)
  v[is.na(v)] <- 0
  r <- terra::setValues(terra::rast(r), v)
  nb <- terra::values(terra::focal(r, terra::focalMat(r, sigma, "Gauss"), fun = "sum", na.rm = TRUE), mat = FALSE)
  nb[is.na(nb)] <- 0
  if (max(nb) > 0) v + 1e-6 * nb / max(nb) else v
}

#' neighbourTieBreak for points (Kevan's cells, whose coordinates need not form an exact grid in the run's CRS):
#' the Gaussian-weighted sum over all points, by distance, in chunks of rows
neighbourTieBreakXY <- function(x, y, v, sigma = 1000, chunk = 500) {
  v[is.na(v)] <- 0
  src <- which(v > 0)
  nb <- numeric(length(v))
  if (length(src)) for (i in split(seq_along(v), ceiling(seq_along(v) / chunk))) {
    d2 <- outer(x[i], x[src], "-")^2 + outer(y[i], y[src], "-")^2
    nb[i] <- as.vector(exp(-d2 / (2 * sigma^2)) %*% v[src])
  }
  if (max(nb) > 0) v + 1e-6 * nb / max(nb) else v
}

#' Null model "same as last year + control", as a multiple of last year's total: the share of last year's attacked trees
#' left uncontrolled x the new attacks per uncontrolled tree (the median of the window's own years), each forecast year.
#' `control`: per year, sumInfestations and sumControlled. NA if a year of the window has no record.
salyControlFactor <- function(control, start, end, horizon) {
  d <- control[match(start:end, control$year), ]
  left <- d$sumInfestations - d$sumControlled
  growth <- stats::median(d$sumInfestations[-1] / left[-length(left)])
  (left[length(left)] / d$sumInfestations[length(left)] * growth)^horizon
}

#' Two forecasts of the same cells together: the mean of each cell's two ranks (equal weights, nothing fitted). It orders
#' the cells; it is not a number of trees.
meanRank <- function(a, b) (rank(a) + rank(b)) / 2

#' Kevan's grid: each forecast's CCM (all his cells) with his observed infestations in the predicted year.
#' Forecast years his data do not have are dropped.
kevanForecastObs <- function(forecastsForKevan, pointsA) {
  k <- as.data.table(sf::st_drop_geometry(sf::st_as_sf(pointsA)))
  obs <- k[, .(obs = sum(infestations, na.rm = TRUE)), by = .(CellID = cellID, PredictedYear = year)]
  out <- obs[forecastsForKevan, on = c("CellID", "PredictedYear"), nomatch = NULL]
  setnames(out, "CCM", "pred")
  out[, c(forecastWindowCols, "CellID", "pred", "obs"), with = FALSE]
}

#' The run's own grid: every study-area cell (non-NA in rasterToMatch, aggregated to the fit's grid like
#' massAttacksStack, so the same cells whatever the pine map), the forecast (0 where none) against the
#' attacks fitted on (massAttacksStack). One forecast at a time; years with no attack layer are dropped.
#' `forKOther`: a second forecast; the two are scored together (meanRank).
wholeAreaScores <- function(forK, windows, massAttacksStack, rasterToMatch, topN, forKOther = NULL) {
  if (!inherits(rasterToMatch, "SpatRaster")) rasterToMatch <- terra::rast(rasterToMatch) # rast(SpatRaster) drops values
  inArea <- terra::not.na(rasterToMatch)
  fact <- round(terra::res(massAttacksStack)[1] / terra::res(inArea)[1])
  if (fact > 1) inArea <- terra::aggregate(inArea, fact, fun = "max", na.rm = TRUE)
  if (!isTRUE(terra::compareGeom(inArea, massAttacksStack, stopOnError = FALSE)))
    stop("wholeAreaScores: rasterToMatch, aggregated, is not on massAttacksStack's grid")
  cells <- which(terra::values(inArea, mat = FALSE) %in% 1)
  w <- windows[paste0("X", PredictedYear) %in% names(massAttacksStack)]
  rbindlist(lapply(seq_len(NROW(w)), function(i) {
    win <- w[i]
    predOnCells <- function(f) {
      pr <- f[win, on = c("StartTrainingYear", "EndTrainingYear", "PredictedYear"), nomatch = NULL][
        , .(pred = sum(CCM)), by = pixelName]
      v <- pr$pred[match(cells, pr[[pixelName]])]
      v[is.na(v)] <- 0
      v
    }
    pred <- predOnCells(forK)
    if (!is.null(forKOther)) pred <- meanRank(pred, predOnCells(forKOther))
    dt <- data.table(pred = pred, obs = terra::values(massAttacksStack[[paste0("X", win$PredictedYear)]],
                                                      mat = FALSE)[cells])
    set(dt, which(is.na(dt$obs)), "obs", 0)
    scoreForecasts(cbind(win[rep(1L, NROW(dt))], dt), topN)
  }))
}



spiralDistances <- function(pixelGroupMap, maxDis, cellSize) {
  spiral <- which(focalWeight(pixelGroupMap, maxDis, type = "circle")>0, arr.ind = TRUE) -
    ceiling(maxDis/cellSize) - 1
  spiral <- cbind(spiral, dists = sqrt( (0 - spiral[,1]) ^ 2 + (0 - spiral[, 2]) ^ 2))
  spiral <- spiral[order(spiral[, "dists"], apply(abs(spiral), 1, sum),
                         abs(spiral[, 1]), abs(spiral[, 2])),, drop = FALSE]
}

distanceFunction <- function(dist, # angle,
                             landscape, fromCell, toCells, fromXY, toXYs, # nextYrVec,
                             propPineRas, p_advectionMag, windDir, p_meanDist, p_sdDist,
                             dispersalKernel, # maxDistance,
                             windSpeed, p_nu = NULL, perCellShare = FALSE, cellArea = NULL, p_stayHome = 0,
                             p_meanDistLong = NULL, p_sdDistLong = NULL, p_mixShort = NULL) {
  dist0 <- if (is.null(dim(dist))) dist else dist[, 1, drop = TRUE] # before wind: the mixture's short part

  if (p_advectionMag > 0) {
    # fromAndToXY <- xyFromCell(propPineRas, c(fromCell, toCells))
    # len <- length(fromCell)
    # fromXY <- fromAndToXY[seq(len), ]
    # toXYs <- fromAndToXY[-seq(len), ]
    if (missing(fromXY))
      fromXY <- xyFromCell(propPineRas, fromCell)
    if (missing(toXYs))
      toXYs <-  xyFromCell(propPineRas, toCells)
    if (length(windDir) > 1) {
      windDir <- windDir[fromCell]
      windSpeed <- windSpeed[fromCell]
    }
    pAdvecMagTimesWindSpeed <- p_advectionMag*windSpeed
    radWindDir <- rad(windDir)
    advectionXY <- c(x = sin(radWindDir)*pAdvecMagTimesWindSpeed,
                     y = cos(radWindDir)*pAdvecMagTimesWindSpeed)
    # The advection is pushing the things in a direction. We need to adjust the distance
    #   so that it is bigger or smaller, based on the
    # distStd <- dist# /p_meanDist
    x <- toXYs[, 'x'] - advectionXY[1]*dist
    y <- toXYs[, 'y'] - advectionXY[2]*dist
    newTo <- cbind(x, y)
    colnames(newTo) <- c("x", "y")
    if (!is.null(dim(dist))) dist <- dist[, 1, drop = TRUE]
    # dists <- cbind(origX = toXYs[, "x"], origY = toXYs[, "y"],
    #                origDist = dist,
    #                .pointDistance(from = fromXY, newTo, angles = FALSE))

    dist <- sqrt((fromXY[, "x"] - newTo[, "x"])^2 +
                   (fromXY[, "y"] - newTo[, "y"])^2)
    # dist <- .pointDistance(from = fromXY, newTo, angles = FALSE)[, "dists"]
    # dist <- dists[, "dists"]
  }

  if (!is.null(p_mixShort)) {
    ## mixWeibull: a share p_mixShort follows the short kernel, unmoved by wind; the rest the long one
    prob <- p_mixShort * kernelShare(dist0, p_meanDist, p_sdDist, perCellShare, cellArea) +
      (1 - p_mixShort) * kernelShare(dist, p_meanDistLong, p_sdDistLong, perCellShare, cellArea)
    if (p_stayHome > 0) prob <- (1 - p_stayHome) * prob + p_stayHome * (toCells == fromCell)
    return(prob * landscape[fromCell])
  }
  prob <- kernelFn(p_meanDist, p_sdDist, dispersalKernel, dist, p_nu = p_nu)
  if (isTRUE(perCellShare)) {
    ## `prob` is a density per metre of distance: summed over cells it is 2*pi*meanDist/cellArea, not 1,
    ## and 0 in the source cell. The share of the source's dispersers landing in a cell is the 2-D density
    ## f(r) / (2*pi*r) times the cell's area; within the cell's own radius, the chance of landing there.
    A <- cellArea # m^2; `landscape` arrives here as values, without a resolution
    R <- sqrt(A / pi)
    own <- dist < R
    prob[!own] <- prob[!own] / (2 * pi * dist[!own]) * A
    if (any(own)) prob[own] <- kernelCdf(R, p_meanDist, p_sdDist, dispersalKernel, p_nu = p_nu)
    ## stayHome: a share p_stayHome of the dispersers stays in the source cell; the rest follow the kernel
    ## (the source cell itself: `own` is judged after advection, which can bring a neighbour within R)
    if (p_stayHome > 0) prob <- (1 - p_stayHome) * prob + p_stayHome * (toCells == fromCell)
  } else if (p_stayHome > 0) {
    stop("p_stayHome needs perCellShare (likelihoodCells = 'allPine')")
  }

  ll <- landscape[fromCell] # THIS BRINGS THE NUMBER OF SOURCE RED TREES INTO THE DISTANCE CALCULATION

  # PROPAGULE SHADOW -- PROBABILITY * SOURCE ABUNDANCE
  prob1 <- prob * ll
  return(prob1)
}

aggregateRasByDT <- function(ras, newRas, fn = sum) {
  whNonNA <- which(!is.na(ras[]))
  rc2 <- rowColFromCell(ras, whNonNA)
  if (!all(((res(newRas)/res(ras)) %% 1) == 0))
    stop("The resolutions of the original raster and new raster are not integer multiples")
  disaggregateFactor <- unique(res(newRas)/res(ras))
  dt <- data.table(vals = ras[][whNonNA], ceiling(rc2 / disaggregateFactor))
  dt2 <- dt[, list(vals = fn(vals)), by = c("row", "col")]
  pixes <- cellFromRowCol(newRas, row = dt2$row, col = dt2$col)
  newRasOut <- raster(newRas)
  newRasOut[pixes] <- dt2$vals
  newRasOut

}


grow <- function(massAttacksDT, dataset, HaPerPixel, growthData, p = NULL, pIdx = NULL) {#, year = NULL) {
  ## determine the actual growth based on the actual number of attacked trees/ha
  # layerNames <- unique(massAttacksDT$layerName)
  # if (!is.null(year)) layerNames <- grep(year, layerNames, value = TRUE)
  ## controlled trees (cut and burned) produce no beetles
  dispersers <- if ("CONTROLLED" %in% names(massAttacksDT))
    massAttacksDT$ATKTREES - massAttacksDT$CONTROLLED else massAttacksDT$ATKTREES
  massAttacksDT[, greenTreesYr_t := 0]
  has <- dispersers > 0
  if (dataset %in% c("Ricker", "Boone2011fit")) {
    ## fitted with the kernel: unknown until p is
    if (is.null(p)) massAttacksDT[, greenTreesYr_t := NA_real_] else if (identical(dataset, "Ricker"))
      massAttacksDT[has, greenTreesYr_t := rickerGrowth(dispersers[has], CLIMATE, HaPerPixel, p)] else
      massAttacksDT[has, greenTreesYr_t := booneFitGrowth(dispersers[has], booneS(CLIMATE, pIdx), HaPerPixel, growthData, p,
                                                          crowding = isTRUE(pIdx$booneCrowding),
                                                          fixedCrowding = pIdx$booneCrowdingFixed %||% 0.03,
                                                          density = if ("NBDISP" %in% names(massAttacksDT))
                                                            NBDISP else dispersers[has])]
  } else {
    massAttacksDT[has, greenTreesYr_t := xt(dispersers[has], if (identical(dataset, "Boone2011")) booneS(CLIMATE, pIdx) else CLIMATE, dataset,
                                            HaPerPixel, growthData)]
  }
  ## growthCovariates: log growth + sum of coefficient x standardized covariate (columns COV_<name>)
  if (!is.null(p) && length(pIdx$cov))
    massAttacksDT[, greenTreesYr_t := greenTreesYr_t *
                    exp(as.vector(as.matrix(.SD) %*% as.numeric(p[pIdx$cov]))), .SDcols = names(pIdx$cov)]
  ## growthByYear: a forecast year's growth, times the typical year's (predictInner() sets it)
  if (!is.null(pIdx$yearGrowth)) massAttacksDT[, greenTreesYr_t := greenTreesYr_t * pIdx$yearGrowth]
  ## maxGrowthRate: no cell's beetles multiply by more than this in a year, the year's own growth included. Not in
  ## growthByYear's fit, where the year's growth is still unknown here (yearLogLik() integrates over it): capping the
  ## typical year alone let fits put every cell at the cap and hold it down with the years' growth, all below 1
  if (!is.null(pIdx$maxGrowthRate) && (is.null(pIdx$growthSd) || !is.null(pIdx$yearGrowth)))
    massAttacksDT[has, greenTreesYr_t := pmin(greenTreesYr_t, pIdx$maxGrowthRate * dispersers[has])]
  ## forecastTypicalGrowth: times the window's factor. After the cap (a lower factor before it would do nothing in the
  ## cells far above the cap), and capped again
  if (!is.null(pIdx$typicalGrowth))
    massAttacksDT[has, greenTreesYr_t := pmin(greenTreesYr_t * pIdx$typicalGrowth,
                                              (pIdx$maxGrowthRate %||% Inf) * dispersers[has])]

  return(massAttacksDT)
}


#' Ricker growth: dispersers * R, log(R) = r0 + c * climate - (dispersers per ha) / K
#' @param p The fitted parameters; the last 3 are p_growthR0, p_growthClimate, p_growthK (trees/ha).
rickerGrowth <- function(dispersers, climate, HaPerPixel, p) {
  gp <- tail(as.vector(p), 3)
  dispersers * exp(gp[1] + gp[2] * climate - dispersers / HaPerPixel / gp[3])
}

## Boone's climate term s from CLIMATE (winter survival), by booneClimateInput (pIdx): "mortality" 1 - survival,
## "none" 0, otherwise ("survival") survival
booneS <- function(climate, pIdx) switch(pIdx$booneClimateInput %||% "survival",
                                         mortality = 1 - climate, none = 0 * climate, climate)

#' Calibrated Boone (2011) growth: the 'Boone2011' curve of mpbutils::xt(), on a fitted density scale and shifted
#' @param density The dispersers per cell that set the per-capita growth (Allee effect and crowding): the cell's
#'   own, or growthNeighbourhood's mean over the cells around it (column NBDISP); each cell's own dispersers multiply it.
#' @param p The fitted parameters; the last 2 are p_booneLog10Scale (the curve's trees/ha = 10^it * the data's)
#'   and p_booneShift (added to log(R)). With both 0 this is xt(dispersers, climate, "Boone2011", HaPerPixel, growthData).
#' @param crowding TRUE: p has a third, last Boone parameter, p_booneLog10Crowding (log10 of the crowding coefficient,
#'   Boone's 0.03); FALSE: fixedCrowding.
#' @param fixedCrowding The crowding coefficient when it is not fitted (parameter booneCrowding; Boone's 0.03).
booneFitGrowth <- function(dispersers, climate, HaPerPixel, growthData, p, density = dispersers, crowding = FALSE,
                           fixedCrowding = 0.03) {
  gp <- tail(as.vector(p), if (crowding) 3 else 2)
  N <- 10^gp[1] * density / HaPerPixel
  dispersers * exp(mpbutils::growthFunction(log(N), climate, "Boone2011", growthData,
                                            crowding = if (crowding) 10^gp[3] else fixedCrowding) + gp[2])
}

hist.DEoptim <- function(DEobj, paramNames) {
  dt <- as.data.table(DEobj$member$pop)
  if (missing(paramNames))
    paramNames <- names(MPBfit$fit_mpbSpreadOptimizer$optim$bestmem)
  colnames(dt) <- paramNames
  dt <- melt(dt, measure.vars = seq(NCOL(dt)))
  gg <- ggplot(dt, aes(x = value)) +
    geom_histogram(bins = 15) +
    facet_grid(. ~ variable, scales = "free") +
    theme_bw()

  gg
}

summary2.DEoptim <- function(DEobj, title) {
  if (!missing(title))
    cat(paste(title, "\n"))
  cat(paste("Likelihood: ", round(DEobj$optim$bestval, 0), "\n"))
  cat(paste("Mean params: ", paste(round(apply(DEobj$member$pop, 2, mean), 2), collapse = ", "), "\n"))
  cat(paste("Best params: ", paste(round(DEobj$optim$bestmem, 2), collapse = ", "), "\n"))
}

plotKernels <- function(p, reps = 10) {
  if ( (is.na(p["meanDistSD"])))
    reps = 1
  nrows <- max(1, floor(sqrt(reps + 1)))
  ncols <- max(1, ceiling((reps + 1)/nrows))
  par(mfrow = c(nrows, ncols))
  if (is.null(names(p))) stop("p must be named and have these 3: p_meanDist, p_sdDist, meanDistSD")
  for (i in 1:reps) {
    p_meanDist <- p["p_meanDist"]
    if (!is.na(p["meanDistSD"]))
      p_meanDist <- rlnorm(1, log(p["p_meanDist"]), log(p["meanDistSD"]))

    p_sdDist = p["p_sdDist"]
    shapeScale <- weibullShapeScale(p_meanDist = p_meanDist, p_sdDist = p_sdDist)
    ww <- rweibull(1e4, shape = shapeScale$shape, scale = shapeScale$scale)
    hist(ww, xlim = c(0, 14e4), main = "", xlab = "Distance (m) from source")
    abline(v = p_meanDist, col = "red")
    abline(v = p[["p_meanDist"]], col = "green")
  }
  plot(type = "n", x = 1:10, axes = F, xlab = "", ylab = "")
  legend(x = 2, y = 8, col = c("red", "green"), lty= 1,
         legend = c("annual average", "global average"),
         cex = 1.5)
  mtext(text = "Dispersal kernels", outer = TRUE, line = -3, xpd = TRUE)
}

## A Weibull3 kernel at distances `dist`: the density, or with perCellShare the share of the source's
## dispersers landing in each cell (as distanceFunction() does for the single kernels)
kernelShare <- function(dist, p_meanDist, p_sdDist, perCellShare, cellArea) {
  prob <- kernelFn(p_meanDist, p_sdDist, "Weibull3", dist)
  if (isTRUE(perCellShare)) {
    R <- sqrt(cellArea / pi)
    own <- dist < R
    prob[!own] <- prob[!own] / (2 * pi * dist[!own]) * cellArea
    if (any(own)) prob[own] <- kernelCdf(R, p_meanDist, p_sdDist, "Weibull3")
  }
  prob
}

kernelFn <- function(p_meanDist, p_sdDist, dispersalKernel, dist, p_nu) {
  dispersalKernel <- tolower(dispersalKernel)
  if (grepl("weib", dispersalKernel)) {
    shapeScale <- weibullShapeScale(p_meanDist, p_sdDist)
    prob <- dweibull(dist, scale = shapeScale$scale, shape = shapeScale$shape)
  } else if (grepl("twodt", dispersalKernel)) {
    muConvert <- mpbutils:::kernel_twoDT_mean(1, 1)
    mu <- p_meanDist / muConvert
    prob <- kernel_twoDT(dist, mu, p = p_sdDist)
  } else if (grepl("generalgamma", dispersalKernel)) {
    prob <- dGG(dist, mu=p_meanDist, sigma=p_sdDist, nu=p_nu, log = F)
  } else {
    # Using exponential
    prob <- dexp(dist, rate = 1/p_meanDist)
  }
  nonFinites <- !is.finite(prob) # captures NaN and -Inf -- different ways that these d* function deal with zeros
  if (any(nonFinites))
    prob[nonFinites] <- 0
  prob
}

## P(distance <= r) for kernelFn()'s kernels
kernelCdf <- function(r, p_meanDist, p_sdDist, dispersalKernel, p_nu = NULL) {
  k <- tolower(dispersalKernel)
  if (grepl("weib", k)) {
    ss <- weibullShapeScale(p_meanDist, p_sdDist)
    stats::pweibull(r, shape = ss$shape, scale = ss$scale)
  } else if (!grepl("twodt|generalgamma", k)) {
    stats::pexp(r, rate = 1 / p_meanDist)
  } else {
    stats::integrate(function(d) kernelFn(p_meanDist, p_sdDist, dispersalKernel, d, p_nu = p_nu), 0, r)$value
  }
}

weibullShapeScale <- function(p_meanDist, p_sdDist) {
  mn <- (p_meanDist)
  sd <- mn/p_sdDist # 0.8 to 2.0 range
  shape <- (sd/mn)^(-1.086)
  scale <- mn/exp(lgamma(1+1/shape))
  return(list(scale = scale, shape = shape))
}


stackFromDT <- function(predictedDT, rasterTemplate, colForStack = "ATKTREES") {
  yrNames <- unique(predictedDT$layerName)
  stackDataAsMatrix <- matrix(rep(NA, length(yrNames) * ncell(rasterTemplate)),
                              ncol = length(yrNames))
  yrNamesPlus1 <- yrNamesPlus1(yrNames)
  colnames(stackDataAsMatrix) <- yrNamesPlus1

  cols <- c("layerName", "pixel", colForStack)
  outW <- dcast(predictedDT[, ..cols], pixel  ~ layerName, value.var = colForStack)
  cols <- grep("^X", colnames(outW), value = TRUE)
  gg <- rep(outW$pixel, NCOL(outW[, ..cols]))
  ff <- rep(as.integer(factor(colnames(stackDataAsMatrix))), each = NROW(outW))
  stackDataAsMatrix[cbind(gg, ff)] <- as.matrix(outW[, ..cols])

  rasterTemplate[] <- NA
  predictedStack <- raster::stack(lapply(yrNames, function(lay) rasterTemplate))
  predictedStack[] <- stackDataAsMatrix
  predictedStack <- raster::stack(predictedStack)
  predictedStack
}

yrNamesPlus1 <- function(yrNames) {
  yrNames <- gsub("X([[:digit:]]{4,4})", "\\1", yrNames)
  paste0("X", as.integer(yrNames) + 1)
}

yrNamesMinus1 <- function(yrNames) {
  yrNames <- gsub("X([[:digit:]]{4,4})", "\\1", yrNames)
  paste0("X", as.integer(yrNames) - 1)
}

createStackPredAndObs <- function(massAttacksStack, predictedStack, threshold = 1) {
  yrNamesPlus1 <- names(predictedStack)
  yrNames <- yrNamesMinus1(yrNamesPlus1)
  stk <- raster::stack()
  for (lay in seq(yrNamesPlus1)) {
    setColors(predictedStack[[yrNamesPlus1[lay]]], 8) <- "Reds"
    AllThree <- raster(predictedStack[[yrNamesPlus1[lay]]])
    AllThree[] <- 0
    if (yrNames[lay] %in% names(massAttacksStack)) {
      whCA <- which(!is.na(massAttacksStack[[lay]][]))
      AllThree[whCA] <- 1
    }
    if (yrNamesPlus1[lay] %in% names(massAttacksStack)) {
      whNY <- which(!is.na(massAttacksStack[[yrNamesPlus1[lay]]][]))
      AllThree[whNY] <- AllThree[whNY] + 2
    }
    whPM <- which(!is.na(predictedStack[[yrNamesPlus1[lay]]][]) &
                    predictedStack[[yrNamesPlus1[lay]]][] > threshold)
    AllThree[whPM] <- AllThree[whPM] + 4
    levels(AllThree) <- data.frame(ID = 1:7,
                                   Label = c("LastYr", "NextYr", "LastAndNext", "PredYr", "LastYrAndPredYr", "NextYrAndPredYr", "LYRandNYandPY"))
    setColors(AllThree, n = 7) <- "Set2"
    AllThree@legend@colortable[6:7] <- "red"
    stk <- addLayer(stk, AllThree)
  }
  names(stk) <- paste0("pred", yrNamesPlus1)
  stk[which(stk[] == 0)] <- NA
  raster::stack(stk)
}


stacksPredVObs <- function(massAttacksStack, predictedStack, propPineMap, threshold = 10, plot.it = FALSE) {
  yrNamesPlus1 <- names(predictedStack)
  yrNames <- yrNamesMinus1(yrNamesPlus1)
  # yrNames <- names(massAttacksStack)
  # yrNamesPlus1 <- yrNamesPlus1(yrNames)
  stk <- raster::stack()
  ROCs <- list()
  if (isTRUE(plot.it)) {
    numR <- floor(sqrt(length(yrNamesPlus1)))
    par(mfrow = c(numR, ceiling(length(yrNamesPlus1)/numR)))
  }
  for (lay in seq(yrNamesPlus1)) {

    preds <- predictedStack[[yrNamesPlus1[lay]]][]
    whHasVal <- if (yrNames[lay] %in% names(massAttacksStack)) {
      which(!is.na(preds) |
              !is.na(massAttacksStack[[lay]][]) |
              propPineMap[] > 0)
    } else {
      which(!is.na(preds))
    }
    preds[is.na(preds)] <- 0

    # setColors(predictedStack[[yrNamesPlus1[lay]]], 8) <- "Reds"
    Both <- raster(predictedStack[[yrNamesPlus1[lay]]])
    best <- raster(Both)
    # whCA <- which(!is.na(massAttacksStack[[yrNamesPlus1[lay]]][]))
    Both[] <- 0
    # Both[whCA] <- 1
    if (yrNamesPlus1[lay] %in% names(massAttacksStack)) {
      whNY <- which(!is.na(massAttacksStack[[yrNamesPlus1[lay]]][]))
      Both[whNY] <- Both[whNY] + 1
    }
    whPM <- which(!is.na(predictedStack[[yrNamesPlus1[lay]]][]) &
                    predictedStack[[yrNamesPlus1[lay]]][] > 0)
    Both[whPM] <- Both[whPM] + 2
    Both[propPineMap[] > 0 & (is.na(Both[]) | Both[] == 0) ] <- 4
    levels(Both) <- data.frame(ID = 1:4,
                               Label = c("Obs", "Pred", "Pred&Obs", "Neither"))
    setColors(Both, n = 4) <- "Set2"
    Both@legend@colortable[1:4] <- c("yellow", "blue", "green", "purple")

    dt <- data.table(pred = preds[whHasVal], outcome = Both[][whHasVal])
    dt[, Attacked := ifelse(outcome %in% c(1, 3), 1, 0)]
    dt <- setorderv(dt, c("pred", "Attacked"), order = c(-1, -1))
    dt <- dt[pred > 0]
    dt[, AttackedSum := cumsum(Attacked)]
    dt[, NoAttackSum := cumsum(Attacked == 0)]
    if (!all(dt$Attacked == 0)) {
      dt[, Sens := AttackedSum / max(AttackedSum, na.rm = TRUE)]
      dt[, OneMinusSpec := NoAttackSum / max(NoAttackSum)]
      ROCs[[lay]] <- data.table(year = yrNamesPlus1[lay],
                                bestAnnualThreshold = dt$pred[which.max(dt$Sens + (1 - dt$OneMinusSpec))],
                                threshold = threshold,
                                sumSensSpecAtThreshold = (dt$Sens + (1 - dt$OneMinusSpec))[which(dt$pred < threshold)[1]],
                                sumSensSpecAtBest = max(dt$Sens + (1 - dt$OneMinusSpec)),
                                ROC = sum(dt$Sens)/NROW(dt))
      if (isTRUE(plot.it)) {
        plot(dt$OneMinusSpec, dt$Sens, type = "l", main = yrNamesPlus1[lay])
        abline(a = 0, b = 1, lty = "dashed")
        # print(paste("year: ", yrNamesPlus1[lay],", threshold: ", threshold, ", ROC: ", round(ROCs[[lay]]$ROC, 2)))
      }
    }
    stk <- addLayer(stk, Both)

  }
  names(stk) <- paste0("pred", yrNamesPlus1)
  stk[which(stk[] == 0)] <- NA
  list(stk = raster::stack(stk), ROCs = rbindlist(ROCs))
}



#' @param massAttacksDT A data.table with `colNameForPrediction` column.
growPredict <- function(massAttacksDT, thresholdAttackTreesMinDetectable, colNameForPrediction,
                        growDataset, growthData, HaPerPixel, p = NULL, pIdx = NULL) {
  #if (missing(growYear))
  #  growYear <- currentTime
  # if (NROW(predictedDT) == 0) {
  massAttacksDTforPredict <- data.table::copy(massAttacksDT)
  #    massAttacksDTforPredict <- massAttacksDTforPredict[grep(growYear, layerName), ]
  #   } else {
  #    massAttacksDTforPredict <- data.table::copy(predictedDT)
  #   }
  # if ("predYear" %in% colnames(massAttacksDTforPredict)) {
  #   massAttacksDTforPredict[, layerName := predYear]
  # }

  if (!is.null(thresholdAttackTreesMinDetectable))
    massAttacksDTforPredict <- massAttacksDTforPredict[get(colNameForPrediction) > thresholdAttackTreesMinDetectable]

  # massAttacksDTforPredict <- massAttacksDTforPredict[grep(growYear, layerName)] # remove all future data
  if (NROW(massAttacksDTforPredict) == 0) {
    # browser()
    message("The number of attacked trees has fallen below sim$thresholdAttackTreesMinDetectable; the outbreak is over!")
  }
  grow(massAttacksDTforPredict, growDataset, HaPerPixel, growthData, p, pIdx)
}

## forecastExpectedGrowth: each cell's expected post-growth dispersers when its attacks are a negative binomial count
## (mean ATKTREES, the given size), E[g(X)] = sum_k P(X = k) g(k), not g(mean): the growth has an Allee effect, so
## growing a fraction of a tree loses the beetles a cell with that chance of a few trees would send out. Controlled
## trees are the same share of every count. Above kMax trees the growth per tree is taken as at kMax (it levels off).
## growFun takes a table like dt and returns it with greenTreesYr_t. The cells are done in chunks to bound memory; those
## alike in all but where they are and how many attacks they have share one growth curve g(k).
nbExpectedGrowth <- function(dt, size, growFun, kMax = 100L, chunk = 2e4L) {
  k <- 0:kMax
  nk <- length(k)
  mu <- dt$ATKTREES
  ctlShare <- if ("CONTROLLED" %in% names(dt)) pmin(dt$CONTROLLED / pmax(mu, 1e-300), 1)
  E <- numeric(NROW(dt))
  alike <- dt[, setdiff(names(dt), c("pixel", "x", "y", "layerNum", "layerName", "ATKTREES", "CONTROLLED", "greenTreesYr_t")),
              with = FALSE]
  if (!is.null(ctlShare)) set(alike, NULL, "ctlShare", signif(ctlShare, 12))
  curve <- if (NCOL(alike)) alike[, id := .GRP, by = names(alike)]$id else rep(1L, NROW(dt))
  logCoef <- lgamma(k + size) - lgamma(size) - lgamma(k + 1) # the negative binomial's, by k
  for (st in seq(1L, by = chunk, length.out = ceiling(NROW(dt) / chunk))) { # none when no cell has attacks
    i <- st:min(NROW(dt), st + chunk - 1L)
    one <- i[!duplicated(curve[i])] # a cell of each curve
    long <- dt[rep(one, each = nk)]
    kk <- rep(k, length(one))
    set(long, NULL, "ATKTREES", as.numeric(kk))
    if (!is.null(ctlShare)) set(long, NULL, "CONTROLLED", kk * rep(ctlShare[one], each = nk))
    g <- matrix(growFun(long)$greenTreesYr_t, nrow = nk)
    g[is.na(g)] <- 0
    ## P(count = k), a column per cell, as dnbinom(). No %*%: it would start threads on every worker
    m <- pmax(mu[i], 1e-300)
    P <- exp(outer(k, log(m / (m + size))) + logCoef + rep(size * log(size / (m + size)), each = nk))
    tailMean <- pmax(m - colSums(P * k), 0) # the mean of the count above kMax
    ci <- match(curve[i], curve[one])
    for (j in seq_along(one)) {
      r <- which(ci == j)
      E[i[r]] <- colSums(P[, r, drop = FALSE] * g[, j]) + g[nk, j] / kMax * tailMean[r]
    }
  }
  out <- data.table::copy(dt)
  set(out, NULL, "greenTreesYr_t", E)
  out
}

colnamesToDEout <- function(fit_mpbSpreadOptimizer, paramNames = c("p_meanDist", "p_advectionMag", "p_sdDist", "p_rescaler")) {

  if (length(colnames(fit_mpbSpreadOptimizer$member$pop)) == 0) {
    # message(crayon::green("Please ensure parameter vector in fit_mpbSpreadOptimizer is named: ", paste(collapse = ", ", paramNames)))
    names(fit_mpbSpreadOptimizer$optim$bestmem) <- paramNames
    names(fit_mpbSpreadOptimizer$member$lower) <- paramNames
    names(fit_mpbSpreadOptimizer$member$upper) <- paramNames
    colnames(fit_mpbSpreadOptimizer$member$bestmemit) <- paramNames
    colnames(fit_mpbSpreadOptimizer$member$pop) <- paramNames
  }

  fit_mpbSpreadOptimizer
}

estimateMinAttackThresh <- function(p_minDensityThresh, meanAttackStk, predictedStk, propPineRast) {
  stackPredVObs <- stacksPredVObs(meanAttackStk, predictedStk, propPineRast, threshold = p_minDensityThresh[[1]])
  2 - mean(stackPredVObs$ROCs$sumSensSpecAtThreshold)
}


makeAnnualMeansDT <- function(pred, obs) {
  predM <- pred[]
  predMean <- colMeans(predM, na.rm = TRUE)
  obsM <- obs[]
  obsMean <- colMeans(obsM, na.rm = TRUE)
  dt <- data.table(`Predicted Mean` = predMean,
                   `Observed Mean` = obsMean, Year = names(predMean))
  dt
}

propPineFromCD <- function(cd, sppEquiv, pgm, pineSpToUse) {
  pinesInCohortData <- equivalentName(pineSpToUse, sppEquiv,
                                      equivalentNameColumn(levels(cd$speciesCode), sppEquiv))
  propPineDT <- cd[, list(propPine = sum(B[speciesCode %in% ..pinesInCohortData])/sum(B) ), by = "pixelGroup"]
  propPineRas <- rasterizeReduced(propPineDT, pgm, "propPine")
  propPineRas[is.na(propPineRas[])] <- 0
  propPineRas
}

## Forecasts on Kevan Rastello's grid (500 m, EPSG:3400): every window x every one of his cells, 0 where nothing is
## predicted. His cellID numbers the unique (x, y) in order of x, then y (MPBforecasting::prepare_data); pointsA
## carries it. A model pixel goes to the cell its centre falls in; pixels in the same cell are summed, and pixels
## outside his grid are dropped.
forecastsOnKevanGrid <- function(forK, pointsA, modelRas, windows, kevanCRS = "EPSG:3400") {
  pa <- pointsA[!duplicated(pointsA$cellID), ]
  xy <- sf::st_coordinates(sf::st_transform(pa, kevanCRS))
  cells <- data.table(CellID = pa$cellID, x = round(xy[, 1], 3), y = round(xy[, 2], 3))
  rs <- min(diff(sort(unique(round(cells$x)))))
  kg <- terra::rast(xmin = min(cells$x) - rs / 2, xmax = max(cells$x) + rs / 2,
                    ymin = min(cells$y) - rs / 2, ymax = max(cells$y) + rs / 2,
                    resolution = rs, crs = kevanCRS)
  kg[terra::cellFromXY(kg, as.matrix(cells[, c("x", "y")]))] <- cells$CellID

  pix <- unique(forK[[pixelName]])
  pxy <- terra::vect(terra::xyFromCell(modelRas, pix), crs = terra::crs(modelRas))
  pixToCell <- data.table(pix, CellID = terra::extract(kg, terra::project(pxy, kevanCRS))[[2]])
  setnames(pixToCell, "pix", pixelName)
  if (all(is.na(pixToCell$CellID)))
    warning("No predicted pixel falls inside Kevan's grid")

  byCols <- setdiff(colnames(windows), c("NYearsTraining", "ForecastHorizon"))
  pred <- pixToCell[forK, on = pixelName, nomatch = NULL][!is.na(CellID),
                                                           .(CCM = sum(CCM)), by = c(byCols, "CellID")]
  full <- windows[rep(seq_len(.N), each = NROW(cells))][, CellID := rep(cells$CellID, NROW(windows))]
  full <- pred[full, on = c(byCols, "CellID")]
  set(full, which(is.na(full$CCM)), "CCM", 0)
  full <- cells[full, on = "CellID"]
  setcolorder(full, c(colnames(windows), "CellID", "x", "y", "CCM"))
  setorderv(full, c(byCols, "CellID"))
  full[]
}

coarseRaster <- function(src, fact = 4) {
  rasTmplate <- raster(src)
  raster(raster::aggregate(rasTmplate, fact = fact))
}

plot_atkYearByYearPlus1 <- function(maDT, title) {
  ggplot(maDT, aes(ATKTREES, greenTreesYr_t)) +
    geom_point() +
    coord_trans(x="log2", y="log2") +
    scale_x_continuous(breaks = 10^(0:ceiling(max(log10(maDT[[colNameForPrediction]]), na.rm = TRUE)))) +
    scale_y_continuous(breaks = 10^(0:ceiling(max(log10(maDT$greenTreesYr_t), na.rm = TRUE))))  +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    ggtitle(title) +
    theme_bw()
}

cohortData2PixelCohortData <- function(cd, pgm) {
  dt <- data.table(pixelGroup = pgm[], pixelIndex = seq(ncell(pgm)))
  dt <- na.omit(dt)
  return(dt)
}


getQuotedSpread <- function(kernel = "weibul") {
  kern <- tolower(kernel)
  quotedSpread <- NULL # "twodt" matched none of these, so this was never assigned and errored
  if (grepl("^mixweib", kern))
    return(quotedSpreadMixWeibull)
  if (grepl("weibul", kern))
    quotedSpread <- quotedSpreadWeibull3
  if (grepl("exponen", kern))
    quotedSpread <- quotedSpreadExponential
  if (grepl("gamma", kern))
    quotedSpread <- quotedSpreadGeneralGamma

  if (is.null(quotedSpread))
    quotedSpread <- quotedSpreadWeibull3

  quotedSpread
}


yearsAndLayerNames <- function(massAttacksDT) {
  sampleSizes <- massAttacksDT[, .(NumCells = .N, NumTrees = round(sum(ATKTREES))), by = "layerName"]
  messageDF(sampleSizes)
  tooSmall <- sampleSizes$NumCells <= 1
  if (any(tooSmall))
    sampleSizes <- sampleSizes[tooSmall %in% FALSE]
  nams <- sampleSizes[["layerName"]]
  years <- gsub("[[:alpha:]]*", "", nams) |> as.integer()
  keepYears <- c(diff(years) == 1, TRUE)
  years <- years[keepYears]
  nams <- nams[keepYears]
  data.table(years = years, nams = nams)
}

DEobjsDir <- "DEobjs"


yearsCreateDT <- function(modelsToRun, yearsAndNams, yearsAndNamesForClimate) {
  if (missing(modelsToRun)) {
    modelsToRun <- sim$validationExperiment[ModelToFit == 1]
  }
  allYears <- modelsToRun[, .(t0Num = StartTrainingYear, t1Num = EndTrainingYear)]
  allYears[ , t0 := yearsAndNams$nams[match(allYears$t0Num, yearsAndNams$years)], ]
  allYears[ , tEnd := yearsAndNams$nams[match(allYears$t1Num, yearsAndNams$years)], ]
  allYears[ , tEnd := yearsAndNams$nams[match(allYears$t1Num, yearsAndNams$years)], ]
  ## Layers are labelled by green-attack year T, which is also the flight year: trees attacked in T overwinter
  ## to T+1, and their beetles fly and attack in T+1. So a window t0 to tEnd has flights t0+1, ..., tEnd, and
  ## tFlight is the first. A window whose flight years lack wind layers is dropped.
  allYears[ , tFlight := yearsAndNamesForClimate$nams[
    match(allYears$t0Num + 1, yearsAndNamesForClimate$years)], ]
  allYears[!allYears$t1Num %in% yearsAndNamesForClimate$years, tFlight := NA_character_]
  allYears <- na.omit(allYears)
  stopifnot(all(allYears$t1Num == as.integer(gsub("X", "", allYears$tEnd))))
  stopifnot(all(allYears$t0Num == as.integer(gsub("X", "", allYears$t0))))
  set(allYears, NULL, c("t1Num", "t0Num"), NULL)
}

## Aerial-survey (red attack) layer names "X<survey year>" -> "X<green-attack year>", one year earlier
greenAttackLayerNames <- function(layerName) {
  paste0("X", as.integer(gsub("[^0-9]", "", layerName)) - 1L)
}

## The climate layer for trees attacked in green-attack year T: the winter between T and T+1, which BioSIM
## (and Kevan's data) label T+1. Layer "X2009" -> "X2010".
overwinterLayerName <- function(layerName) {
  paste0("X", as.integer(gsub("[^0-9]", "", layerName)) + 1L)
}

yearsAndNamesForClimate <- function(climateStack) {
  namsForClimate <- names(climateStack)
  yearsForClimate <- gsub("[[:alpha:]]*", "", namsForClimate) |> as.integer()
  data.table(years = yearsForClimate, nams = namsForClimate)
}




## The cells a year's attacks can reach: pine (above `threshold`) within `bufferDist` of an attacked cell.
## Prediction scores these; with likelihoodCells = "allPine" the fit does too.
cellsThatCanBeAttacked <- function(template, sourceCells, propPineRas, threshold, bufferDist = 2e5) {
  hasBeetle <- terra::rast(template)
  hasBeetle[sourceCells] <- 1
  near <- which(values(terra::buffer(hasBeetle, bufferDist), mat = FALSE))
  intersect(which(values(propPineRas, mat = FALSE) > threshold), near)
}

predictInner <- function(file, objsToExport, simLs, simEnvir,
                         EndTrainingYear, PredictedYear,
                         StartTrainingYear, layerName, endLabel, startLabel,
                         massAttacksDT, propPineRas,
                         massAttacksStack, quotedSpread, # windStacksDig,
                         hostPerHa, pIdx,
                         windDirStack, windSpeedStack, climateSuitabilityMaps,
                         thresholdAttackTreesMinDetectable,
                         colNameForPrediction, growDataset,
                         growthData, HaPerPixel, .runName, maxDistance,
                         dispersalKernel, thresholdPineProportion, likelihoodCells, dig,
                         outputPath, currentModule, objFunInner, growthCovDT = NULL,
                         suppression = "none", kevanControl = NULL, areaRatio = 1, hostDepletionOn = TRUE,
                         growthNeighbourhood = 1L, immigrationOn = TRUE, forecastRounding = FALSE,
                         forecastExpectedGrowth = FALSE, forecastTypicalGrowth = FALSE,
                         forecastWind = "observed", kevanCells = NULL, perKevanCell = 1,
                         growthCovariateForecast = "observed", controlOffKevan = FALSE,
                         controlUniform = FALSE,
                         simSeed = NULL) { # a number: one simulation, not the expected attacks (nForecastSims)
  DEout <- readRDS(file)
  maDTOrig <- copy(massAttacksDT)
  attackedTreesName <- colNameForPrediction
  messageColoured("Predicting with ", file, colour = "col_br_blue")

  DEout <- unlist(DEout, recursive = FALSE)
  p <- tail(DEout, 1)$member$bestmemit
  ## fits since 2026-12-11 search log10(mean distance); their bounds say so (log10 of 250 m is 2.4)
  if (tail(DEout, 1)$member$upper[1] < 10) p[1] <- 10^p[1]
  if (!immigrationOn && !is.null(pIdx$immigrants)) # forecastImmigration = FALSE: no immigrants
    p[[pIdx$immigrants]] <- if (is.null(pIdx$immigrantSd)) 0 else -Inf
  if (is.null(hostPerHa)) { # hostDepletion = "fit" or "fitFraction"
    hostPerHa <- 10^p[[pIdx$host]]
    message("Host for depletion (fitted): ", signif(hostPerHa, 3), " attacks per ha of full pine")
  }

  omitPastPines <- FALSE
  objsToExportFromSim <- intersect(objsToExport, simLs)
  objsToExportFromHere <- intersect(objsToExport, ls())
  ll <- modifyList(mget(objsToExportFromHere), mget(objsToExportFromSim, envir = simEnvir))
  list2env(ll, envir = .GlobalEnv)
  on.exit(rm(list = objsToExport, envir = .GlobalEnv), add = TRUE)

  predictYears <- seq(EndTrainingYear, PredictedYear)[-1]
  fitYears <- seq(StartTrainingYear, EndTrainingYear)
  fitYearsTrunc <- fitYears[-1]
  immigrantDraws <- NULL
  growthDraws <- rep(1, length(predictYears))
  if (!is.null(simSeed)) {
    set.seed(simSeed)
    if (immigrationOn && !is.null(pIdx$immigrantSd))
      immigrantDraws <- pmin(drawYears(length(predictYears), p[[pIdx$immigrants]], p[[pIdx$immigrantSd]],
                                       length(fitYearsTrunc)), 6) # at most 10^6 trees, the fit's upper bound for the median
    if (!is.null(pIdx$growthSd))
      growthDraws <- exp(drawYears(length(predictYears), 0, p[[pIdx$growthSd]], length(fitYearsTrunc)))
  }
  # fitYearsNam <- paste0("X", fitYears)

  if (isTRUE(forecastTypicalGrowth)) { # before any pine is removed: the fit's own pine map, as in the fit
    if (controlOffKevan && is.null(pIdx$uncontrolled)) stop("forecastTypicalGrowth needs the fit years' uncontrolled shares")
    pIdx$typicalGrowth <- typicalGrowth(paste0("X", fitYears), massAttacksDT = maDTOrig, p = p, pIdx = pIdx,
                                        growDataset = growDataset, growthData = growthData, HaPerPixel = HaPerPixel,
                                        massAttacksStack = massAttacksStack, propPineRas = propPineRas,
                                        thresholdPineProportion = thresholdPineProportion,
                                        windDirStack = windDirStack, windSpeedStack = windSpeedStack,
                                        quotedSpread = quotedSpread, dispersalKernel = dispersalKernel,
                                        maxDistance = maxDistance, likelihoodCells = likelihoodCells,
                                        colNameForPrediction = colNameForPrediction,
                                        growthNeighbourhood = growthNeighbourhood, objFunInner = objFunInner)
    message("Forecast growth multiplied by ", signif(pIdx$typicalGrowth, 3), " (forecastTypicalGrowth)")
  }

  # Lower the propPineRas based on the year(s) prior to the endLabel (also endTrainingYear)
  allNams <- unique(maDTOrig$layerName)
  earliestYearCh <- min(gsub("[^0-9]", "", maDTOrig$layerName))
  earliestYear <- earliestYearCh |> as.integer()
  currentYearCh <- gsub("[^0-9]", "", endLabel)
  currentYear <- currentYearCh  |> as.integer()
  yrsToRm <- data.table(yrToRmPine = seq(earliestYear, currentYear))
  set(yrsToRm, NULL, "yrToRmPineCh", sapply(yrsToRm$yrToRmPine, grep, x = allNams, value = TRUE))
  if (!hostDepletionOn) yrsToRm <- yrsToRm[0] # forecastHostDepletion = FALSE: no pine removed
  ## hostDepletion = "fitFraction": each forecast year's attacks scale with the pine left over the pine at the start
  ## (the host and the observed attacks up to the forecast start, as in the fit; then the forecast's own attacks)
  pineStart <- if (isTRUE(pIdx$hostFraction)) {
    if (terra::nlyr(propPineRas) > 1) stop("hostDepletion = 'fitFraction' needs a single pine layer")
    terra::values(propPineRas, mat = FALSE)
  }
  for (row in seq_len(NROW(yrsToRm)))  {
    colsToKeep <- c("pixel", colNameForPrediction) # in massAttacksDT, it is singular -- pixel
    ## one observed year per pass (every pass used to remove all the years again)
    predNoZeros <- maDTOrig[layerName %in% yrsToRm$yrToRmPineCh[row], ..colsToKeep] # |> setNames(c(pixelName, attackedTreesName))
    pinePropDecrease(hostPerHa, propPineRas, predNoZeros, attackedTreesName)
    # TODO remove the pines from both the propPineRas and maDTOrig
    propPineRas[predNoZeros[[pixelName]]] <- predNoZeros[[pinePropNewName]]
  }
  maDT <- maDTOrig[layerName %in% endLabel]
  ## growthCovariateForecast = "meanToEnd": every forecast year, the first included, uses each pixel's mean over
  ## the window's source years (their values are known by EndTrainingYear), not that year's observed value
  if (!is.null(growthCovDT) && identical(growthCovariateForecast, "meanToEnd")) {
    growthCovDT <- meanGrowthCovariates(growthCovDT, StartTrainingYear, EndTrainingYear)
    maDT <- addGrowthCovariates(maDT, growthCovDT)
  }

  ## predicted years have no control records. suppression "none": none. "treatLargest": each year the nTreat
  ## cells with the most attacks have propTreat of their attacks controlled, both from Kevan's records in this
  ## window's own years (mean treated cells per year x areaRatio; mean controlled share in a treated cell).
  ## The forecast start keeps its observed control (Kevan's area); without records it is treated the same way.
  if (controlOffKevan) { # the forecast attacks are those left by control; the start year's already are
    pIdx$uncontrolled <- scenarioUncontrolled(suppression, kevanControl, StartTrainingYear, EndTrainingYear, predictYears)
    message("Simulated suppression: share of each forecast year's attacks left uncontrolled: ",
            paste(round(pIdx$uncontrolled, 2), collapse = ", "))
  }
  ctlRule <- if (controlOffKevan) "none" else if (controlUniform) uniformControlRule(suppression) else suppression
  nTreat <- 0
  propTreat <- 0
  shareTreat <- NULL
  shareByYear <- NULL
  if (identical(ctlRule, "noControl") && "CONTROLLED" %in% names(maDT))
    set(maDT, NULL, "CONTROLLED", 0)
  if (identical(ctlRule, "actualShare")) {
    shareByYear <- kevanControl[, .(year, share = sumControlled / pmax(sumInfestations, 1),
                                    prop = sumProp / pmax(treatedCells, 1))]
    if (controlUniform) shareByYear[, prop := share]
    message("Simulated suppression: each year's own controlled share of attacks (Kevan's records)")
    if (!"CONTROLLED" %in% names(maDTOrig)) {
      sy <- shareByYear[year == EndTrainingYear]
      if (NROW(sy)) maDT <- treatShare(maDT, sy$share, sy$prop)
    }
  }
  if (ctlRule %in% c("treatShare", "treatLastShare")) {
    ctlStart <- if (identical(ctlRule, "treatLastShare")) EndTrainingYear else StartTrainingYear
    ctlShares <- controlShares(kevanControl, ctlStart, EndTrainingYear)
    shareTreat <- ctlShares$shareTreat
    propTreat <- if (controlUniform) shareTreat else ctlShares$propTreat # uniform: every cell, by the share of all attacks
    message("Simulated suppression: ", round(shareTreat, 2), " of all attacks controlled a year, ",
            round(propTreat, 2), " of each treated cell, most-attacked first (Kevan's records ",
            ctlStart, "-", EndTrainingYear, ")")
    if (!"CONTROLLED" %in% names(maDTOrig))
      maDT <- treatShare(maDT, shareTreat, propTreat)
  }
  ctlModel <- NULL
  learnedShares <- NULL
  if (ctlRule %in% c("treatLearned", "treatLearnedLastShare", "treatLearnedDrawnShare", "treatLearnedActualShare")) {
    tr <- kevanCells[year >= StartTrainingYear & year <= EndTrainingYear]
    ctlModel <- learnControl(tr)
    propTreat <- ctlModel$propTreat
    if (!identical(ctlRule, "treatLearned")) {
      ctlModel$shareTreat <- controlShares(kevanControl, EndTrainingYear, EndTrainingYear)$shareTreat # the start year
      learnedShares <- forecastControlShares(ctlRule, kevanControl, StartTrainingYear, EndTrainingYear, predictYears,
                                             draw = !is.null(simSeed))
      message("  scaled so that these shares of all attacks are controlled (", ctlRule, "): ",
              paste(predictYears, round(learnedShares, 2), collapse = ", "))
    }
    message("Simulated suppression: P(cell treated) from its attacks and last year's (logit coefs ",
            paste(round(coef(ctlModel$glm), 2), collapse = ", "), "), ", round(propTreat, 2),
            " of a treated cell (Kevan's records ", StartTrainingYear, "-", EndTrainingYear, ")")
    if (!"CONTROLLED" %in% names(maDTOrig)) {
      prevStart <- maDTOrig[layerName %in% grep(EndTrainingYear - 1, allNams, value = TRUE),
                            .(pixel, ATKTREES = get(colNameForPrediction))]
      maDT <- treatLearned(maDT, prevStart, ctlModel, perKevanCell)
    }
  }
  if (identical(ctlRule, "treatLargest")) {
    kc <- kevanControl[year >= StartTrainingYear & year <= EndTrainingYear]
    nTreat <- round(mean(kc$treatedCells) * areaRatio)
    propTreat <- sum(kc$sumProp) / max(sum(kc$treatedCells), 1)
    message("Simulated suppression: the ", nTreat, " most-attacked cells a year, ", round(propTreat, 2),
            " of their attacks controlled (Kevan's records ", StartTrainingYear, "-", EndTrainingYear, ")")
    if (!"CONTROLLED" %in% names(maDTOrig))
      maDT <- treatLargest(maDT, nTreat, propTreat)
  }

  set(maDT, NULL, "greenTreesYr_t", NULL)

  growYearLabel <- endLabel

  fitLabel <- paste(startLabel, "to", endLabel)
  if (identical(forecastWind, "meanToEnd")) {
    mw <- meanWind(windDirStack, windSpeedStack, EndTrainingYear)
    message("Forecast wind: the mean wind vector of flight years ", mw$years, " (forecastWind = 'meanToEnd')")
  }
  dt <- list()
  for (py in seq_along(predictYears)) {
    startPineProp <- round(mean(propPineRas[], na.rm = TRUE), 3)

    t0 <- predictYears[py] - 1
    tEnd <- predictYears[py]
    tFlight <- tEnd # green-attack years: trees attacked in t0 fly in tEnd (see yearsCreateDT)
    tFlightNam <- grep(tFlight, names(windDirStack), value = TRUE)
    t0Nam <- grep(t0, allNams, value = TRUE)
    t1Nam <- grep(predictYears[py], allNams, value = TRUE)
    # messageColoured("Starting with fit using:", startLabel, " to ", endLabel,
    #                 ", predict: ", tail(predictYears, 1), ", on: ", t1Nam, colour = "green")

    if (!is.null(pIdx$growthSd)) pIdx$yearGrowth <- growthDraws[py]
    if (growthNeighbourhood > 1) maDT <- neighbourhoodDispersers(maDT, massAttacksStack[[1]], growthNeighbourhood)
    massAttacksDT_t0_1Yr <- growPredict(maDT,
                                            # sim$predictedDT,
                                            # growYearLabel,
                                            # currentTime = time(sim),
                                            thresholdAttackTreesMinDetectable =
                                              if (forecastRounding) thresholdAttackTreesMinDetectable,
                                            colNameForPrediction = colNameForPrediction,
                                            growDataset = growDataset,
                                            growthData = growthData,
                                            HaPerPixel = HaPerPixel, p = p, pIdx = pIdx)

    ## after the first year maDT holds expected attacks, not trees: grow the count each cell could have
    if (forecastExpectedGrowth && py > 1 && !forecastRounding && is.null(simSeed))
      massAttacksDT_t0_1Yr <- nbExpectedGrowth(maDT, if (is.null(pIdx$nbSize)) 0.2 else 10^p[[pIdx$nbSize]],
                                               function(d) growPredict(d, NULL, colNameForPrediction, growDataset,
                                                                       growthData, HaPerPixel, p = p, pIdx = pIdx))
    message("Mean pixel growth rate: ", round(mean(massAttacksDT_t0_1Yr$greenTreesYr_t/massAttacksDT_t0_1Yr$ATKTREES), 3))
    hasBeetleMap <- terra::rast(massAttacksStack[[t0Nam]])# > 1
    hasBeetleMap[maDT$pixel] <- maDT[[colNameForPrediction]]
    propPineRas <- if (length(propPineRas) == 1) propPineRas else propPineRas[[t0Nam]]
    toCells <- cellsThatCanBeAttacked(hasBeetleMap, maDT$pixel, propPineRas, thresholdPineProportion)

    if (FALSE) { # map it
      couldHaveBeetleNextYear <- terra::rast(hasBeetleMap)
      couldHaveBeetleNextYear[toCells] <- 1L
    }
    rasTemplate <- terra::rast(massAttacksStack[[1]])
    rasTemplate <- setValues(rasTemplate, values = NA)
    digs <- c(list(dig, tFlightNam), if (!hostDepletionOn) "noHostDepletion",
              if (!immigrationOn) "noImmigration", # propPineRas is omitted from the key
              if (identical(forecastWind, "meanToEnd")) list("meanWind", EndTrainingYear)) # so are the winds
    if (endLabel == "X2012" && startLabel == "X2010") {
      # browser() # why is this objFunInner producing all zeros?
      # debug(objFunInner)
    }

    if (!is.null(immigrantDraws)) p[[pIdx$immigrants]] <- immigrantDraws[py]
    out <- objFunInner(
      quotedSpread,
      toCells = toCells,
      t0, tEnd, tFlight,
      rasterTemplate = rasTemplate,
      massAttacksDT = massAttacksDT_t0_1Yr,
      windDirStack = if (identical(forecastWind, "meanToEnd")) mw$dir else windDirStack[[tFlightNam]],
      windSpeedStack = if (identical(forecastWind, "meanToEnd")) mw$speed else windSpeedStack[[tFlightNam]],
      propPineRas = propPineRas,
      p = p, dispersalKernel = dispersalKernel,
      maxDistance = maxDistance,
      # objFunValOnFail = 1e3,
      omitPastPines = omitPastPines,
      mode = "predict", likelihoodCells = likelihoodCells, pIdx = pIdx,
      hostLeft = if (!is.null(pineStart)) {
        h <- terra::values(propPineRas, mat = FALSE) / pineStart
        h[!is.finite(h)] <- 1 # no pine in the map: nothing to deplete (hostLeftFraction())
        if (hostDepletionOn) h else NULL
      }
    ) |> Cache(useCache = identical(py, 1L) && is.null(simSeed),
               omitArgs = c("quotedSpread", "propPineRas", "windDirStack", "windSpeedStack", "rasTemplate"),
               .cacheExtra = digs, verbose = 0)
    draw1 <- rnbinom(n = length(out), mu = out, size = 0.2)
    draw <- if (!is.null(simSeed))
      rnbinom(length(out), mu = as.numeric(out), size = if (is.null(pIdx$nbSize)) 0.2 else 10^p[[pIdx$nbSize]])
    else if (forecastRounding) round(out) else out
    # pred <- data.table(numAttackedTreesExpected = out, pixels = toCells, numAttackedTrees = draw)
    pred <- data.table(out, toCells, draw) |>
      setNames(c(attackedTreesExpectedName, pixelName, attackedTreesName))
    predNoZeros <- pred[pred[[attackedTreesName]] > 0]

    numPixelsWithBeetle <- NROW(predNoZeros)
    numBeetlesLostToDispersal <- sum(predNoZeros[[attackedTreesName]])

    # Remove pine trees i.e., they are dead
    if (hostDepletionOn) {
      predNoZeros <- pinePropDecrease(hostPerHa, propPineRas, predNoZeros, attackedTreesName)
      propPineRas[predNoZeros[[pixelName]]] <- predNoZeros[[pinePropNewName]]
    }

    dt[[t1Nam]] <- pred

    if (is.null(simSeed) && (isTRUE(attr(out, ".Cache")$newCache) || is.null(attr(out, ".Cache")))) {
      predOutFilename <- file.path(outputPath, currentModule, 'preds',
                                   paste0(paste("pred", .runName, suppression, if (!hostDepletionOn) "noDepletion",
                                                if (!immigrationOn) "noImmigration", startLabel,
                                                endLabel, tail(predictYears, 1), t1Nam,
                                                round(Sys.time(), 0), sep = "_"), ".rds"))
      messageColoured("Saving pred outputs to: ", predOutFilename, colour = "yellow")
      dir.create(dirname(predOutFilename), recursive = TRUE, showWarnings = FALSE)
      saveRDS(pred, file = predOutFilename)
    }

    maDTNew <- data.table(
      pixel = predNoZeros[[pixelName]],
      CLIMATE = values(climateSuitabilityMaps[[overwinterLayerName(t1Nam)]], mat = FALSE)[predNoZeros[[pixelName]]],
      ATKTREES = predNoZeros[[attackedTreesName]],
      layerName = t1Nam
    )
    if (nTreat > 0) maDTNew <- treatLargest(maDTNew, nTreat, propTreat)
    if (!is.null(learnedShares)) ctlModel$shareTreat <- learnedShares[py]
    if (!is.null(ctlModel)) maDTNew <- treatLearned(maDTNew, maDT[, .(pixel, ATKTREES)], ctlModel, perKevanCell)
    if (!is.null(shareTreat)) maDTNew <- treatShare(maDTNew, shareTreat, propTreat)
    if (!is.null(shareByYear)) {
      sy <- shareByYear[year == as.integer(sub("X", "", t1Nam))]
      if (NROW(sy)) maDTNew <- treatShare(maDTNew, sy$share, sy$prop)
    }
    if (!is.null(growthCovDT)) maDTNew <- addGrowthCovariates(maDTNew, growthCovDT)
    xys <- terra::xyFromCell(climateSuitabilityMaps[[t1Nam]], cell = predNoZeros[[pixelName]])
    maDT <- data.table(maDTNew, xys)

    if (FALSE) { # map it
      probBeetleNextYear <- terra::rast(hasBeetleMap)
      probBeetleNextYear[pred[[pixelName]]] <- pred[[attackedTreesExpectedName]]
      names(probBeetleNextYear) <- paste0("prob beetle ", t1Nam)
      dtNoZero <- pred[pred[[attackedTreesName]] > 0]
      drawBeetleNextYear <- terra::rast(hasBeetleMap)
      drawBeetleNextYear[dtNoZero[[pixelName]]] <- dtNoZero[[attackedTreesName]]
      names(drawBeetleNextYear) <- paste0("predicted beetle ", t1Nam)
      beetleNextYear <- c(probBeetleNextYear, drawBeetleNextYear, massAttacksStack[[t1Nam]])
      terra::plot(beetleNextYear)
    }
    messageColoured("Done predict! Fit years:", startLabel, " to ", endLabel,
                    ", predict: ", tail(predictYears, 1), ", on: ", t1Nam,
                    ", startOfYear pine:", startPineProp,
                    "; endOfYear pine: ", round(mean(propPineRas[], na.rm = TRUE),3),
                    ", outbreakSize: ", round(sum(maDT[[colNameForPrediction]])),
                    colour = "col_br_magenta")
  }
  dt
}



## forecastTypicalGrowth: the factor that makes a window's typical (median) year right: over its transitions, the median of
## observed total / predicted total, each year predicted from the observed attacks (and control) the year before. `p` has no
## immigrants (as the forecasts it corrects) and natural-scale p[1]. years: the window's layer names. A year with no
## observed attacks, or none predicted, has no ratio; 1 if no year has one.
typicalGrowth <- function(years, massAttacksDT, p, pIdx, growDataset, growthData, HaPerPixel, massAttacksStack,
                          propPineRas, thresholdPineProportion, windDirStack, windSpeedStack, quotedSpread,
                          dispersalKernel, maxDistance, likelihoodCells, colNameForPrediction, growthNeighbourhood,
                          objFunInner) {
  if (!is.null(pIdx$immigrants)) p[[pIdx$immigrants]] <- if (is.null(pIdx$immigrantSd)) 0 else -Inf
  ratio <- vapply(seq_along(years)[-1], function(i) {
    dt <- massAttacksDT[layerName == years[i - 1]]
    obs <- sum(massAttacksDT[layerName == years[i]][[colNameForPrediction]])
    if (NROW(dt) == 0 || obs == 0) return(NA_real_)
    set(dt, NULL, "greenTreesYr_t", NULL)
    if (growthNeighbourhood > 1) dt <- neighbourhoodDispersers(dt, massAttacksStack[[1]], growthNeighbourhood)
    dt <- growPredict(dt, NULL, colNameForPrediction, growDataset, growthData, HaPerPixel, p = p, pIdx = pIdx)
    pine <- if (terra::nlyr(propPineRas) == 1) propPineRas else propPineRas[[years[i - 1]]]
    template <- terra::rast(massAttacksStack[[1]])
    out <- objFunInner(quotedSpread, toCells = cellsThatCanBeAttacked(template, dt$pixel, pine, thresholdPineProportion),
                       t0 = years[i - 1], tEnd = years[i], tFlight = years[i], # trees attacked in t0 fly in tEnd
                       rasterTemplate = terra::setValues(template, NA), massAttacksDT = dt,
                       windDirStack = windDirStack, windSpeedStack = windSpeedStack, propPineRas = pine, p = p,
                       dispersalKernel = dispersalKernel, maxDistance = maxDistance, omitPastPines = FALSE,
                       mode = "predict", likelihoodCells = likelihoodCells, pIdx = pIdx)
    obs / sum(out)
  }, numeric(1))
  message("  observed / predicted total, by year: ", paste(years[-1], signif(ratio, 3), collapse = ", "))
  ratio <- ratio[is.finite(ratio)]
  if (length(ratio)) exp(stats::median(log(ratio))) else 1
}

## The windows (rows) predictSims() can simulate: with immigration by year, those with 2 or more transitions (one
## transition has no year-to-year variation to draw from, drawYears()). The others keep their forecasts, without simulations
windowsToSimulate <- function(start, end, immigrationByYear) {
  ok <- !immigrationByYear | end - start >= 2
  if (any(!ok)) message("No simulations for ", sum(!ok), " window(s) with one transition (immigrationByYear)")
  which(ok)
}

## nForecastSims simulations of a window's forecast: the total attacked trees by simulation and forecast year.
## `...`: predictInner()'s other arguments. Each window has its own seeds, so the chance error of its draws is not shared
## with the other windows; a window's seeds are the same in every suppression scenario, so scenarios compare on the same draws
predictSims <- function(nSims, ..., StartTrainingYear, EndTrainingYear, colNameForPrediction) {
  windowSeed <- 1e5 * (100 * (StartTrainingYear %% 100) + EndTrainingYear %% 100)
  rbindlist(lapply(seq_len(nSims), function(s) {
    d <- suppressMessages(predictInner(..., StartTrainingYear = StartTrainingYear, EndTrainingYear = EndTrainingYear,
                                       colNameForPrediction = colNameForPrediction, simSeed = windowSeed + s))
    data.table(sim = s, PredictedYear = as.integer(sub("X", "", names(d))),
               total = vapply(d, function(x) sum(x[[colNameForPrediction]]), numeric(1)))
  }))
}

## forecastWind = "meanToEnd": per cell, the mean wind vector over the flight years up to endYear (the layers
## named by year), as a direction (degrees, the convention of windDirStack) and a speed (its length)
meanWind <- function(windDirStack, windSpeedStack, endYear) {
  yrs <- as.integer(gsub("[^0-9]", "", names(windDirStack)))
  keep <- which(yrs <= endYear)
  if (!length(keep)) stop("meanWind: no wind layer up to ", endYear)
  d <- terra::values(windDirStack[[keep]], mat = TRUE) * pi / 180
  sp <- terra::values(windSpeedStack[[names(windDirStack)[keep]]], mat = TRUE)
  u <- rowMeans(sp * sin(d), na.rm = TRUE)
  v <- rowMeans(sp * cos(d), na.rm = TRUE)
  tmpl <- terra::rast(windDirStack[[1]])
  list(dir = terra::setValues(tmpl, (atan2(u, v) * 180 / pi) %% 360),
       speed = terra::setValues(tmpl, sqrt(u^2 + v^2)),
       years = paste(range(yrs[keep]), collapse = "-"))
}

## growthNeighbourhood: each cell's mean dispersers (attacks less controlled) over the n x n cells around it, per
## layer, in column NBDISP; Boone2011fit growth takes its per-capita rate at that density. In Kevan's data, at the same
## attacks in a cell, next year's attacks rise with the 3 x 3 mean (cells with 3-5: 3.0 with an empty neighbourhood
## to 18.7 with a mean over 30), and an isolated cell does not die out as Boone's Allee effect would have it.
neighbourhoodDispersers <- function(dt, rasTemplate, n) {
  disp <- if ("CONTROLLED" %in% names(dt)) dt$ATKTREES - dt$CONTROLLED else dt$ATKTREES
  nb <- numeric(NROW(dt))
  r0 <- terra::rast(rasTemplate, nlyrs = 1)
  for (ln in unique(dt$layerName)) {
    i <- which(dt$layerName == ln)
    r <- terra::init(r0, 0)
    r[dt$pixel[i]] <- disp[i]
    nb[i] <- terra::focal(r, w = n, fun = "mean", na.rm = TRUE)[dt$pixel[i]][[1]]
  }
  set(dt, NULL, "NBDISP", nb)
  dt
}

## Simulated suppression: the nTreat cells with the most attacks have propTreat of them controlled
treatLargest <- function(dt, nTreat, propTreat) {
  ctl <- numeric(NROW(dt))
  top <- head(order(dt$ATKTREES, decreasing = TRUE), nTreat)
  ctl[top] <- dt$ATKTREES[top] * propTreat
  set(dt, NULL, "CONTROLLED", ctl)
  dt
}

## controlOnKevan = "yearShare": each year's CONTROLLED spread over its attacked cells in proportion to their attacks (by reference)
spreadControlByYear <- function(massAttacksDT) {
  massAttacksDT[, CONTROLLED := ATKTREES * sum(CONTROLLED) / sum(ATKTREES), by = "layerName"]
}

## controlOnKevan = "yearShare": the scenario with the same yearly share, but not learned from which cells were treated
uniformControlRule <- function(suppression) {
  switch(suppression, treatLearned = "treatShare", treatLearnedLastShare = "treatLastShare",
         treatLargest = , treatLearnedDrawnShare = , treatLearnedActualShare =
           stop("suppressionScenarios '", suppression, "' is not available with controlOnKevan = 'yearShare'"),
         suppression)
}

## The control effort in Kevan's records of years `from` to `to`: the share of all attacks that was controlled
## (shareTreat) and the mean controlled share of a treated cell (propTreat)
controlShares <- function(kevanControl, from, to) {
  kc <- kevanControl[year >= from & year <= to]
  list(shareTreat = sum(kc$sumControlled) / max(sum(kc$sumInfestations), 1),
       propTreat = sum(kc$sumProp) / max(sum(kc$treatedCells), 1))
}

## The share of all attacks controlled in each forecast year, for the scenarios that spread it as "treatLearned" does.
## DrawnShare: each year's from one of the window's own years, at random (draw = TRUE, a simulation), or their mean
forecastControlShares <- function(ctlRule, kevanControl, start, end, predictYears, draw) {
  yearShares <- function(years) vapply(years, function(y) controlShares(kevanControl, y, y)$shareTreat, numeric(1))
  n <- length(predictYears)
  switch(ctlRule,
         treatLearnedLastShare = rep(yearShares(end), n),
         treatLearnedActualShare = yearShares(predictYears),
         treatLearnedDrawnShare = {
           own <- yearShares(seq(start, end))
           if (draw) own[sample.int(length(own), n, replace = TRUE)] else rep(mean(own), n)
         })
}

## Simulated suppression: propTreat of a cell's attacks controlled, most-attacked cells first, until
## shareTreat of all attacks are controlled (the last cell partly)
treatShare <- function(dt, shareTreat, propTreat) {
  ctl <- numeric(NROW(dt))
  o <- order(dt$ATKTREES, decreasing = TRUE)
  want <- shareTreat * sum(dt$ATKTREES)
  cellCtl <- dt$ATKTREES[o] * propTreat
  before <- cumsum(cellCtl) - cellCtl
  ctl[o] <- pmax(0, pmin(cellCtl, want - before))
  set(dt, NULL, "CONTROLLED", ctl)
  dt
}

## Simulated suppression "treatLearned", from Kevan's records in a window's own years (`tr`: per attacked cell
## and year, inf, ctl and prevInf): a logistic regression of whether a cell was treated on log1p of its attacks
## and of its attacks the year before, and the mean controlled share of a treated cell. In his records the
## treated cells are mostly the large ones that were attacked the year before (out of sample, AUC 0.65-0.88).
learnControl <- function(tr) {
  treated <- tr$ctl > 0
  if (!any(treated)) return(list(glm = NULL, propTreat = 0))
  list(glm = suppressWarnings(glm(treated ~ log1p(inf) + log1p(prevInf), binomial, data = tr)),
       propTreat = mean(pmin(tr$ctl, tr$inf)[treated] / tr$inf[treated]))
}

## Each cell's expected control: P(treated | its attacks, its attacks last year in `prev` (pixel, ATKTREES))
## x the share controlled in a treated cell x its attacks. perKevanCell converts attacks per cell to attacks per
## 500 m cell (Kevan's grid), the scale the regression was fitted on. With ctlModel$shareTreat, the regression's
## intercept is shifted so that this share of all attacks is controlled (at most every cell treated).
treatLearned <- function(dt, prev, ctlModel, perKevanCell = 1) {
  ## no attacked cell is left (a runaway forecast has killed all the pine): predict() errors on no rows
  if (is.null(ctlModel$glm) || NROW(dt) == 0) return(set(dt, NULL, "CONTROLLED", numeric(NROW(dt)))[])
  prevInf <- prev$ATKTREES[match(dt$pixel, prev$pixel)]
  prevInf[is.na(prevInf)] <- 0
  pT <- predict(ctlModel$glm, type = "response",
                newdata = data.frame(inf = dt$ATKTREES * perKevanCell, prevInf = prevInf * perKevanCell))
  if (!is.null(ctlModel$shareTreat)) {
    ## the share of the treated cells' attacks needed, over the attacks: mean of pT weighted by attacks
    want <- ctlModel$shareTreat / ctlModel$propTreat
    w <- dt$ATKTREES / sum(dt$ATKTREES)
    eta <- qlogis(pmin(pmax(pT, 1e-12), 1 - 1e-12))
    off <- function(a) sum(w * plogis(eta + a)) - want
    pT <- if (want >= 1) rep(1, NROW(dt)) else if (want <= 0) rep(0, NROW(dt)) else
      plogis(eta + uniroot(off, c(-60, 60), tol = 1e-8)$root)
  }
  set(dt, NULL, "CONTROLLED", pT * ctlModel$propTreat * dt$ATKTREES)
  dt
}

setupParFun <- function(coresList) {
  if (any(!is.na(coresList)) && length(coresList) > 0 && any(lengths(coresList))) {
    parFun <- mcmapply
    opts <- options("mc.cores" = length(coresList))
    reproducible:::on.exit2(options(opts), envir = parent.frame())
    # parArgs <- list(# mc.cores = length(coresList),
    #   mc.preschedule = FALSE)
  } else  {
    parFun <- mapply
    # parArgs <- list()
  }
  parFun
}


## The attacks a hectare of full pine absorbs before its host is gone, in the attack data's units.
## Kevan's counts are about 0.5% of the stems (median ~20,000 pine per 500 m pixel), so stems cannot be the
## host: a pixel would take centuries to empty. From the observed runs of consecutive attacked years lasting
## `years` (not still running in the last year): median of total attacks / pine share, per hectare.
## Each pixel's attacks summed over all years up to and including each layer, for fitting the host
hostCumAttacks <- function(massAttacksDT, colNameForPrediction = "ATKTREES") {
  d <- massAttacksDT[, .(pixel, layerName, atk = get(colNameForPrediction))]
  d[, yr := as.integer(gsub("[^0-9]", "", layerName))]
  lays <- unique(d[, .(layerName, yr)])[order(yr)]
  d <- d[, .(atk = sum(atk)), by = .(pixel, yr)]
  rbindlist(lapply(seq_len(NROW(lays)), function(i)
    d[yr <= lays$yr[i], .(cum = sum(atk)), by = pixel][, layerName := lays$layerName[i]]))
}

## Where the optional fitted parameters sit in p: after the kernel's, in this order, before the growth's.
## The fit and prediction both use this, so they agree.
## growthCovariates: each covariate's standardized value per pixel, keyed by the SOURCE year's layerName (the
## value is the next year's: the year the brood flies). NULL when none are asked for.
growthCovariatesDT <- function(k, covs, rasTemplate, crsTo, scaling) {
  if (!length(covs) || all(is.na(covs))) return(NULL)
  miss <- setdiff(covs, names(k))
  if (length(miss)) stop("growthCovariates not in Kevan's data: ", paste(miss, collapse = ", "))
  xy <- terra::crds(terra::project(terra::vect(k), crsTo))
  cd <- data.table(pixel = terra::cellFromXY(rasTemplate, xy), year = as.integer(k$year),
                   as.data.frame(k)[, covs, drop = FALSE])
  cd <- cd[!is.na(pixel), lapply(.SD, mean, na.rm = TRUE), by = c("pixel", "year"), .SDcols = covs]
  standardizeGrowthCovariates(cd, covs, scaling)
}

## growthCovariatesDT, from mpbClimateData's sim$growthCovariateStacks (layers X<year>, BioSIM's year, which is
## Kevan's year) instead of Kevan's data: for study areas other than Kevan's. Each stack is averaged onto
## rasTemplate (the fit's grid).
growthCovariatesFromStacks <- function(stacks, covs, rasTemplate, scaling) {
  if (!length(covs) || all(is.na(covs))) return(NULL)
  miss <- setdiff(covs, names(stacks))
  if (length(miss)) stop("growthCovariates not in sim$growthCovariateStacks: ", paste(miss, collapse = ", "),
                         "; set mpbClimateData's growthCovariates parameter to the same values")
  cd <- Reduce(function(a, b) merge(a, b, by = c("pixel", "year")), lapply(covs, function(cv) {
    v <- as.data.table(terra::values(terra::resample(stacks[[cv]], rasTemplate, method = "average")))
    v[, pixel := .I]
    v <- melt(v, id.vars = "pixel", variable.name = "layer", value.name = cv, na.rm = TRUE)
    v[, year := as.integer(sub("^X", "", layer))][, layer := NULL][]
  }))
  standardizeGrowthCovariates(cd, covs, scaling)
}

## Rescales each covariate by the fixed growthCovariateScaling, not by the data, so the same value means the
## same in every fit and forecast; keys each year's value by the previous (source) year
standardizeGrowthCovariates <- function(cd, covs, scaling) {
  miss <- setdiff(covs, names(scaling))
  if (length(miss)) stop("growthCovariateScaling has no centre and scale for: ", paste(miss, collapse = ", "))
  for (cv in covs) set(cd, NULL, cv, (cd[[cv]] - scaling[[cv]][["centre"]]) / scaling[[cv]][["scale"]])
  setnames(cd, covs, paste0("COV_", covs))
  cd[, layerName := paste0("X", year - 1L)][, year := NULL][]
}

## Kevan's control records (`k`: pointsA as a data.table) by year
kevanControlByYear <- function(k) {
  k[, .(treatedCells = sum(controlled > 0, na.rm = TRUE),
        sumProp = sum(pmin(controlled / infestations, 1)[controlled > 0], na.rm = TRUE),
        sumControlled = sum(pmin(controlled, infestations), na.rm = TRUE),
        sumInfestations = sum(infestations, na.rm = TRUE)), by = year]
}

## controlOffKevan = "kevanYear": 1 - Kevan's controlled share of all attacks, for each attack layer X<year>; 1 in years
## without his records
uncontrolledFromKevan <- function(kevanControl, layers) {
  yrs <- as.integer(sub("^X", "", layers))
  share <- kevanControl[match(yrs, year), sumControlled / sumInfestations]
  if (all(is.na(share))) stop("controlOffKevan = 'kevanYear': no control records in the attack data's years")
  message("controlOffKevan: Kevan's controlled share of attacks, by year: ",
          paste(yrs, round(share, 2), collapse = ", "), " (NA: no record, taken as 0)")
  setNames(1 - fifelse(is.na(share), 0, share), layers)
}

## controlOffKevan: the share of attacks left by control in each forecast year (named X<year>), under a scenario
scenarioUncontrolled <- function(suppression, kevanControl, start, end, predictYears) {
  share <- switch(suppression,
                  none = , noControl = 0,
                  treatLastShare = , treatLearnedLastShare = controlShares(kevanControl, end, end)$shareTreat,
                  treatShare = , treatLearned = controlShares(kevanControl, start, end)$shareTreat,
                  actualShare = vapply(predictYears, function(y) controlShares(kevanControl, y, y)$shareTreat, numeric(1)),
                  stop("suppressionScenarios '", suppression, "' is not available with controlOffKevan"))
  setNames(1 - rep_len(share, length(predictYears)), paste0("X", predictYears))
}

## surveyDetection = "kevanYear": each green-attack layer X<year> divided by the survey's share of Kevan's trees
## that year: the survey's sum over the cells holding his points over the sum of his infestations
surveyDetectionCorrect <- function(stack, pointsA) {
  k <- sf::st_as_sf(pointsA)
  xy <- sf::st_coordinates(sf::st_transform(k, terra::crs(stack)))
  kd <- data.table(cell = terra::cellFromXY(stack, xy), year = as.integer(k$year), inf = k$infestations)
  cells <- unique(kd$cell[!is.na(kd$cell)])
  if (!length(cells)) stop("surveyDetection = 'kevanYear': none of Kevan's cells is in the study area")
  yrs <- as.integer(sub("^X", "", names(stack)))
  kev <- kd[!is.na(cell), .(kev = sum(inf, na.rm = TRUE)), by = year]
  surv <- terra::extract(stack, cells)
  d <- data.table(year = yrs, surv = colSums(as.matrix(surv), na.rm = TRUE))[kev, on = "year", kev := i.kev]
  d[, share := fifelse(kev > 0 & surv > 0, surv / kev, NA_real_)]
  mn <- mean(d$share, na.rm = TRUE)
  message("surveyDetection: the survey's share of Kevan's trees, by year: ",
          paste0(d$year[!is.na(d$share)], " ", round(d$share[!is.na(d$share)], 2), collapse = ", "),
          "; other years ", round(mn, 2))
  d[is.na(share), share := mn]
  stack / d$share
}

## growthCovariateCentring = "yearMean": each layerName's mean over its pixels subtracted from every value
centreGrowthCovariatesByYear <- function(growthCovDT) {
  cols <- grep("^COV_", names(growthCovDT), value = TRUE)
  out <- copy(growthCovDT)
  out[, (cols) := lapply(.SD, function(v) v - mean(v, na.rm = TRUE)), by = "layerName", .SDcols = cols][]
}

## growthCovariateForecast = "meanToEnd": each pixel's mean over the source layers of a window's transitions,
## X<startYear> .. X<endYear - 1> (values of the years startYear + 1 .. endYear); one row per pixel, no layerName
meanGrowthCovariates <- function(growthCovDT, startYear, endYear) {
  cols <- grep("^COV_", names(growthCovDT), value = TRUE)
  src <- paste0("X", seq(startYear, endYear - 1L))
  growthCovDT[layerName %in% src, lapply(.SD, mean, na.rm = TRUE), by = "pixel", .SDcols = cols]
}

## Adds growthCovDT's COV_ columns to `dt` by pixel and layerName (by pixel alone when growthCovDT has no
## layerName: meanGrowthCovariates); a missing value is 0 (the centre)
addGrowthCovariates <- function(dt, growthCovDT) {
  cols <- grep("^COV_", names(growthCovDT), value = TRUE)
  v <- growthCovDT[dt, on = intersect(c("pixel", "layerName"), names(growthCovDT)), mget(cols)]
  for (cv in cols) set(dt, NULL, cv, fifelse(is.na(v[[cv]]), 0, v[[cv]]))
  dt
}

paramIndex <- function(dispersalKernel, params) {
  i <- kernelParamCount(dispersalKernel)
  out <- list()
  if (isTRUE(params$hostDepletion %in% c("fit", "fitFraction"))) out$host <- (i <- i + 1L)
  if (isTRUE(params$fitNBsize)) out$nbSize <- (i <- i + 1L)
  if (isTRUE(params$stayHome)) out$stayHome <- (i <- i + 1L)
  if (isTRUE(params$immigration)) {
    out$immigrants <- (i <- i + 1L)
    out$immigrantDecay <- (i <- i + 1L)
    if (isTRUE(params$immigrationByYear)) out$immigrantSd <- (i <- i + 1L)
  }
  if (isTRUE(params$growthByYear)) {
    if (is.null(out$immigrantSd)) stop("growthByYear needs immigration = TRUE and immigrationByYear = TRUE")
    out$growthSd <- (i <- i + 1L)
  }
  covs <- params$growthCovariates
  if (length(covs) && !all(is.na(covs))) {
    out$cov <- setNames(i + seq_along(covs), paste0("COV_", covs)) # names: the massAttacksDT columns
    i <- i + length(covs)
  }
  out$nKernelAndExtra <- i
  ## not a parameter: the length of the sequences the fit runs (objFun)
  if (!is.na(params$fitHorizon %||% NA)) out$fitHorizon <- params$fitHorizon
  ## not a parameter: with hostDepletion "fitFraction", attacks scale with the susceptible pine left (objFunInner)
  if (identical(params$hostDepletion, "fitFraction")) out$hostFraction <- TRUE
  ## not a parameter: grow()'s cap, carried with the indices to the fit's and the forecast's grow() calls
  if (is.finite(params$maxGrowthRate %||% Inf)) out$maxGrowthRate <- params$maxGrowthRate
  ## not a parameter: by year, the share of new attacks left by control (controlOffKevan), for objFunInner()
  if (!is.null(params$uncontrolledShare)) {
    if (!identical(params$likelihoodCells, "allPine")) stop("controlOffKevan needs likelihoodCells = 'allPine'")
    out$uncontrolled <- params$uncontrolledShare
  }
  ## not a parameter either: the kernel's spread reads it (argsSetup())
  if (isTRUE(params$booneClimateInput %in% c("mortality", "none"))) out$booneClimateInput <- params$booneClimateInput
  ## not counted in nKernelAndExtra: the Boone parameters are appended after it (dispersalFitIndiv)
  if (isTRUE(params$fitBooneCrowding) && identical(params$dataset, "Boone2011fit")) out$booneCrowding <- TRUE
  ## not a parameter: a fixed crowding coefficient other than Boone's 0.03 (booneFitGrowth)
  if (!isTRUE(params$fitBooneCrowding) && identical(params$dataset, "Boone2011fit") &&
      !isTRUE(all.equal(params$booneCrowding %||% 0.03, 0.03))) out$booneCrowdingFixed <- params$booneCrowding
  if (isTRUE(params$conserveDispersers)) {
    if (grepl("weib", tolower(dispersalKernel))) out$conserveDispersers <- TRUE else
      warning("conserveDispersers: only the Weibull kernels conserve dispersers; ", dispersalKernel, " does not")
  }
  out
}

## The number of kernel parameters, which come first in p (see dispersalFitIndiv)
kernelParamCount <- function(dispersalKernel) {
  switch(substr(tolower(dispersalKernel), 1, 6), weibul = 3L, genera = 4L, expone = 2L, twodt = 3L, mixwei = 6L)
}

hostAttacksPerHa <- function(massAttacksDT, propPineRas, years = c(5, 6), colNameForPrediction = "ATKTREES") {
  d <- massAttacksDT[, .(pixel, year = as.integer(gsub("[^0-9]", "", layerName)), atk = get(colNameForPrediction))]
  d <- d[atk > 0]
  setorderv(d, c("pixel", "year"))
  d[, run := cumsum(c(1L, diff(year) != 1L)), by = pixel]
  runs <- d[, .(len = .N, cum = sum(atk), last = max(year)), by = .(pixel, run)]
  runs <- runs[len %in% years & last < max(d$year)]
  prop <- values(propPineRas, mat = FALSE)[runs$pixel]
  ok <- is.finite(prop) & prop > 0
  if (!any(ok)) stop("hostAttacksPerHa(): no observed run of ", paste(years, collapse = " or "), " attacked years")
  out <- stats::median(runs$cum[ok] / prop[ok]) / (prod(res(propPineRas)) / 100^2)
  message("Host for depletion: ", signif(out, 3), " attacks per ha of full pine (from ", sum(ok),
          " runs of ", paste(years, collapse = " or "), " attacked years)")
  out
}

## The host per ha of full pine that forecasts deplete, by hostDepletion: "stems" the pine stems per ha
## (stemsPerHaAvg); "fixed" the attacks over observed runs (fixedHost, from hostAttacksPerHa(), evaluated only
## then); "fit" NULL (each fit's own, in predictInner)
forecastHostPerHa <- function(hostDepletion, stemsPerHaAvg, fixedHost) {
  switch(hostDepletion,
         stems = {message("Host for depletion: ", stemsPerHaAvg, " pine stems per ha of full pine (stemsPerHaAvg)")
           stemsPerHaAvg},
         fixed = fixedHost,
         fit = , fitFraction = NULL,
         stop("hostDepletion must be 'stems', 'fixed', 'fit' or 'fitFraction', not ", hostDepletion))
}

## `hostPerHa`: the attacks a hectare of full pine absorbs before its host is gone, in the attack data's
## units (see hostAttacksPerHa()), not stems
pinePropDecrease <- function(hostPerHa, propPineRas, predNoZeros, attackedTreesName) {
  nptn <- "numPineTreesNew"
  npt <- "numPineTrees"
  MAXTREES <- hostPerHa * prod(res(propPineRas)) / 100^2
  pix <- predNoZeros[[pixelName]]
  numPineTrees <- values(propPineRas, mat = FALSE)[pix] * MAXTREES
  set(predNoZeros, NULL, npt, numPineTrees)
  set(predNoZeros, NULL, attackedTreesName, pmin(predNoZeros[[npt]], predNoZeros[[attackedTreesName]]))
  left <- predNoZeros[[npt]] - predNoZeros[[attackedTreesName]]
  left[left < 1e-6 * MAXTREES] <- 0 # no rounding remainder left as host
  set(predNoZeros, NULL, nptn, left)
  set(predNoZeros, NULL, pinePropNewName, predNoZeros[[nptn]] / MAXTREES)
  predNoZeros
}

## attackedTreesName is P(sim)$colNameForPrediction, set in the functions that use it: at the top level of
## the module no module is current, so P(sim) here gave NULL
pixelName <- "pixel"
# attackedTreesName <- "numAttackedTrees" # this is the same meaning as the columns with colNameForPrediction
# pixelName <- "pixels"
attackedTreesExpectedName <- "numAttackedTreesExpected"
pinePropNewName <- "pinePropNew"


makeDEoptimFilename <- function(dirname, runName, start, end, stHere) {
  DEoutputFilenameNoTime <- file.path(dirname, paste0(paste("DE", runName, start, end, sep = "_")))
  DEoutputFilename <- paste0(paste(DEoutputFilenameNoTime, round(stHere, 0), sep = "_"), ".rds")
  list(filename = DEoutputFilename, filenameNoTime = DEoutputFilenameNoTime)
}

## Pine in stands younger than minAge (SCANFI stand age for ageYear, on the pine raster's grid) is no host
dropYoungPine <- function(pine, minAge, ageYear, destinationPath) {
  age <- forestInputs::prepInputsStandAgeMap(rasterToMatch = pine, dataSource = "SCANFI", dataYear = ageYear,
                                             destinationPath = destinationPath)
  pine[age < minAge] <- 0
  pine
}
