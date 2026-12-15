defineModule(sim, list(
  name = "fireSense_spreadFit",
  description = paste("Fit statistical models that can be used to parameterize the",
                      "fire spread component of simulation models (e.g. fireSense).",
                      "This module implement a Pattern Oriented Modelling (POM)",
                      "approach to derive spread probabilities from final fire sizes.",
                      "Spread probabilities can vary between pixels, and thus reflect",
                      "local heterogeneity in environmental conditions."),
  keywords = c("fire", "spread", "POM", "percolation"),
  authors = c(
    person("Eliot", "McIntire", email = "eliot.mcintire@nrcan-rncan.gc.ca", role = c("aut", "cre")),
    person("Tati", "Micheletti", email = "tati.micheletti@gmail.com", role = "aut"),
    person("Ian", "Eddy", email = "ian.eddy@nrcan-rncan.gc.ca", role = "aut"),
    person("Jean", "Marchal", email = "jean.d.marchal@gmail.com", role = "aut"),
    person("Alex M.", "Chubaty", email = "achubaty@for-cast.ca", role = "ctb")
  ),
  childModules = character(),
  version = list(fireSense_spreadFit = "1.2.0.9063"),
  timeframe = as.POSIXlt(c(NA, NA)),
  timeunit = NA_character_, # e.g., "year",
  citation = list("citation.bib"),
  documentation = list("README.txt", "fireSense_spreadFit.Rmd"),
  loadOrder = list(after = c("fireSense_dataPrepFit", "fireSense_ignitionFit")),
  reqdPkgs = list("codetools", "data.table", "DEoptim", "dplyr", "fpCompare", "future",
                  "ggplot2", "googledrive", "httr2", "scales", "kSamples",
                  "munsell",
                  "logging", "magrittr", "parallel", "parallelly", "raster", "RhpcBLASctl", "sf", "terra", "tidyr", "withr", ## TODO: remove magrittr
                  "PredictiveEcology/pemisc@development",
                  "PredictiveEcology/reproducible@development (>= 3.2.1.9067)", # CacheGeo: `le = le` no longer partially matches `ledger`
                  "PredictiveEcology/clusters@development (>= 0.0.95)", # requestedWorkers(); .slurmAllocation(): the job's memory; DEoptimIterative() stops with `deoptimNoFeasibleMember`; clusterSetup() cuts initialpop to NP
                  "PredictiveEcology/Require@development (>= 0.3.1)",
                  "PredictiveEcology/spreadEmulator@development (>= 0.0.1)", # the emulator search (initialPopMethod = "emulator"), moved there from R/emulator.R
                  "PredictiveEcology/fireSenseUtils@development (>= 0.2.3.9196)", # 9196 (fireSenseUtils#265): climateCurveRanges(), spreadFitClimateCurveParsTxt; 9194 (fireSenseUtils#263): annualAreaYearWeights, annualClimateCovariate, yearClimateZ, crpsWeights$climateSlope, spreadYearClimate(); 9191 (placeholder until fireSenseUtils#260 merges and is bumped): spreadCovStats(), spreadFuelEffect(), spreadFitCovMedianNonZeroTxt, spreadFitCovSDTxt (fireSenseUtils fuel effect PR); 9186: climateSplitRanges() (fireSenseUtils#244); 9183: spreadClimate = "activation" and pcAtP50 (activationInterceptTxt, spreadClimateTxt, checkLinkParams(activation =), activationDudYearShare(), fireSenseUtils#255); 9181: spreadLinkInputs(), powerLawPc50 (climate in the power-law ceiling, fireSenseUtils#250); 9172: scoreFireSizesByYear(), spreadFitInSampleSizesTxt (fireSenseUtils#238); 9171: spreadHasCovariates() (#236); 9169: fitDataNeeded() (#234); 9166: profileCoefficients(at =), phaseEvents(profiles =) (#231); 9165: lowerAsymptote >= spreadLowerAsymptoteMin (#230); 9162: spreadLink "powerLawSmooth" and "richards", checkLinkParams() (#229); 9159: spreadFitValidationData() takes wholeLandscape, fitFireSpreadSD (#225); 9156: wholeLandscape, every fire spreads on the given (whole-ELF) tables (fireSenseUtils#219; CHECK the version after it merges); 9144: SNLL_FS and the threshold removed, tests = "crps" default; 9141: spreadFitLedgerInputs(), spreadFitLedgerInputLists(); 9138: powerLawShape; 9132: tests = "crps", gateRefusal, crpsWeights; 9128: burnableHaTxt: fire target size on burnable pixels
                  "PredictiveEcology/SpaDES.core@development (>= 3.2.1.9047)", # defineParameter(cacheKey = FALSE)
                  "PredictiveEcology/SpaDES.tools@development (>= 2.2.0.9004)"),
  parameters = rbind(
    defineParameter(".plots", "character|logical", default = "screen", ## TODO: use .plotInitialTime etc.
                    desc = "Plot types passed to `Plots()`, e.g. 'screen' (default) or 'png'; NULL or NA for none."),
    defineParameter(".plotInterval", "numeric", default = 25, NA, NA,
                    desc = paste("DEoptim generations between DEoptim progress figures; the final figures",
                                 "are always drawn. Passed to `fireSenseUtils::runDEoptim()` as `plotEvery`.")),
    defineParameter("convergence", "list", default = NULL, NA, NA,
                    desc = paste("When DEoptim stops early, a list with any of `window`, `minGenerations`, `se`,",
                                 "`sdChange` (see `clusters::deoptimConvergence()`). What is missing comes from",
                                 "`options(clusters.deoptimConvergenceWindow, clusters.deoptimMinGenerations,",
                                 "clusters.deoptimConvergenceSE, clusters.deoptimConvergenceSDChange)`, then clusters'",
                                 "defaults (300, 350, 1, 0.1). The resolved list is part of the fit's cache key, and",
                                 "clusters keeps it out of the cache of each generation: a fit that stopped early",
                                 "continues from its cached generations when rerun with a stricter rule.")),
    defineParameter(".plotSize", "list", default = list(height = 1600, width = 2000),
                    desc = paste("List specifying height and width of plotting device (in pixels)",
                                 "used to plot DEoptim histograms when `visualizeDEoptim` is TRUE.")),
    defineParameter(".runInitialTime", "numeric", default = start(sim),
                    desc = "when to start this module? By default, the start time of the simulation."),
    defineParameter(".studyAreaName", "character", NA, NA, NA,
                    "Human-readable name for the study area used."),
    defineParameter(".useCache", c("logical", "character"), "init", NA, NA,
                    desc = paste("Should this entire module be run",
                                 "with caching activated? This is generally intended for data-type",
                                 "modules, where stochasticity and time are not relevant.")),
    defineParameter("cores", "integer", default = 1L,
                    desc = paste("Passed to `cores` in `fireSenseUtils::runDEoptim()`: a number of local cores, or a",
                                 "character vector of machine names, one element per core wanted on that machine.",
                                 "Not part of this module's cache keys: it changes where the work is done, not the result."),
                    cacheKey = FALSE),
    defineParameter("DEoptimTests", "character", default = "crps",
                    desc = paste("`'crps'` (default): an objective of proper scores (per-fire CRPS on log size, adTest, areaDist,",
                                 "CRPS of the log total area, CRPS of the 10 largest fires; weights in `crpsWeights`; annual-area term when",
                                 "`crpsWeights` weights it). Or any of `'adTest'` (pooled Anderson-Darling on fire sizes) and `'pitAD'` (rank-based",
                                 "Anderson-Darling: each fire's observed size ranked among its replicates; does not depend on the fit",
                                 "buffers). The 2026-10-28 profile used `'crps'` alone, with `gateRefusal = 'simulate'` and",
                                 "`objfunFireReps = 100L`. `'SNLL_FS'` was removed and stops the fit. Passed to `tests` in",
                                 "`fireSenseUtils::.objfunSpreadFit()`.")),
    defineParameter("crpsWeights", "list",
                    default = list(fire = 1, adTest = 0.34, areaDist = 2.6, totalArea = 164, top10 = 49.5, annualArea = 520),
                    desc = paste("Named list of the multipliers of the `'crps'` objective's terms: `fire`, `adTest`,",
                                 "`areaDist`, `totalArea`, `top10`, `annualArea`, `topShare`, `climateSlope` (0: the CRPS of the slope of log annual area on the year's climate, off unless weighted). Names left out take `fireSenseUtils::crpsWeightsDefault()`",
                                 "(1, 0.34, 2.6, 164, 16.5, 0, 0, 0). The default is the decided configuration (trial lp05): top10 49.5 (3 times the",
                                 "profile's 16.5) and an annual-area term of 520, which `crpsWeightsDefault()` leaves out. NULL is all `crpsWeightsDefault()`. Passed to `fireSenseUtils::runDEoptim()`; unused without `'crps'` in `DEoptimTests`.")),
    defineParameter("annualAreaYearWeights", "character", default = "equal",
                    desc = paste("How the fit years count in the annual-area term of the `'crps'` objective (`crpsWeights$annualArea`):",
                                 "'equal' (default) every year the same, or 'climate' each year's score times max(abs(z), 0.25) of its standardised",
                                 "climate (`fireSenseUtils::spreadYearClimate()`, rescaled to average 1), so extreme-climate years count more and the term's scale is unchanged on average.",
                                 "Passed to `fireSenseUtils::runDEoptim()`.")),
    defineParameter("annualClimateCovariate", "character", default = "CMDsm",
                    desc = paste("The climate covariate whose yearly mean gives the year climate z of `annualAreaYearWeights = 'climate'` and of",
                                 "`crpsWeights$climateSlope`: the one the ignition year-climate term (`fireSense_ignitionFit`'s `ignitionYearClimate`)",
                                 "and the hindcast validation use. Matched ignoring underscores. Taken from the spread covariates, else from",
                                 "`fireSense_ignitionCovariates` (as the ignition fit does); stops if neither has it. Unused when both options are off.")),
    defineParameter("gateRefusal", "character", default = "simulate",
                    desc = paste("What a year that fails the spread-probability gates gets in the objective: 'simulate'",
                                 "(default) simulates and scores it like any other year; 'minLik' is not simulated and scores the floor. Passed to `fireSenseUtils::runDEoptim()`, for any `DEoptimTests`.")),
    defineParameter("doFit", "logical", default = FALSE,
                    desc = paste("Whether to fit this polygon. FALSE (default): never fit -- use the ledger's fit, and",
                                 "stop with an error if it holds none for this polygon (`spreadFitFilename` picks the ledger),",
                                 "so a run that only predicts can never start a fit by accident. NA: do whatever is",
                                 "needed -- use the ledger's fit if it holds one for this polygon, otherwise fit. TRUE:",
                                 "always fit, replacing any ledger fit (a re-fit is a full DEoptim run, practical only",
                                 "with at least 40 cores; use it when the fit's INPUTS changed -- new land cover,",
                                 "vegetation parameters, objective).")),
    defineParameter("skipUnusedFitPrep", "logical", default = TRUE,
                    desc = paste("TRUE (default): a job that uses the ledger's fit and does not validate or hold",
                                 "out a fold (`fireSenseUtils::fitDataNeeded()`: not fitting, `mode` without \"validate\" or \"profile\", no `heldOutFold`)",
                                 "does not schedule `spreadFitPrepare`, whose covariates only a fit, `crossValidate` and a profile read.",
                                 "A prediction reads the ledger row's `covMinMax_spread`, `covCentre_spread` and `climateRef_spread`; only a",
                                 "ledger row without ranges (written before `covMinMax_spread`) falls back on `sim$covMinMax_spread`.",
                                 "The row also holds `covMedianNonZero_spread` and `covSD_spread`, the fuel covariates' median non-zero value and sd on the",
                                 "scale of `covCentre_spread`; prediction does not read them, `fireSenseUtils::spreadFuelEffect()` does.",
                                 "FALSE: always schedule `spreadFitPrepare`, as before this parameter existed.",
                                 "The same parameter of `fireSense_dataPrepFit`: set it for both with",
                                 "`.globals = list(skipUnusedFitPrep = FALSE)`. Not part of the cache keys. The modules must agree on it",
                                 "and on `doFit`."),
                    cacheKey = FALSE),
    defineParameter("doObjFunAssertions", "logical", default = getOption("fireSenseUtils.assertions", FALSE),
                    desc = paste("Passed to `fireSenseUtils::.objfunSpreadFit()`; TRUE runs",
                                 "diagnostics but is slower; FALSE for operational runs. The default follows",
                                 "`options(fireSenseUtils.assertions = )`.")),
    defineParameter("initialpop", "numeric", default = NULL,
                    desc = paste("A numeric matrix of dimensions `NCOL = length(lower)`",
                                 "and `NROW = NP`. This will be passed into DEoptim",
                                 "through `control$initialpop = P(sim)$initialpop` if it is",
                                 "not NULL")),
    defineParameter("initialPopMethod", "character", default = "calibration",
                    desc = paste("Where DEoptim's starting population comes from. 'calibration' (default; the name is historical):",
                                 "DEoptim's own draw, or, when no member of it passes the objective's spreadProb gates, a start of",
                                 "gate-passing draws.",
                                 "'emulator': `nCoresNeeded` good, spread-out points evaluated by a Gaussian-process emulator",
                                 "search of the fit's objective (~1,000-1,600 real evaluations on the fit's `cores`, between",
                                 "`lower` and `upper`, wide one-sided parameters on a log1p scale; a global phase, then",
                                 "trust-region rounds; see `emulatorControl`). The search is cached. The fit then stops by the",
                                 "same rule as any other (`convergence`).",
                                 "The `initialpop` parameter, when set, wins over both.")),
    defineParameter("emulatorControl", "list", default = list(), NA, NA,
                    desc = paste("Settings of the emulator search (`initialPopMethod = 'emulator'`), by name; what is",
                                 "missing comes from `spreadEmulator::emulatorDefaults()`: the design size (`designPerParam`, 20), the budget",
                                 "(`globalMaxEvals` 1000, `maxEvals` 1600, `minEvals` 600), the global phase's stopping rule",
                                 "(`globalWindow`, `relTol`), the response caps (`globalCapRatio`, `localCapRatio`), the log1p",
                                 "rule (`logSpanMin`), the trust-region rounds (`trustRoundBatches`, `localTopFrac`, `localWiden`,",
                                 "`trustTolSD`, `trustShrink`, `trustExpand`, `trustSuccessTol`, `trustFailureTol`,",
                                 "`trustMinWidth`), the starting population's pool and spacing (`popPoolFrac`, `popMinDist`) and the most",
                                 "evaluations the GP is fitted to (`gpMaxPoints`, 400: the best points and the most spread out of the",
                                 "rest; `Inf` fits all of them, slower with the workers idle).",
                                 "Part of the search's cache key.")),
    defineParameter("emulatorMaxParams", "integer", default = 18L, 1L, NA,
                    desc = paste("With more fitted parameters than this, `initialPopMethod = 'emulator'` falls back to",
                                 "'calibration', with a message: a GP in that many dimensions needs more evaluations",
                                 "than the search saves.")),
    defineParameter("iterDEoptim", "integer", default = 5000L,
                    desc = paste("integer defining the maximum number of iterations allowed (DEoptim optimizer).",
                                 "A ceiling: clusters (>= 0.0.46) stops the fit earlier, once the population's",
                                 "median value has stopped improving.")),
    defineParameter("libPathDEoptim", "character", default = NA_character_,
                    desc = paste("Absolute path specifying R package directory location to use when running DEotpim.",
                                 "NOTE: this path must be read/write accessible on ALL machines",
                                 "used for fitting (identified in cores).",
                                 "Therefore, it's best use a directory in your user's `~` directory.",
                                 "If the directory does not exist at this path, will attempt to create it.",
                                 "A vector is allowed (a dev library, then a stable one); all are shipped to the workers, in order.",
                                 "NA (default) means `.libPaths()` when the fit runs (clusters ships the user libraries, not R's own),",
                                 "so the default is not a path of one machine or one install.",
                                 "Not part of this module's cache keys, nor of the fit's: it says where the workers load packages from,",
                                 "not what they compute."),
                    cacheKey = FALSE),
    defineParameter("lower", "numeric", default = NA,
                    desc = paste("see `?DEoptim`. Lower limits for the logistic function",
                                 "parameters (maxAsymptote, then upperTail1 if `link` is 'logistic3pUpper')",
                                 "and the statistical model parameters (named in the order they",
                                 "appear in the formula). Do not include `hillSlope1` or `inflectionPoint1`:",
                                 "they are fixed at 1, not fitted (see `estimateSpreadParams()`); supplying",
                                 "either is an error.")),
    defineParameter("maxFireSpread", "numeric", default = fireSenseUtils::spreadProbCeiling,
                    desc = paste0("optional. Maximum fire spread average to be passed to the `.objFun`; default ",
                                  "`fireSenseUtils::spreadProbCeiling`, also the upper bound of `maxAsymptote`. ",
                                  "`maxAsymptote` is the spread-probability ceiling in a typical year. The year random ",
                                  "effect (`yearSpreadSD`) is added on the logit of the final spread probability, after the ",
                                  "link, so in a given year p can exceed `maxAsymptote` or fall below `lowerSpreadProb`; ",
                                  "that is intended, and there is no absolute cap because `spreadCpp` does not need one. ",
                                  "`maxAsymptote` is bounded because runaway fires are slow to simulate and wasted if the ",
                                  "parameters are wrong.")),
    defineParameter("link", "character", default = "logistic3p",
                    desc = paste("The spread link. 'logistic3p', or 'logistic3pUpper': the same curve with",
                                 "Stukel's upper tail, one more parameter `upperTail1` that changes only how the",
                                 "curve approaches its ceiling (`fireSenseUtils::logistic3pUpper()`). Its default",
                                 "bounds are `upperTailBounds`.")),
    defineParameter("spreadLink", "character", default = "powerLawSmooth",
                    desc = paste("Where climate enters the spread probability (`fireSenseUtils::spreadProbFromCovs()`).",
                                 "'powerLawSmooth' (default, the decided configuration, trial lp05): see below. 'powerLaw': the first power-law link, below. 'ceiling': climate is a covariate inside the logistic, under the `maxAsymptote`",
                                 "ceiling, the link before the power laws -- its fits and cache keys are unchanged. 'climateOutside': the",
                                 "logistic, with its ceiling, is fitted to the other covariates only (intercept, fuels,",
                                 "`youngAge`, non-forest), giving p0; the climate term is added on the logit after it,",
                                 "p = plogis(qlogis(p0) + beta_clim * (climate - climateRef)), uncapped, and the year effect",
                                 "`yearSpreadSD` (eps_Y) on the same logit. Where fuel put a pixel near the ceiling, climate could",
                                 "add almost nothing under 'ceiling' (2026-10 hindcasts: 59-77% of pixels within 0.01 of the",
                                 "ceiling every year, spread nearly the same in every year). `climateRef` is the mean of each",
                                 "climate covariate over the fit's pixel-years (`fireSenseUtils::spreadClimateRef()`,",
                                 "`sim$climateRef_spread`), stored in the ledger row with this choice",
                                 "(`fireSenseUtils::spreadFitClimateRefTxt`, `spreadLinkTxt`) so `fireSense_spreadPredict` applies",
                                 "the same link; a row without them is 'ceiling'. The objective's gates and saturation summary",
                                 "then look at p0. The climate coefficient's sign follows `coefSigns`. Needs a climate",
                                 "covariate in the formula (`fireSenseUtils::spreadClimateCols()`). 'powerLaw': the link from a",
                                 "percolation calibration, p = p_c - (p_c - lowerSpreadProb) * exp(-x / `powerLawGamma`), with x the",
                                 "linear predictor and p below 0 set to 0 (`fireSenseUtils::powerLawLink()`). The calibration",
                                 "(`fireSenseUtils::calibratePowerLaw()`, on `flammableRTM`, once per ELF) runs when the job fits or validates, not when it uses the ledger row: its p_c50, the",
                                 "spread probability at which half the fires burn a quarter of the largest flammable patch, sets",
                                 "the bounds of p_c (`fireSenseUtils::powerLawPcBounds()`: `lowerSpreadProb` + 0.01 to p_c50 +",
                                 "`powerLawPcMargin`), so a fit never tries thresholds far above the ELF's own. `maxAsymptote` is p_c,",
                                 "fitted; the year effect `yearSpreadSD` is added",
                                 "to x, not to the logit of p, so no year takes p past p_c. Stored in the ledger row with",
                                 "`powerLawGamma` (`fireSenseUtils::spreadLinkTxt`, `spreadFitPowerLawGammaTxt`) so",
                                 "`fireSense_spreadPredict` applies the same link. Not with `link = 'logistic3pUpper'`.",
                                 "'powerLaw' treats `lowerSpreadProb` as p at x = 0, not as a lower asymptote: p falls to 0 for a low",
                                 "enough x, so such cells cannot burn and escaped fires stop early in low-spread years.",
                                 "'powerLawSmooth': the same curve for x >= 0 (so the same calibration, `powerLawGamma`, `powerLawShape` and",
                                 "bounds of p_c), and for x < 0 p falls from `lowerSpreadProb` towards the lower asymptote `lowerAsymptote`,",
                                 "never below it (`fireSenseUtils::powerLawSmoothLink()`). 'richards': a generalized logistic between",
                                 "`lowerAsymptote` and p_c with the fixed shape `richardsNu` (0 is Gompertz) and the fixed scale",
                                 "1 / `fireSenseUtils::spreadPowerLawGamma` (`fireSenseUtils::richardsLink()`). It does not use the",
                                 "calibration (not run, `powerLawGamma` ignored and not written to the ledger), and bounds p_c by",
                                 "`fireSenseUtils::spreadPowerLawPcBounds`. Both are fitted like 'powerLaw': `maxAsymptote` is p_c and `yearSpreadSD`",
                                 "is added to x; the ledger row records the link, `lowerAsymptote` and (with 'richards') `richardsNu`",
                                 "(`fireSenseUtils::spreadFitLowerAsymptoteTxt`, `spreadFitRichardsNuTxt`).")),
    defineParameter("spreadClimate", "character", default = "predictor",
                    desc = paste("Where climate enters a power-law `spreadLink` ('powerLaw', 'powerLawSmooth'). 'predictor' (default): in the",
                                 "linear predictor with the fuels, under the fixed ceiling p_c, so p never passes `maxAsymptote` and",
                                 "simulated burned area grows with drought about half as fast as observed. 'ceiling': climate moves the",
                                 "ceiling toward the landscape's runaway threshold p50 and never past it:",
                                 "p_c = max(p50 - (p50 - p_c0) * exp(-sum(beta_clim * (climate - climateRef))), `lowerSpreadProb`),",
                                 "with p_c0 = `maxAsymptote` (fitted, bounded above by p50 exactly, not p50 + `powerLawPcMargin`) and",
                                 "x the fuel terms only (`fireSenseUtils::spreadLinkInputs()`). Needs a power-law `spreadLink` and a",
                                 "climate covariate (`fireSenseUtils::spreadClimateCols()`). `climateRef` is found as with",
                                 "'climateOutside' (`sim$climateRef_spread`); with the p50 in the ledger row",
                                 "(`fireSenseUtils::spreadFitPowerLawPc50Txt`) it makes `fireSense_spreadPredict` apply the same ceiling.",
                                 "'activation': the roles are swapped. Fuel sets each pixel's own ceiling,",
                                 "p_c = `lowerSpreadProb` + (p50 - `lowerSpreadProb`) * plogis(eta), eta the linear predictor of the",
                                 "non-climate terms (with the intercept), and climate is x:",
                                 "x = activationIntercept + sum(beta_clim * (climate - climateRef)), with the year effect added to x",
                                 "(`fireSenseUtils::spreadLinkInputs()`). p never passes p50 and the ratio of p - `lowerSpreadProb`",
                                 "between two pixels does not change with climate. `activationIntercept` is fitted",
                                 "(`activationInterceptBounds`), `maxAsymptote` is not (the ledger row has p50 there). Needs",
                                 "`spreadLink = 'powerLawSmooth'`, `lowerAsymptote` = `fireSenseUtils::spreadProbFloor` and a climate",
                                 "covariate. The ledger row records the choice (`fireSenseUtils::spreadClimateTxt`), and",
                                 "`fireSense_spreadPredict` predicts each row by its own.")),
    defineParameter("activationInterceptBounds", "numeric", default = fireSenseUtils::spreadActivationInterceptBounds,
                    desc = paste("With `spreadClimate = 'activation'`, the bounds of `activationIntercept`, x at the reference",
                                 "climate, when `lower`/`upper` are not supplied. It comes right after the covariate",
                                 "coefficients, before the random-effect sds. Not bounded away from 0: a low value with a",
                                 "large `yearSpreadSD` makes many years 'duds' (every pixel at the floor); the fit reports",
                                 "and stores that share (`fireSenseUtils::activationDudYearShare()`) instead.")),
    defineParameter("activationFuelInterceptBounds", "numeric", default = c(-6, 6),
                    desc = paste("With `spreadClimate = 'activation'` and a formula with an intercept, the bounds of the",
                                 "intercept, which sits inside plogis() there (each pixel's ceiling is",
                                 "`lowerSpreadProb` + (p50 - `lowerSpreadProb`) * plogis(eta)), when `lower`/`upper` are",
                                 "not supplied; the other modes keep +-`upperAndLowerVal`. Beyond about +-6 plogis is flat",
                                 "(every pixel's ceiling at the floor or at p50, no fuel effect), so a wider range only",
                                 "feeds the ridge between it and `activationIntercept`.")),
    defineParameter("powerLawGamma", "numeric", default = NA_real_,
                    desc = paste("The exponent `gamma` of `spreadLink = 'powerLaw'`. `NA` (default): the calibrated value for",
                                 "the ELF's flammable map. A number overrides `gamma` only (the bounds of p_c still come from",
                                 "the calibration). It is fixed, not fitted: it is exactly confounded with the scale of the",
                                 "coefficients. Ignored with the other links.")),
    defineParameter("powerLawShape", "numeric", default = 0.5,
                    desc = paste("The curvature exponent `shape` of `spreadLink = 'powerLaw'`: p = p_c - (p_c - lowerSpreadProb) *",
                                 "exp(-sign(x) * abs(x / `powerLawGamma`)^`shape`) (`fireSenseUtils::powerLawLink()`). 0.5 is the default (the",
                                 "decided configuration, trial lp05); 1 is the original exponential approach to p_c. A `shape` above 1 gives a lower p for a moderate x and a p",
                                 "closer to p_c for a large x, so extreme pixels and years can burn large without the medium ones",
                                 "burning too much. Fixed, not fitted. At 1 (`fireSenseUtils::spreadPowerLawShape`) it is left out of the cache keys; the ledger row",
                                 "gets `fireSenseUtils::spreadFitPowerLawShapeTxt` with a `powerLaw` fit. Ignored with the other links.")),
    defineParameter("lowerAsymptote", "numeric", default = fireSenseUtils::spreadProbFloor,
                    desc = paste("The lower asymptote L of `spreadLink = 'powerLawSmooth'` or 'richards', from",
                                 "`fireSenseUtils::spreadLowerAsymptoteMin` (0.001) to `fireSenseUtils::spreadProbFloor` (0.13, the",
                                 "default), checked by `fireSenseUtils::checkLinkParams()`. Never 0: a fire under its `minSize` keeps",
                                 "trying to spread until it has reached it, which with a probability near 0 takes an unbounded number of",
                                 "generations. Fixed, not fitted. Ignored with the other links.",
                                 "The spread-probability gates use it as their lower bound with these links.")),
    defineParameter("richardsNu", "numeric", default = 0.5,
                    desc = paste("The shape `nu` of `spreadLink = 'richards'`, 0 or more: p = L + (p_c - L) / (1 + nu * exp(-x / ",
                                 "`fireSenseUtils::spreadPowerLawGamma`))^(1 / nu); 0 is the Gompertz curve, 1 the logistic. Fixed, not",
                                 "fitted. Ignored with the other links.")),
    defineParameter("powerLawPcMargin", "numeric", default = 0.005,
                    desc = paste("With `spreadLink = 'powerLaw'` or 'powerLawSmooth', the upper bound of p_c is the calibrated p_c50 plus this",
                                 "(`fireSenseUtils::powerLawPcBounds()`). Written to the ledger row.")),
    defineParameter("powerLawPcAtP50", "logical", default = FALSE,
                    desc = paste("With `spreadLink = 'powerLaw'` or 'powerLawSmooth', fix p_c (`maxAsymptote`) at the calibrated p_c50",
                                 "instead of fitting it below p_c50: it is left out of `lower`/`upper` and the objective puts p_c50 in its",
                                 "place (`fireSenseUtils::.objfunSpreadFit(pcAtP50 = TRUE)`), as with `spreadClimate = 'activation'`; the",
                                 "ledger row carries p_c50 as `maxAsymptote`. With `powerLawShape = 1` every pixel's distance to p_c50 then",
                                 "scales with exp(-x / gamma). Stops with `spreadClimate = 'ceiling'` or another link.")),
    defineParameter("powerLawFires", "integer", default = 400L,
                    desc = paste("Fires per spread probability in the calibration (`fireSenseUtils::calibratePowerLaw()`).",
                                 "400 took 5-10 minutes on 16 cores.")),
    defineParameter("powerLawPGrid", "numeric", default = fireSenseUtils::spreadPowerLawPGrid,
                    desc = paste("The spread probabilities the calibration simulates; the default brackets p_c50 of 0.22-0.32.")),
    defineParameter("mode", "character", default = "fit",
                    desc = paste("Options: debug, fit, visualize, validate, profile. Can use multiples. 'debug' runs the",
                                 "objective function with visuals instead of DEoptim; 'fit' runs DEoptim; 'visualize'",
                                 "adds the `debug` and `plot` events after the fit; 'validate' adds `crossValidate`,",
                                 "two more fits, each on half the years, predicting the other half",
                                 "(`sim$spreadFitHeldOut`). Validation never writes the ledger, but does write",
                                 "`sim$spreadFitHeldOut` to `outputPath(sim)`, since a batch run typically stops",
                                 "after `crossValidate` and the simList is discarded. See `heldOutFold` to run a",
                                 "single fold as its own job instead of both folds together. 'profile' replaces",
                                 "everything else: no fit, only `spreadFitPrepare` and `profileFromLedger`, which",
                                 "profiles this ELF's ledger fit at `profileAt` (`profileLedgerFit()`, `sim$spreadFitProfile`,",
                                 "also written to `outputPath(sim)`); `doFit` is not consulted and the ledger is not written.")),
    defineParameter("heldOutFold", "integer", default = NA,
                    desc = paste("NA (default): unchanged behaviour, governed by `mode`. `1` or `2`: run ONLY",
                                 "that cross-validation fold, as its own job. `init` then schedules",
                                 "`spreadFitPrepare` and `crossValidate` -- never `run`, so",
                                 "the full fit and the ledger write never happen, and the ledger",
                                 "(`doFit`) is not consulted. `crossValidate` fits on",
                                 "the OTHER fold's years and scores this fold's held-out years (`cvFolds()` in",
                                 "`R/fitSpread.R`), and writes",
                                 "`spreadFitHeldOut_<.runName>_fold<heldOutFold>.rds` instead of",
                                 "`spreadFitHeldOut_<.runName>.rds`. A run script stops after `crossValidate`:",
                                 "`events = list(.stopAfter = list(fireSense_spreadFit = \"crossValidate\"))`.",
                                 "Any other value is an error.")),
    defineParameter("profileReps", "integer", default = 10L,
                    desc = paste("After the fit, each covariate coefficient in turn is set to 0 and to 5 values",
                                 "across the final population, the others held at the best member, and each point",
                                 "is evaluated this many times (`fireSenseUtils::profileCoefficients()`). About",
                                 "`6 * nCoefficients * profileReps` evaluations, on the fit's workers. It decides",
                                 "which coefficients are identified in isolation (`sim$spreadFitIdentifiability`).",
                                 "0 skips it.")),
    defineParameter("profileAt", "numeric", default = NA,
                    desc = paste("Mode 'profile': the values each coefficient of `profileCoefs` is set to in turn, the",
                                 "others held at the ledger fit's best set, e.g. `c(-20, -10, -5, -2, -1, 0, 1, 2, 5, 10, 20)`.",
                                 "They may lie outside the fit's bounds. Each is evaluated `profileReps` times.")),
    defineParameter("profileCoefs", "character", default = NA,
                    desc = paste("Mode 'profile': the covariate coefficients to profile. `NA`: all of them;",
                                 "\"fuel\": the fuel biomass coefficients.")),
    defineParameter("mutuallyExclusiveCols", "list", list("youngAge" = c("class", "nonForest")), NA, NA,
                    desc = "a named list of mutually exclusive covariates - see `fireSenseUtils::makeMutuallyExclusive`"),
    defineParameter("nCoresNeeded", "integer", default = NULL,
                    desc = paste("How many workers to request for the DEoptim cluster. This IS the population",
                                 "size: `clusters::clusterSetup()` sets NP to the workers it builds. A `cores`",
                                 "that is a number above 1, or a host named more than once, is that many workers, and so NP; this is not used then (`clusters::requestedWorkers()`). `NULL`",
                                 "takes `fireSenseUtils::deoptimPopulationSize()` of the number of parameters: 30 for 4-7,",
                                 "40 for 8-12, 50 for 13-15 (40 was a good middle in tests of 10 per parameter against",
                                 "other sizes, with little gain above it; current ledgers have 10-12 parameters).",
                                 "A generation costs the slowest of NP evaluations and that barely",
                                 "falls as NP falls, so a smaller NP buys throughput by allowing more fits at",
                                 "once rather than by shortening generations (measured 2026-09-16).")),
    defineParameter("simulateMembers", "integer", default = 10L,
                    desc = paste("After the fit, this many best members simulate the observed fires,",
                                 "for `sim$spreadFitSizes` and `sim$spreadFitLinkSaturation`; also the",
                                 "members each `crossValidate` fold predicts with. 0 skips it after the fit.")),
    defineParameter("sizeLik", "character", default = "t",
                    desc = paste("Likelihood of fire size in the objective, 'kde' or 't' (or 'kernel', the kernel log score on the",
                                 "log scale, `fireSenseUtils::kernelLogScore()`), passed to",
                                 "`fireSenseUtils::runDEoptim()`. 't' with `weighted = FALSE` predicted held-out",
                                 "years best in the 2026-09-21 cross-validation.")),
    defineParameter("escapeSizeHa", "numeric", default = fireSenseUtils::fireSenseEscapeSizeHa,
                    desc = paste("Size (ha) a fire must reach to count as escaped. The spread model is fitted to",
                                 "escaped fires only, and each simulated fire first grows to this size with its",
                                 "own spread probabilities (its burning cells stay active until it gets there),",
                                 "then spreads normally. `NULL` or `NA` gives the old fit (any fire over 1",
                                 "pixel). Passed to `fireSenseUtils::runDEoptim()`. Written to the ledger row with",
                                 "`fireCauses` (`fireSenseUtils::escapeDefinition()`); it must equal the same parameter of the",
                                 "other fireSense modules (`SpaDES.core::paramCheckOtherMods()`, an error if it does not).")),
    defineParameter("fireCauses", "character", default = fireSenseUtils::fireSenseFireCauses,
                    desc = paste("Cause groups of the fires the fit's escape definition counts",
                                 "(`fireSenseUtils::escapeDefinition()`). Written to the ledger row; it must equal the same",
                                 "parameter of the other fireSense modules (`SpaDES.core::paramCheckOtherMods()`, an error",
                                 "if it does not).")),
    defineParameter("sizeLikDf", "numeric", default = 5,
                    desc = "Degrees of freedom of the 't' size likelihood."),
    defineParameter("weighted", "logical|character", default = FALSE,
                    desc = paste("Weight of each fire in the size likelihood: FALSE (none), TRUE (log size) or",
                                 "'sqrt'. Passed to `fireSenseUtils::runDEoptim()`.")),
    defineParameter("adWeight", "character|numeric", default = "auto",
                    desc = paste("Weight of the Anderson-Darling term against the size likelihood; 'auto' is",
                                 "`fireSenseUtils::adWeightAuto()`.")),
    defineParameter("yearAreaWeight", "numeric|character", default = "auto",
                    desc = paste("Weight of the annual-area term in the objective: each fit year's observed area",
                                 "burned is scored against that year's simulated totals (one per replicate) with",
                                 "the size likelihood. 0 leaves it out; 'auto' (default) is (number of fitted",
                                 "fires) / (number of fit years), so the year view and the per-fire view weigh",
                                 "the same. Passed to `fireSenseUtils::runDEoptim()`.")),
    defineParameter("areaDistWeight", "numeric|character", default = "auto",
                    desc = paste("Weight of the area-weighted size-distribution term: simulated and observed fires",
                                 "compared by the share of area burned that fires up to each size make up",
                                 "(`fireSenseUtils::areaWeightedCvM()`). 0 leaves it out; 'auto' (default) uses",
                                 "the Anderson-Darling term's weight (`fireSenseUtils::adWeightAuto()`).")),
    defineParameter("penaliseRunaways", "logical", default = FALSE,
                    desc = paste("A simulated fire that burns an open edge pixel of its year's buffers (one next to",
                                 "flammable land outside every buffer, `fireSenseUtils::bufferOpen()`) is cut: it has no",
                                 "density at the observed size in the size likelihood, and the other terms score the size",
                                 "it reached. TRUE also stops such a fire at the first open pixel of its own buffer, which",
                                 "saves time. Passed to `fireSenseUtils::runDEoptim()`.")),
    defineParameter("wholeLandscapeSpread", "logical", default = TRUE,
                    desc = paste("TRUE spreads every fire of the fit on all pixels of the covariate tables, with no buffer",
                                 "edge, so no fire is cut and every fire is scored at the size it burns. For tables of the",
                                 "whole ELF (`fireSense_dataPrepFit`, parameter `wholeLandscapeSpreadCovariates`); the spread",
                                 "probability is computed only on the cells a fire reaches, so an evaluation costs about what",
                                 "a buffered one does. Needs `spreadLink` \"powerLaw\", \"powerLawSmooth\" or \"richards\" and `penaliseRunaways = FALSE`.",
                                 "Passed to `fireSenseUtils::runDEoptim()` and `.objfunSpreadFit()` as `wholeLandscape`.",
                                 "Default TRUE (the decided configuration, trial lp05); set `wholeLandscapeSpreadCovariates` of `fireSense_dataPrepFit`",
                                 "to match. FALSE is the buffered fit, with the cache key it had.")),
    defineParameter("runawayBufferMultiple", "numeric", default = NA_real_,
                    desc = paste("Retired: a cut fire is scored at the size it reached. It set the size a runaway counted",
                                 "as in the Anderson-Darling, annual-area and area-distribution terms.",
                                 "fireSenseUtils ignores it, with a warning unless NA.")),
    defineParameter("runawayEdgeFrac", "numeric", default = fireSenseUtils::fireSenseRunawayEdgeFrac,
                    desc = paste("Retired: fireSenseUtils (>= 0.2.3.9123) ignores it. A fire was a runaway when it",
                                 "burned at least `max(runawayEdgeMin, ceiling(runawayEdgeFrac * n))` of the `n` edge",
                                 "pixels of its own buffer; it is now cut at the first open edge pixel.",
                                 "Not part of the DEoptim cache key.")),
    defineParameter("runawayEdgeMin", "integer", default = fireSenseUtils::fireSenseRunawayEdgeMin,
                    desc = "Retired: fireSenseUtils (>= 0.2.3.9123) ignores it; see `runawayEdgeFrac`."),
    defineParameter("jumpTries", "numeric", default = 20,
                    desc = paste("With `escapeSizeHa`: how many attempts a simulated fire that is still below the",
                                 "escape size, with no burnable neighbour left, may make to jump to burnable land",
                                 "nearby (`SpaDES.tools::spreadCpp()`). Default 20; 0 is off.")),
    defineParameter("jumpMeanDist", "numeric", default = 3,
                    desc = paste("Mean jump distance (pixels) for `jumpTries`; distances are exponential,",
                                 "truncated to 1.5-20 pixels. No effect while `jumpTries` is 0.")),
    defineParameter("objFunCoresInternal", "integer", default = 1L,
                    desc = paste("Integer defining the number of cores to pass to `mcmapply(mc.cores = ...)`",
                                 "This will fork this many to do the years loop internally.",
                                 "This would be in addition to `cores` and is effecively a multiplier.",
                                 "The computer needs to have `cores * objFunCoresInternal` threads or it will stall.",
                                 "Not part of this module's cache keys: it sets how many forks the objective uses, not its result."),
                    cacheKey = FALSE),
    defineParameter("objfunFireReps", "integer", default = 50L,
                    desc = paste("integer defining the number of replicates the objective function",
                                 "will attempt each fire.")),
    defineParameter(".runName", "character", NA_character_, NA, NA,
                    desc = paste("A short name for this fit, e.g. \"4.3_NRV_370_1\". It labels the DEoptim run, its",
                                 "progress file and cache entries.")),
    defineParameter(".rep", "integer", 1L, NA, NA,
                    desc = paste("An optional integer indicating which replicate run this represents. ",
                                 "This is used to identify unique runs of `runDEoptim`, from a Cache perspective. ",
                                 "For example, if this module is run twice with all the same data, ",
                                 "Cache will think that the second run ",
                                 "should recover the cache result, unless this `.rep` is modified. A SpaDES-aware parameter: ",
                                 "`SpaDES.project::setupProject()` sets `.globals$.rep` from the experiment's `.rep`.")),
    defineParameter(".c", "numeric", 0, NA, NA,
                    desc = paste("the `c` argument passed to DEoptim.control. `iterStep` is hard-coded to 1, so",
                                 "DEoptim's adaptation restarts every generation, and `c` has no effect either way.")),
    defineParameter("DEoptimControl", "list", list(p = 0.1), NA, NA,
                    desc = paste("Further `DEoptim.control()` settings, e.g. `list(CR = 0.7, F = 0.6)`,",
                                 "passed through `fireSenseUtils::runDEoptim()` to DEoptim. Names must be",
                                 "`DEoptim.control()` arguments. `strategy`, `trace`, `initialpop` and `.c`",
                                 "have their own parameters; `NP` is the number of workers the cluster gets.",
                                 "The default `p = 0.1` is for `strategy = 6`.")),
    defineParameter("rescaleAll", "logical", TRUE, NA, NA,
                    desc = "rescale covariates for `DEOptim`"),
    defineParameter("spreadFitGoogleDriveFolder", "character", fireSenseUtils::spreadFitLedgerFolder(),
                    NA, NA, "Google Drive folder url holding the shared fit ledger (`spreadFitFilename`)."),
    defineParameter("spreadFitFilename", "character", "latest",
                    NA, NA, paste("File name of the shared fit ledger: an `sf` object with one row of fitted parameters",
                                  "per polygon. A name (e.g. an experiment's, starting `fireSenseParams_`) is read and",
                                  "written as it is. `\"latest\"` (the default) reads each polygon's newest fit this run can",
                                  "use from any ledger file (`fireSenseUtils::latestSpreadFits()`), and a fit writes to the file",
                                  "named for its fire years, `fireSenseUtils::spreadFitFilenameFor()`, e.g.",
                                  "`fireSenseParams_1986-2024_linearFuel_esc50_20260925.rds`. The same parameter of",
                                  "`fireSense_dataPrepFit`, `fireSense_ELFs` and `fireSense_dataPrepPredict`.")),
    defineParameter("sppEquivCol", "character", "LandR", NA, NA,
                    paste("Column of each ledger row's `sppEquiv` naming the species; used to rebuild the per-ELF",
                          "lists after the fit writes its row. The same parameter of `fireSense_dataPrepFit`.")),
    defineParameter("fuelClassCol", "character", fireSenseUtils::fireSenseFuelClassCol, NA, NA,
                    paste("Column of each ledger row's `sppEquiv` naming the fuel classes; used as `sppEquivCol` is.",
                          "The same parameter of `fireSense_dataPrepFit`.")),
    defineParameter("strategy", "integer", default = 6L,
                    desc = paste("Passed to `DEoptim.control`. 6 (DE/current-to-p-best/1) with `p = 0.1` did best",
                                 "in a settings study (see NEWS).")),
    defineParameter("refitExisting", "logical", NA, NA, NA,
                    paste("DEPRECATED, use `doFit`. TRUE is `doFit = TRUE`; NA (unset) and FALSE do nothing.",
                          "Overrides `doFit = FALSE` (the default), not `doFit = NA` or TRUE.")),
    defineParameter("stopIfNoPreRunFit", "logical", default = NA,
                    desc = paste("DEPRECATED, use `doFit`. TRUE is `doFit = FALSE`; FALSE (allow a fit) is `doFit = NA`.",
                                 "Overrides `doFit = FALSE` (the default), not `doFit = NA` or TRUE. Ignored when",
                                 "`refitExisting` is TRUE.")),
    
    defineParameter("trace", "numeric", default = 1L,
                    desc = paste("non-negative integer. If > 0, tracing information on",
                                 "the progress of the optimization are printed every",
                                 "`trace` iteration. Default is 1, i.e. every iteration. ",
                                 "Setting to 0 turns off tracing.")),
    defineParameter("upper", "numeric", default = NA,
                    desc = paste("see `?DEoptim`. Upper limits for the logistic function",
                                 "parameters (maxAsymptote, then upperTail1 if `link` is 'logistic3pUpper')",
                                 "and the statistical model parameters (named in the order they",
                                 "appear in the formula). Do not include `hillSlope1` or `inflectionPoint1`:",
                                 "they are fixed at 1, not fitted (see `estimateSpreadParams()`); supplying",
                                 "either is an error.")),
    defineParameter("useCache_DE", "logical", default = TRUE,
                    desc = "should `DEoptim` use `Cache`? to do multiple independent runs, use FALSE"),
    defineParameter("verbose", "numeric", default = 1,
                    desc = paste0("optional. With increasing number, more verbosity. Level 1 is ",
                                  "normal reproducible (e.g., Cache), level 2 includes objective function ",
                                  "e.g., print median of spreadProb during calculations")),
    defineParameter("visualizeDEoptim", "Path", default = asPath(figurePath(sim)),
                    desc = paste("Directory where `runDEoptim` saves parameter plots every `.plotInterval` generations.",
                                 "Reset to `figurePath(sim)` unless its last folder is the module name.")),
    defineParameter("covFixedRange", "list", default = fireSenseUtils::climateCovRanges,
                    desc = paste("Named list of `c(min, max)`: the FIXED range every climate covariate is rescaled with, not",
                                 "the range of this polygon's data. Default `fireSenseUtils::climateCovRanges`, the one table of",
                                 "climate ranges, which documents each variable's units and says its values are provisional.",
                                 "`CMDsm = c(0, 100)` makes the covariate CMDsm / 100 in every polygon. With the data's range,",
                                 "1 meant a CMDsm of 104 in one polygon and 297 in another, so the coefficient could not be",
                                 "compared across polygons, and a polygon that never gets dry stretched its small range over",
                                 "[0, 1]. A climate covariate with no entry stops the fit; there is no fallback to the data's",
                                 "range. `youngAge`, the `nfLCC_*` groups and the `treedWetland` indicator are always `c(0, 1)`",
                                 "(`fireSenseUtils::spreadIndicatorRanges()`). `fireSense_spreadPredict` rescales with the",
                                 "stored `covMinMax_spread`, so it follows.")),
    defineParameter("fireSpreadSDBounds", "numeric", default = NA_real_,
                    desc = paste("Bounds of `fireSpreadSD`, the sd of a per-fire random effect on spread (added to the",
                                 "linear predictor like `yearSpreadSD`; each fire draws its own eps), when `lower`/`upper` are",
                                 "not supplied. It comes just before `yearSpreadSD` in the bounds. Only a fit with",
                                 "`wholeLandscapeSpread = TRUE` can fit it (`fireSenseUtils::runDEoptim()` stops otherwise): with",
                                 "FALSE it is left out of the bounds, with a message, and the fit is what it was. `NA` (default: no per-fire",
                                 "effect, the decided configuration, trial lp05) turns it off; `c(0, 10)` was the default before.")),
    defineParameter("yearSpreadSDBounds", "numeric", default = c(0, 10),
                    desc = paste("Bounds of `yearSpreadSD`, the sd of a per-year random effect on spread",
                                 "(`fireSenseUtils::.objfunSpreadFit()`), when `lower`/`upper` are not supplied. It is",
                                 "added to the linear predictor with `spreadLink = 'powerLaw'` (one unit there scales a",
                                 "year's mean fire size by about e) and to the logit of spread probability with the other",
                                 "links. A seasonal departure: each year draws one eps, so all of a year's fires burn",
                                 "hotter or cooler together, which widens the simulated fire-size distribution. The upper",
                                 "bound is wide so it never binds: power-law fits reached the former bounds of 1 and then 5 (6.6.1, 6.1.3, 6.2.3). `NA`",
                                 "turns it off.")),
    defineParameter("upperTailBounds", "numeric", default = c(-1, 1),
                    desc = "Bounds of `upperTail1` when `link` is 'logistic3pUpper' and `lower`/`upper` are not supplied."),
    defineParameter("upperAndLowerVal", "numeric", default = 50,
                    desc = paste("Bound given to each covariate coefficient (`upper` = this, `lower` = minus this) when `upper` or",
                                 "`lower` is not supplied. Bounds should be wide enough that they do not influence the fitted",
                                 "value; with `coefSigns = 'constrained'` the sign of drought-index, `youngAge` and fuel biomass terms is",
                                 "restricted (see `estimateSpreadParams()`). A held-out experiment (7 ELFs x 2 folds) found estimates up to",
                                 "25.7 and youngAge medians down to -23.0 with the previous default of 9.")),
    defineParameter("coefSigns", "character", default = "free",
                    desc = paste("Sign rules of the default `lower`/`upper` bounds (`estimateSpreadParams()`). 'free' (default): every",
                                 "covariate coefficient (drought and other climate, fuel biomass, `youngAge`, non-forest,",
                                 "interactions) may be positive or negative, within the same magnitudes (+-`upperAndLowerVal`, fuel",
                                 "+-`upperAndLowerValFuel`), and the data decide the sign. 'constrained': the rules before this",
                                 "parameter: drought-index terms (`CMD`, `MDC`) and fuel biomass >= 0, `youngAge` <= 0. Part of the",
                                 "bounds, so part of the fit's cache key.")),
    defineParameter("upperAndLowerValFuel", "numeric", default = 100,
                    desc = paste("As `upperAndLowerVal`, for the fuel biomass covariates. They are biomass / 1e4, so their",
                                 "coefficients are larger than those of covariates rescaled to [0, 1]. The same held-out",
                                 "experiment found fuel estimates up to 54.5 (29 of 82 above 25) with the previous default of 60."))
  ),
  inputObjects = rbind(
    expectsInput(".ELFind", "character",
                 desc = paste("Identifier of the polygon being fit, e.g. '6.1.1'. This becomes the",
                              "`polygonID` of the row this module writes to the shared cloud fit",
                              "ledger (`spreadFitFilename` in `spreadFitGoogleDriveFolder`), which",
                              "`fireSense_dataPrepFit` matches against the polygon ids carried by",
                              "`rasterToMatchELF`. It must therefore be the polygon's identity, not",
                              "a run label: `.runName` encodes the whole scenario (climate period,",
                              "GCM, SSP, rep) in some projects, and keying the ledger on it writes",
                              "rows no other run can find and trips dataPrepFit's id match.",
                              "Defaults to the `.runName` parameter.")),
    expectsInput("fireBufferedListDT", "list",
                 desc = "list of data.tables with fire id, pixelID, and buffer status"),
    expectsInput("fireSense_ignitionCovariates", "data.frame", sourceURL = NA,
                 desc = paste("Optional: the ignition fit's covariate table (`year`, climate columns, optional `coreFraction`). Read only when",
                              "`annualAreaYearWeights = 'climate'` or `crpsWeights$climateSlope` is on and `annualClimateCovariate` is not a",
                              "spread covariate: its yearly mean (`fireSenseUtils::yearClimateMeans()`) is then the year climate, as in the",
                              "ignition fit's year-climate term.")),
    expectsInput("fireSense_annualSpreadFitCovariates", "data.table",
                 desc = "table of climate and/or veg covariates, burn status, polyID, and pixelID"),
    expectsInput("climateCurvePars", "list",
                 desc = paste("Optional. With `fireSense_dataPrepFit`'s `spreadClimateCurve`, `k` and `s` of each climate variable's curve",
                              "term (`<var>_curve`) in the annual covariates (`fireSenseUtils::climateCurvePars()`); stored in the",
                              "ledger row (`fireSenseUtils::spreadFitClimateCurveParsTxt`) so `fireSense_spreadPredict` builds the term alike.",
                              "`NULL` for a fit without curve terms.")),
    expectsInput("fireSense_nonAnnualSpreadFitCovariates", "data.table",
                 desc = "table of veg covariates, burn status, polyID, and pixelID"),
    expectsInput("spreadFitAdditionalColNames", "character",
                 desc = paste0("Names of the list-columns of the ledger row. Reset to ",
                               "`fireSenseUtils::spreadFitAdditionalColNamesTxt` if different.")),
    expectsInput("fireSense_spreadFormula", "character",
                 desc = paste0("a formula that contains the annual and non-annual covariates ",
                               "e.g. `~ 0 + MDC + class2 + class3 + youngAge`.")),
    expectsInput("parsKnown", "numeric",
                 desc = paste0("Optional vector of known parameters, e.g., from a previous `DEoptim` run. ",
                               "If this is supplied, then 'mode' will be automatically converted to 'debug'")),
    expectsInput("rasterToMatch", "SpatRaster",
                 desc = "template raster for study area"),
    expectsInput("flammableRTM", "SpatRaster",
                 desc = paste("Flammable (1) land of `rasterToMatch` in the latest vegetation year, from `fireSense_dataPrepFit`.",
                              "The `\"powerLaw\"` link is calibrated on it. Not used with the other links.")),
    expectsInput("spreadFirePoints", "sf",
                 desc = paste("list of `sf` points, one element per year, of fire ignition locations, with each fire's",
                              "area on burnable pixels (column `fireSenseUtils::burnableHaTxt`), its target size.")),
    expectsInput("studyAreaWithSpreadParams", "sf",
                 desc = paste("Rows of the shared fit ledger, set by `fireSense_dataPrepFit`; `init` checks them for a",
                              "fit of this polygon. Declared as an input so the event's cache key includes it,",
                              "otherwise a cache hit restores an older copy over the current rows.")),
    expectsInput("studyArea", "sf",
                 desc = "Polygon being fit; its geometry and crs go in the ledger row. Defaults to NWT.",
                 sourceURL = "https://drive.google.com/open?id=1LUxoY2-pgkCmmNH5goagBp3IMpj6YrdU")
  ),
  outputObjects = rbind(
    createsOutput("covMinMax_spread", "data.table",
                  desc = "`data.table` of covariates min and max"),
    createsOutput("climateRef_spread", "list",
                  desc = paste("With `spreadLink = 'climateOutside'`, the reference value of each climate covariate of the",
                               "formula, on the rescaled (and, with an intercept, centred) scale: its mean over the fit's",
                               "pixel-years (`fireSenseUtils::spreadClimateRef()`), the climate at which the spread probability",
                               "is the fuel ceiling's p0. Given to the fit, the validation and the ledger row.",
                               "With `spreadClimate = 'ceiling'` it is the reference of the shift that moves p_c.",
                               "`NULL` with `spreadLink = 'ceiling'` and `spreadClimate = 'predictor'`.")),
    createsOutput("powerLawCalibration", "list",
                  desc = paste("With `spreadLink = 'powerLaw'`, the result of `fireSenseUtils::calibratePowerLaw()` on",
                               "`flammableRTM`: `p50`, `gamma`, `R2` and the per-p `table`. `p50` bounds p_c, `gamma` is the",
                               "link's unless `powerLawGamma` is a number; `p50`, `R2` and the margin go to the ledger row",
                               "(`fireSenseUtils::spreadFitPowerLawPc50Txt`, `spreadFitPowerLawR2Txt`, `spreadFitPowerLawPcMarginTxt`).")),
    createsOutput("covCentre_spread", "list",
                  desc = paste("Named list, the mean of each rescaled covariate over the fitting data",
                               "(`fireSenseUtils::spreadCovCentre()`), subtracted from it in the fit; `NULL` unless the",
                               "formula has an intercept. Stored in the ledger row as",
                               "`fireSenseUtils::spreadFitCovCentreTxt`, so `fireSense_spreadPredict` centres alike. The fuel covariates' median",
                               "non-zero values and sds, on the same scale, are `covMedianNonZero_spread` and `covSD_spread`.")),
    createsOutput("covMedianNonZero_spread", "list",
                  desc = paste("Named list, one value per fuel covariate of the formula (`dom_agb_*`, `sec_agb_*`, `treedWetland_agb`):",
                               "the median of its non-zero values over the fitting data, on the scale of `covCentre_spread` (rescaled,",
                               "before centring; `fireSenseUtils::spreadCovStats()`). `NULL` without a fuel covariate. Stored in",
                               "the ledger row as `fireSenseUtils::spreadFitCovMedianNonZeroTxt`, so the change in spread probability a fuel",
                               "makes (`fireSenseUtils::spreadFuelEffect()`) can be found from the row alone.")),
    createsOutput("covSD_spread", "list",
                  desc = paste("Named list, the standard deviation of each fuel covariate over all of the fitting data, on the same scale",
                               "as `covMedianNonZero_spread`; `NULL` without a fuel covariate. Stored in the ledger row as",
                               "`fireSenseUtils::spreadFitCovSDTxt`.")),
    createsOutput("DE", "data.table",
                  desc = "list of `DEoptim` objects, one per generation, ordered by best objective value"),
    createsOutput("studyAreaWithSpreadParams", "sf",
                  desc = paste("Rows of the shared fit ledger that intersect `studyArea`, including the row this",
                               "fit writes: `studyArea` geometry, `polygonID`, and list-columns named by",
                               "`spreadFitAdditionalColNames` (the 5 best parameter sets are in `params`).")),
    createsOutput("missingLCCgroupList", "list",
                  desc = paste("Per ledger row of `studyAreaWithSpreadParams` (named by `polygonID`), its `missingLCCgroup`.",
                               "Rebuilt by the `run` event after it writes this fit's row, with",
                               "`fireSenseUtils::spreadFitLedgerInputLists()`, so prediction in the same run finds this ELF.",
                               "`fireSense_dataPrepFit` sets it, and the next four, from the ledger before the fit.")),
    createsOutput("nonForestedLCCGroupsList", "list",
                  desc = "As `missingLCCgroupList`, each row's `nonForestedLCCGroups`."),
    createsOutput("sppColorVects", "list",
                  desc = "As `missingLCCgroupList`, each row's species colours."),
    createsOutput("sppEquivs", "list",
                  desc = "As `missingLCCgroupList`, each row's `sppEquiv`, harmonized (`LandR::sppHarmonize()`)."),
    createsOutput("sppNameVectors", "list",
                  desc = "As `missingLCCgroupList`, each row's species names."),
    createsOutput("fsSpreadFit_hists", "ggplot",
                  desc = "histograms of each parameter used in `DEoptim` fitting."),
    createsOutput("lociList", "list",
                  desc = paste("per-year `data.table`s of fire start cells and sizes (area on burnable pixels), of the fires",
                               "in `fireBufferedListDT`, from `fireSenseUtils::makeLociList()`")),
    createsOutput("spreadFitConvergence", "data.table",
                  desc = "The objective across the fit's generations (`fireSenseUtils::fitConvergence()`)."),
    createsOutput("spreadFitRescore", "data.table",
                  desc = paste("The final population, one row per member, with the mean and sd of its replicated",
                               "re-scores (`reMean`, `reSD`). The ledger's parameter sets are the best of these.")),
    createsOutput("spreadFitIdentifiability", "data.table",
                  desc = paste("One row per covariate coefficient: how tightly the population pins it",
                               "(`fireSenseUtils::coefIdentifiability()`) and, with `profileReps > 0`, whether",
                               "dropping it worsens the fit; `identified` = identified in isolation",
                               "(`fireSenseUtils::identifiedInIsolation()`).")),
    createsOutput("spreadFitProfile", "data.table",
                  desc = paste("The one-at-a-time profile around the best member (`fireSenseUtils::profileCoefficients()`):",
                               "after a fit, or in mode 'profile' of the ledger fit at `profileAt` (`profileLedgerFit()`).")),
    createsOutput("spreadFitSizes", "data.table",
                  desc = paste("Observed against simulated fire sizes of the fitted years",
                               "(`fireSenseUtils::scoreFireSizes()`): bias, error, quantiles.")),
    createsOutput("spreadFitLinkSaturation", "data.table",
                  desc = paste("Per member, the share of pixel-years at the spread-probability ceiling and the",
                               "quantiles of spread probability (`fireSenseUtils::linkSaturation()`).")),
    createsOutput("spreadFitHeldOut", "list",
                  desc = paste("mode 'validate', or `heldOutFold` in `1:2`: `sims`, the held-out years simulated",
                               "from the fit to the other years (column `fold`), and `score`, from",
                               "`fireSenseUtils::scoreFireSizes()`. With `heldOutFold`, `sims` holds only that",
                               "fold, and the list also has `fit` (the fold's fitted parameters as a one-row ledger",
                               "`sf` object, the same columns the `run` event writes, with all `simulateMembers`",
                               "members in `params`), `heldOutFold`, `fitYears`, `heldOutYears`, `formula` (`fireSense_spreadFormula`) and `link`, so",
                               "`fireSense_spreadPredict` can predict with the fold's fit. Also written to",
                               "`file.path(outputPath(sim), currentModule(sim), \"spreadFitHeldOut_<.runName>.rds\")`",
                               "(mode 'validate') or `\"...spreadFitHeldOut_<.runName>_fold<heldOutFold>.rds\"`",
                               "(`heldOutFold`)."))
  )
))

#' Event dispatcher for fireSense_spreadFit
#'
#' `init` schedules `spreadFitPrepare`, and, unless the ledger already holds a fit for this polygon
#' (or `doFit` is TRUE), `run` (or `debug` when `mode` has "debug").
#' When `heldOutFold` is 1 or 2, `init` instead schedules only `spreadFitPrepare`,
#' `crossValidate` (that one fold): never `run`, so the full fit and the
#' ledger write never happen.
#'
#' @param sim a `simList`.
#' @param eventTime numeric; current simulation time.
#' @param eventType character; one of `init`, `spreadFitPrepare`, `run`,
#'   `debug`, `plot`, `postFitDiagnostics` (after every fit), `crossValidate` (mode "validate"),
#'   `profileFromLedger` (mode "profile").
#' @param debug not used.
#' @return the `simList`, invisibly.
doEvent.fireSense_spreadFit = function(sim, eventTime, eventType, debug = FALSE) {
  moduleName <- current(sim)$moduleName
  switch(
    eventType,
    init = {
      if (!is.null(Par$debugMode)) if (Par$debugMode)
        params(sim)[[moduleName]][["mode"]] <- unique(c(P(sim)$mode, "debug"))

      # If user supplies known DEOptim outputs as simple coefficients using parsKnown...
      if (!is.null(sim$parsKnown)) {
        params(sim)[[moduleName]][["mode"]] <- unique(c(P(sim)$mode, "debug"))
      }

      if (!isTRUE(is.na(Par$heldOutFold))) {
        if (!(length(Par$heldOutFold) == 1L && !is.na(Par$heldOutFold) && Par$heldOutFold %in% 1:2))
          stop("fireSense_spreadFit: parameter 'heldOutFold' must be NA, 1L or 2L; got: ",
               paste(format(Par$heldOutFold), collapse = ", "))
        # A held-out-fold job runs ONE cross-validation fold as its own job: `crossValidate`
        # fits on the OTHER fold's years and scores this fold's held-out years
        # (R/fitSpread.R crossValidateSpreadOneFold()). It never runs the full fit or writes
        # the ledger, so it does not consult the ledger (hasPreRunFitForThisPolygon()) or
        # `doFit`: those decide whether to run the full fit, which this job never does.
        sim <- scheduleEvent(sim, P(sim)$.runInitialTime, moduleName, "spreadFitPrepare")
        sim <- scheduleEvent(sim, P(sim)$.runInitialTime, moduleName, "crossValidate")
        return(invisible(sim))
      }

      if (isTRUE(P(sim)$skipUnusedFitPrep)) {
        ## the modules must agree: dataPrepFit leaves out the same data when it too skips
        for (nm in c("skipUnusedFitPrep", "doFit"))
          SpaDES.core::paramCheckOtherMods(sim, nm, ifSetButDifferent = "error")
      }
      if (!isTRUE(P(sim)$skipUnusedFitPrep) || jobNeedsFitData(sim))
        sim <- scheduleEvent(sim, P(sim)$.runInitialTime, moduleName, "spreadFitPrepare")
      ## mode "profile": profile the ledger's fit of this ELF, nothing else (no fit, no ledger write; see profileLedgerFit())
      if ("profile" %in% P(sim)$mode) {
        sim <- scheduleEvent(sim, P(sim)$.runInitialTime, moduleName, "profileFromLedger")
        return(invisible(sim))
      }

      # Fit unless the ledger already holds parameters for THIS polygon. The object
      # may exist and be a data.frame while holding only neighbours' rows, or none.
      # `doFit` overrides that: TRUE refits (the stored row is stale when the inputs have changed),
      # FALSE stops when there is no row.
      if (mustFitThisPolygon(sim, message = TRUE)) {
        if ("debug" %in% P(sim)$mode) {
          sim <- scheduleEvent(sim, P(sim)$.runInitialTime, moduleName, "debug")
        } else {
          sim <- scheduleEvent(sim, P(sim)$.runInitialTime, moduleName, "run")
          sim <- scheduleEvent(sim, P(sim)$.runInitialTime, moduleName, "postFitDiagnostics")
          if ("visualize" %in% P(sim)$mode) {
            sim <- scheduleEvent(sim, P(sim)$.runInitialTime, moduleName, "debug")
            sim <- scheduleEvent(sim, P(sim)$.runInitialTime, moduleName, "plot")
          }
        }
      }
      if ("validate" %in% P(sim)$mode)
        sim <- scheduleEvent(sim, P(sim)$.runInitialTime, moduleName, "crossValidate")
    },
    spreadFitPrepare = {
      sim <- spreadFitPrep(sim) # makes the covariates into the x1000 integers
    },
    debug = {
      ## This below is to test the code without running DEOptim
      runSpreadWithoutDEoptim(
        lower = P(sim)$lower, upper = P(sim)$upper,
        fireSense_spreadFormula = sim$fireSense_spreadFormula,
        flammableRTM = sim$rasterToMatch,
        mutuallyExclusive =  P(sim)$mutuallyExclusiveCols,
        doObjFunAssertions = P(sim)$doObjFunAssertions,
        annualDTx1000 = mod$covsX1000$annualDTx1000,
        nonAnnualDTx1000 = mod$covsX1000$nonAnnualDTx1000,
        fireBufferedListDT = mod$covsX1000$fireBufferedListDT,
        historicalFires = mod$covsX1000$historicalFires,
        covMinMax = sim$covMinMax_spread, covCentre = sim$covCentre_spread, climateRef = sim$climateRef_spread, powerLawPc50 = spreadPowerLawPc50(sim),
        formulaToFit = sim$fireSense_spreadFormula,
        objfunFireReps = P(sim)$objfunFireReps,
        tests = P(sim)$DEoptimTests,
        escapeSizeHa = escapeSizeHaOrNULL(P(sim)$escapeSizeHa),
        weighted = P(sim)$weighted, sizeLik = P(sim)$sizeLik, sizeLikDf = P(sim)$sizeLikDf,
        adWeight = P(sim)$adWeight, link = spreadLink(P(sim)), powerLawGamma = powerLawGammaOf(sim),
        powerLawShape = P(sim)$powerLawShape, lowerAsymptote = P(sim)$lowerAsymptote, richardsNu = P(sim)$richardsNu,
        jumpTries = P(sim)$jumpTries, jumpMeanDist = P(sim)$jumpMeanDist,
        yearAreaWeight = P(sim)$yearAreaWeight, areaDistWeight = P(sim)$areaDistWeight,
        crpsWeights = P(sim)$crpsWeights, annualAreaYearWeights = P(sim)$annualAreaYearWeights,
        annualClimateCovariate = P(sim)$annualClimateCovariate,
        yearClimateZ = yearClimateArgs(P(sim), mod$covsX1000$annualDTx1000, sim$fireSense_ignitionCovariates)$yearClimateZ,
        gateRefusal = P(sim)$gateRefusal,
        penaliseRunaways = P(sim)$penaliseRunaways,
        runawayEdgeFrac = P(sim)$runawayEdgeFrac, runawayEdgeMin = P(sim)$runawayEdgeMin,
        runawayBufferMultiple = runawayBufferMultipleOrNULL(P(sim)$runawayBufferMultiple),
        maxFireSpread = P(sim)$maxFireSpread, wholeLandscape = isTRUE(P(sim)$wholeLandscapeSpread))
    },
    run = {
      if (mustFitThisPolygon(sim)) {

        if (!identical(basename(Par$visualizeDEoptim), currentModule(sim))) {
          params(sim)[[currentModule(sim)]][["visualizeDEoptim"]] <- figurePath(sim)
        }
        DE <- fitSpread(sim, mod$covsX1000, runName = P(sim)$.runName)
        mod$fitDE <- DE # sim$DE is reordered below, which drops the attributes postFitDiagnostics reads
        sim$DE <- DE
        objFunVal <- vapply(sim$DE, function(D) D$member$bestvalit, FUN.VALUE = numeric(1))
        ord <- order(objFunVal, decreasing = FALSE)
        sim$DE <- sim$DE[ord]
        ## The 5 distinct members of the final population with the lowest replicated mean -- not the 5
        ## generations with the lowest best value, which are copies of one (lucky) member. Read from `DE`:
        ## reordering `sim$DE` above drops its "finalRescore" attribute.
        best <- bestParamSets(DE, names(P(sim)$lower), n = 5L)
        ## hillSlope1 and inflectionPoint1 are fixed at 1, not fitted, so they are not in
        ## names(P(sim)$lower); restore them here, by position, so the ledger row predicts the same way
        ## as one with them fitted (see addFixedParsToLedger()).
        paramsBest <- addFixedParsToLedger(best$params, fixedMaxAsymptote(sim))
        ## the activation's dud years (every pixel at the floor at the reference climate), also in the ledger row
        if (isActivation(Par))
          message("fireSense_spreadFit: ", P(sim)$.runName, ": share of dud years at the reference climate, ",
                  "pnorm(-activationIntercept / yearSpreadSD), of the ", NROW(paramsBest), " sets: ",
                  paste(format(fireSenseUtils::activationDudYearShare(paramsBest), digits = 3), collapse = ", "))
        objFunValBest <- best$objFunVal
        numIterations <- length(sim$DE)
        
        # This is normally OK, but there are cached calls that are recovering the wrong ones.
        if (!setequal(sim$spreadFitAdditionalColNames, fireSenseUtils::spreadFitAdditionalColNamesTxt)) {
          sim$spreadFitAdditionalColNames <- fireSenseUtils::spreadFitAdditionalColNamesTxt
        }
        
        sim$studyAreaWithSpreadParams <- spreadFitLedgerRow(sim, numIterations, objFunValBest, paramsBest,
                                                              inSample = inSampleSizes(DE))
        saHere <- sim$studyAreaWithSpreadParams[, "geometry"]
        le <- function(x) {x}
        sim$studyAreaWithSpreadParams <- CacheGeo(cloudFolderID = Par$spreadFitGoogleDriveFolder,
                                                  targetFile = ledgerWriteFile(
                                                    Par$spreadFitFilename,
                                                    P(sim, module = "fireSense_dataPrepFit")$fireYears,
                                                    names(sim$fireSense_annualSpreadFitCovariates)),
                                                  domain = saHere,
                                                  destinationPath = inputPath(sim),
                                                  FUN = le(studyAreaFireSense),
                                                  le = le, purge = 7,
                                                  studyAreaFireSense = sim$studyAreaWithSpreadParams,
                                                  action = "update")
        ## fireSense_dataPrepFit built the per-ELF lists from the ledger before this fit, without this ELF's row
        ## when it had none: rebuild them from the ledger with it, so prediction in this run finds this ELF
        ledgerLists <- fireSenseUtils::spreadFitLedgerInputLists(fireSenseUtils::spreadFitLedgerInputs(
          sim$studyAreaWithSpreadParams, sppEquivCol = SpaDES.core::paramCheckOtherMods(sim, "sppEquivCol"),
          fuelClassCol = SpaDES.core::paramCheckOtherMods(sim, "fuelClassCol"), studyArea = sim$studyArea,
          colNames = sim$spreadFitAdditionalColNames))
        for (nm in names(ledgerLists)) sim[[nm]] <- ledgerLists[[nm]]
        ## observed against simulated burning, and the response curves, for the best parameter set
        spreadFitValidationFigures(sim, as.matrix(best$params)[1L, ], mod$covsX1000, P(sim)$.runName)
      }
    },
    profileFromLedger = {
      sim$spreadFitProfile <- profileLedgerFit(sim, mod$covsX1000, P(sim)$.runName)
    },
    postFitDiagnostics = {
      sim <- makeFitDiagnostics(sim, mod$fitDE)
    },
    crossValidate = {
      if (isTRUE(is.na(Par$heldOutFold))) {
        sim$spreadFitHeldOut <- crossValidateSpread(sim, mod$covsX1000)
        heldOutPath <- file.path(outputPath(sim), currentModule(sim),
                                 paste0("spreadFitHeldOut_", P(sim)$.runName, ".rds"))
      } else {
        sim$spreadFitHeldOut <- crossValidateSpreadOneFold(sim, mod$covsX1000, Par$heldOutFold)
        heldOutPath <- file.path(outputPath(sim), currentModule(sim),
                                 paste0("spreadFitHeldOut_", P(sim)$.runName, "_fold", Par$heldOutFold, ".rds"))
      }
      checkPath(dirname(heldOutPath), create = TRUE)
      saveRDS(sim$spreadFitHeldOut, heldOutPath)
      message("fireSense_spreadFit: wrote held-out validation to ", heldOutPath)
    },
    plot = {
      DEpop_df <- as.data.frame(sim$DE[[1]]$member$pop)
      colnames(DEpop_df) <- names(P(sim)$lower) ## the names the `run` event gives these coefficients
      sim$fsSpreadFit_hists <- ggplot(tidyr::gather(DEpop_df), aes(value)) +
        geom_histogram(bins = 20) +
        facet_wrap(~key, scales = "free_x") +
        ggtitle(paste("distributions of SpreadFit coefficients for", basename(outputPath(sim))))

      checkPath(file.path(outputPath(sim), currentModule(sim), "figures"), create = TRUE)
      ggsave(file.path(outputPath(sim), currentModule(sim), "figures", "spreadFit_coeffs.png"), sim$fsSpreadFit_hists)

      sim$fsSpreadFit_hists ## show plot in session
    },
    warning(paste("Undefined event type: '", current(sim)[1, "eventType", with = FALSE],
                  "' in module '", current(sim)[1, "moduleName", with = FALSE], "'", sep = ""))
  )

  invisible(sim)
}

#' Prepare the inputs of the fit
#'
#' Fills `upper`/`lower` and `mutuallyExclusiveCols` when left at their defaults, checks inputs, and
#' makes `sim$covMinMax_spread`, `sim$lociList` and `mod$covsX1000` (covariates as integers x 1000,
#' restricted to years present in every annual list).
#'
#' @param sim a `simList`.
#' @return the `simList`.
spreadFitPrep <- function(sim) {
  # Mutually Exclusive Columns -- basically no class with biomass or land cover can also be in the
  #   youngAge class. Inside the optimization function, the covariates are set to zero if
  #   youngAge is 1
  mec <- "mutuallyExclusiveCols"
  defaults <- depends(sim)@dependencies$fireSense_spreadFit@parameters
  defaultMutuallyExclusive <- defaults[defaults$paramName %in% mec, "default"][[1]]
  if (identical(Par[[mec]], defaultMutuallyExclusive)) {
    sp_lcc <- colnames(sim$fireSense_nonAnnualSpreadFitCovariates[[1]])
    sp_lcc <- grep("pixel", sp_lcc, invert = TRUE, value = TRUE)
    sp_lcc <- setdiff(sp_lcc, youngAge) ## youngAge is a non-annual column for some ELFs; it must
    ## never be one of its own mutually-exclusive patterns, or makeMutuallyExclusive() zeroes it
    P(sim)[[mec]] <- Map(l = Par[[mec]], nam = names(Par[[mec]]), function(l, nam) {
      if (identical(nam, youngAge))
        c(l, sp_lcc)
      else
        l
    })
    message("Mutually exclusive is now:")
    message(Par[[mec]]) # message doesn't show name of list

  }

  ## Fuel biomass arrives from fireSense_dataPrepFit on the log scale (fireSenseUtils::logMinB). The
  ## spread model takes it on the LINEAR scale, divided by a fixed 1e4 -- see
  ## fireSenseUtils::fuelLogToLinear() for why, and why the log is undone here and not at its source.
  ## The input is left as it is; everything below that feeds the fit uses this copy.
  ## fireSense_spreadPredict applies the same function, recognising a linear fit by covMinMax_spread.
  fuelCols <- fuelColumns(sim$fireSense_nonAnnualSpreadFitCovariates)
  nonAnnualLinear <- lapply(sim$fireSense_nonAnnualSpreadFitCovariates, function(dt) {
    dt <- data.table::copy(dt)
    for (cn in intersect(fuelCols, names(dt))) set(dt, NULL, cn, fireSenseUtils::fuelLogToLinear(dt[[cn]]))
    dt
  })

  # veg coefficients should probably have bounds of 4
  # coefSigns = "constrained": youngAge has an upper limit of zero (no self-propagating fires), drought-index
  # terms and fuel biomass a lower limit of zero; "free" (default) leaves every sign to the data
  ## yearSpreadSD (the per-year random effect) is in the default bounds unless turned off; when one bound
  ## is supplied, the one filled in includes it only if the supplied one does, so the two stay aligned
  checkSpreadLink(Par)
  checkWholeLandscapeSpread(Par)
  sim <- calibratePowerLawFor(sim)
  fireSenseUtils::escapeDefinitionOf(sim) # stops now, not after the fit, if the escape definition differs from the other modules'
  sdBounds <- randomEffectBounds(Par, P(sim)$upper, P(sim)$lower)
  ## the default bounds, as far as `upper` and `lower` are not supplied
  defaultBound <- function(whichBound)
    estimateSpreadParams(sim$fireSense_spreadFormula,
                         sim$fireSense_annualSpreadFitCovariates,
                         whichBound = whichBound, upperAndLower = Par$upperAndLowerVal,
                         fuelTerms = fuelCols, upperAndLowerFuel = Par$upperAndLowerValFuel,
                         upperTailBounds = if (identical(Par$link, "logistic3pUpper")) Par$upperTailBounds,
                         fireSpreadSDBounds = sdBounds$fireSpreadSD, yearSpreadSDBounds = sdBounds$yearSpreadSD,
                         maxAsymptoteBounds = maxAsymptoteBoundsOf(Par$spreadLink, sim$powerLawCalibration$p50, Par$powerLawPcMargin, climateCeiling = isCeiling(Par),
                                                                   pcAtP50 = pcAtP50(Par)),
                         activationInterceptBounds = activationInterceptBoundsOf(Par),
                         interceptBounds = if (isActivation(Par)) Par$activationFuelInterceptBounds,
                         coefSigns = Par$coefSigns)
  if (is.null(P(sim)$upper) || any(is.na(P(sim)$upper))) P(sim)$upper <- defaultBound("upper")
  if (is.null(P(sim)$lower) || any(is.na(P(sim)$lower))) P(sim)$lower <- defaultBound("lower")
  ## hillSlope1 (the spread link's slope) and inflectionPoint1 (its Richards exponent) are fixed at 1,
  ## not fitted (see estimateSpreadParams()). A supplied 'upper'/'lower' naming either would silently
  ## be fitted and then ignored downstream (fireSenseUtils' fixLogisticPars() inserts the fixed values
  ## before the objective runs), so refuse instead of misleading the caller.
  fixedSupplied <- intersect(names(fireSenseUtils::fixedLogisticPars),
                             c(names(P(sim)$upper), names(P(sim)$lower)))
  if (length(fixedSupplied))
    stop("fireSense_spreadFit: ", paste0("'", fixedSupplied, "'", collapse = ", "),
         " found in the supplied 'upper'/'lower'. hillSlope1 and inflectionPoint1 are ",
         "fixed at 1, not fitted; remove them from 'upper' and 'lower'.")

  ## sanity check parameters + inputs
  #cores can be NA for interactive debugging
  stopifnot(
    "parameter 'trace' must be postive" = P(sim)$trace >= 0,
    "parameter 'cores' must be a postive integer" = length(P(sim)$cores) >= 0 || isTRUE(is.na(P(sim)$cores)),
    "each non-annual spreadFit covariate cannot be all zeros" =
      all(sapply(rbindlist(sim$fireSense_nonAnnualSpreadFitCovariates), max) > 0)
  )

  if (!all(names(P(sim)$upper) == names(P(sim)$lower))) {
    stop("please ensure 'upper' and 'lower' params are named with an identical order")
  }

  if (P(sim)$rescaleAll) {
    sim$covMinMax_spread <- deriveCovMinMax(
      annualList = sim$fireSense_annualSpreadFitCovariates,
      nonAnnualList = nonAnnualLinear, fuelCols = fuelCols, fixedRange = Par$covFixedRange
    )
    if (any(is.na(sim$covMinMax_spread))) {
      stop("covMinMax_spread contains NA values. Check upstream for introduction of NAs.")
    }
  }

  if (anyPlotting(Par$.plots)) {
    digASFC <- .robustDigest(sim$fireSense_annualSpreadFitCovariates)
    digNASFC <- .robustDigest(sim$fireSense_nonAnnualSpreadFitCovariates)
    histOuts <- histOfCovariates(annualList = sim$fireSense_annualSpreadFitCovariates,
                         nonAnnualList = nonAnnualLinear)
    Plots(histOuts[["annual"]], filename = "Histograms of AnnualClimateLayers", useCache = "png")
    Plots(histOuts[["nonAnnual"]], filename = "Histograms of FuelLayers", useCache = "png") 
  }

  sim$lociList <- spreadFitLoci(sim$rasterToMatch, sim$spreadFirePoints, sim$fireBufferedListDT)

  keepNames <- intersect(names(sim$fireSense_annualSpreadFitCovariates), names(sim$fireBufferedListDT))
  mod$covsX1000 <- covsX1000AndSetDF(
    annualList = sim$fireSense_annualSpreadFitCovariates[keepNames],
    nonAnnualList = nonAnnualLinear,
    fireBufferedList = sim$fireBufferedListDT[keepNames],
    fireLociList = sim$lociList,
    paramOrder = P(sim)$upper)
  
  ## With an intercept the covariates are centred; the centre is found once, from the data the objective
  ## uses, and every fit, validation and prediction of this fit uses it (NULL: no intercept). The same pass finds the fuel covariates'
  ## median non-zero value and sd, on the same scale: with the centre, what the change in spread probability a fuel makes is found
  ## from (fireSenseUtils::spreadFuelEffect()); NULL without a fuel covariate.
  covStats <- fireSenseUtils::spreadCovStats(
    mod$covsX1000$annualDTx1000, mod$covsX1000$nonAnnualDTx1000, sim$fireSense_spreadFormula,
    covMinMax = sim$covMinMax_spread, mutuallyExclusive = P(sim)[[mec]])
  sim$covCentre_spread <- covStats$centre
  sim$covMedianNonZero_spread <- covStats$medianNonZero
  sim$covSD_spread <- covStats$sd

  ## With climate outside the ceiling (spreadLink) or moving it (spreadClimate), the climate reference is found once, from the same data, on
  ## the same scale (after the centre), and every fit, validation and prediction of this fit uses it.
  ## NULL with the default link, so nothing downstream (calls, cache keys, the ledger row) changes.
  sim$climateRef_spread <- NULL
  if (climateAsReference(P(sim))) {
    if (!length(fireSenseUtils::spreadClimateCols(sim$fireSense_spreadFormula, mod$covsX1000$annualDTx1000)))
      stop("fireSense_spreadFit: ", if (identical(P(sim)$spreadLink, "climateOutside")) "spreadLink = 'climateOutside'" else paste0("spreadClimate = '", P(sim)$spreadClimate, "'"), " needs a climate covariate in the spread formula (",
           sim$fireSense_spreadFormula, " has none: an annual covariate that is not a 0/1 indicator).")
    sim$climateRef_spread <- fireSenseUtils::spreadClimateRef(
      mod$covsX1000$annualDTx1000, mod$covsX1000$nonAnnualDTx1000, sim$fireSense_spreadFormula,
      covMinMax = sim$covMinMax_spread, mutuallyExclusive = P(sim)[[mec]], covCentre = sim$covCentre_spread)
  }

  namesWithGTZeroRows <- lapply(mod$covsX1000, function(x) names(x[sapply(x, function(y) NROW(y)) > 0]))
  annualDataNames <- grep("nonAnnual", names(namesWithGTZeroRows), invert = TRUE, value = TRUE)
  keepYearsNamed <- table(unname(unlist(namesWithGTZeroRows[annualDataNames]))) == length(annualDataNames)
  keepYears <- names(keepYearsNamed)[keepYearsNamed]
  mod$covsX1000[annualDataNames] <- lapply(mod$covsX1000[annualDataNames], function(x) x[keepYears])

  return(sim)
}

#' Names of the fuel biomass columns among the non-annual covariates
#'
#' As they arrive from `fireSense_dataPrepFit`, fuel biomass columns are on the
#' `fireSenseUtils::logMinB()` scale, whose floor is 3.6; every other non-annual covariate is an
#' indicator or a proportion, at most 1. So a maximum above 1 marks a fuel column, which is the rule
#' `deriveCovMinMax()` always used to find them.
#'
#' @param nonAnnualList list of `data.table`s of non-annual covariates, as supplied to the module.
#' @return character vector of column names.
fuelColumns <- function(nonAnnualList) {
  dt <- rbindlist(nonAnnualList)
  cols <- setdiff(colnames(dt), "pixelID")
  cols[vapply(cols, function(cn) max(dt[[cn]], na.rm = TRUE) > 1, logical(1))]
}

#' Minimum and maximum of each covariate, for rescaling
#'
#' Fuel biomass columns all get `fireSenseUtils::fuelLinearRange`, `c(0, 1e4)`: a fixed range, not
#' the data's, so that rescaling is `biomass / 1e4` in every polygon and in every predicted year.
#'
#' @param annualList list of `data.table`s of annual covariates, one per year.
#' @param nonAnnualList list of `data.table`s of non-annual covariates, fuel biomass on the LINEAR scale.
#' @param fuelCols names of the fuel biomass columns, from [fuelColumns()].
#' @param fixedRange named list of `c(min, max)` that replace the data's range for those covariates;
#'   default `fireSenseUtils::climateCovRanges`, with the ranges of the split terms of each variable added
#'   (`fireSenseUtils::climateSplitRanges()`) and of the curve terms (`fireSenseUtils::climateCurveRanges()`). Every annual covariate that is not a 0/1 indicator is
#'   climate and must be in it, or this stops. Indicators are always `c(0, 1)`.
#' @return `data.table` with 2 rows (min, max) and one column per covariate. Stops if a covariate that
#'   is not given a fixed range has max <= min.
deriveCovMinMax <- function(annualList, nonAnnualList, fuelCols, fixedRange = fireSenseUtils::climateCovRanges) {

  ## the split climate terms (`<var>_yr`, `<var>_dev`) of fireSense_dataPrepFit's spreadClimateSplit have ranges derived from the variable's
  fixedRange <- fireSenseUtils::climateSplitRanges(fixedRange)
  ## and so do the curve terms (`<var>_curve`) of its spreadClimateCurve
  fixedRange <- fireSenseUtils::climateCurveRanges(fixedRange)

  nonAnnRescales <- rbindlist(nonAnnualList)
  vals1 <- setdiff(colnames(nonAnnRescales), "pixelID")

  #Biomass columns should be normalized together
  #else 140 Mg/ha pine is treated the same as e.g. 80 Mg/ha White spruce
  # assuming those were the fuel classes and respective maximum observed biomass
  minMax <- nonAnnRescales[, lapply(.SD, range), .SDcols = vals1]
  names(minMax) <- vals1
  biomassCols <- intersect(vals1, fuelCols)
  sharedRange <- fireSenseUtils::fuelLinearRange

  biomassMax <- minMax[, lapply(.SD,FUN = function(x){return(sharedRange)}), .SDcols = biomassCols]

  #override the min and max
  coverCols <- setdiff(vals1, biomassCols)
  covMinMax1 <- cbind(biomassMax, minMax[, .SD, .SDcols = coverCols])
  #just in case covMinMax must respect original order
  setcolorder(covMinMax1, vals1)

  #annual covariates (climate/youngAge)
  annRescales <- rbindlist(annualList, fill = TRUE)
  vals2 <- setdiff(colnames(annRescales), c("buffer", "pixelID", "ids"))
  covMinMax2 <- annRescales[, lapply(.SD, range), .SDcols = vals2]
  covMinMax <- cbind(covMinMax1, covMinMax2)
  ## 0/1 indicators (youngAge, nfLCC_*, treedWetland) are always c(0, 1): the data's range of a constant
  ## one is 0 wide and rescaleKnown2() would divide by 0. An annual column that is not one is climate, and
  ## has no fallback to the data's range: it needs an entry in `fixedRange`.
  indicatorRange <- fireSenseUtils::spreadIndicatorRanges(names(covMinMax))
  noRange <- setdiff(vals2, c(names(indicatorRange), names(fixedRange)))
  if (length(noRange))
    stop("fireSense_spreadFit: climate covariate(s) ", paste0("'", noRange, "'", collapse = ", "),
         " have no fixed range. Add each to fireSenseUtils::climateCovRanges (or to the `covFixedRange` ",
         "parameter); climate is never rescaled with the data's range.")
  fixedRange <- c(indicatorRange, fixedRange[setdiff(names(fixedRange), names(indicatorRange))])
  ## a fixed range is the same in every polygon and every predicted year; the data's range is neither
  for (cn in intersect(names(fixedRange), names(covMinMax))) {
    stopifnot(length(fixedRange[[cn]]) == 2L, is.numeric(fixedRange[[cn]]), fixedRange[[cn]][2] > fixedRange[[cn]][1])
    ## an NA in the data must still reach spreadFitPrep()'s check, so a range that is NA is left NA
    if (!anyNA(covMinMax[[cn]])) set(covMinMax, NULL, cn, as.numeric(fixedRange[[cn]]))
  }
  ## what is left has the data's range: a covariate that is constant cannot be rescaled (0 / 0)
  flat <- names(covMinMax)[vapply(covMinMax, function(r) isTRUE(r[2] <= r[1]), logical(1))]
  if (length(flat))
    stop("fireSense_spreadFit: covariate(s) ", paste0("'", flat, "'", collapse = ", "),
         " are constant in the data (max <= min), so they cannot be rescaled. Remove them from the formula.")
  covMinMax
}

#' Histograms of the spread-fit covariates
#'
#' @param annualList list of `data.table`s of annual covariates, one per year.
#' @param nonAnnualList list of `data.table`s of non-annual (log biomass) covariates.
#' @return list of two `ggplot`s: `annual` (every annual covariate by covariate and year) and
#'   `nonAnnual` (biomass by fuel and year).
histOfCovariates <- function(annualList, nonAnnualList) {
  annualCols <- colnames(annualList[[1]])
  annualColsToPlot <- setdiff(annualCols, "pixelID")
  nonAnnualCols <- colnames(nonAnnualList[[1]])
  nonAnnualColsToPlot <- setdiff(nonAnnualCols, "pixelID")

  yr <- "year"

  nplots <- length(annualColsToPlot) * length(annualList) +
    length(nonAnnualColsToPlot) * length(nonAnnualList)
  ncols <- ceiling(sqrt(nplots))
  nrows <- ceiling(nplots/ncols)
  par(mfrow = c(ncols, nrows))
  ann <- rbindlist(annualList, idcol = yr, use.names = TRUE, fill = TRUE)
  set(ann, NULL, "pixelID", NULL)

  cv <- "Covariate"
  vAnn <- "value"
  annDT <- melt(
    ann,
    id.vars = yr,             # keep year as an identifier
    variable.name = cv,        # new column holding the old column names
    value.name = vAnn         # numeric values
  )

  # 1. Create a clean environment
  clean_env <- new.env(parent = .GlobalEnv)
  # 2. "Inject" only the necessary objects
  clean_env$annDT <- annDT
  clean_env$yr  <- yr
  clean_env$cv  <- cv
  clean_env$vAnn <- vAnn
  # 3. Evaluate the plot inside that environment
  annHists <- local({
    ggplot(annDT, aes(x = .data[[vAnn]])) +
      geom_histogram(bins = 20) +
      facet_grid(
        rows = vars(.data[[yr]]),     # one strip per row, showing year
        cols = vars(.data[[cv]])      # one strip per column, showing covariate
      ) +
      ggplot2::theme_bw()
  }, envir = clean_env)

  nonAnn <- rbindlist(nonAnnualList, idcol = yr, use.names = TRUE, fill = TRUE)
  set(nonAnn, NULL, "pixelID", NULL)

  v <- "LogBiomass"
  Fue <- "Fuel"
  nonAnnDT <- melt(
    nonAnn,
    id.vars = yr,              # keep year as an identifier
    variable.name = Fue,        # new column holding the old column names
    value.name = v           # numeric values
  )
  whMin <- which(nonAnnDT[[v]] == min(nonAnnDT[[v]]))
  set(nonAnnDT, NULL, v, exp(nonAnnDT[[v]]))
  set(nonAnnDT, whMin, v, 1)

  # 1. Create a clean environment
  clean_env <- new.env(parent = .GlobalEnv)
  # 2. "Inject" only the necessary objects
  clean_env$nonAnnDT <- nonAnnDT
  clean_env$yr  <- yr
  clean_env$Fue  <- Fue
  clean_env$v <- v
  
  nonAnnHists <- local({
    ggplot(nonAnnDT, aes(x = .data[[v]])) +
    geom_histogram(bins = 20, color = "white") +
    facet_grid(
      rows = vars(.data[[yr]]),      # one strip per row, showing year
      cols = vars(.data[[Fue]]),     # one strip per column, showing fuel
      labeller = labeller(.multi_line = FALSE)  # cleaner strip labels
    ) +
    scale_x_log10(                     # compress the axis but keep original values
      breaks = scales::breaks_log(n = 6),                   # nice log breaks
      labels = scales::label_number(scale_cut = scales::cut_short_scale())
    ) +
    labs(
      x = "Biomass (log-compressed axis)",
      y = "Num Pixels",
      title = "Histogram of Biomass by Fuel × Year"
    ) +
    theme_bw() +
    theme(
      strip.placement = "outside",   # move strips outside the panels
      strip.background = element_rect(fill = "grey90", color = NA),
      strip.text.y.left = element_text(angle = 0)  # readable vertical strips
    )}, envir = clean_env)

  list(annual = annHists, nonAnnual = nonAnnHists)
}


#' A seed that depends only on the ELF
#'
#' Seeds the emulator search, the uniform draws that fill a given `initialpop`, and the gate-passing start
#' of the retry in `fitSpread()`. Those draws are part of the fit's cache key, so a seed drawn by chance
#' would give every call a new start and a cache miss; keyed on the ELF, the same ELF draws the same start.
#'
#' @param elf character; `sim$.ELFind` (which falls back to the `.runName` parameter).
#' @return a single integer in `1:1e6`.
.elfSeed <- function(elf) {
  stopifnot(is.character(elf), length(elf) == 1L, nzchar(elf))
  ## a stable digest of the identifier, folded into DEoptim's seed range; no RNG involved, so it is
  ## identical across sessions, machines and R versions
  bytes <- utils::head(as.integer(charToRaw(elf)), 64L)
  1L + as.integer(sum(bytes * seq_along(bytes) * 7919) %% 1e6)
}

#' Default `upper` or `lower` bounds for DEoptim
#'
#' Bounds should be wide enough that they do not influence the fitted value. With `coefSigns = "free"` (the
#' default) every covariate coefficient gets +/- `upperAndLower` (fuel biomass terms, `fuelTerms`: +/- `upperAndLowerFuel`),
#' and the data decide the sign. With `coefSigns = "constrained"`: drought-index terms (name matches
#' `droughtIndexPattern`, e.g. `CMD`, `CMD_sm`, `cumMDC` -- lower bound 0, since drought should not
#' increase spread probability), fuel biomass terms (lower bound 0, upper `upperAndLowerFuel`)
#' and `youngAge` (upper bound 0, to prevent self-propagating fires). Fuel was bounded below by 0
#' because, with the intercept and centred covariates, fits put the intercept near the spread-probability
#' ceiling and gave fuel biomass negative coefficients, so low-biomass (recently burned) stands were the
#' most flammable. That positive feedback produced runaway fires 3-6 times the observed area in NRV runs
#' (ELFs 5.4 and 14.3). With fuel >= 0, more fuel can only raise spread probability and the intercept must come down.
#' Every other term, including any other annual covariate and any interaction (`a:b`, whatever its covariates'
#' bounds are), is symmetric. The two remaining logistic
#' parameters get fixed bounds. `hillSlope1`, the logistic slope, and `inflectionPoint1`, its Richards
#' exponent, are not among them: both are fixed at 1, not fitted. `hillSlope1` is not identifiable
#' together with the covariate coefficients -- with the linear predictor `x = covariates %*% beta`, it
#' enters the link only as `hillSlope1 * x`, so scaling every coefficient by `k` and dividing
#' `hillSlope1` by `k` leaves every prediction unchanged. `inflectionPoint1` is not a location; its
#' fitted values were bimodal and spanned the bounds at no cost in the objective, and the
#' coefficients explained half of its variance (`fireSenseUtils::fixedLogisticPars`; `fixLogisticPars()`
#' reinserts both before the objective evaluates `par`).
#'
#' @param fireSense_spreadFormula character; the spread formula.
#' @param anyAnnualCovariates list of annual covariate `data.table`s; kept for call-site
#'   compatibility but no longer used -- bound sign is now decided by term name, not by annual
#'   table membership.
#' @param coefSigns "free" (default) or "constrained": see the module parameter `coefSigns`.
#' @param whichBound "upper" or "lower".
#' @param upperAndLower numeric; absolute bound for covariate coefficients.
#' @param fuelTerms,upperAndLowerFuel character names of the fuel biomass terms, and their bound (lower is 0 only when `coefSigns = "constrained"`).
#' @param upperTailBounds numeric; if not `NULL`, the bounds of `upperTail1`, which is added after
#'   `maxAsymptote` (link "logistic3pUpper").
#' @param fireSpreadSDBounds,yearSpreadSDBounds numeric(2) or `NULL`; the bounds of the per-fire and per-year random
#'   effects' sds, added last, `fireSpreadSD` before `yearSpreadSD` (`randomEffectBounds()`). `NULL` leaves one out.
#' @param maxAsymptoteBounds numeric(2); the bounds of `maxAsymptote` (`maxAsymptoteBoundsOf()`); `NULL` (with
#'   `spreadClimate = "activation"` or `powerLawPcAtP50`) leaves it out: it is not fitted.
#' @param interceptBounds numeric(2) or `NULL` (default: +-`upperAndLower`); the bounds of the intercept, when the
#'   formula has one (`activationFuelInterceptBounds` with `spreadClimate = "activation"`).
#' @param activationInterceptBounds numeric(2) or `NULL`; the bounds of `activationIntercept`
#'   (`fireSenseUtils::activationInterceptTxt`, `spreadClimate = "activation"`), added right after the formula terms.
#' @return named numeric vector: `maxAsymptote` (bounded by `maxAsymptoteBounds`, by default
#'   `fireSenseUtils::spreadProbFloor` and `fireSenseUtils::spreadProbCeiling`), `upperTail1` (with `upperTailBounds`), then
#'   `fireSenseUtils::spreadInterceptTxt` if the formula has an intercept (`~ 1 + ...`), then formula
#'   terms, then `activationIntercept` (with `activationInterceptBounds`), then the random effects' sds. No `hillSlope1` or
#'   `inflectionPoint1` -- both are fixed at 1, not fitted.
estimateSpreadParams <- function(fireSense_spreadFormula, anyAnnualCovariates, whichBound,
                                 upperAndLower, fuelTerms = character(), upperAndLowerFuel = upperAndLower,
                                 upperTailBounds = NULL, fireSpreadSDBounds = NULL, yearSpreadSDBounds = NULL,
                                 maxAsymptoteBounds = maxAsymptoteBoundsOf(), activationInterceptBounds = NULL,
                                 interceptBounds = NULL, coefSigns = "free") {

  stopifnot(whichBound %in% c("upper", "lower"), coefSigns %in% c("free", "constrained"))

  formulaTerms <- attr(terms(as.formula(fireSense_spreadFormula, env = .GlobalEnv)), "term.labels")
  termLength <- length(formulaTerms)
  if (whichBound == "upper") {
    newParams <- rep(upperAndLower, times = termLength)
  } else {
    newParams <- rep(-(upperAndLower), termLength)
  }
  newParams <- as.vector(newParams)
  upper <- whichBound == "upper"
  constrained <- identical(coefSigns, "constrained")
  ## fuel biomass is biomass / 1e4, not [0, 1], so its coefficients need a wider box. "constrained" is today's sign
  ## rules, in one place: more fuel can only raise spread probability (lower 0), drought should not increase it
  ## (lower 0), and youngAge cannot raise it (upper 0, no self-propagating fires)
  newParams[formulaTerms %in% fuelTerms] <- if (upper) upperAndLowerFuel else if (constrained) 0 else -upperAndLowerFuel
  if (constrained) {
    newParams[grepl(droughtIndexPattern, formulaTerms)] <- if (upper) upperAndLower else 0
    newParams[formulaTerms %in% youngAge] <- if (upper) 0 else -upperAndLower
  }

  ## an interaction (`CMD:fuel`) is a free term like any other: a wide symmetric box, whatever its covariates are
  ## called (a drought climate's name would match droughtIndexPattern) and whatever sign they are bounded to
  whInteraction <- formulaTerms %in% fireSenseUtils::spreadInteractionCols(formulaTerms)
  newParams[whInteraction] <- if (whichBound == "upper") upperAndLower else -upperAndLower

  names(newParams) <- formulaTerms
  ## The intercept (a formula with `1 +`) is first among the covariate coefficients. It is the level of
  ## the linear predictor, so like the covariates it gets a wide symmetric box that does not bind.
  if (fireSenseUtils::spreadInterceptTxt %in% fireSenseUtils::spreadDesignCols(fireSense_spreadFormula))
    newParams <- c(stats::setNames(if (is.null(interceptBounds)) (if (whichBound == "upper") upperAndLower else -upperAndLower)
                                   else if (whichBound == "upper") max(interceptBounds) else min(interceptBounds),
                                   fireSenseUtils::spreadInterceptTxt), newParams)

  if (!is.null(maxAsymptoteBounds))
    newParams <- c("maxAsymptote" = if (whichBound == "upper") max(maxAsymptoteBounds) else min(maxAsymptoteBounds),
                   newParams)
  ## after the covariates, before the random effects' sds (fireSenseUtils::spreadRandomEffectArgs() checks the order)
  if (!is.null(activationInterceptBounds))
    newParams <- c(newParams, stats::setNames(if (whichBound == "upper") max(activationInterceptBounds) else min(activationInterceptBounds),
                                              fireSenseUtils::activationInterceptTxt))
  ## the objective takes the logistic parameters by position, so upperTail1 must be the 2nd
  ## (the fixed hillSlope1 and inflectionPoint1 go between them)
  if (!is.null(upperTailBounds))
    newParams <- append(newParams, c(upperTail1 = if (whichBound == "upper") max(upperTailBounds)
                                                  else min(upperTailBounds)), after = 1L)
  ## the random effects' sds (fireSpreadSD, then yearSpreadSD); the objective finds them by name and requires them LAST
  sdBounds <- list(fireSpreadSD = fireSpreadSDBounds, yearSpreadSD = yearSpreadSDBounds)
  for (nm in fireSenseUtils::spreadRandomEffectTxt)
    if (!is.null(sdBounds[[nm]]))
      newParams <- c(newParams, stats::setNames(if (whichBound == "upper") max(sdBounds[[nm]]) else min(sdBounds[[nm]]), nm))

  return(newParams)
}

#' Default inputs
#'
#' Supplies `studyArea`, `rasterToMatch`, `.ELFind` (from `.runName`) and
#' `spreadFitAdditionalColNames` when absent; stops if `fireSense_spreadFormula` is absent.
#'
#' @param sim a `simList`.
#' @return the `simList`, invisibly.
.inputObjects <- function(sim) {
  dPath <- asPath(inputPath(sim), 1)
  message(currentModule(sim), ": using dataPath '", dPath, "'.")

  if (!suppliedElsewhere(object = "studyArea", sim = sim)) {
    sim$studyArea <- Cache(prepInputs,
                           url = extractURL("studyArea"),
                           destinationPath = dPath,
                           cloudFolderID = sim$cloudFolderID,
                           omitArgs = c("destinationPath", "cloudFolderID"))
  }

  if (!suppliedElsewhere(object = "rasterToMatch", sim = sim)) {
    sim$rasterToMatch <- Cache(prepInputs, url = extractURL("rasterToMatch"),
                               studyArea = sim$studyArea,
                               targetFile = "RTM.tif",
                               destinationPath = dPath,
                               overwrite = TRUE, filename2 = NULL,
                               omitArgs = c("destinationPath", "cloudFolderID",
                                            "useCloud", "overwrite", "filename2"))
  }

  if (!suppliedElsewhere(object = ".ELFind", sim = sim)) {
    # Backwards compatibility: before `.ELFind` was declared, the ledger was keyed
    # on `.runName`. Keep that behaviour for pipelines that do not supply a polygon
    # id, but say so, because a `.runName` that encodes a whole scenario produces a
    # ledger key nothing else can match.
    sim$.ELFind <- P(sim)$.runName
    message(currentModule(sim), ": `.ELFind` not supplied; keying the shared fit ",
            "ledger on `.runName` ('", P(sim)$.runName, "'). Supply `.ELFind` if this ",
            "is not the polygon's identifier.")
  }

  if (!suppliedElsewhere("fireSense_spreadFormula", sim)) {
    stop("fireSense_spreadFormula must be supplied.")
  }

  if (!suppliedElsewhere("spreadFitAdditionalColNames")) {
    sim$spreadFitAdditionalColNames <- fireSenseUtils::spreadFitAdditionalColNamesTxt
  }

  return(invisible(sim))
}

## name of the young-age covariate
youngAge <- fireSenseUtils::youngAgeTxt

## drought-index terms (CMD or MDC anywhere in the name, e.g. CMD, CMD_sm, CMD_sp, CMDsm, cumMDC,
## MDC): wetter conditions should not increase spread probability, so these get a lower bound of 0.
## The split terms of such a variable (`CMD_yr`, `CMD_dev`; fireSense_dataPrepFit's `spreadClimateSplit`) have it
## in their names and so the same bound; `Tmaxsm_yr` and `Tmaxsm_dev` are not constrained, as `Tmaxsm` is not.
droughtIndexPattern <- "CMD|MDC"
