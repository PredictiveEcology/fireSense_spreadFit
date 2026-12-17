#' Fit the spread model
#'
#' The module's one `fireSenseUtils::runDEoptim()` call, shared by the `run` event (every year) and
#' `crossValidate` (one fold's years). After the fit, `runDEoptim()` re-scores the final population
#' and, with `profileReps`/`simulateMembers` above 0, profiles the best member and simulates the best
#' members' fires, on the same workers; `makeFitDiagnostics()` turns those into `sim` objects.
#'
#' @param sim a `simList`.
#' @param covs the covariates as integers x 1000 (`mod$covsX1000`, or a subset of its years).
#' @param runName character; labels the run and its cache entry. Also names the fit's progress file,
#'   `DEoptimProgress_<runName>.csv` in the module's output folder.
#' @param diagnostics logical; `FALSE` skips the profile and the simulations.
#' @return the `runDEoptim()` result. Stops if every member of the final population has the
#'   objective's fail value: no parameter set was ever accepted, so there is no fit.
fitSpread <- function(sim, covs, runName, diagnostics = TRUE) {
  fnName <- paste0("runDEoptim_", runName, "_", P(sim)$.rep)
  runawayMultiple <- runawayBufferMultipleOrNULL(P(sim)$runawayBufferMultiple)
  deArgs <- spreadFitDEArgs(sim, covs, runName, diagnostics)
  lower <- P(sim)$lower
  ## the population size runDEoptim() asks clusters for
  NP <- spreadFitNP(sim)
  ## at least NP rows (clusters uses the first NP and stops on fewer). The 10 per parameter is DEoptim's own default
  ## NP, from before NP was the cluster's size (f6e9b3d); it stays so a fit's initialpop, and so its cache key, does not change.
  n <- max(10L * length(lower), NP)
  ## forced only when a start is drawn: a bad .ELFind is reported by the ledger's check, after the fit
  delayedAssign("seed", .elfSeed(sim$.ELFind))
  emulated <- if (useEmulator(P(sim), length(lower)))
    Cache(emulatorStartPopulation, objArgs = emulatorObjectiveArgs(deArgs), lower = lower, upper = P(sim)$upper,
          NP = NP, control = P(sim)$emulatorControl, seed = seed,
          cores = deArgs$cores, nCoresNeeded = NP, libPath = deArgs$libPath, logPath = deArgs$logPath, runName = runName,
          .functionName = paste0("emulatorStartPopulation_", runName),
          ## the emulator's own code and the objective's, which Cache() does not digest
          .cacheExtra = list(emulatorBodies(), objectiveBodies()),
          omitArgs = c("cores", "libPath", "logPath", "runName"),
          useCache = P(sim)$useCache_DE)
  seedPop <- if (is.null(emulated)) P(sim)$initialpop else emulated$pop
  ## the early-stop rule in full (parameter, else options, else clusters' defaults; the same whatever the start),
  ## so it is in the fit's key
  deArgs$convergence <- clusters::deoptimConvergence(P(sim)$convergence)
  ## `initialpop` is NULL without a given start: DEoptim draws its own, and nothing in the cache key changes.
  ## With one it is a matrix (the given rows, then uniform draws), a new fit with its own key, as is the retry
  ## below.
  fit <- function(initialpop = NULL) {
    args <- deArgs
    args$DEoptimControl <- deoptimControlStart(args$DEoptimControl, initialpop)
    Cache(do.call(runDEoptim, args),
        .functionName = fnName,
        ## The objective is a callee Cache() does not digest; its bodies are in the key, so a change in
        ## how fits are scored (e.g. fireSenseUtils' runaway censoring, 2026-10-01) is a cache miss,
        ## not an old fit served under the new rules.
        .cacheExtra = list(fnName, objectiveBodies()),
        ## runawayEdgeFrac/Min only change how quickly DEoptim moves away from an unlucky draw, not what a
        ## fit means, so fits cached under the 1-cell rule stay valid and must not rerun.
        omitArgs = c(".verbose", "cores", "paths", "libPath", "logPath", "plotEvery", "progressFile", "runawayEdgeFrac", "runawayEdgeMin",
                     ## only the links that use them have gamma, shape, the lower asymptote and nu
                     fireSenseUtils::powerLawOmitArgs(spreadLink(P(sim)), P(sim)$powerLawShape),
                     ## NULL without an intercept (or with runawayBufferMultiple NA, or with the default spreadLink):
                     ## omitted then, so fits cached before it existed are found
                     fireSenseUtils::omitNullArgs(covCentre = sim$covCentre_spread,
                                                  climateRef = sim$climateRef_spread,
                                                  runawayBufferMultiple = runawayMultiple)),
        useCache = P(sim)$useCache_DE
    )
  }
  firstStart <- startPopulation(seedPop, n, lower, P(sim)$upper, seed)
  ## clusters stops after the first generation when every member holds the fail value: DEoptim's
  ## uniform start had no member the objective accepts, and DE cannot improve on a population of fail
  ## values (ELF 6.6.2, 2026-10-20). Start again from a population the gates accept
  ## (feasibleInitialPopulation()); a second stop is final and says so.
  DE <- tryCatch(fit(initialpop = firstStart), deoptimNoFeasibleMember = function(e) {
    message("fireSense_spreadFit: ", conditionMessage(e),
            "\nDrawing a starting population that passes the spreadProb gates")
    gates <- do.call(spreadGates, c(list(covs, formulaToFit = sim$fireSense_spreadFormula, covMinMax = sim$covMinMax_spread,
                         covCentre = sim$covCentre_spread, climateRef = sim$climateRef_spread,
                         mutuallyExclusive = P(sim)$mutuallyExclusiveCols, maxFireSpread = P(sim)$maxFireSpread,
                         escapeSizeHa = escapeSizeHaOrNULL(P(sim)$escapeSizeHa), landscape = sim$rasterToMatch),
                         spreadLinkArgs(sim)))
    localSingleThreadBLAS()
    pop <- feasibleInitialPopulation(n, lower = lower, upper = P(sim)$upper, gates = gates,
                                     seed = seed, cores = forkBudget(n))
    tryCatch(fit(initialpop = pop), deoptimNoFeasibleMember = function(e2)
      stop("fireSense_spreadFit: fit '", runName, "' failed again from a starting population of which ",
           attr(pop, "feasible"), " of ", nrow(pop), " members pass the spreadProb gates: ", conditionMessage(e2),
           call. = FALSE))
  })
  ## 1e6 is the objective's fail value (fireSenseUtils::.objfunSpreadFit). A population that is all
  ## fail values was never fitted; its "best" members are random draws.
  if (length(DE) && all(as.numeric(DE[[length(DE)]]$member$popval) >= 1e6))
    stop("fireSense_spreadFit: fit '", runName, "' failed: every member of the final DEoptim ",
         "population has the fail value 1e6, i.e. the objective accepted no parameter set.")
  DE
}

#' The arguments `fitSpread()` gives `fireSenseUtils::runDEoptim()`
#'
#' Shared by the fit and the profile of a ledger fit ([profileLedgerFit()]), which evaluates the same objective
#' (`emulatorObjectiveArgs()` of these) on a cluster built from the same `cores`.
#'
#' @inheritParams fitSpread
#' @return a named list; `cores` is the cluster the fit asks for.
spreadFitDEArgs <- function(sim, covs, runName, diagnostics = TRUE) {
  if (!is.null(P(sim)$cores) && !any(is.na(P(sim)$cores)) &&
      identical(sort(unique(P(sim)$cores)), sort(P(sim)$cores))) {
    best <- list(cluster = P(sim)$cores)
  } else {
    best <- list(cluster = P(sim)$cores,
                 bestCluster = as.data.table(table(P(sim)$cores)))
  }
  messageDF(best$bestCluster)
  runawayMultiple <- runawayBufferMultipleOrNULL(P(sim)$runawayBufferMultiple)
  ## one progress file per fit (the main fit, each fold), in the run's own output folder
  progressFile <- file.path(checkPath(file.path(outputPath(sim), currentModule(sim)), create = TRUE),
                            paste0("DEoptimProgress_", runName, ".csv"))
  ## runDEoptim()'s arguments, once: the fit gets them, and the emulator (`initialPopMethod = "emulator"`)
  ## evaluates the objective they define
  deArgs <- c(crpsObjectiveArgs(P(sim)), yearClimateArgs(P(sim), covs$annualDTx1000, sim$fireSense_ignitionCovariates), list(landscape = sim$rasterToMatch,
                   annualDTx1000 = covs$annualDTx1000,
                   nonAnnualDTx1000 = covs$nonAnnualDTx1000,
                   fireBufferedListDT = covs$fireBufferedListDT,
                   historicalFires = covs$historicalFires,
                   itermax = P(sim)$iterDEoptim,
                   iterStep = 1L, ## hard-coded: iterStep > 1 crashed fits (clusters' c = 0 adaptation, see NEWS)
                   ## the cluster's size is the population size; see the parameter's doc
                   nCoresNeeded = P(sim)$nCoresNeeded,
                   trace = P(sim)$trace,
                   initialpop = P(sim)$initialpop,
                   strategy = P(sim)$strategy,
                   cores = best$cluster,
                   doObjFunAssertions = P(sim)$doObjFunAssertions,
                   paths = getPaths(),
                   libPath = normPath(if (all(is.na(P(sim)$libPathDEoptim))) .libPaths() else P(sim)$libPathDEoptim),
                   logPath = logPath(sim), ## TODO (#6): use tempdir()
                   lower = P(sim)$lower,
                   upper = P(sim)$upper,
                   mutuallyExclusive = P(sim)$mutuallyExclusiveCols, ## TODO: test
                   formulaToFit = sim$fireSense_spreadFormula,
                   covMinMax = sim$covMinMax_spread,
                   covCentre = sim$covCentre_spread,
                   climateRef = sim$climateRef_spread,
                   objFunCoresInternal = P(sim)$objFunCoresInternal,
                   tests = P(sim)$DEoptimTests,
                   maxFireSpread = P(sim)$maxFireSpread,
                   Nreps = P(sim)$objfunFireReps,
                   .c = P(sim)$.c,
                   DEoptimControl = P(sim)$DEoptimControl,
                   .verbose = P(sim)$verbose,
                   visualizeDEoptim = P(sim)$visualizeDEoptim,
                   .plotSize = P(sim)$.plotSize,
                   .plots = P(sim)$.plots,
                   plotEvery = P(sim)$.plotInterval,
                   rep = P(sim)$.rep,
                   runName = runName,
                   progressFile = progressFile,
                   convergence = NULL, # set below: it depends on the start
                   sizeLik = P(sim)$sizeLik,
                   sizeLikDf = P(sim)$sizeLikDf,
                   weighted = P(sim)$weighted,
                   adWeight = P(sim)$adWeight),
                   spreadLinkArgs(sim), list(
                   escapeSizeHa = escapeSizeHaOrNULL(P(sim)$escapeSizeHa),
                   jumpTries = P(sim)$jumpTries,
                   jumpMeanDist = P(sim)$jumpMeanDist,
                   yearAreaWeight = P(sim)$yearAreaWeight,
                   areaDistWeight = P(sim)$areaDistWeight,
                   penaliseRunaways = P(sim)$penaliseRunaways,
                   runawayEdgeFrac = P(sim)$runawayEdgeFrac,
                   runawayEdgeMin = P(sim)$runawayEdgeMin,
                   runawayBufferMultiple = runawayMultiple,
                   profileReps = if (diagnostics) P(sim)$profileReps else 0L,
                   simulateMembers = if (diagnostics) P(sim)$simulateMembers else 0L))
  deArgs
}

## The population size, which is the number of workers clusters::clusterSetup() builds: clusters::requestedWorkers() of
## `cores` and `nCoresNeeded` (else fireSenseUtils::deoptimPopulationSize()). NULL or NA `cores` builds no cluster.
spreadFitNP <- function(sim) {
  cores <- P(sim)$cores
  nCoresNeeded <- if (is.null(P(sim)$nCoresNeeded)) fireSenseUtils::deoptimPopulationSize(length(P(sim)$lower)) else
    P(sim)$nCoresNeeded
  if (is.null(cores) || anyNA(cores)) return(as.integer(nCoresNeeded))
  clusters::requestedWorkers(cores, nCoresNeeded)
}

## The functions of `ns` (an environment: fireSenseUtils' namespace, or this module's) that `entry` reaches, by name,
## sorted (codetools::findGlobals() on each, followed until nothing new turns up)
calleesOf <- function(entry, ns = asNamespace("fireSenseUtils")) {
  isFn <- function(nm) exists(nm, envir = ns, inherits = FALSE) && is.function(get(nm, envir = ns))
  seen <- character()
  todo <- entry
  while (length(todo)) {
    fn <- todo[[1L]]
    todo <- todo[-1L]
    if (fn %in% seen) next
    seen <- c(seen, fn)
    globals <- codetools::findGlobals(get(fn, envir = ns), merge = TRUE)
    todo <- c(todo, setdiff(Filter(isFn, globals), seen))
  }
  sort(seen)
}

## The spread objective's bodies, for the Cache key of the fit: the objective (the two functions DEoptim evaluates) and
## every fireSenseUtils function it reaches (the spread link, the climate ceiling or activation, which replicates are cut,
## the per-fire score, and the terms added to it). Found from the objective, not listed by hand, so a function added to it
## is in the key (a hand list had missed crpsAnnualArea, spreadLinkInputs, linkParsMatrix, ...).
objectiveBodies <- function() {
  fns <- calleesOf(c(".objfunSpreadFit", "objFunInner"))
  stats::setNames(lapply(fns, function(f) deparse(utils::getFromNamespace(f, "fireSenseUtils"))), fns)
}

## The CRPS objective's options (`crpsWeights`, `annualAreaYearWeights`, `gateRefusal`) as `runDEoptim()` arguments: nothing at their
## defaults, so a fit's cache key is what it was before they existed
crpsObjectiveArgs <- function(Par) {
  out <- list()
  out$crpsWeights <- Par$crpsWeights
  if (!identical(Par$annualAreaYearWeights, "equal")) out$annualAreaYearWeights <- Par$annualAreaYearWeights
  if (!identical(Par$gateRefusal, "minLik")) out$gateRefusal <- Par$gateRefusal
  ## only a whole-landscape fit has it, so every other fit keeps its cache key
  if (isTRUE(Par$wholeLandscapeSpread)) out$wholeLandscape <- TRUE
  out
}

## The year climate of the `"climate"` year weights and of `crpsWeights$climateSlope`: the covariate of the ignition
## year-climate term (`annualClimateCovariate`, "CMDsm"), as `fireSenseUtils::spreadYearClimate()` finds it in the spread data or,
## if it is not there, in the ignition fit's covariates (`fireSense_ignitionCovariates`). The yearly means, not standardised
## (`yearClimateZ` is a misnomer kept for the argument): the objective standardises them once, over its own fit years. Nothing at the defaults (neither
## option on), so a fit's cache key is what it was before. Stops, once, when it is needed and neither source has it.
yearClimateArgs <- function(Par, annualDTx1000, ignitionCovariates = NULL) {
  needed <- identical(Par$annualAreaYearWeights, "climate") || isTRUE(as.numeric(Par$crpsWeights$climateSlope) != 0)
  if (!needed) return(list())
  z <- fireSenseUtils::spreadYearClimate(annualDTx1000, Par$annualClimateCovariate, covariates = ignitionCovariates,
                                       standardise = FALSE)
  if (is.null(z))
    stop("fireSense_spreadFit: `annualAreaYearWeights = \"climate\"` or `crpsWeights$climateSlope` needs the year climate ",
         "covariate `annualClimateCovariate` ('", Par$annualClimateCovariate, "'), which is neither in the spread covariates ",
         "nor in `fireSense_ignitionCovariates`.", call. = FALSE)
  list(annualClimateCovariate = Par$annualClimateCovariate, yearClimateZ = z)
}

## `wholeLandscapeSpread` needs a link of `fireSenseUtils::spreadLinearLinks` (fireSenseUtils computes p per cell from it), and cannot go with
## `penaliseRunaways`, which stops a fire at the first open pixel of its buffer
checkWholeLandscapeSpread <- function(Par) {
  if (!isTRUE(Par$wholeLandscapeSpread)) return(invisible(NULL))
  if (!Par$spreadLink %in% fireSenseUtils::spreadLinearLinks)
    stop("fireSense_spreadFit: wholeLandscapeSpread = TRUE needs spreadLink = ",
         paste(dQuote(fireSenseUtils::spreadLinearLinks, FALSE), collapse = ", "))
  if (isTRUE(Par$penaliseRunaways))
    stop("fireSense_spreadFit: wholeLandscapeSpread = TRUE cannot be combined with penaliseRunaways = TRUE")
  invisible(NULL)
}

## The bounds of the random effects' sds (`fireSenseUtils::spreadRandomEffectTxt`) for `estimateSpreadParams()`: a
## named list, NULL for one that is off. Off are: `NA` in its `*Bounds` parameter; `fireSpreadSD` when the fit is not
## `wholeLandscapeSpread` (fireSenseUtils stops otherwise; said in a message); one the supplied `upper` or `lower` lacks,
## so the bound filled in stays aligned with the supplied one.
randomEffectBounds <- function(Par, upper = NULL, lower = NULL) {
  upperMissing <- is.null(upper) || any(is.na(upper))
  lowerMissing <- is.null(lower) || any(is.na(lower))
  out <- lapply(stats::setNames(nm = fireSenseUtils::spreadRandomEffectTxt), function(nm) {
    b <- Par[[paste0(nm, "Bounds")]]
    if (anyNA(b)) return(NULL)
    if (upperMissing && !lowerMissing && !nm %in% names(lower)) return(NULL)
    if (lowerMissing && !upperMissing && !nm %in% names(upper)) return(NULL)
    b
  })
  if (!is.null(out$fireSpreadSD) && !isTRUE(Par$wholeLandscapeSpread)) {
    message("fireSense_spreadFit: fireSpreadSD is left out of the bounds: it needs wholeLandscapeSpread = TRUE")
    out$fireSpreadSD <- NULL
  }
  out
}

## The `link` the objective is given, from the parameters `Par` (`P(sim)`): the `spreadLink` if it is one of
## `fireSenseUtils::spreadLinearLinks` ("powerLaw", "powerLawSmooth", "richards"), else the `link` parameter's
## "logistic3pUpper", else NULL, its default, logistic3p
spreadLink <- function(Par) {
  if (Par$spreadLink %in% fireSenseUtils::spreadLinearLinks) Par$spreadLink else if (identical(Par$link, "logistic3pUpper")) Par$link
}

## The link's arguments of the objective, `fireSenseUtils::runDEoptim()`, `spreadProbGates()` and
## `runSpreadWithoutDEoptim()`: `link`, `powerLawPc50` (with `spreadClimate = "ceiling"`), the power law's `gamma` (calibrated unless given) and `shape`, and
## `lowerAsymptote` and `richardsNu` for the links that use them (the others keep the objective's defaults).
## With `forKey` (arguments that are also a cache key) every argument that `fireSenseUtils::powerLawOmitArgs()` leaves
## out of the key is left out, so the key is what it was
spreadLinkArgs <- function(sim, forKey = FALSE) {
  Par <- P(sim)
  link <- spreadLink(Par)
  args <- list(powerLawGamma = powerLawGammaOf(sim), powerLawShape = Par$powerLawShape,
               lowerAsymptote = Par$lowerAsymptote, richardsNu = Par$richardsNu)
  omit <- fireSenseUtils::powerLawOmitArgs(link, Par$powerLawShape)
  c(list(link = link), args[setdiff(names(args), if (forKey) omit else intersect(omit, c("lowerAsymptote", "richardsNu")))],
    ## only with spreadClimate = "ceiling" or "activation", or powerLawPcAtP50: NULL adds nothing, so the other fits'
    ## arguments and keys are what they were
    if (!is.null(p50 <- spreadPowerLawPc50(sim))) list(powerLawPc50 = p50),
    ## maxAsymptote is not in the bounds: the objective puts p50 in its place (the activation implies it there)
    if (isTRUE(Par$powerLawPcAtP50)) list(pcAtP50 = TRUE))
}

## The bounds of `maxAsymptote`: for `spreadLink = "powerLaw"` or "powerLawSmooth" it is p_c, which must stay above the floor and,
## per ELF, within `margin` of the calibrated threshold `p50` (fireSenseUtils::powerLawPcBounds()). "richards" has no
## calibration, so p_c is bounded by the outer limits, `fireSenseUtils::spreadPowerLawPcBounds`
## With `pcAtP50` (`pcAtP50()`: `powerLawPcAtP50`, or `spreadClimate = "activation"`) maxAsymptote is not fitted (NULL): it
## is p50, which the objective puts in its place; p50 must still be within the outer limits (`powerLawPcBounds()` checks it).
## No zero-width bound, which the emulator's search space (emulatorSpace()) cannot scale.
maxAsymptoteBoundsOf <- function(spreadLink = "ceiling", p50 = NULL, margin = 0.005, climateCeiling = FALSE, pcAtP50 = FALSE) {
  if (isTRUE(pcAtP50)) {
    if (!is.null(p50)) fireSenseUtils::powerLawPcBounds(p50, climateCeiling = TRUE)
    NULL
  } else if (spreadLink %in% fireSenseUtils::spreadPowerLawLinks && !is.null(p50))
    fireSenseUtils::powerLawPcBounds(p50, margin, climateCeiling = climateCeiling)
  else if (identical(spreadLink, "richards")) fireSenseUtils::spreadPowerLawPcBounds # no calibration: the outer limits
  else c(fireSenseUtils::spreadProbFloor, fireSenseUtils::spreadProbCeiling)
}

## `spreadClimate = "ceiling"`: climate moves p_c toward p50 (`fireSenseUtils::spreadLinkInputs()`); `Par` is `P(sim)`
isCeiling <- function(Par) identical(Par$spreadClimate, "ceiling")

## `spreadClimate = "activation"`: fuel sets each pixel's p_c below p50, climate is x (`fireSenseUtils::spreadLinkInputs()`)
isActivation <- function(Par) identical(Par$spreadClimate, "activation")

## The fit takes the climate reference (`fireSenseUtils::spreadClimateRef()`) with `climateOutside`, the ceiling and the activation
climateAsReference <- function(Par) identical(Par$spreadLink, "climateOutside") || isCeiling(Par) || isActivation(Par)

## p_c (maxAsymptote) is not fitted but fixed at p50: `powerLawPcAtP50`, or the activation (every pixel's own ceiling is below p50)
pcAtP50 <- function(Par) isTRUE(Par$powerLawPcAtP50) || isActivation(Par)

## The runaway threshold p50 the objective, the gates and the figures need when climate moves the ceiling or when p_c is
## fixed at p50, else NULL
spreadPowerLawPc50 <- function(sim) if (isCeiling(P(sim)) || pcAtP50(P(sim))) sim$powerLawCalibration$p50

## The bounds of `activationIntercept` with the activation, else NULL (not fitted)
activationInterceptBoundsOf <- function(Par) if (isActivation(Par)) Par$activationInterceptBounds

## When p_c is fixed at p50 (`pcAtP50()`) `maxAsymptote` is not fitted; the ledger row has p50 in its place
## (addFixedParsToLedger()), as the objective uses it (fireSenseUtils' splitSpreadPar()). NULL otherwise.
fixedMaxAsymptote <- function(sim) if (pcAtP50(P(sim))) sim$powerLawCalibration$p50

## Stop on a `spreadLink` the fit does not know, or one that cannot go with the other parameters
checkSpreadLink <- function(Par) {
  if (!Par$spreadLink %in% fireSenseUtils::spreadLinkOptions)
    stop("fireSense_spreadFit: spreadLink must be one of ", paste(dQuote(fireSenseUtils::spreadLinkOptions, FALSE), collapse = ", "),
         "; got ", dQuote(Par$spreadLink, FALSE))
  if (Par$spreadLink %in% fireSenseUtils::spreadLinearLinks && identical(Par$link, "logistic3pUpper"))
    stop("fireSense_spreadFit: spreadLink = '", Par$spreadLink, "' cannot be combined with link = 'logistic3pUpper'")
  if (!Par$spreadClimate %in% fireSenseUtils::spreadClimateOptions)
    stop("fireSense_spreadFit: spreadClimate must be one of ", paste(dQuote(fireSenseUtils::spreadClimateOptions, FALSE), collapse = ", "),
         "; got ", dQuote(Par$spreadClimate, FALSE))
  if (isCeiling(Par) && !Par$spreadLink %in% fireSenseUtils::spreadPowerLawLinks)
    stop("fireSense_spreadFit: spreadClimate = 'ceiling' needs spreadLink one of ",
         paste(dQuote(fireSenseUtils::spreadPowerLawLinks, FALSE), collapse = ", "), "; got ", dQuote(Par$spreadLink, FALSE))
  if (isTRUE(Par$powerLawPcAtP50)) {
    if (isCeiling(Par))
      stop("fireSense_spreadFit: powerLawPcAtP50 = TRUE cannot be combined with spreadClimate = 'ceiling' (p_c is already p50 or moved toward it)")
    if (!Par$spreadLink %in% fireSenseUtils::spreadPowerLawLinks)
      stop("fireSense_spreadFit: powerLawPcAtP50 = TRUE needs spreadLink one of ",
           paste(dQuote(fireSenseUtils::spreadPowerLawLinks, FALSE), collapse = ", "), "; got ", dQuote(Par$spreadLink, FALSE))
  }
  ## the activation's link and lower asymptote are checked there too
  tryCatch(fireSenseUtils::checkLinkParams(Par$spreadLink, Par$lowerAsymptote, Par$richardsNu, activation = isActivation(Par)),
           error = function(e) stop("fireSense_spreadFit: ", conditionMessage(e), call. = FALSE))
  if (Par$spreadLink %in% fireSenseUtils::spreadPowerLawLinks) {
    if (!(is.numeric(Par$powerLawGamma) && length(Par$powerLawGamma) == 1L &&
          (is.na(Par$powerLawGamma) || (is.finite(Par$powerLawGamma) && Par$powerLawGamma > 0))))
      stop("fireSense_spreadFit: powerLawGamma must be one positive number, or NA to calibrate it; got ", format(Par$powerLawGamma))
    if (!(is.numeric(Par$powerLawShape) && length(Par$powerLawShape) == 1L && is.finite(Par$powerLawShape) && Par$powerLawShape > 0))
      stop("fireSense_spreadFit: powerLawShape must be one positive number; got ", format(Par$powerLawShape))
  }
}

## `escapeSizeHa` as the objective takes it: NULL (the old fit) for NULL or NA
escapeSizeHaOrNULL <- function(x) if (length(x) && !is.na(x)) x

## `runawayBufferMultiple` as the objective takes it, by the same rule: NULL (a runaway scores the size it
## burned) for NULL or NA
runawayBufferMultipleOrNULL <- escapeSizeHaOrNULL

#' The in-sample fire-size validation of a fit
#'
#' @param DE the fit, with the `"fitSims"` attribute `fireSenseUtils::runDEoptim()` attaches when
#'   `simulateMembers > 0`.
#' @return `NULL` without `"fitSims"`; else a list: `sizes`, the one-row `fireSenseUtils::scoreFireSizes()`, and
#'   `byYear`, `fireSenseUtils::scoreFireSizesByYear()`. It is what the ledger row's
#'   `fireSenseUtils::spreadFitInSampleSizesTxt` column holds.
inSampleSizes <- function(DE) {
  sims <- attr(DE, "fitSims")
  if (is.null(sims)) return(NULL)
  list(sizes = fireSenseUtils::scoreFireSizes(sims), byYear = fireSenseUtils::scoreFireSizesByYear(sims))
}

#' Turn the fit's re-score, profile and simulations into `sim` objects
#'
#' @param sim a `simList`.
#' @param DE the `runDEoptim()` result, with its attributes (not the reordered `sim$DE`).
#' @return the `simList`.
makeFitDiagnostics <- function(sim, DE) {
  if (is.null(DE)) return(sim)
  pop <- DE[[length(DE)]]$member$pop
  colnames(pop) <- names(P(sim)$lower)
  sim$spreadFitConvergence <- fireSenseUtils::fitConvergence(DE)

  scores <- attr(DE, "finalRescore")
  if (!is.null(scores)) {
    member <- seq_len(NROW(pop))
    reMean <- tapply(scores$value, scores$member, mean)
    reSD <- tapply(scores$value, scores$member, stats::sd)
    sim$spreadFitRescore <- data.table(member = member, pop,
                                       reMean = as.numeric(reMean[as.character(member)]),
                                       reSD = as.numeric(reSD[as.character(member)]))
  }

  ident <- fireSenseUtils::coefIdentifiability(pop, P(sim)$lower, P(sim)$upper)
  sim$spreadFitProfile <- attr(DE, "profile")
  if (!is.null(sim$spreadFitProfile)) {
    ident <- fireSenseUtils::identifiedInIsolation(ident, sim$spreadFitProfile)
    message("Identified in isolation (sign pinned by the population, and dropping it worsens the fit): ",
            paste(ident$coef[ident$identified], collapse = ", "),
            "\nNot identified in isolation: ", paste(ident$coef[!ident$identified], collapse = ", "))
  }
  sim$spreadFitIdentifiability <- ident

  inSample <- inSampleSizes(DE)
  if (!is.null(inSample)) {
    sim$spreadFitSizes <- inSample$sizes
    sim$spreadFitLinkSaturation <- fireSenseUtils::linkSaturation(attr(DE, "fitSims"))
  }
  sim
}

## Year folds: every other year, in year order, so each fold spans the whole period
cvFolds <- function(years) {
  fold <- integer(length(years))
  fold[order(years)] <- rep_len(1:2, length(years))
  fold
}

#' Fit one cross-validation fold's complement and score its held-out years
#'
#' The per-fold work shared by [crossValidateSpread()] (both folds, one job) and
#' [crossValidateSpreadOneFold()] (one fold, one job -- the `heldOutFold` parameter). The fit's
#' `runName` (and so its `Cache` key, see `fitSpread()`) is suffixed by `k`, so fold 1, fold 2 and
#' a full fit (plain `P(sim)$.runName`, no suffix) never share a cache entry.
#'
#' @param sim a `simList`.
#' @param covs `mod$covsX1000`.
#' @param fold integer vector, one element per year in `names(covs$historicalFires)`, from `cvFolds()`.
#' @param k integer; the fold (1 or 2) to hold out.
#' @return list: `sims`, this fold's simulated held-out years (`fireSenseUtils::simulateFireSizes()`), with
#'   `fold`; and `fit`, the fold's fit as a ledger row (`spreadFitLedgerRow()`) with all `simulateMembers` members.
fitAndScoreFold <- function(sim, covs, fold, k) {
  yearLists <- c("annualDTx1000", "fireBufferedListDT", "historicalFires")
  years <- names(covs$historicalFires)
  fitCovs <- heldCovs <- covs
  fitCovs[yearLists] <- lapply(covs[yearLists], function(x) x[years[fold != k]])
  heldCovs[yearLists] <- lapply(covs[yearLists], function(x) x[years[fold == k]])
  DE <- fitSpread(sim, fitCovs, runName = paste0(P(sim)$.runName, "_cvFold", k), diagnostics = FALSE)
  best <- bestParamSets(DE, names(P(sim)$lower), n = max(1L, P(sim)$simulateMembers))
  s <- Cache(fireSenseUtils::simulateFireSizes, pop = best$params,
             fnArgs = spreadObjFunArgs(sim, heldCovs),
             .functionName = paste0("simulateHeldOut_", P(sim)$.runName, "_cvFold", k))
  ## the held-out years only: observed against simulated burning from the other fold's fit
  spreadFitValidationFigures(sim, as.matrix(best$params)[1L, ], heldCovs, paste0(P(sim)$.runName, "_cvFold", k, "_heldOut"))
  fit <- spreadFitLedgerRow(sim, length(DE), best$objFunVal, addFixedParsToLedger(best$params, fixedMaxAsymptote(sim)))
  list(sims = data.table(fold = k, s), fit = fit,
       fitYears = years[fold != k], heldOutYears = years[fold == k])
}

#' Two-fold cross-validation of the spread fit
#'
#' Fits the model to every other year and simulates the held-out years from the `simulateMembers`
#' best members of that fit, then the same the other way round. Uses the
#' same objective settings as the `run` event. Writes nothing to the ledger.
#'
#' @param sim a `simList`.
#' @param covs `mod$covsX1000`.
#' @return list: `sims` (from `fireSenseUtils::simulateFireSizes()`, with `fold`) and `score` (from
#'   `fireSenseUtils::scoreFireSizes()` on both folds together, so every year is predicted once).
crossValidateSpread <- function(sim, covs) {
  years <- names(covs$historicalFires)
  fold <- cvFolds(years)
  sims <- lapply(sort(unique(fold)), function(k) fitAndScoreFold(sim, covs, fold, k)$sims)
  sims <- rbindlist(sims)
  list(sims = sims, score = fireSenseUtils::scoreFireSizes(sims))
}

#' One cross-validation fold, run on its own (`heldOutFold`)
#'
#' Fits fold `k`'s complement and scores fold `k`'s held-out years only -- the other fold is never
#' run. Used by the `heldOutFold` parameter so the two folds can be separate jobs.
#'
#' @param sim a `simList`.
#' @param covs `mod$covsX1000`.
#' @param k integer; the fold (1 or 2) to hold out.
#' @return list: `sims` (this fold only), `score` (from `fireSenseUtils::scoreFireSizes()`), `fit` (see
#'   `fitAndScoreFold()`), `heldOutFold`, `fitYears` and `heldOutYears` (which fold, and its years), and the `formula` and `link` a prediction with `fit` needs.
crossValidateSpreadOneFold <- function(sim, covs, k) {
  years <- names(covs$historicalFires)
  fold <- cvFolds(years)
  res <- fitAndScoreFold(sim, covs, fold, k)
  list(sims = res$sims, score = fireSenseUtils::scoreFireSizes(res$sims), fit = res$fit,
       heldOutFold = k, fitYears = res$fitYears, heldOutYears = res$heldOutYears,
       formula = sim$fireSense_spreadFormula, link = P(sim)$link)
}

## The objective's arguments for simulating `covs`' years; the likelihood options do not matter, the
## escape rule does (the fit simulates every fire from its escape size)
spreadObjFunArgs <- function(sim, covs) {
  linkArgs <- spreadLinkArgs(sim, forKey = TRUE)
  args <- list(landscape = sim$rasterToMatch,
       annualDTx1000 = covs$annualDTx1000, nonAnnualDTx1000 = covs$nonAnnualDTx1000,
       fireBufferedListDT = covs$fireBufferedListDT, historicalFires = covs$historicalFires,
       formulaToFit = sim$fireSense_spreadFormula, covMinMax = sim$covMinMax_spread,
       tests = P(sim)$DEoptimTests, maxFireSpread = P(sim)$maxFireSpread,
       objFunCoresInternal = P(sim)$objFunCoresInternal, Nreps = P(sim)$objfunFireReps,
       mutuallyExclusive = P(sim)$mutuallyExclusiveCols, doAssertions = FALSE, verbose = 0,
       link = linkArgs$link, escapeSizeHa = escapeSizeHaOrNULL(P(sim)$escapeSizeHa),
       jumpTries = P(sim)$jumpTries, jumpMeanDist = P(sim)$jumpMeanDist)
  ## the fit's centre and climate reference, not the held-out years': assigning NULL adds nothing, so without
  ## an intercept (or with the default spreadLink) the arguments (and the cache key of the simulation that
  ## holds them) are what they were. The link's arguments are only those its cache key has (`powerLawOmitArgs()`).
  args$covCentre <- sim$covCentre_spread
  args$climateRef <- sim$climateRef_spread
  args <- c(args, linkArgs[names(linkArgs) != "link"])
  ## a whole-landscape fit simulates on the whole landscape (which the objective refuses with `penaliseRunaways`, so the fit's
  ## setting, FALSE: checkWholeLandscapeSpread()); a buffered fit adds nothing, as above
  whole <- isTRUE(P(sim)$wholeLandscapeSpread)
  args$wholeLandscape <- if (whole) TRUE
  args$penaliseRunaways <- if (whole) P(sim)$penaliseRunaways
  args
}
