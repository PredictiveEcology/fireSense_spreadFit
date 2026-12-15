## A Gaussian-process emulator of the spread objective, used to choose DEoptim's starting population
## (`initialPopMethod = "emulator"`). The search itself (`emulateObjective()` and its helpers) is in the spreadEmulator
## package, so other modules can use it; this file runs it on the spread objective. Ported from the 2026-10-25/26 prototype (ELFs 6.6.1, 6.6.2, 6.3.1, 6.1.2):
## ~1,000 real evaluations found sets whose DEoptim population then reached, within 16 generations, a median the
## unseeded fit needed 249 generations for (6.3.1). The emulator knows nothing about the covariates or the link: it
## sees only `lower`/`upper` (named) and a function that evaluates parameter sets.

#' The objective's arguments, from the fit's `runDEoptim()` arguments
#'
#' What `runDEoptim()` hands `fireSenseUtils::.objfunSpreadFit()`: its arguments that the objective also has, plus
#' `doAssertions` (its `doObjFunAssertions`) and `fitYearSpreadSD` and `fitFireSpreadSD` (whether `lower` has `yearSpreadSD`, `fireSpreadSD`), and the
#' buffer edges it adds to `fireBufferedListDT` before the fit (`fireSenseUtils::addBufferEdge()`).
#'
#' @param deArgs named list, the arguments `fitSpread()` gives `runDEoptim()`.
#' @return a named list of arguments to `.objfunSpreadFit()` (all but `par`).
emulatorObjectiveArgs <- function(deArgs) {
  fn <- fireSenseUtils::.objfunSpreadFit
  args <- deArgs[intersect(names(deArgs), setdiff(names(formals(fn)), "..."))]
  args$fireBufferedListDT <- fireSenseUtils::addBufferEdge(deArgs$fireBufferedListDT, deArgs$landscape)
  args$doAssertions <- deArgs$doObjFunAssertions
  ## the random effects of the fit's bounds, as runDEoptim() gives them (`fitFireSpreadSD` only when fitted, so the
  ## other fits' emulator keys are what they were)
  re <- fireSenseUtils::spreadRandomEffectArgs(deArgs$lower, deArgs$wholeLandscape)
  args[names(re)] <- re
  args$verbose <- 0
  args
}

## The objective's data: shipped to the workers once, as runDEoptim() ships them (clusterSetup(objsNeeded)), not
## sent with each evaluation
emulatorDataArgs <- c("landscape", "annualDTx1000", "nonAnnualDTx1000", "fireBufferedListDT", "historicalFires")

#' Run the emulator on the fit's objective, on a cluster built as the fit's is
#'
#' With `cores`, the evaluations run on a cluster from `clusters::clusterSetup()`, asked for `nCoresNeeded` workers
#' on `cores` (booked in clusters' reservations, so other fits see it), with the objective's data shipped once; the
#' cluster is stopped and its booking released when this function returns, as `runDEoptim()`'s is. Without `cores`
#' (`NULL` or `NA`) the evaluations run here, one at a time.
#'
#' @param objArgs `emulatorObjectiveArgs()`.
#' @param lower,upper the bounds, named.
#' @param NP integer; the starting population's size.
#' @param control list; see `spreadEmulator::emulatorDefaults()`.
#' @param seed integer.
#' @param cores,nCoresNeeded,libPath,logPath,runName as for the fit (`runDEoptim()`).
#' @return the `spreadEmulator::emulateObjective()` list.
emulatorStartPopulation <- function(objArgs, lower, upper, NP, control, seed,
                                    cores = NULL, nCoresNeeded = NP, libPath = .libPaths(), logPath = tempdir(),
                                    runName = "") {
  ctl <- spreadEmulator::emulatorControlOf(control)
  withObjectiveCluster(objArgs, cores = cores, nCoresNeeded = nCoresNeeded, libPath = libPath, logPath = logPath,
                       runName = paste0("emulator_", runName), FUN = function(cl) {
    if (!is.null(cl) && is.null(ctl$batchSize)) ctl$batchSize <- length(cl)
    message("fireSense_spreadFit: emulator search for the starting population (", length(lower), " parameters, ",
            if (is.null(cl)) "evaluated here" else paste(length(cl), "workers"), ", between lower and upper; on a log1p ",
            "scale: ", paste(spreadEmulator::emulatorSpace(lower, upper, ctl$logSpanMin)$logPars, collapse = ", "), ")")
    spreadEmulator::emulateObjective(emulatorEvaluator(objArgs, cl), lower, upper, NP, ctl, seed)
  })
}

#' Run code on a cluster that holds the spread objective's data, built as the fit's is
#'
#' With `cores`, a cluster from `clusters::clusterSetup()`, asked for `nCoresNeeded` workers on `cores` (booked in
#' clusters' reservations, so other fits see it), with the objective's data (`emulatorDataArgs` of `objArgs`) shipped
#' once. `FUN(cl)` runs on it, and the cluster is stopped and its booking released when this function returns, as
#' `runDEoptim()`'s is (`clusterSetup()` ties that to its caller). Without `cores` (`NULL` or `NA`) `FUN(NULL)` runs
#' here, and the objective's data must go with each evaluation's arguments. Used by the emulator
#' ([emulatorStartPopulation()]) and the profile of a ledger fit ([profileLedgerFit()]).
#'
#' @param objArgs `emulatorObjectiveArgs()`.
#' @param cores,nCoresNeeded,libPath,logPath as for the fit (`runDEoptim()`).
#' @param runName character; labels the cluster's log and its booking.
#' @param FUN a function of the cluster (or `NULL`).
#' @return what `FUN` returns.
withObjectiveCluster <- function(objArgs, cores, nCoresNeeded, libPath = .libPaths(), logPath = tempdir(),
                                 runName = "", FUN) {
  if (isTRUE(is.na(cores)) || is.null(cores)) return(FUN(NULL))
  withr::local_options(clusters.workerMemoryGB =
                         getOption("clusters.workerMemoryGB", fireSenseUtils::spreadFitWorkerMemoryGB))
  shipped <- list2env(objArgs[emulatorDataArgs])
  built <- clusters::clusterSetup(messagePrefix = paste0(runName, "_"), cores = cores,
                                  nCoresNeeded = nCoresNeeded, libPath = libPath, logPath = logPath,
                                  objsNeeded = as.list(emulatorDataArgs),
                                  pkgsNeeded = c("data.table", "fireSenseUtils"), envir = shipped,
                                  runName = runName)
  FUN(built$cluster)
}

## Evaluates parameter sets (rows) once each with fireSenseUtils::rescorePopulation(), on `cl` (whose workers hold
## the data) or here (the data go with the arguments)
emulatorEvaluator <- function(objArgs, cl = NULL) {
  fnArgs <- objectiveFnArgs(objArgs, cl)
  function(P, seed) {
    if (!is.null(cl)) cl <- clusters::currentCluster(cl)
    fireSenseUtils::rescorePopulation(P, fn = fireSenseUtils::.objfunSpreadFit, reps = 1L, cl = cl,
                                      seed = seed, fnArgs = fnArgs)$value
  }
}

## The objective's arguments for each evaluation: all of `objArgs` here, or without the data the workers of `cl` hold
objectiveFnArgs <- function(objArgs, cl) {
  if (is.null(cl)) objArgs else objArgs[setdiff(names(objArgs), emulatorDataArgs)]
}

## The emulator's code, for the Cache key of its result: Cache() digests the arguments, not the functions they reach.
## Every function of this module that emulatorStartPopulation() reaches, and every function of spreadEmulator that
## emulateObjective() reaches, found as objectiveBodies() finds the objective's; by name, sorted
emulatorBodies <- function() {
  bodiesOf <- function(fns, env) stats::setNames(lapply(fns, function(f) deparse(get(f, envir = env, mode = "function"))), fns)
  out <- c(bodiesOf(calleesOf("emulatorStartPopulation", environment(emulatorStartPopulation)), environment(emulatorStartPopulation)),
           bodiesOf(calleesOf("emulateObjective", asNamespace("spreadEmulator")), asNamespace("spreadEmulator")))
  out[sort(names(out))]
}

#' Whether this fit starts from the emulator
#'
#' `initialPopMethod = "emulator"`, unless the `initialpop` parameter is set (it wins) or there are more parameters
#' than `emulatorMaxParams` (a GP in that many dimensions needs more evaluations than the search saves); each
#' fallback says so and the fit starts as with `"calibration"`.
#'
#' @param Par the module's parameters, `P(sim)`.
#' @param nPar integer; the number of fitted parameters, `length(lower)`.
#' @return logical.
useEmulator <- function(Par, nPar) {
  if (!Par$initialPopMethod %in% c("calibration", "emulator"))
    stop("fireSense_spreadFit: initialPopMethod must be 'calibration' or 'emulator'; got ",
         dQuote(Par$initialPopMethod, FALSE), call. = FALSE)
  if (Par$initialPopMethod != "emulator") return(FALSE)
  if (!is.null(Par$initialpop)) {
    message("fireSense_spreadFit: initialpop is set, so the emulator is not run")
    return(FALSE)
  }
  if (nPar > Par$emulatorMaxParams) {
    message("fireSense_spreadFit: ", nPar, " parameters is more than emulatorMaxParams (", Par$emulatorMaxParams,
            "); starting as with initialPopMethod = 'calibration'")
    return(FALSE)
  }
  TRUE
}
