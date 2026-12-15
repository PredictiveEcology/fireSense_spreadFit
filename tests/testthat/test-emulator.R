## initialPopMethod = "emulator": a Gaussian-process emulator of the objective chooses DEoptim's starting population
## (prototype 2026-10-25/26: ELF 6.3.1 seeded reached in 16 generations the median the unseeded fit took 249 for).

test_that("with initialPopMethod = 'emulator' the emulator's points start DEoptim", {
  rec <- seededRun(params = list(initialPopMethod = "emulator"), mocks = emulatorMock)
  expect_false(is.null(rec$emu))
  call <- rec$calls[[1]]
  pop <- call$DEoptimControl$initialpop
  expect_identical(unname(pop[seq_len(nrow(rec$emuPop)), ]), unname(rec$emuPop))
  expect_identical(colnames(pop), names(rec$lower))
  ## the stopping rule is the one an unseeded fit gets
  expect_identical(call$convergence, clusters::deoptimConvergence(NULL))
  ## the population size and the cores are the fit's
  expect_identical(rec$emu$NP, fireSenseUtils::deoptimPopulationSize(length(rec$lower)))
  expect_identical(rec$emu$cores, call$cores)
  ## the objective the emulator evaluates is the fit's: the same arguments
  oa <- rec$emu$objArgs
  shared <- setdiff(intersect(names(oa), names(call)), "fireBufferedListDT")
  expect_true(all(c("formulaToFit", "covMinMax", "tests", "Nreps", "landscape", "link") %in% shared))
  for (nm in shared) expect_identical(oa[[nm]], call[[nm]], label = nm)
  expect_false("thresh" %in% names(oa))
  expect_false(any(c("itermax", "cores", "DEoptimControl", "lower") %in% names(oa)))
  expect_identical(oa$doAssertions, call$doObjFunAssertions)
  expect_identical(oa$fitYearSpreadSD, "yearSpreadSD" %in% names(rec$lower))
  expect_identical(oa$fireBufferedListDT, fireSenseUtils::addBufferEdge(call$fireBufferedListDT, call$landscape))
})

test_that("an emulator-started fit stops by the run's rule, as every fit does", {
  withr::local_options(clusters.deoptimConvergenceWindow = 300L, clusters.deoptimMinGenerations = 350L)
  rec <- seededRun(params = list(initialPopMethod = "emulator"), mocks = emulatorMock)
  expect_false(is.null(rec$emu))
  expect_identical(rec$calls[[1]]$convergence$window, 300L)
  expect_identical(rec$calls[[1]]$convergence$minGenerations, 350L)
})

test_that("a convergence parameter wins over the run's options for an emulator-started fit", {
  withr::local_options(clusters.deoptimConvergenceWindow = 300L, clusters.deoptimMinGenerations = 350L)
  rec <- seededRun(params = list(initialPopMethod = "emulator", convergence = list(window = 250L)),
                   mocks = emulatorMock)
  expect_identical(rec$calls[[1]]$convergence$window, 250L)
  expect_identical(rec$calls[[1]]$convergence$minGenerations, 350L)
})

test_that("initialPopMethod = 'calibration' (the default) is the fit as before: no emulator, the usual stopping rule", {
  rec <- seededRun(mocks = emulatorMock)
  expect_null(rec$emu)
  expect_identical(rec$calls[[1]]$convergence, clusters::deoptimConvergence(NULL))
  expect_null(rec$calls[[1]]$DEoptimControl$initialpop)
})

test_that("more parameters than emulatorMaxParams, or a given initialpop, start the fit as 'calibration' does", {
  rec <- seededRun(params = list(initialPopMethod = "emulator", emulatorMaxParams = 2L), mocks = emulatorMock)
  expect_null(rec$emu)
  expect_identical(rec$calls[[1]]$convergence, clusters::deoptimConvergence(NULL))
  expect_null(rec$calls[[1]]$DEoptimControl$initialpop)
  expect_message(expect_false(useEmulator(list(initialPopMethod = "emulator", emulatorMaxParams = 2L), 3L)),
                 "more than emulatorMaxParams")
  expect_true(useEmulator(list(initialPopMethod = "emulator", emulatorMaxParams = 18L), 3L))
  expect_false(useEmulator(list(initialPopMethod = "calibration", emulatorMaxParams = 18L), 3L))
  expect_error(useEmulator(list(initialPopMethod = "GP", emulatorMaxParams = 18L), 3L), "initialPopMethod")

  first <- seededRun()
  given <- passingSets(first$lower, first$upper)[3:1, , drop = FALSE]
  rec <- seededRun(params = list(initialPopMethod = "emulator", initialpop = given), mocks = emulatorMock)
  expect_null(rec$emu)
  expect_equal(unname(rec$calls[[1]]$DEoptimControl$initialpop[1:3, ]), unname(given))
})

## The search's own tests (emulateObjective() and its helpers) are in the spreadEmulator package.

test_that("the emulator's evaluations run on a cluster built by clusters::clusterSetup() from the fit's cores", {
  rec <- new.env()
  testthat::local_mocked_bindings(.package = "clusters", clusterSetup = function(...) {
    a <- list(...)
    rec$setup <- a
    rec$shipped <- mget(unlist(a$objsNeeded), envir = a$envir)
    list(cluster = list("w1", "w2", "w3"))
  })
  testthat::local_mocked_bindings(.package = "spreadEmulator", emulateObjective = function(evaluate, lower, upper, NP, control, seed) {
    rec$batchSize <- control$batchSize
    list(pop = NULL)
  })
  objArgs <- list(landscape = "L", annualDTx1000 = 1, nonAnnualDTx1000 = 2, fireBufferedListDT = 3,
                  historicalFires = 4, mutuallyExclusive = list(), tests = "adTest")
  lo <- c(a = 0); up <- c(a = 1)
  suppressMessages(emulatorStartPopulation(objArgs, lo, up, NP = 30L, control = list(), seed = 1L,
                                           cores = c("hostA", "hostB"), nCoresNeeded = 30L, runName = "toy"))
  expect_identical(rec$setup$cores, c("hostA", "hostB"))
  expect_identical(rec$setup$nCoresNeeded, 30L)
  expect_identical(rec$shipped, objArgs[emulatorDataArgs])
  expect_identical(rec$batchSize, 3L)                                   # one evaluation per worker per batch
  ## without cores, nothing is built and the evaluations run here
  rec$setup <- NULL
  suppressMessages(emulatorStartPopulation(objArgs, lo, up, NP = 30L, control = list(), seed = 1L, cores = NA))
  expect_null(rec$setup)
  expect_null(rec$batchSize)
})
