## deriveCovMinMax(): the ranges that rescale covariates, in the fit and again in prediction.
## Fuel biomass columns get the FIXED range fireSenseUtils::fuelLinearRange, c(0, 1e4), so rescaling is
## biomass / 1e4 in every polygon and every predicted year; a data-derived maximum would differ between
## polygons and would have to be the fitted polygon's, forever. 0/1 indicators are always c(0, 1); every
## other covariate (climate, any other continuous column) gets c(0, fireSenseUtils::powerOf10Scale(data)): no table
## of variables, and not the data's min and max.

dt <- data.table::data.table

test_that("fuel columns get the fixed range, indicators c(0, 1); climate and the rest get the power of 10 of their data", {
  nonAnnual <- list(a = dt(pixelID = 1:3, class1 = c(0, 300, 22601), class2 = c(40, 0, 9000), nf = c(0, 0.4, 0.8)))
  annual <- list(year2001 = dt(pixelID = 1:2, CMDsm = c(10, 40), youngAge = c(0, 1)))
  out <- deriveCovMinMax(annual, nonAnnual, fuelCols = c("class1", "class2"))
  expect_identical(as.list(out),
                   list(class1 = c(0, 1e4), class2 = c(0, 1e4), nf = c(0, 0.1),
                        CMDsm = c(0, 10), youngAge = c(0, 1)))
})

test_that("the fuel range is fixed, whatever the biomass in the data", {
  annual <- list(year2001 = dt(pixelID = 1:2, CMDsm = c(1, 2)))
  low  <- deriveCovMinMax(annual, list(a = dt(pixelID = 1:2, class1 = c(5, 50))), fuelCols = "class1")
  high <- deriveCovMinMax(annual, list(a = dt(pixelID = 1:2, class1 = c(3000, 76308))), fuelCols = "class1")
  expect_identical(low$class1, c(0, 1e4))
  expect_identical(high$class1, c(0, 1e4))
  expect_identical(low$class1, fireSenseUtils::fuelLinearRange)
})

test_that("only the columns named as fuel get the fixed range", {
  nonAnnual <- list(a = dt(pixelID = 1:2, class1 = c(2, 500), other = c(3, 4)))
  annual <- list(year2001 = dt(pixelID = 1:2, CMDsm = c(1, 2)))
  out <- deriveCovMinMax(annual, nonAnnual, fuelCols = "class1")
  expect_identical(out$class1, c(0, 1e4))
  expect_identical(out$other, c(0, 1))
})

test_that("non-annual ranges span every list element, and pixelID, buffer and ids are never covariates", {
  nonAnnual <- list(a = dt(pixelID = 1:2, nf = c(0.2, 0.3)), b = dt(pixelID = 3:4, nf = c(0.1, 0.7)))
  annual <- list(year2001 = dt(pixelID = 1:2, buffer = 1L, ids = 5L, CMDsm = c(10, 40)),
                 year2002 = dt(pixelID = 3:4, buffer = 0L, ids = 6L, CMDsm = c(5, 12)))
  out <- deriveCovMinMax(annual, nonAnnual, fuelCols = character())
  expect_identical(names(out), c("nf", "CMDsm"))
  expect_identical(out$nf, c(0, 0.1))
})

test_that("column order is the non-annual table's, then the annual one's", {
  nonAnnual <- list(a = dt(pixelID = 1:2, nf = c(0, 0.5), class2 = c(2, 3), class1 = c(1, 9)))
  annual <- list(year2001 = dt(pixelID = 1:2, youngAge = c(0, 1), CMDsm = c(1, 2)))
  expect_identical(names(deriveCovMinMax(annual, nonAnnual, fuelCols = c("class1", "class2"))),
                   c("nf", "class2", "class1", "youngAge", "CMDsm"))
})

test_that("an annual column missing from some years is filled, and an NA reaches the result", {
  ## spreadFitPrep() stops on an NA here; this is where it comes from
  nonAnnual <- list(a = dt(pixelID = 1:2, class1 = c(2, 3)))
  annual <- list(year2001 = dt(pixelID = 1:2, CMDsm = c(10, 40)),
                 year2002 = dt(pixelID = 1:2, CMDsm = c(5, 12), extra = c(1, 2)))
  out <- deriveCovMinMax(annual, nonAnnual, fuelCols = "class1",
                         fixedRange = list(extra = c(0, 5)))
  expect_identical(out$CMDsm, c(0, 10))
  expect_true(all(is.na(out$extra)))
})

## fixedRange: a covariate rescaled the same way in every polygon
test_that("a fixed range replaces the automatic range, for the covariates named and no others", {
  nonAnnual <- list(a = dt(pixelID = 1:2, nf = c(0, 0.5)))
  wet <- list(year2001 = dt(pixelID = 1:2, CMDsm = c(0, 104), youngAge = c(0, 1)))
  dry <- list(year2001 = dt(pixelID = 1:2, CMDsm = c(35, 297), youngAge = c(0, 1)))
  fx <- list(CMDsm = c(0, 100), notACovariate = c(0, 5))
  a <- deriveCovMinMax(wet, nonAnnual, fuelCols = character(), fixedRange = fx)
  b <- deriveCovMinMax(dry, nonAnnual, fuelCols = character(), fixedRange = fx)
  expect_identical(a$CMDsm, c(0, 100)); expect_identical(b$CMDsm, c(0, 100))   # same in both polygons
  expect_identical(a$youngAge, c(0, 1)); expect_identical(a$nf, c(0, 0.1))     # others keep their automatic one
  expect_identical(names(a), c("nf", "CMDsm", "youngAge"))                     # nothing added
})

test_that("a fixed range that is not c(min, max) with max > min is refused", {
  ann <- list(year2001 = dt(pixelID = 1:2, CMDsm = c(1, 2))); na <- list(a = dt(pixelID = 1:2, nf = c(0, 0.5)))
  expect_error(deriveCovMinMax(ann, na, character(), fixedRange = list(CMDsm = c(100, 0))))
  expect_error(deriveCovMinMax(ann, na, character(), fixedRange = list(CMDsm = 100)))
})

## fuelColumns(): which non-annual columns are fuel biomass, judged on the log scale they arrive on.
test_that("fuelColumns(): a maximum above 1 marks fuel; indicators and proportions are not fuel", {
  nonAnnual <- list(a = dt(pixelID = 1:2, class1 = c(3.605, 9.2), nf = c(0, 0.8), youngAge = c(0, 1)),
                    b = dt(pixelID = 3:4, class1 = c(3.605, 3.605), nf = c(0.1, 0.2), youngAge = c(1, 1)))
  expect_identical(fuelColumns(nonAnnual), "class1")
})

test_that("fuelColumns(): a column exactly at 1 is not fuel, and pixelID never is", {
  expect_identical(fuelColumns(list(a = dt(pixelID = 100:101, cover = c(0.2, 1), fuel = c(3.605, 4)))), "fuel")
})

## a climate variable that nothing knows is scaled by its data: the same rule as the ignition data
test_that("a new climate covariate needs no table entry: c(0, power of 10 of its data), the same in every polygon", {
  nonAnnual <- list(a = dt(pixelID = 1:2, nf = c(0, 0.5)))
  annual <- list(year2001 = dt(pixelID = 1:2, CMDsm = c(10, 350), cumNewIndex = c(1, 2500), youngAge = c(0, 1)))
  out <- deriveCovMinMax(annual, nonAnnual, fuelCols = character())   # no longer stops
  expect_identical(out$CMDsm, c(0, 100))
  expect_identical(out$cumNewIndex, c(0, 1000))
  ## a polygon that never gets dry: the same power of 10, not its own range stretched over [0, 1]
  expect_identical(deriveCovMinMax(list(year2001 = dt(pixelID = 1:2, CMDsm = c(35, 297))), nonAnnual, character())$CMDsm, c(0, 100))
  ## a covariate list the module never had (any name), a negative-valued one (by its absolute maximum), an all-zero one
  odd <- list(year2001 = dt(pixelID = 1:2, Tmin = c(-25, 4), zero = c(0, 0)))
  out2 <- deriveCovMinMax(odd, nonAnnual, fuelCols = character())
  expect_identical(out2$Tmin, c(0, 10)); expect_identical(out2$zero, c(0, 1))
})

test_that("a covariate with a constant value is rescaled, not refused (the scale is a power of 10, never 0 wide)", {
  out <- deriveCovMinMax(list(year2001 = dt(pixelID = 1:3, CMDsm = c(10, 40, 50))),
                         list(a = dt(pixelID = 1:3, nf = c(0.3, 0.3, 0.3), other = c(0, 1, 2))), fuelCols = character())
  expect_identical(out$nf, c(0, 0.1))
})

## 0/1 indicators
test_that("youngAge, nfLCC_* and treedWetland are always c(0, 1), also when constant in the data", {
  nonAnnual <- list(a = dt(pixelID = 1:3, class1 = c(0, 300, 900), nfLCC_100 = c(1, 1, 1),
                           nfLCC_40_50 = c(0, 0.5, 1), treedWetland = c(0, 0, 0)))
  annual <- list(year2001 = dt(pixelID = 1:3, CMDsm = c(10, 40, 50), youngAge = c(0, 0, 0)))
  out <- deriveCovMinMax(annual, nonAnnual, fuelCols = "class1")
  for (cn in c("nfLCC_100", "nfLCC_40_50", "treedWetland", "youngAge")) expect_identical(out[[cn]], c(0, 1))
  ## a constant youngAge column no longer rescales to NaN
  x <- annual$year2001$youngAge * 1000
  expect_true(all(is.finite(fireSenseUtils::rescaleKnown2(x, 0, 1000, out$youngAge[1] * 1000, out$youngAge[2] * 1000))))
})

test_that("the split climate terms (spreadClimateSplit) are scaled by their own power of 10; a range given for the variable derives theirs", {
  annual <- list(year2001 = dt(pixelID = 1:2, Tmaxsm_yr = c(14, 15), Tmaxsm_dev = c(-1, 1), youngAge = c(0, 1)))
  out <- deriveCovMinMax(annual, list(a = dt(pixelID = 1:2, nf = c(0, 1))), fuelCols = character())
  expect_identical(out$Tmaxsm_yr, c(0, 10))
  expect_identical(out$Tmaxsm_dev, c(0, 1))
  ## a range given for the variable (the covFixedRange override) derives the split terms' ranges, and one for a term is kept
  out2 <- deriveCovMinMax(annual, list(a = dt(pixelID = 1:2, nf = c(0, 1))), fuelCols = character(),
                          fixedRange = list(Tmaxsm = c(0, 10), Tmaxsm_dev = c(-2, 2)))
  expect_identical(out2$Tmaxsm_yr, c(0, 10))
  expect_identical(out2$Tmaxsm_dev, c(-2, 2))
})

## fireSense_dataPrepFit's spreadClimateCurve adds `<var>_curve` columns to the annual covariates: a fixed range, 0 to half the variable's
test_that("a curve climate term is scaled by its own power of 10; a range given for the variable derives c(0, half its width)", {
  annual <- list(year2001 = dt(pixelID = 1:2, CMD = c(10, 40), CMD_curve = c(0, 25), youngAge = c(0, 1)))
  nonAnn <- list(a = dt(pixelID = 1:2, nf = c(0.1, 0.2)))
  expect_identical(deriveCovMinMax(annual, nonAnn, fuelCols = character())$CMD_curve, c(0, 10))
  expect_identical(deriveCovMinMax(annual, nonAnn, fuelCols = character(), fixedRange = list(CMD = c(0, 100)))$CMD_curve, c(0, 50))
})

test_that("the ledger row stores the curve k and s only when the fit has them", {
  rowSrc <- paste(readLines(file.path(moduleRoot, "R", "spreadFitLedgerRow.R"), warn = FALSE), collapse = "\n")
  expect_match(rowSrc, "if (!is.null(sim$climateCurvePars))", fixed = TRUE)
  expect_match(rowSrc, "df[[fireSenseUtils::spreadFitClimateCurveParsTxt]] <- I(list(sim$climateCurvePars))", fixed = TRUE)
})
