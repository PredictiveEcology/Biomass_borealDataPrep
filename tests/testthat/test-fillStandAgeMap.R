## makeAndCleanInitialCohortData() imputes an age for each cohort of a pixel with no input stand
## age, but only in the cohort tables: sim$standAgeMap kept NA there, so a project reading stand
## age (e.g. as time since fire) from it got NA in pixels that start with cohorts.
## fillStandAgeMap() gives those cells one age from the pixel's cohorts (P(sim)$standAgeMapWeight).

## standAgeMap on a 3 x 4 grid, as a file with an integer datatype (the module's input is usually
## read from a file). Cell 1 has an input age; cells 2, 3, 4 and 7 have none and have cohorts, of
## different ages in 2, 4 and 7; cell 5 has an input age but younger cohorts (e.g. a pixel in
## sim$imputedPixID); cell 6 has no input age and no cohorts.
testAgeMap <- function(dir) {
  r <- terra::rast(nrows = 3, ncols = 4, xmin = 0, xmax = 1000, ymin = 0, ymax = 750,
                   crs = "EPSG:3978")
  terra::values(r) <- c(50, NA, NA, NA, 80, NA, NA, 20, 30, 40, 60, 70)
  f <- file.path(dir, "standAgeMap.tif")
  terra::writeRaster(r, f, datatype = "INT2U")
  r <- terra::rast(f)
  attr(r, "imputedPixID") <- c(5L, 7L)
  r
}

## pixel 2: weighted (30 * 300 + 75 * 100 + 41 * 600) / 1000 = 41.1; pixel 4: no biomass;
## pixel 7: weighted 34.5, which rounds half up to 35 (round() gives 34, the decade floor 30)
testCohorts <- function() {
  data.table::data.table(
    pixelIndex = c(1L, 1L, 2L, 2L, 2L, 3L, 4L, 4L, 5L, 5L, 7L, 7L),
    age = c(50L, 50L, 30L, 75L, 41L, 12L, 3L, 7L, 20L, 35L, 30L, 39L),
    B = c(100L, 200L, 300L, 100L, 600L, 500L, 0L, 0L, 400L, 400L, 100L, 100L)
  )
}

test_that("fillStandAgeMap() gives cells with no input age their oldest cohort's age by default", {
  sam <- testAgeMap(withr::local_tempdir())
  before <- terra::values(sam, mat = FALSE)
  ## imputedPixID here is sim$imputedPixID: cell 5 has cohorts and an input age, cell 7 none
  out <- expect_message(
    fillStandAgeMap(sam, testCohorts(), imputedPixID = c(5L, 7L)),
    paste("4 pixels with no input age take the age of the oldest cohort;",
          "1 pixel in imputedPixID that has cohorts and an input age keeps it"),
    fixed = TRUE
  )

  expect_equal(terra::values(out, mat = FALSE), c(50, 75, 12, 7, 80, NA, 39, 20, 30, 40, 60, 70))
  expect_true(terra::compareGeom(out, sam, stopOnError = FALSE))
  expect_identical(terra::datatype(out), terra::datatype(sam))
  ## the filled cells are marked imputed, once each
  expect_setequal(attr(out, "imputedPixID"), c(2L, 3L, 4L, 5L, 7L))
  expect_false(anyDuplicated(attr(out, "imputedPixID")) > 0)
  ## the input raster is not modified
  expect_identical(terra::values(sam, mat = FALSE), before)
  expect_identical(attr(sam, "imputedPixID"), c(5L, 7L))
})

test_that("fillStandAgeMap(weight = \"biomass\") gives the biomass-weighted mean age, in whole years", {
  sam <- testAgeMap(withr::local_tempdir())
  out <- expect_message(fillStandAgeMap(sam, testCohorts(), weight = "biomass"),
                        "4 pixels with no input age take the biomass-weighted mean age", fixed = TRUE)
  ## pixel 4's cohorts have no biomass: the oldest cohort's age
  expected <- c(50, 41, 12, 7, 80, NA, 35, 20, 30, 40, 60, 70)
  expect_equal(terra::values(out, mat = FALSE), expected)
  expect_identical(terra::datatype(out), terra::datatype(sam))
  expect_setequal(attr(out, "imputedPixID"), c(2L, 3L, 4L, 5L, 7L))
  ## case does not matter, as in LandR::standAgeMapGenerator()
  out2 <- suppressMessages(fillStandAgeMap(sam, testCohorts(), weight = "Biomass"))
  expect_equal(terra::values(out2, mat = FALSE), expected)

  expect_error(fillStandAgeMap(sam, testCohorts()[, -"B"], weight = "biomass"), "column 'B'")
})

test_that("checkStandAgeMapWeight() takes NA or \"biomass\" and stops on anything else", {
  expect_identical(checkStandAgeMapWeight(NA_character_), NA_character_)
  expect_identical(checkStandAgeMapWeight(NA), NA_character_)
  expect_identical(checkStandAgeMapWeight("BIOMASS"), "biomass")
  expect_error(checkStandAgeMapWeight("max"), "standAgeMapWeight")
  expect_error(checkStandAgeMapWeight(c(NA, "biomass")), "standAgeMapWeight")
  expect_error(checkStandAgeMapWeight(NULL), "standAgeMapWeight")
  sam <- testAgeMap(withr::local_tempdir())
  expect_error(fillStandAgeMap(sam, testCohorts(), weight = "mean"), "standAgeMapWeight")
})

test_that("fillStandAgeMap() leaves the map as it is when no cell needs an age", {
  sam <- testAgeMap(withr::local_tempdir())
  cohorts <- data.table::data.table(pixelIndex = c(1L, 5L, 8L), age = c(50L, 20L, 10L))
  out <- expect_message(fillStandAgeMap(sam, cohorts), "0 pixels with no input age take", fixed = TRUE)
  expect_identical(terra::values(out, mat = FALSE), terra::values(sam, mat = FALSE))
  expect_identical(attr(out, "imputedPixID"), c(5L, 7L))
  ## one pixel: singular
  expect_message(fillStandAgeMap(sam, data.table::data.table(pixelIndex = 2L, age = 5L)),
                 "1 pixel with no input age takes", fixed = TRUE)
})

## rasterToMatch_biomassParam is 6 x 10 cells; rasterToMatch is the 4 x 5 window in its rows 2-5
## and columns 3-7, as in test-inFirePerimeters.R. Cohort pixelIndex is on rasterToMatch.
test_that("fillStandAgeMap() maps renumbered pixels back to standAgeMap's cells", {
  bp <- terra::rast(nrows = 6, ncols = 10, xmin = 0, xmax = 2400, ymin = 0, ymax = 1440,
                    crs = "EPSG:3978", vals = 100)
  bp[c(13, 17, 24)] <- NA
  rtm <- terra::rast(nrows = 4, ncols = 5, xmin = 480, xmax = 1680, ymin = 240, ymax = 1200,
                     crs = "EPSG:3978", vals = 1)
  idx <- terra::crop(terra::setValues(bp, seq_len(terra::ncell(bp))), rtm)
  map <- data.table::data.table(pixelIndex = terra::values(idx, mat = FALSE),
                                newPixelIndex = seq_len(terra::ncell(idx)))
  expect_equal(map$pixelIndex[c(1, 5, 7)], c(13, 17, 24))

  ## new 1 (old 13) has cohorts aged 15 and 40; new 7 (old 24) one aged 9; old 17 (new 5) none
  cohorts <- data.table::data.table(pixelIndex = c(1L, 1L, 7L), age = c(15L, 40L, 9L))
  out <- suppressMessages(fillStandAgeMap(bp, cohorts, pixelIndexMap = map))
  v <- terra::values(out, mat = FALSE)
  expect_identical(v[c(13, 17, 24)], c(40, NA, 9))
  ## every other cell is unchanged, including the cells the new indices name on this grid
  expect_identical(v[-c(13, 17, 24)], rep(100, terra::ncell(bp) - 3))
  ## the filled cells are marked by their cell numbers on this grid, not the cohorts' indices
  expect_setequal(attr(out, "imputedPixID"), c(13, 24))

  expect_error(fillStandAgeMap(bp, data.table::data.table(pixelIndex = 99L, age = 1L),
                               pixelIndexMap = map),
               "not in pixelIndexMap")
})

test_that("createBiomass_coreInputs() fills standAgeMap from the cohort ages before rounding", {
  exprs <- parse(testthat::test_path("..", "..", "Biomass_borealDataPrep.R"), keep.source = FALSE)
  def <- Filter(function(x) is.call(x) && identical(x[[1]], as.name("<-")) &&
                  identical(x[[2]], as.name("createBiomass_coreInputs")), exprs)
  stmts <- as.list(body(eval(def[[1]][[3]])))
  at <- function(pattern) {
    which(vapply(stmts, function(s) any(grepl(pattern, deparse(s), fixed = TRUE)), logical(1)))
  }
  ## start ages are copied before makeCohortDataFiles() rounds ages to pixelGroupAgeClass, and
  ## standAgeMap is filled from the cohorts it keeps, with the parameter's rule
  starts <- at("cohortStartAges <- pixelCohortData")
  rounds <- at("makeCohortDataFiles(")
  fills <- at("sim$standAgeMap <- fillStandAgeMap(")
  expect_length(starts, 1L)
  expect_length(rounds, 1L)
  expect_length(fills, 1L)
  expect_lt(starts, rounds)
  expect_gt(fills, at("pixelCohortData <- cohortDataFiles$pixelCohortData"))
  expect_match(paste(deparse(stmts[[fills]]), collapse = ""), "P(sim)$standAgeMapWeight", fixed = TRUE)
  ## a bad value stops before the slow steps
  expect_length(at("checkStandAgeMapWeight(P(sim)$standAgeMapWeight)"), 1L)
  expect_lt(at("checkStandAgeMapWeight(P(sim)$standAgeMapWeight)"), at("makePixelTable("))

  md <- SpaDES.core::moduleMetadata(module = moduleName, path = modulePath)
  i <- match("standAgeMapWeight", md$parameters$paramName)
  expect_identical(md$parameters$default[[i]], NA_character_)
  ## a plain NA from a user passes SpaDES.core's class check
  expect_identical(md$parameters$paramClass[[i]], c("character", "logical"))
})
