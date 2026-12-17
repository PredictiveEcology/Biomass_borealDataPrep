#' Check `P(sim)$standAgeMapWeight`
#'
#' @param weight `NA` (age of the oldest cohort) or `"biomass"` (biomass-weighted mean age), in
#'   any case, as the `weight` of `LandR::standAgeMapGenerator()`.
#'
#' @return `NA_character_` or `"biomass"`; stops on any other value.
#' @noRd
checkStandAgeMapWeight <- function(weight) {
  ok <- length(weight) == 1L &&
    (is.na(weight) || (is.character(weight) && identical(tolower(weight), "biomass")))
  if (!isTRUE(ok)) {
    stop("P(sim)$standAgeMapWeight must be NA (the age of the oldest cohort) or \"biomass\" ",
         "(the biomass-weighted mean age of the cohorts); got ",
         paste(deparse(weight), collapse = ""), call. = FALSE)
  }
  if (is.na(weight)) NA_character_ else "biomass"
}

#' Fill missing stand ages from the cohorts each pixel starts with
#'
#' `LandR::makeAndCleanInitialCohortData()` imputes an age for each cohort of a pixel whose input
#' stand age is `NA`, but only in the cohort tables, so `standAgeMap` stayed `NA` there. The
#' cohorts of one such pixel get different ages (the default age model has species and cover
#' terms), so one age is taken from them:
#' - `weight = NA`: the age of the oldest cohort. Time since a stand-replacing fire is the age of
#'   the oldest cohort that regenerated after it.
#' - `weight = "biomass"`: the biomass-weighted mean age, rounded half up to whole years; the
#'   oldest cohort's age if no cohort has biomass.
#'
#' `LandR::standAgeMapGenerator()` takes the same two values but floors its result to the decade;
#' this does not. Cells with an input age, and cells with no cohorts, are not changed. The filled
#' cells are added to the map's `imputedPixID` attribute.
#'
#' @param standAgeMap `SpatRaster` on the `rasterToMatch_biomassParam` grid, whose
#'   `imputedPixID` attribute holds cell numbers of that grid. Its grid and datatype are kept.
#' @param cohorts `data.table` with one row per cohort the simulation starts with: `pixelIndex`,
#'   `age` (before rounding to `pixelGroupAgeClass`) and, for `weight = "biomass"`, `B`.
#' @param weight See `checkStandAgeMapWeight()`.
#' @param pixelIndexMap `NULL` if `pixelIndex` is on the `standAgeMap` grid. Otherwise a
#'   `data.table` with columns `pixelIndex` (on `rasterToMatch_biomassParam`) and
#'   `newPixelIndex` (on `rasterToMatch`), as built when subsetting to `studyArea`; see
#'   `inFirePerimeters()`.
#' @param imputedPixID optional pixel IDs on the `cohorts` grid (`sim$imputedPixID`: pixels with
#'   any imputation, not only of age), only to report how many of them have cohorts and an input
#'   age; those are left as they are.
#'
#' @return `standAgeMap` with the filled cells.
#' @noRd
fillStandAgeMap <- function(standAgeMap, cohorts, weight = NA_character_, pixelIndexMap = NULL,
                            imputedPixID = NULL) {
  weight <- checkStandAgeMapWeight(weight)
  if (is.na(weight)) {
    pixAge <- cohorts[, list(age = max(age)), by = "pixelIndex"]
  } else {
    if (is.null(cohorts[["B"]])) {
      stop("fillStandAgeMap(): weight = \"biomass\" needs column 'B' in cohorts")
    }
    pixAge <- cohorts[, list(oldest = max(age), sumB = sum(as.numeric(B)),
                             sumAgeB = sum(as.numeric(age) * B)), by = "pixelIndex"]
    pixAge[, age := data.table::fifelse(sumB > 0, LandR::asInteger(sumAgeB / sumB),
                                        LandR::asInteger(oldest))]
  }

  cells <- pixAge$pixelIndex
  if (!is.null(pixelIndexMap)) {
    cells <- pixelIndexMap$pixelIndex[match(cells, pixelIndexMap$newPixelIndex)]
    if (anyNA(cells)) {
      stop("fillStandAgeMap(): some pixelIndex values are not in pixelIndexMap$newPixelIndex")
    }
  }
  ## only these cells are read, not the whole map
  inputAge <- if (length(cells)) terra::extract(standAgeMap, cells)[[1]] else numeric(0)
  toFill <- is.na(inputAge) & !is.na(pixAge$age)

  nPix <- function(n, one, many) paste(n, if (n == 1) one else many)
  nFill <- sum(toFill)
  nKept <- sum(pixAge$pixelIndex %in% imputedPixID & !is.na(inputAge))
  message(cli::col_blue(
    "  standAgeMap: ",
    nPix(nFill, "pixel with no input age takes", "pixels with no input age take"), " ",
    if (is.na(weight)) "the age of the oldest cohort" else "the biomass-weighted mean age of the cohorts",
    if (!is.null(imputedPixID)) {
      paste0("; ", nPix(nKept, "pixel in imputedPixID that has cohorts and an input age keeps it",
                        "pixels in imputedPixID that have cohorts and an input age keep it"))
    }
  ))

  if (nFill > 0) {
    ## the attribute is on this map's grid: `cells`, not the cohorts' pixelIndex
    imputedPixIDAttr <- unique(c(attr(standAgeMap, "imputedPixID"), cells[toFill]))
    standAgeMap[cells[toFill]] <- pixAge$age[toFill]
    attr(standAgeMap, "imputedPixID") <- imputedPixIDAttr
  }
  standAgeMap
}
