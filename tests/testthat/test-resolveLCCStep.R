## The class-240 step is gated by the map's legend: Canada LCC (NTEMS/SCANFI) codes, with 60
## (SCANFI v3 burn scars off forest land), run it; any other code stops loudly instead of skipping.
test_that("a map with 60 and 240 resolves", {
  expect_true(resolveLCCStep(c(0, 20, 31, 40, 60, 81, 210, 240, NA), 240, FALSE))
  expect_true(resolveLCCStep(c(60, 240, 840), c(240, 840), FALSE))
})

test_that("every code LandR's SCANFI v3 crosswalk can produce is in the legend", {
  expect_true(resolveLCCStep(c(na.omit(LandR::scanfiV3ToCanadaLCC$lcc), 240), 240, FALSE))
})

test_that("a code outside the legend stops and is named", {
  expect_error(resolveLCCStep(c(5, 34, 210, 240), 240, FALSE), "5, 34")
  expect_error(resolveLCCStep(1:39, 240, FALSE), "numeric\\(0\\)")
})

test_that("landis or no classes to replace gives FALSE, whatever the map holds", {
  expect_false(resolveLCCStep(c(5, 240), 240, TRUE))
  expect_false(resolveLCCStep(c(5, 240), integer(0), FALSE))
  expect_false(resolveLCCStep(c(5, 240), NULL, NULL))
})

test_that("the module's step is gated only by resolveLCCStep()", {
  src <- readLines(file.path("..", "..", "Biomass_borealDataPrep.R"))
  expect_equal(sum(grepl("resolveHere <-", src)), 1)
  expect_match(src[grep("resolveHere <-", src)], "resolveLCCStep\\(as.vector\\(sim\\$rstLCC\\)")
})
