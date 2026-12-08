## The class-240 step is gated by the map's legend: Canada LCC (NTEMS/SCANFI) codes run it; any
## other code stops loudly instead of skipping silently. SCANFI v3 burn scars (60) reach this module
## as 240 (LandR >= 1.2.0.9072), so a 60 stops too.
test_that("a Canada LCC map with 240 resolves", {
  expect_true(resolveLCCStep(c(0, 20, 31, 40, 81, 210, 240, NA), 240, FALSE))
  expect_true(resolveLCCStep(c(50, 240, 840), c(240, 840), FALSE))
})

test_that("a burn scar (60) stops, pointing to LandR", {
  expect_error(resolveLCCStep(c(60, 210, 240), 240, FALSE), "older than 1.2.0.9072")
})

test_that("every code LandR's SCANFI v3 crosswalk can leave in rstLCC is in the legend", {
  ## 60 is relabelled to 240 by LandR::.applyForestLand(); everything else must pass
  lcc <- setdiff(na.omit(LandR::scanfiV3ToCanadaLCC$lcc), 60)
  expect_true(resolveLCCStep(c(lcc, 240), 240, FALSE))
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
