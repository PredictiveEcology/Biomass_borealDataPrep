## The class-240 step must not depend on which other codes the land-cover map holds.
## SCANFI v3 maps have code 60 (burn scars); with one such pixel the step used to be skipped.
test_that("class 240 resolves whatever other codes (60) the map holds; the map is not an input", {
  expect_true(resolveLCCStep(240, landis = FALSE, haveSpeciesLayers = TRUE))
  expect_true(resolveLCCStep(c(240, 840), landis = FALSE, haveSpeciesLayers = TRUE))
})

test_that("the step is off for landis or when no classes are to be replaced", {
  expect_false(resolveLCCStep(240, landis = TRUE, haveSpeciesLayers = TRUE))
  expect_false(resolveLCCStep(integer(0), landis = FALSE, haveSpeciesLayers = TRUE))
  expect_false(resolveLCCStep(NULL, landis = NULL, haveSpeciesLayers = FALSE))
})

test_that("wanted but unable to run is an error, not a silent skip", {
  expect_error(resolveLCCStep(240, landis = FALSE, haveSpeciesLayers = FALSE), "species layers")
})
