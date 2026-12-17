test_that("renameSppLayers uses the plot column and keeps unmatched names", {
  sppEquiv <- data.table::data.table(LandR = c("Pice_mar", "Pinu_ban"),
                                     EN_generic_full = c("Black spruce", "Jack pine"))
  r <- terra::rast(nrows = 2, ncols = 2, nlyrs = 3, vals = 1)
  names(r) <- c("Pice_mar", "Pinu_ban", "Unknown")
  out <- renameSppLayers(r, sppEquiv, "LandR", "EN_generic_full")
  expect_identical(names(out), c("Black spruce", "Jack pine", "Unknown"))
  expect_identical(names(renameSppLayers(r, sppEquiv, "LandR", "LandR")), names(r))
})
