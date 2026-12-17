#' Rename species layers using another `sppEquiv` column
#'
#' @param x a `SpatRaster` whose layer names are in `sppEquiv[[fromCol]]`.
#' @param sppEquiv the `sppEquiv` `data.table`.
#' @param fromCol,toCol columns of `sppEquiv`: the current naming convention and the wanted one.
#' @return `x`, with layers renamed; a layer with no match keeps its name.
#' @noRd
renameSppLayers <- function(x, sppEquiv, fromCol, toCol) {
  nms <- names(x)
  newNms <- LandR::equivalentName(nms, sppEquiv, toCol, searchColumn = fromCol)
  names(x) <- ifelse(is.na(newNms), nms, newNms)
  x
}
