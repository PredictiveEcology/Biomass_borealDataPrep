## Does the class-240 step (typing from species cover, convertUnwantedLCC(), the inferred-pixel
## bookkeeping) run? It runs whenever there are classes to replace and the module is not
## following LANDIS. What other codes the land-cover map holds does not matter: a code the module
## does not know (e.g. 60, "Burn scars", in SCANFI v3 maps) is not a reason to skip the step,
## and skipping silently left every class-240 pixel unresolved and fed it into estimation.
## If the step is wanted but cannot run, stop rather than skip.
resolveLCCStep <- function(classesToReplace, landis, haveSpeciesLayers) {
  resolve <- !isTRUE(landis) && length(classesToReplace) > 0
  if (resolve && !isTRUE(haveSpeciesLayers)) {
    stop("LCCClassesToReplaceNN is ", paste(classesToReplace, collapse = ", "),
         " but there are no species layers to resolve those land-cover classes from.")
  }
  resolve
}
