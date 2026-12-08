## Does the class-240 step (typing from species cover, convertUnwantedLCC(), the inferred-pixel
## bookkeeping, the 80/81 wetland strata) run? It needs the Canada LCC legend of NTEMS and SCANFI,
## because it writes NTEMS treed codes (210/220/230) and wet codes (80/81) into the map. A map in
## another legend (e.g. LCC2005, 1-39) would be silently restratified, so a code outside the legend
## stops the run and is named, rather than switching the step off.
##
## Code 60 ("Burn scars") is in the legend because LandR::scanfiV3ToCanadaLCC (LandR 6cb1631)
## maps SCANFI v3 code 4 to it; LandR makes it 240 only on forest land. Off forest land it stays
## non-forest: not a forested class, so it gets no growth parameters here, and fireSense bins it with
## the other non-forest codes. Skipping the step for it left class-240 pixels unresolved.
canadaLCCCodes <- c(0, 20, 30, 31, 32, 33, 40, 50, 60, 80, 81, 100, 210, 220, 230)

resolveLCCStep <- function(lccCodes, classesToReplace, landis) {
  if (isTRUE(landis) || length(classesToReplace) == 0) return(FALSE)
  bad <- setdiff(unique(na.omit(as.vector(lccCodes))), c(canadaLCCCodes, classesToReplace))
  if (length(bad)) {
    stop("rstLCC has codes ", paste(sort(bad), collapse = ", "), ", which are not in the Canada ",
         "LCC (NTEMS/SCANFI) legend. Class replacement (LCCClassesToReplaceNN = ",
         paste(classesToReplace, collapse = ", "), ") needs that legend.",
         " For a map in another legend (e.g. LCC2005), pass LCCClassesToReplaceNN = numeric(0).")
  }
  TRUE
}
