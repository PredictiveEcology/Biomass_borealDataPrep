## Does the class-240 step (typing from species cover, convertUnwantedLCC(), the inferred-pixel
## bookkeeping, the 80/81 wetland strata) run? It needs the Canada LCC legend of NTEMS and SCANFI,
## because it writes NTEMS treed codes (210/220/230) and wet codes (80/81) into the map. A map in
## another legend (e.g. LCC2005, 1-39) would be silently restratified, so a code outside the legend
## stops the run and is named, rather than switching the step off.
##
## Code 60 (SCANFI v3 burn scars, LandR::scanfiV3ToCanadaLCC) is not in the legend: from LandR
## 1.2.0.9072 every 60 becomes 240 (LandR#304), so a 60 here means an rstLCC built by an older LandR.
## It is transient, like 240, and must not become a class with its own parameters.
canadaLCCCodes <- c(0, 20, 30, 31, 32, 33, 40, 50, 80, 81, 100, 210, 220, 230)

resolveLCCStep <- function(lccCodes, classesToReplace, landis) {
  if (isTRUE(landis) || length(classesToReplace) == 0) return(FALSE)
  bad <- setdiff(unique(na.omit(as.vector(lccCodes))), c(canadaLCCCodes, classesToReplace))
  if (length(bad)) {
    stop("rstLCC has codes ", paste(sort(bad), collapse = ", "), ", which are not in the Canada ",
         "LCC (NTEMS/SCANFI) legend. Class replacement (LCCClassesToReplaceNN = ",
         paste(classesToReplace, collapse = ", "), ") needs that legend.",
         if (60 %in% bad) paste(" Code 60 (SCANFI v3 burn scars) means rstLCC was built by LandR",
                                "older than 1.2.0.9072; rebuild it with a newer LandR."),
         " For a map in another legend (e.g. LCC2005), pass LCCClassesToReplaceNN = numeric(0).")
  }
  TRUE
}
