## =============================================================================
##  SHARED COLOUR-BLIND-SAFE PALETTE FOR ALL FIGURES
## -----------------------------------------------------------------------------
##  Sourced by every figure script (source(file.path("R", "palette.R"))). Values
##  are the reference categorical palette of the dataviz method, checked with its
##  validator (OKLab Delta E under Machado et al. 2009 protan / deutan / tritan
##  simulation, light surface #ffffff):
##    - CFF_CAT[1:3] (blue, orange, aqua) pass every pair (worst CVD Delta E 12.6,
##      normal vision 23.0), so up to three series may share a scatter or map;
##    - the first five pass as an adjacent sequence (lines, bars; worst 11.8), so
##      four or five series need a second channel (linetype, shape or direct labels);
##    - orange and aqua sit below 3:1 contrast on white: label them directly or
##      give the values in a table;
##    - CFF_REF (grey) is the neutral reference series (1996, "early", "other"),
##      paired only with blue (CVD Delta E 15.7);
##    - one sequential hue (blue, light to dark; orange for a second sequential
##      variable) and one diverging pair (red = decline / loss, blue = gain, grey
##      midpoint). The former brown-teal, red-blue and brown-blue-red schemes
##      failed the CVD check (#2b6a99 / #8c510a / #b2182b).
##  Fixed meanings across figures (upstream to coast = slots 1, 2, 3):
##    transects Upper / Middle / Lower, Light's reaches riverine / upper tidal /
##    lower tidal, and indices NDMI / EVI (/ TCW).
## =============================================================================
CFF_CAT <- c(blue = "#257de0", orange = "#f47230", aqua = "#00b894", yellow = "#f2a600",
             magenta = "#ee7fac", green = "#008a17", violet = "#6a4ce2", red = "#ec4647")
CFF_REF <- "#8c8c8c"          # neutral reference series
CFF_INK <- "#191919"; CFF_INK2 <- "#666666"   # text, secondary text
CFF_TRANSECT <- c(Upper = "#257de0", Middle = "#f47230", Lower = "#00b894")
CFF_SITE3 <- c(MS = "#257de0", TK = "#f47230", LK = "#00b894")
CFF_REACH <- c(riverine = "#257de0", `upper tidal` = "#f47230", `lower tidal` = "#00b894")
CFF_INDEX <- c(ndmi = "#257de0", evi = "#f47230", tcw = "#00b894")
CFF_PERIOD <- c(early = CFF_REF, late = "#257de0")
## sequential: blue (steps 100-700); a second sequential variable takes orange
CFF_SEQ <- c("#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e")
CFF_SEQ_ORANGE <- c("#fde6d8", "#f9b48f", "#f47230", "#c4521b", "#8a3410")
## ordinal (discrete ordered classes): blue steps 250-700, the light end clears 2:1 on white
CFF_ORD <- c("#84b9f3", "#338ced", "#1b64be", "#0e3d7e")
## diverging: loss (red) - grey midpoint - gain (blue)
CFF_DIV <- c(red = "#c43031", mid = "#efefef", blue = "#1757ac")
CFF_DIV5 <- c("#c43031", "#f08f8f", "#efefef", "#84b9f3", "#1757ac")
## light washes for shaded backgrounds (dry years, a time window)
CFF_WASH <- "#e8f1fc"; CFF_WASH_WARM <- "#fdeee5"
