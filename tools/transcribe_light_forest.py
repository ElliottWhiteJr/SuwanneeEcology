#!/usr/bin/env python3
"""Forest composition of all 12 Light et al. transects on the lower Suwannee River,
from three USGS reports:

  Light, Darst, Lewis and Howell 2002, USGS Professional Paper 1656-A ("Light")
      Table 2 (p. 10)  transect locations, lengths, areas, canopy plant counts
      Fig. 15 (pp. 30-32, PDF pp. 47-49) forest types along each transect (vector bars)
      Tables 14, 16, 18 (pp. 50, 56, 58)  canopy relative basal area by forest type,
          pooled over transects AND verification plots, with stand totals
      Table 10 (p. 42) continuously saturated soils by transect and forest-type group
      Table 11 (p. 43) soil conductivity at lower tidal sample points
      App. I (p. 101) median monthly high / daily high / daily low stage at tidal transects
      App. II (p. 101) median land-surface elevation of each forest type at each transect
  Lewis, Light and Darst 2002, USGS OFR 01-410 ("Lewis") = data/Lewis_transects.pdf
      Appendix 1 (pp. 37-81, PDF pp. 44-88): every canopy tree on every transect
          (distance, species code, dbh of each trunk > 4 cm, side), plus snags and markers
      Figs. 7-29 marker positions on the transect elevation figures; marker tables 2-13
  Darst, Light and Lewis 2003, WRIR 03-4008 ("Darst FT") Table 2 (forest-type rules,
      p. 10) and Table 4 (hydrologic conditions by forest type, p. 13); Darst, Light and
      Lewis 2002, WRIR 02-4027 ("Darst GC") Table 10 (hydrologic characteristics, p. 26).

Tables printed in Light (small, clean text layer) are read from the PDF text layer with
column positions taken from the header words, and every column is checked against its
printed total. The tree list (2,629 rows on 43 pages) is read from the Lewis text layer
by geometry: each tree's dbh values and distance are vertically centred on its row
(multi-trunk trees span several lines; merged cells share one distance or dbh), so
labels and values are matched by a contiguous-block assignment that minimises the
offset between block centre and label; every block is centred within 1 pt.
Short tables (App. I, II, Tables 2, 10, 11, forest-type hydrology) are typed in below.

Forest types along the line come from the gray bars in Light Fig. 15 (drawn as one
continuous chain of 3.6-pt strokes per transect, so the bars tile the line). Their
x axis is calibrated on the tick marks under the axis labels. Light Fig. 15 and the
Lewis elevation figures use the same axis ("distance from beginning of transect");
Lewis App. 1 distances are from the beginning of the transect, or of the segment at CF
and FK, and run opposite to the figure axis at KN and in two segments. The App. 1 ->
figure-axis mapping (fig = c + s*d) is fitted per transect segment from the marker
squares on the Lewis figures. Precision of a bar edge is about +-3-5 m.

Writes (into outdir, default data/):
  light_transects.csv          one row per transect and verification-plot group
  light_trees.csv              one row per tree in Lewis App. 1 (incl. snags, < 10 cm)
  light_forest_segments.csv    forest-type segments along each transect (Fig. 15)
  light_forest_composition.csv long: level x transect x forest type x species
  light_forest_types.csv       one row per forest type: Light stand totals, Darst
                               hydrology descriptors, App. II elevations

Usage: python3 tools/transcribe_light_forest.py LIGHT.pdf [LEWIS.pdf] [outdir]
       (LEWIS defaults to data/Lewis_transects.pdf). Needs pdfplumber.
"""
import csv, math, os, re, sys, collections
import pdfplumber

NUM = re.compile(r"^-?\d+(\.\d+)?$")
mid = lambda w: (w["top"] + w["bottom"]) / 2

# ---------------------------------------------------------------- typed tables
# Light Table 2 (p. 10) = Darst FT Table 1 (p. 6). rkm, length m, canopy area m2, canopy
# n plants, subcanopy area m2, subcanopy n plants.
TABLE2 = [
 # code, name, reach, rkm, length, area, n, sub_area, sub_n
 ("CF", "Confluence",            "riverine",    104.3, 441.0, 4400, 293, 2200, 557),
 ("LL", "Log Landing",           "riverine",     77.6, 921.2, 4606, 189, 4606, 330),
 ("FK", "Falkenburry",           "riverine",     64.4, 362.6, 2570, 233, 1813, 458),
 ("MS (blh)", "Manatee Springs (blh)", "riverine", 42.5, 414.1, 3330, 145, 2478, 112),
 ("VP riverine", "58 verification plots", "riverine", None, None, 27965, 1440, None, None),
 ("MS (sw)", "Manatee Springs (sw)", "upper tidal", 42.5, 594.9, 4189, 392, 2975, 271),
 ("KN", "Keen",                  "upper tidal",  31.2, 734.1, 3709, 329, 3447, 369),
 ("KI", "Keen Island",           "upper tidal",  31.2, 100.0, 1000, 21, 500, 97),
 ("VP upper tidal", "24 verification plots", "upper tidal", None, None, 9824, 771, None, None),
 ("TK", "Turkey Island",         "lower tidal",  19.8, 411.9, 2056, 201, 824, 36),
 ("SN", "Sandfly North",         "lower tidal",  13.0, 88.3, 1148, 110, 441, 64),
 ("SH", "Sandfly Hammock",       "lower tidal",  12.6, 151.0, 1510, 102, 755, 48),
 ("BC", "Barnett Creek",         "lower tidal",  11.3, 215.6, 2126, 235, 1078, 91),
 ("LK", "Lock",                  "lower tidal",   5.1, 145.5, 1455, 184, 394, 163),
 ("DM", "Demory",                "lower tidal",   4.8, 53.2, 532, 86, 266, 79),
 ("VP lower tidal", "29 verification plots", "lower tidal", None, None, 11600, 1170, None, None),
]
VP_RKM = {"VP riverine": "47.9-106.7", "VP upper tidal": "23.0-36.5", "VP lower tidal": "11.7-21.4"}
# Light Fig. 15 panel labels (rkm printed on the figure)
RKM_FIG15 = {"CF": 104.4, "LL": 77.7, "FK": 64.5, "MS": 42.5, "KN": 31.2, "KI": 31.2, "TK": 19.9,
             "SN": 12.9, "SH": 12.9, "BC": 11.2, "LK": 5.2, "DM": 4.8}
STUDY = {"MS": "Upper", "TK": "Middle", "LK": "Lower"}
REACH = {"CF": "riverine", "LL": "riverine", "FK": "riverine", "MS": "riverine/upper tidal",
         "KN": "upper tidal", "KI": "upper tidal", "TK": "lower tidal", "SN": "lower tidal",
         "SH": "lower tidal", "BC": "lower tidal", "LK": "lower tidal", "DM": "lower tidal"}
ORDER = ["CF", "LL", "FK", "MS", "KN", "KI", "TK", "SN", "SH", "BC", "LK", "DM"]
LENGTH = {"CF": 441.0, "LL": 921.2, "FK": 362.6, "MS": 1009.0, "KN": 734.1, "KI": 100.0,
          "TK": 411.9, "SN": 88.3, "SH": 151.0, "BC": 215.6, "LK": 145.5, "DM": 53.2}  # Lewis Table 1
MARKERS = {"CF": (1, 21), "LL": (22, 51), "FK": (52, 66), "MS": (67, 94), "KN": (95, 121),
           "KI": (122, 125), "TK": (126, 140), "SN": (141, 145), "SH": (146, 151),
           "BC": (152, 159), "LK": (160, 165), "DM": (166, 169)}          # Lewis Table 1

# Light App. I (p. 101): location rkm, MMH, MDH, MDL (m above sea level, NGVD29)
APP1 = {"MS": (42.49, 1.18, 0.99, 0.67), "KN": (31.21, 1.01, 0.86, 0.35), "KI": (31.21, 1.01, 0.86, 0.35),
        "TK": (19.90, 0.96, 0.78, 0.10), "SN": (12.87, 0.95, 0.75, -0.05), "SH": (12.87, 0.95, 0.75, -0.05)}
APP1_GAGES = {"Gopher River gage": (9.06, 0.90, 0.68, -0.16), "Upper West Pass gage": (4.47, 0.84, 0.62, -0.31)}

# Light App. II (p. 101): median land-surface elevation (m above sea level) by forest type.
# Row keys as printed; "/" columns are area-weighted combinations (footnote 1); "Upland"
# is the 10-year 1-day high-water elevation (footnote 2).
APP2 = {
 "CF": {"Rsw1": 4.30, "Rsw2": 4.67, "Rsw1/sw2": 4.57, "Rblh1": 5.34, "Rblh2": 6.82, "Rblh3": 6.55, "Rblh2/blh3": 6.68, "Upland": 8.41},
 "LL": {"Rsw1": 2.93, "Rsw2": 3.21, "Rsw1/sw2": 3.13, "Rblh1": 3.58, "Rblh2": 4.62, "Rblh3": 4.94, "Rblh2/blh3": 4.79, "Upland": 6.36},
 "FK": {"Rsw1": 1.83, "Rsw2": 1.87, "Rsw1/sw2": 1.86, "Rblh1": 2.90, "Rblh2": 4.03, "Rblh2/blh3": 4.03, "Upland": 5.41},
 "MS (blh)": {"Rblh1": 1.55, "Rblh2": 1.88, "Rblh3": 2.46, "Rblh2/blh3": 2.18, "Upland": 3.75},
 "MS (sw)": {"UTsw1": 0.98, "UTsw2": 1.03, "UTsw1/sw2": 1.01},
 "KN & KI": {"UTsw1": 0.90, "UTsw2": 0.90, "UTsw1/sw2": 0.90, "UTmix": 1.09, "UTblh": 1.57, "Upland": 2.84},
 "TK": {"LTsw1": 0.76, "LTsw2": 0.76, "LTsw1/sw2": 0.76, "Upland": 1.84},
 "SN": {"LTmix": 0.75},
 "SH": {"LTham": 1.03},
 "BC": {"LTsw1": 0.70, "LTsw2": 0.75, "LTsw1/sw2": 0.73, "LTmix": 0.85},
 "LK & DM": {"LTsw1": 0.42, "LTsw2": 0.38, "LTsw1/sw2": 0.40, "LTmix": 0.54},
}
# The MS (blh) row is printed with five values under eight riverine headings; the value
# placement above (Rblh1, Rblh2, Rblh3, Rblh2/blh3, Upland) was read from the page image
# (no Rsw types on the MS blh part). Checked: p. 101 image.

# Light Table 10 (p. 42): % of forest type at each transect with continuously saturated
# surface soils, 1996-99; None = forest type not present ("---").
TABLE10 = {  # (high blh/ham, low blh/mixed, swamp type 2, swamp type 1)
 "CF": (0, 0, 0, 54), "LL": (0, 0, 4, 100), "FK": (0, 0, 0, 82), "MS": (0, 15, 62, 95),
 "KN/KI": (0, 37, 100, 99), "TK": (None, None, 100, 99), "SN/SH": (35, 100, None, None),
 "BC": (None, 94, 94, 92), "LK/DM": (None, 92, 100, 100)}
T10KEY = {"KN": "KN/KI", "KI": "KN/KI", "SN": "SN/SH", "SH": "SN/SH", "LK": "LK/DM", "DM": "LK/DM"}

# Light Table 11 (p. 43): surface (shallowest) soil sample at transect points:
# (point, forest type, date, depth cm, method, EC mmhos/cm, tidal frequency)
TABLE11 = [
 ("DM-31", "LTsw1", "1999-01-11", "0-25", "SP", 2.3, "daily"),
 ("LK-0", "LTmix", "1999-01-11", "0-20", "SP", 4.6, "daily"),
 ("LK-64", "LTmix", "1999-01-11", "0-20", "SP", 4.4, "daily"),
 ("LK-131", "LTsw1", "1999-01-11", "0-20", "SP", 1.5, "daily"),
 ("BC-67", "LTsw1", "1999-03-24", "0-20", "Pred EC", 5.4, "uncommon"),
 ("BC-139", "LTmix", "1999-03-24", "0-20", "SP", 13.7, "uncommon"),
 ("BC-206", "LTsw2", "1999-03-24", "10-33", "Pred EC", 5.2, "uncommon"),
 ("SH-0", "LTham", "1999-02-09", "0-20", "Pred EC", 4.5, "uncommon"),
 ("SH-65", "LTham", "1999-02-09", "8-23", "SP", 0.9, "uncommon"),
 ("SN-77", "LTmix", "1999-02-09", "0-20", "Pred EC", 1.4, "almost daily"),
 ("TK-412", "LTsw1", "1999-03-24", "15-38", "SP", 1.2, "monthly"),
]

# Forest-type hydrology. Darst FT Table 4 (p. 13) "typical hydrologic conditions" and
# soil texture; Darst GC Table 10 (p. 26) flood depth in the 2-yr and 5-yr 14-day
# floods, inundation, saturation months/yr, subject to salinity in storm surges.
FT_HYDRO = {
 "Oak/pine": ("Flooded average of every 10 years; soils dry quickly after floods recede", "Sand", None, None, None, None, None),
 "Rblh3": ("Flooded average of every 3 years, sometimes for durations of 1-2 months or more; soils dry quickly after floods recede", "Sand",
           "not flooded", "moderate (0.4 m)", "1 to 2 months every 3 years", "less than 1", "no"),
 "Rblh2": ("Flooded average of every 3 years, sometimes for durations of 1-2 months or more; soils dry quickly after floods recede", "Sand",
           "not flooded", "moderate (0.6 m)", "1 to 2 months every 3 years", "less than 1", "no"),
 "Rblh1": ("Flooded average of 2 months every year; soils remain saturated another month", "Sand, loam, clay",
           "moderate (0.5 m)", "deep (1.6 m)", "1 to 3 months every year", "2 to 8", "no"),
 "Rsw2": ("Flooded 4-7 months every year; soils remain saturated another 5 months", "Clay, muck",
          "deep (1.2 m)", "very deep (2.4 m)", "2 to 7 months every year", "5 to 10", "no"),
 "Rsw1": ("Flooded 4-7 months every year; soils remain saturated another 5 months", "Clay, muck",
          "deep (1.5 m)", "very deep (2.6 m)", "5 to 9 months every year", "12", "no"),
 "UTblh": ("Flooded 1 to 2 months every 2 years; soils dry quickly after floods recede", "Sand",
           "not flooded", "moderate (0.4 m)", "1 to 2 months every 2 years", "less than 1", "no"),
 "UTmix": ("Flooded 2 to 3 months every year; soils dry quickly in some areas and remain continuously saturated in others", "Loam, muck, sand",
           "shallow (0.2 m)", "deep (0.9 m)", "2 to 3 months every year", "variable -- 3 to 12", "no"),
 "UTsw2": ("Flooded monthly by high tides or high river flows; most soils continuously saturated", "Muck",
           "moderate (0.4 m)", "deep (1.1 m)", "2 to 3 months every year by river floods and during high tides", "12", "in areas closest to lower tidal reach"),
 "UTsw1": ("Flooded monthly by high tides or high river flows; most soils continuously saturated", "Muck",
           "moderate (0.4 m)", "deep (1.1 m)", "2 to 3 months every year by river floods and during high tides", "12", "in areas closest to lower tidal reach"),
 "LTham": ("Flooded every 1-2 years by either storm surge or high river flows; high water table; surface soils on higher elevations dry quickly and soils are continuously saturated in low areas", "Muck, sand",
           "stage usually tide dependent", "stage usually tide dependent", "less than 1 month every 1 to 2 years", "variable -- from less than 1 to 12", "yes"),
 "LTmix": ("Flooded daily or several times a month by high tides, except in isolated areas; soils continuously saturated except for hummock tops, which have conditions similar to hammocks", "Muck",
           "stage usually tide dependent", "stage usually tide dependent", "daily or several times a month (except in isolated areas)", "12", "yes"),
 "LTsw2": ("Flooded daily or several times a month by high tides, except in isolated areas; soils continuously saturated except for hummock tops, which have conditions similar to hammocks", "Muck",
           "stage usually tide dependent", "stage usually tide dependent", "daily or several times a month (except in isolated areas)", "12", "yes"),
 "LTsw1": ("Flooded daily or several times a month by high tides, except in isolated areas; soils continuously saturated except for hummock tops, which have conditions similar to hammocks", "Muck",
           "stage usually tide dependent", "stage usually tide dependent", "daily or several times a month (except in isolated areas)", "12", "yes"),
}
FT_REACH = {"Oak/pine": "upland", "Rblh3": "riverine", "Rblh2": "riverine", "Rblh1": "riverine", "Rsw2": "riverine",
            "Rsw1": "riverine", "UTblh": "upper tidal", "UTmix": "upper tidal", "UTsw2": "upper tidal",
            "UTsw1": "upper tidal", "LTham": "lower tidal", "LTmix": "lower tidal", "LTsw2": "lower tidal",
            "LTsw1": "lower tidal", "Marsh": "marsh"}

# Lewis App. 1 species codes (p. 37-38), names as printed (authorities dropped).
CODES = {
 "acerub": "Acer rubrum", "betnig": "Betula nigra", "carcar": "Carpinus caroliniana", "caraqu": "Carya aquatica",
 "cargla": "Carya glabra", "cellae": "Celtis laevigata", "cepocc": "Cephalanthus occidentalis", "corfoe": "Cornus foemina",
 "crafla": "Crataegus flava", "cravir": "Crataegus viridis", "cyrrac": "Cyrilla racemiflora", "diovir": "Diospyros virginiana",
 "foracu": "Forestiera acuminata", "fracar": "Fraxinus caroliniana", "frapro": "Fraxinus profunda", "gleaqu": "Gleditsia aquatica",
 "ilecas": "Ilex cassine", "iledec": "Ilex decidua var. curtissii", "ileopa": "Ilex opaca var. opaca",
 "junsil": "Juniperus silicicola", "liqsty": "Liquidambar styraciflua", "magvir": "Magnolia virginiana",
 "myrcer": "Myrica cerifera", "nysaqu": "Nyssa aquatica", "nysbif": "Nyssa biflora", "nyssyl": "Nyssa sylvatica",
 "ostvir": "Ostrya virginiana", "perpal": "Persea palustris", "pinell": "Pinus elliottii var. elliottii",
 "pingla": "Pinus glabra", "pintae": "Pinus taeda", "plaaqu": "Planera aquatica", "quegem": "Quercus geminata",
 "quehem": "Quercus hemisphaerica", "quelau": "Quercus laurifolia", "quelyr": "Quercus lyrata", "quenig": "Quercus nigra",
 "quevir": "Quercus virginiana", "sabpal": "Sabal palmetto", "salcar": "Salix caroliniana", "salnig": "Salix nigra",
 "taxdis": "Taxodium distichum", "ulmala": "Ulmus alata", "ulmame": "Ulmus americana", "ulmcra": "Ulmus crassifolia",
 "vacarb": "Vaccinium arboreum", "vibobo": "Viburnum obovatum", "vitcin": "Vitis cinerea var. floridana",
 "snag": "snag",
}
base_name = lambda s: " ".join(s.split()[:2])

# Lewis App. 1 PDF pages per transect, and sampled belt (App. 1 section headings):
# list of (from, to, width m) in App. 1 distance; per Lewis segment where relevant.
APP1_PAGES = {"CF": (46, 51), "LL": (52, 55), "FK": (56, 59), "MS": (60, 68), "KN": (69, 73), "KI": (74, 74),
              "TK": (75, 77), "SN": (78, 79), "SH": (80, 81), "BC": (82, 84), "LK": (85, 87), "DM": (88, 88)}
BELT = {
 ("CF", "West"): [(0, 128.3, 10)], ("CF", "East"): [(0, 312.7, 10)],
 ("LL", ""): [(0, 921.2, 5)],
 ("FK", "East"): [(0, 211.3, 5)], ("FK", "West"): [(0, 151.3, 10)],
 ("MS", ""): [(5.3, 413, 10), (413, 825.6, 5), (825.6, 902.2, 10), (902.2, 1003.7, 5)],
 ("KN", ""): [(-3.1, 721.5, 5), (721.5, 729.3, 10)],
 ("KI", ""): [(0, 100, 10)], ("TK", ""): [(0, 411.9, 5)], ("SN", ""): [(0, 88.3, 13)],
 ("SH", ""): [(0, 151.0, 10)], ("BC", ""): [(0, 215.6, 10)], ("LK", ""): [(0, 145.5, 10)],
 ("DM", ""): [(0, 53.2, 10)],
}
# Segment lengths: CF Lewis p. 7 (128.3 / 312.7); FK Lewis p. 15 (west 151.3; east = 362.6 - 151.3).

# Lewis elevation figures: PDF page, and which axis row (top to bottom) holds the transect
LEWIS_FIG = {"CF": (17, 0), "LL": (20, 0), "FK": (22, 0), "MS": (26, 0), "KN": (28, 0), "KI": (28, 1),
             "TK": (31, 0), "SN": (33, 0), "SH": (34, 0), "BC": (35, 0), "LK": (38, 0), "DM": (39, 0)}
# Light Fig. 15 panels: PDF page, axis-row index on the page (top to bottom), run index in row
LIGHT_FIG = {"CF": (47, 0, 0), "LL": (47, 1, 0), "FK": (48, 0, 0), "MS": (48, 1, 0), "KN": (48, 2, 0),
             "KI": (48, 2, 1), "TK": (49, 0, 0), "SN": (49, 1, 0), "SH": (49, 1, 1), "BC": (49, 2, 0),
             "LK": (49, 2, 1), "DM": (49, 2, 2)}

# ------------------------------------------------------- Darst FT Table 2 categories
SW = {"Cephalanthus occidentalis", "Fraxinus caroliniana", "Fraxinus profunda", "Nyssa aquatica",
      "Planera aquatica", "Taxodium ascendens", "Taxodium distichum"}            # + Nyssa biflora (tidal)
LOW = {"Acer rubrum", "Betula nigra", "Carya aquatica", "Cornus foemina", "Crataegus viridis",
       "Forestiera acuminata", "Gleditsia aquatica", "Quercus laurifolia", "Quercus lyrata",
       "Ulmus americana", "Ulmus crassifolia", "Vitis cinerea"}
HIGH = {"Carpinus caroliniana", "Celtis laevigata", "Crataegus flava", "Crataegus marshallii",
        "Diospyros virginiana", "Ilex decidua", "Ilex opaca", "Liquidambar styraciflua", "Pinus glabra",
        "Quercus michauxii", "Quercus nigra", "Quercus virginiana"}              # + Nyssa biflora (riverine)
HAM = {"Ilex cassine", "Juniperus silicicola", "Myrica cerifera", "Persea palustris", "Sabal palmetto",
       "Viburnum obovatum"}                                                      # + pines (tidal)
UP = {"Carya glabra", "Lyonia ferruginea", "Magnolia grandiflora", "Magnolia grandifolia", "Nyssa sylvatica",
      "Persea borbonia", "Quercus austrina", "Quercus chapmanii", "Quercus geminata", "Quercus hemisphaerica",
      "Quercus hemispherica", "Quercus myrtifolia", "Symplocos tinctoria", "Symplocus tinctoria",
      "Ulmus alata", "Vaccinium arboreum"}                                       # + pines (riverine)
PINES = {"Pinus elliottii", "Pinus taeda"}


def categories(rba, reach):
    """Sum relative basal area (%) by Darst Table 2 category for a reach."""
    tidal = reach != "riverine"
    c = collections.Counter()
    for sp, v in rba.items():
        s = base_name(sp)
        if s in SW or (s == "Nyssa biflora" and tidal): c["sw"] += v
        if s in LOW: c["low"] += v
        if s in HIGH or (s == "Nyssa biflora" and not tidal): c["high"] += v
        if s in HAM or (s in PINES and tidal): c["ham"] += v
        if s in UP or (s in PINES and not tidal): c["up"] += v
    c["blh"] = c["low"] + c["high"]
    return c


def classify(rba):
    """Darst FT Table 2: reach, then forest type, from relative basal area (%)."""
    g = lambda s: sum(v for k, v in rba.items() if base_name(k) == s)
    sab, mv, js, nb, fp, na, pa = (g("Sabal palmetto"), g("Magnolia virginiana"), g("Juniperus silicicola"),
                                   g("Nyssa biflora"), g("Fraxinus profunda"), g("Nyssa aquatica"), g("Planera aquatica"))
    sw_all = categories(rba, "tidal")["sw"]          # "sw (including Nyssa biflora)"
    if sab >= 60 or mv > 0 or js > 0: reach = "lower tidal"
    elif sw_all >= 40:
        if nb + fp >= 1:
            reach = "upper tidal" if na >= 5 else ("lower tidal" if fp + nb >= 40 else "upper tidal")
        else:
            reach = "upper tidal" if sab >= 2 else "riverine"
    else:
        reach = "upper tidal" if sab >= 2 else ("upper tidal" if fp >= 1 else "riverine")
    c = categories(rba, reach)
    sw, blh, ham, up, high = c["sw"], c["blh"], c["ham"], c["up"], c["high"]
    if reach == "riverine":
        if sw > 50: ft = "Rsw2" if pa >= 50 else ("Rsw1" if blh < 15 else "Rsw2")
        elif blh > 50: ft = "Rblh1" if sw >= 1 else ("Rblh2" if high + up < 85 else "Rblh3")
        else: ft = "Oak/pine"
    elif reach == "upper tidal":
        if sw >= 85: ft = "UTsw1"
        elif sw >= 60: ft = "UTsw2"
        elif up <= 50: ft = "UTmix" if ham + blh < 75 else "UTblh"
        else: ft = "Oak/pine"
    else:
        if sw > 70:
            if fp + nb >= 60: ft = "LTsw1" if (ham < 10 and mv < 6) else "LTsw2"
            elif fp >= 20: ft = "LTsw1" if (ham < 10 and mv < 6 and blh < 15) else "LTsw2"
            else: ft = "LTsw2"
        elif up < 50: ft = "LTmix" if ham + blh < 75 else "LTham"
        else: ft = "Oak/pine"
    return reach, ft


# ------------------------------------------------------------------ PDF readers
def blocks(centers, ys):
    """Split sorted ys into len(centers) contiguous non-empty blocks whose means best
    match the centers (sum of |mean - center|). Returns [(i0, i1)] or None."""
    L, V = len(centers), len(ys)
    INF = 1e18
    best = [[INF] * (V + 1) for _ in range(L + 1)]
    arg = [[None] * (V + 1) for _ in range(L + 1)]
    best[0][0] = 0
    pre = [0]
    for y in ys: pre.append(pre[-1] + y)
    for i in range(1, L + 1):
        for j in range(i, V - (L - i) + 1):
            for k in range(i - 1, j):
                b = best[i - 1][k]
                if b >= INF: continue
                c = b + abs((pre[j] - pre[k]) / (j - k) - centers[i - 1])
                if c < best[i][j]: best[i][j], arg[i][j] = c, k
    if best[L][V] >= INF: return None
    out, j = [], V
    for i in range(L, 0, -1):
        k = arg[i][j]; out.append((k, j)); j = k
    return out[::-1]


def read_app1(pdf):
    """Lewis App. 1: trees and markers, in reading order."""
    trees, events = [], []
    for tr in ORDER:
        p0, p1 = APP1_PAGES[tr]
        for pno in range(p0, p1 + 1):
            p = pdf.pages[pno - 1]
            ws = p.extract_words()
            hdr = lambda t: sorted([w for w in ws if w["text"] == t and w["top"] < 140], key=lambda w: w["x0"])
            D, T, B, S = hdr("Distance"), hdr("Tree"), hdr("Dbh,"), hdr("Side")
            assert len(D) == len(T) == len(B) == len(S) >= 1, pno
            hy = max(w["top"] for w in ws if w["text"] in ("species", "segment,", "segment", "transect,", "m", "cm") and w["top"] < 150)
            foot = min([w["top"] for w in ws if w["text"] in ("Location", "Appendix") and w["top"] > 600] + [745])
            body = [w for w in ws if hy + 2 < w["top"] < foot - 2]
            for h in range(len(D)):
                xlo = D[h]["x0"] - 30
                xhi = D[h + 1]["x0"] - 30 if h + 1 < len(D) else 1e9
                bw = [w for w in body if xlo <= w["x0"] < xhi]
                same = lambda y, f: [x for x in bw if abs(mid(x) - y) < 2 and f(x)]
                used = set()
                for m in [w for w in bw if w["text"] == "marker"]:
                    y = mid(m)
                    num = same(y, lambda x: NUM.match(x["text"]) and x["x0"] > m["x1"]) + \
                          same(y, lambda x: x["text"].startswith("#") and len(x["text"]) > 1)
                    dist = same(y, lambda x: NUM.match(x["text"]) and x["x1"] <= T[h]["x0"])
                    for x in num + dist: used.add(id(x))
                    events.append(dict(transect=tr, page=pno, half=h, y=y, kind="marker",
                                       label=int(num[0]["text"].lstrip("#")), dist=float(dist[0]["text"])))
                for s in bw:
                    if s["text"].lower() == "segment":
                        nm = [x["text"] for x in same(mid(s), lambda x: x["x1"] < s["x0"])]
                        events.append(dict(transect=tr, page=pno, half=h, y=mid(s), kind="segment", label=nm[-1], dist=None))
                lab = sorted([(mid(w), w["text"]) for w in bw if w["text"] in CODES and abs(w["x0"] - T[h]["x0"]) < 25])
                dts = sorted([(mid(w), float(w["text"])) for w in bw if NUM.match(w["text"]) and w["x1"] <= T[h]["x0"] and id(w) not in used])
                vals = sorted([(mid(w), float(w["text"])) for w in bw if NUM.match(w["text"]) and w["x0"] >= B[h]["x0"] - 15
                               and w["x1"] <= S[h]["x0"] - 3 and id(w) not in used])
                sides = sorted([(mid(w), w["text"]) for w in bw if w["text"] in ("n", "s", "e", "w") and abs(w["x0"] - S[h]["x0"]) < 25])
                if not lab: continue
                g = blocks([d[0] for d in dts], [l[0] for l in lab])
                vb = blocks([d[0] for d in dts], [v[0] for v in vals])
                assert g and vb, (pno, h)
                for gi, ((a, b), (c, d)) in enumerate(zip(g, vb)):
                    L, V, gy = lab[a:b], vals[c:d], dts[gi][0]
                    err = max(abs(sum(l[0] for l in L) / len(L) - gy), abs(sum(v[0] for v in V) / len(V) - gy))
                    assert err < 1.0, (pno, h, L, V, err)
                    note = ""
                    if len(L) == 1: parts = [[v[1] for v in V]]
                    elif len(V) == 1:
                        parts = [[V[0][1]] for _ in L]
                        note = f"merged cell: {len(L)} trees share one distance and one dbh"
                    else:
                        sb = blocks([l[0] for l in L], [v[0] for v in V]); assert sb
                        parts = [[v[1] for v in V[x:y]] for x, y in sb]
                        note = f"merged distance cell: {len(L)} trees"
                    for (ly, code), dd in zip(L, parts):
                        sd = min(sides, key=lambda s: abs(s[0] - ly))[1] if sides else ""
                        trees.append(dict(transect=tr, page=pno, half=h, y=ly, dist=dts[gi][1], code=code, dbh=dd, side=sd, note=note))
    # assign Lewis segment (CF, FK) by reading order
    for tr in ("CF", "FK"):
        seq = sorted([("e", e) for e in events if e["transect"] == tr] + [("t", t) for t in trees if t["transect"] == tr],
                     key=lambda r: (r[1]["page"], r[1]["half"], r[1]["y"]))
        cur = "East" if tr == "FK" else None     # FK's first heading ("East segment") sits in the page title
        for k, r in seq:
            if k == "e" and r["kind"] == "segment": cur = r["label"]
            r["segment"] = cur
    for r in trees + events: r.setdefault("segment", "")
    return trees, events


def axis_runs(p, yfilter=None):
    """Distance-axis label rows: runs of 0,100,200.. labels -> linear map x -> m,
    label centres snapped to the tick marks drawn above them."""
    ws = p.extract_words()
    nums = [w for w in ws if re.match(r"^\d{1,3}(,\d{3})?$", w["text"])]
    rows = collections.defaultdict(list)
    for w in nums: rows[round(w["top"])].append(w)
    ticks = [l for l in p.lines if abs(l["x0"] - l["x1"]) < 0.1 and l["linewidth"] < 0.6 and l["bottom"] - l["top"] > 2]
    runs = []
    for y, r in rows.items():
        r.sort(key=lambda w: w["x0"]); cur = []
        for w in r:
            v = int(w["text"].replace(",", ""))
            if cur and v <= cur[-1][0]: runs.append((y, cur)); cur = []
            cur.append((v, (w["x0"] + w["x1"]) / 2, w))
        runs.append((y, cur))
    out = []
    for y, c in runs:
        if len(c) < 3 or c[0][0] != 0 or len(set(b[0] - a[0] for a, b in zip(c, c[1:]))) != 1: continue
        pts = []
        for v, x, w in c:
            tk = [l["x0"] for l in ticks if 0 < w["top"] - l["bottom"] < 12 and abs(l["x0"] - x) < 3]
            pts.append((v, min(tk, key=lambda t: abs(t - x)) if tk else x))
        n = len(pts); sx = sum(x for v, x in pts) / n; sv = sum(v for v, x in pts) / n
        b = sum((x - sx) * (v - sv) for v, x in pts) / sum((x - sx) ** 2 for v, x in pts); a = sv - b * sx
        res = max(abs(a + b * x - v) for v, x in pts)
        out.append(dict(y=y, a=a, b=b, res=res, x0=pts[0][1], x1=pts[-1][1], step=c[1][1] - c[0][1], vmax=c[-1][0], words=[w for _, _, w in c]))
    out.sort(key=lambda r: (r["y"], r["x0"]))
    rowsy = sorted(set(r["y"] for r in out))
    for r in out: r["row"] = rowsy.index(r["y"])
    for r in out:
        sib = [s for s in out if s["row"] == r["row"]]
        r["run"] = sib.index(r)
        nxt = [s["x0"] for s in sib if s["x0"] > r["x0"]]
        prv = [s["x1"] for s in sib if s["x0"] < r["x0"]]
        r["xlo"] = max([r["x0"] - 0.6 * r["step"]] + [x + 5 for x in prv])
        r["xhi"] = min([r["x1"] + 0.6 * r["step"]] + [x - 5 for x in nxt])
    return out


def read_lewis_markers(pdf):
    """Marker squares on the Lewis elevation figures -> {transect: {marker: fig_m}}."""
    res = {}
    for tr, (pg, row) in LEWIS_FIG.items():
        p = pdf.pages[pg - 1]
        ax = [r for r in axis_runs(p) if r["row"] == row][0]
        ws = p.extract_words()
        lo, hi = MARKERS[tr]
        labs = [w for w in ws if w["text"].isdigit() and lo <= int(w["text"]) <= hi and w["top"] < ax["y"] - 3]
        sq = [r for r in p.rects if r["fill"] and 1 < r["width"] < 4 and 1 < r["height"] < 4 and r["top"] < ax["y"]
              and ax["xlo"] - 15 < r["x0"] < ax["xhi"] + 15]
        if row > 0:
            prev = [r for r in axis_runs(p) if r["row"] == row - 1][0]
            sq = [s for s in sq if s["top"] > prev["y"]]
            labs = [w for w in labs if w["top"] > prev["y"]]
        else:
            nxt = [r for r in axis_runs(p) if r["row"] == 1]
            if nxt: pass
        m = {}
        for s in sq:
            cx, cy = (s["x0"] + s["x1"]) / 2, (s["top"] + s["bottom"]) / 2
            if not labs: continue
            l = min(labs, key=lambda w: ((w["x0"] + w["x1"]) / 2 - cx) ** 2 + (mid(w) - cy) ** 2)
            d = (((l["x0"] + l["x1"]) / 2 - cx) ** 2 + (mid(l) - cy) ** 2) ** .5
            if d < 20: m.setdefault(int(l["text"]), []).append(ax["a"] + ax["b"] * cx)
        res[tr] = m
    return res


def fit_mapping(trees, events, figm):
    """Per transect x Lewis segment: fig = c + s * app1_dist, robust to mislabelled squares."""
    maps = {}
    for tr in ORDER:
        for seg in sorted(set(e["segment"] for e in events if e["transect"] == tr and e["kind"] == "marker")):
            pairs = []
            for e in events:
                if e["transect"] == tr and e["kind"] == "marker" and e["segment"] == seg and e["label"] in figm[tr]:
                    for f in figm[tr][e["label"]]: pairs.append((e["dist"], f))
            best = None
            for s in (1, -1):
                cs = sorted(f - s * d for d, f in pairs)
                c = cs[len(cs) // 2]
                r = sorted(abs(f - (c + s * d)) for d, f in pairs)
                good = [x for x in r if x < 6]
                # refine c on inliers
                inl = [(d, f) for d, f in pairs if abs(f - (c + s * d)) < 6]
                c = sum(f - s * d for d, f in inl) / len(inl)
                rms = math.sqrt(sum((f - (c + s * d)) ** 2 for d, f in inl) / len(inl))
                cand = (len(good), -rms, s, c, rms, len(pairs))
                if best is None or cand[:2] > best[:2]: best = cand
            n_in, _, s, c, rms, n = best
            maps[(tr, seg)] = dict(s=s, c=c, rms=rms, n_in=n_in, n=n)
    return maps


FTRE = re.compile(r"^(Rblh[123]|Rsw[12]|UTsw[12]|UTmix|UTblh|LTsw[12]|LTmix|LTham|Oak/Pine|Marsh)$")


def read_fig15(pdf):
    """Light Fig. 15 forest-type bars -> {transect: [(from_m, to_m, type)]} on the figure axis."""
    out, cal = {}, {}
    for pg in (47, 48, 49):
        p = pdf.pages[pg - 1]
        runs = axis_runs(p)
        ws = p.extract_words()
        labs = [w for w in ws if FTRE.match(w["text"])]
        bars = [l for l in p.lines if abs(l["linewidth"] - 3.6) < 0.2]
        for tr, (tpg, row, run) in LIGHT_FIG.items():
            if tpg != pg: continue
            ax = [r for r in runs if r["row"] == row and r["run"] == run][0]
            prev = max([r["y"] for r in runs if r["row"] < row and r["xlo"] < ax["xhi"] and r["xhi"] > ax["xlo"]] + [0])
            mine = [l for l in bars if prev < l["top"] < ax["y"] and ax["xlo"] <= (l["x0"] + l["x1"]) / 2 <= ax["xhi"]]
            segs = set()
            for l in mine:
                cand = [w for w in labs if prev < w["top"] < ax["y"] and abs(mid(w) - l["top"]) < 3.2
                        and ax["xlo"] - 70 < w["x0"] < ax["xhi"] + 45]
                names = set(w["text"] for w in cand)
                assert len(names) == 1, (tr, l["x0"], names)
                ft = names.pop().replace("Oak/Pine", "Oak/pine")
                segs.add((round(ax["a"] + ax["b"] * l["x0"], 1), round(ax["a"] + ax["b"] * l["x1"], 1), ft))
            out[tr] = sorted(segs)
            cal[tr] = ax
    return out, cal


def read_light_table(pdf, pg, cols, xmax):
    """Light canopy composition table: species rows -> {col: rba}, plus the stand-total rows."""
    p = pdf.pages[pg - 1]
    ws = [w for w in p.extract_words() if w["x1"] <= xmax]
    hdr = {}
    for c in cols:
        key = "uplands" if c == "Oak/pine" else c
        cand = [w for w in ws if w["text"] == key and w["top"] < 200]
        hdr[c] = (cand[-1]["x0"] + cand[-1]["x1"]) / 2
    rows = collections.defaultdict(list)
    for w in ws:
        if w["top"] > 160 or True: rows[round(mid(w))].append(w)
    species, totals, after = [], [], False
    for y in sorted(rows):
        r = sorted(rows[y], key=lambda w: w["x0"])
        name = " ".join(w["text"] for w in r if not re.match(r"^\d[\d,]*(\.\d+)?$", w["text"]))
        nums = [w for w in r if re.match(r"^\d[\d,]*(\.\d+)?$", w["text"]) and w["x0"] > min(hdr.values()) - 30]
        if not nums or y < 150 or y > 700: continue
        vals = {}
        for w in nums:
            cx = (w["x0"] + w["x1"]) / 2
            c = min(hdr, key=lambda c: abs(hdr[c] - cx))
            assert c not in vals and abs(hdr[c] - cx) < 16, (pg, y, name, c)
            vals[c] = float(w["text"].replace(",", ""))
        if name.startswith("Totals"): after = True; totals.append(("Totals", vals)); continue
        if after: totals.append((name, vals))
        else:
            assert re.match(r"^[A-Z][a-z]+ [a-z]+$", name), (pg, name)
            species.append((name, vals))
    return species, totals


def read_marker_coords(pdf):
    R = re.compile(r"(?<![\d.])(\d{1,3})\s+(-?[\d.]+)\s+(?:[\d.]+|-)\s+(\d+)º\s*(\d+)′?\s*([\d.]+)″?\s+(\d+)º\s*(\d+)′?\s*([\d.]+)″?")
    found = {}
    for i in range(5, 40):
        for line in (pdf.pages[i].extract_text(layout=True) or "").splitlines():
            for m in R.finditer(line):
                g = m.groups()
                found.setdefault(int(g[0]), (float(g[1]), round(int(g[2]) + int(g[3]) / 60 + float(g[4]) / 3600, 6),
                                             round(-(int(g[5]) + int(g[6]) / 60 + float(g[7]) / 3600), 6)))
    return found


# ------------------------------------------------------------------------- main
def belt_width(tr, seg, d):
    for a, b, w in BELT[(tr, seg)]:
        if a <= d <= b: return w
    return 0.0


def belt_area(tr, seg, d0, d1):
    """Sampled area (m2) between App. 1 distances d0 < d1 on one Lewis segment."""
    return sum(max(0.0, min(b, d1) - max(a, d0)) * w for a, b, w in BELT[(tr, seg)])


def fmt(v, nd=None):
    if v is None or (isinstance(v, float) and math.isnan(v)): return "NA"
    if nd is not None and isinstance(v, float): return f"{v:.{nd}f}"
    return v


def write(path, header, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f); w.writerow(header)
        for r in rows: w.writerow([fmt(r.get(h)) for h in header])
    print(f"wrote {path} ({len(rows)} rows)")


def main(light_pdf, lewis_pdf="data/Lewis_transects.pdf", outdir="data"):
    LP, WP = pdfplumber.open(light_pdf), pdfplumber.open(lewis_pdf)
    trees, events = read_app1(WP)
    figm = read_lewis_markers(WP)
    maps = fit_mapping(trees, events, figm)
    bars, cal = read_fig15(LP)
    coords = read_marker_coords(WP)
    checks = []

    # ---- markers: App. 1 distances agree with the Lewis marker tables
    for e in events:
        if e["kind"] == "marker":
            cd = coords.get(e["label"])
            if cd and abs(cd[0] - e["dist"]) > 0.05:
                checks.append(f"marker {e['label']} ({e['transect']}): App. 1 {e['dist']} m vs marker table {cd[0]} m")
    nmk = {tr: sum(1 for e in events if e["transect"] == tr and e["kind"] == "marker") for tr in ORDER}
    for tr in ORDER:
        lo, hi = MARKERS[tr]
        assert nmk[tr] == hi - lo + 1, (tr, nmk[tr])

    # ---- trees: basal area, figure-axis position, forest type
    segs = []
    for tr in ORDER:
        for i, (a, b, ft) in enumerate(bars[tr]):
            segs.append(dict(transect=tr, seg_no=i + 1, fig_from_m=max(a, 0.0), fig_to_m=b, forest_type=ft))
    for t in trees:
        mp = maps[(t["transect"], t["segment"])]
        t["fig_m"] = mp["c"] + mp["s"] * t["dist"]
        t["species"] = CODES[t["code"]]
        t["live"] = t["code"] != "snag"
        t["canopy"] = t["live"] and max(t["dbh"]) >= 10.0
        t["ba_m2"] = sum(math.pi * (x / 200.0) ** 2 for x in t["dbh"])
        mine = [s for s in segs if s["transect"] == t["transect"]]
        inside = [s for s in mine if s["fig_from_m"] - 0.01 <= t["fig_m"] <= s["fig_to_m"] + 0.01]
        notes = [t["note"]] if t["note"] else []
        if inside: s = inside[0]
        else:
            s = min(mine, key=lambda s: min(abs(t["fig_m"] - s["fig_from_m"]), abs(t["fig_m"] - s["fig_to_m"])))
            gap = min(abs(t["fig_m"] - s["fig_from_m"]), abs(t["fig_m"] - s["fig_to_m"]))
            if gap > 8: s = None; notes.append(f"no Fig. 15 bar within 8 m (fig {t['fig_m']:.1f} m)")
            else: notes.append(f"{gap:.1f} m outside the Fig. 15 bars; nearest segment used")
        if s:
            edge = min(t["fig_m"] - s["fig_from_m"], s["fig_to_m"] - t["fig_m"])
            if 0 <= edge < 4 and len([x for x in mine if x is not s and (abs(x["fig_to_m"] - s["fig_from_m"]) < .5 or abs(x["fig_from_m"] - s["fig_to_m"]) < .5)]):
                notes.append(f"within {edge:.1f} m of a forest-type boundary")
        t["forest_type"] = s["forest_type"] if s else None
        t["seg_no"] = s["seg_no"] if s else None
        t["tnote"] = "; ".join(notes)

    # ---- segments: App. 1 coordinates, area, trees
    for s in segs:
        tr = s["transect"]
        s["reach"] = FT_REACH[s["forest_type"]]
        s["length_m"] = round(s["fig_to_m"] - s["fig_from_m"], 1)
        s["area_m2"] = 0.0; parts = []
        for (t2, seg), mp in maps.items():
            if t2 != tr: continue
            d0 = (s["fig_from_m"] - mp["c"]) * mp["s"]; d1 = (s["fig_to_m"] - mp["c"]) * mp["s"]
            d0, d1 = min(d0, d1), max(d0, d1)
            a = belt_area(tr, seg, d0, d1)
            if a > 0:
                s["area_m2"] += a
                lim = [x for x in BELT[(tr, seg)]]
                parts.append((seg, max(d0, lim[0][0]), min(d1, lim[-1][1])))
        s["lewis_segment"] = ";".join(p[0] for p in parts if p[0])
        s["app1_from_m"] = round(min(p[1] for p in parts), 1) if parts else None
        s["app1_to_m"] = round(max(p[2] for p in parts), 1) if parts else None
        s["area_m2"] = round(s["area_m2"], 1)
        tt = [t for t in trees if t["transect"] == tr and t["seg_no"] == s["seg_no"] and t["canopy"]]
        s["n_trees"] = len(tt)
        s["ba_m2_ha"] = round(sum(t["ba_m2"] for t in tt) / s["area_m2"] * 1e4, 2) if s["area_m2"] else None
        notes = []
        if s["area_m2"] == 0: notes.append("outside the sampled belt (not a transect tree segment)")
        if tr == "LL" and s["fig_from_m"] > LENGTH["LL"]: notes.append("verification plot V1-5 beyond the end of LL (Fig. 15)")
        if s["length_m"] < 10: notes.append("short segment (< 10 m): bar width near the figure's resolution")
        s["note"] = "; ".join(notes)
    # segments with no area do not get trees (sanity)
    for s in segs:
        if s["area_m2"] == 0: assert s["n_trees"] == 0, s

    # ---- transect-level checks vs Light Table 2
    t2 = {r[0]: r for r in TABLE2}
    tr_rows = []
    for tr in ORDER:
        tt = [t for t in trees if t["transect"] == tr]
        can = [t for t in tt if t["canopy"]]
        area = sum(belt_area(tr, seg, -1e9, 1e9) for (t3, seg) in BELT if t3 == tr)
        keys = ["MS (blh)", "MS (sw)"] if tr == "MS" else [tr]
        n_t2 = sum(t2[k][6] for k in keys); a_t2 = sum(t2[k][5] for k in keys)
        row = dict(transect=tr, name=("Manatee Springs" if tr == "MS" else t2[tr][1]), study_name=STUDY.get(tr, ""),
                   reach=REACH[tr], rkm=t2[keys[0]][3], rkm_fig15=RKM_FIG15[tr], length_m=LENGTH[tr],
                   area_m2=a_t2, n_plants=n_t2,
                   subcanopy_area_m2=sum(t2[k][7] for k in keys), subcanopy_n=sum(t2[k][8] for k in keys),
                   app1_area_m2=round(area, 1), app1_n_canopy=len(can), app1_n_live_lt10=sum(1 for t in tt if t["live"] and not t["canopy"]),
                   app1_n_snags=sum(1 for t in tt if not t["live"]),
                   app1_ba_m2_ha=round(sum(t["ba_m2"] for t in can) / a_t2 * 1e4, 2),
                   app1_density_ha=round(len(can) / a_t2 * 1e4, 1))
        lo, hi = MARKERS[tr]
        for k, m in (("start", lo), ("end", hi)):
            if m in coords: row[f"{k}_marker"], row[f"{k}_lat_nad27"], row[f"{k}_lon_nad27"] = m, coords[m][1], coords[m][2]
        if tr == "CF": row["end_marker"], row["end_lat_nad27"], row["end_lon_nad27"] = 21, coords[21][1], coords[21][2]
        if tr in APP1: row["rkm_app1"], row["mmh_m"], row["mdh_m"], row["mdl_m"] = APP1[tr]
        tk = T10KEY.get(tr, tr)
        for k, v in zip(("sat_pct_high_blh_ham", "sat_pct_low_blh_mixed", "sat_pct_swamp2", "sat_pct_swamp1"), TABLE10[tk]):
            row[k] = v
        row["table10_group"] = tk
        ec = [r for r in TABLE11 if r[0].split("-")[0] == tr]
        if ec:
            row["soil_ec_surface_n"] = len(ec)
            row["soil_ec_surface_min"] = min(r[5] for r in ec); row["soil_ec_surface_max"] = max(r[5] for r in ec)
            row["soil_ec_points"] = "; ".join(f"{r[0]} {r[1]} {r[5]} ({r[6]} tides)" for r in ec)
        for (t3, seg), mp in maps.items():
            if t3 == tr:
                checks.append(f"{tr} {seg or '-'}: fig = {mp['c']:.1f} {'+' if mp['s'] > 0 else '-'} d  (markers {mp['n_in']}/{mp['n']}, rms {mp['rms']:.1f} m)")
        notes = []
        if len(can) != n_t2: notes.append(f"App. 1 has {len(can)} live trees with a trunk >= 10 cm vs {n_t2} in Light Table 2")
        if abs(area - a_t2) > 15: notes.append(f"belt widths in App. 1 headings give {area:.0f} m2 vs {a_t2} m2 in Table 2")
        if tr == "KI": notes.append("the 21 trees of Table 2 equal the App. 1 trees in the UTblh segment (34-99 m on Fig. 15); the other 11 are in UTmix (0-34 m)")
        if tr == "FK": notes.append("4 App. 1 trees at -9.5 to -8.0 m (east segment, before marker 52) lie outside the Fig. 15 bars and have no forest type")
        if tr == "MS": notes.append("Table 2 splits MS into blh (414.1 m, 3,330 m2, 145 plants) and sw (594.9 m, 4,189 m2, 392 plants); total length 1,009 m")
        if tr in ("KN", "KI", "SN", "SH", "LK", "DM"): notes.append(f"App. II elevations and Table 10 are given for {APP2_KEY(tr)} / {tk} combined")
        row["note"] = "; ".join(notes)
        tr_rows.append(row)
    for k in ("VP riverine", "VP upper tidal", "VP lower tidal"):
        r = t2[k]
        tr_rows.append(dict(transect=k, name=r[1], reach=r[2], rkm=VP_RKM[k], area_m2=r[5], n_plants=r[6],
                            note="verification-plot group; plots tabulated only in aggregate (no per-plot data in these reports)"))
    for k, (rk, a, b, c) in APP1_GAGES.items():
        tr_rows.append(dict(transect=k, name=k, reach="tidal", rkm_app1=rk, mmh_m=a, mdh_m=b, mdl_m=c, note="gage (Light App. I)"))

    # ---- composition
    comp = []
    SRC_T = {"Rsw1": "Light 2002 Table 14 p.50", "Rsw2": "Light 2002 Table 14 p.50", "Rblh1": "Light 2002 Table 14 p.50",
             "Rblh2": "Light 2002 Table 14 p.50", "Rblh3": "Light 2002 Table 14 p.50", "Oak/pine": "Light 2002 Table 14 p.50",
             "UTsw1": "Light 2002 Table 16 p.56", "UTsw2": "Light 2002 Table 16 p.56", "UTmix": "Light 2002 Table 16 p.56",
             "UTblh": "Light 2002 Table 16 p.56", "LTsw1": "Light 2002 Table 18 p.58", "LTsw2": "Light 2002 Table 18 p.58",
             "LTmix": "Light 2002 Table 18 p.58", "LTham": "Light 2002 Table 18 p.58"}
    ft_rows = {}
    for pg, cols, xmax in [(67, ["Rsw1", "Rsw2", "Rblh1", "Rblh2", "Rblh3", "Oak/pine"], 600),
                           (73, ["UTsw1", "UTsw2", "UTmix", "UTblh"], 320),
                           (75, ["LTsw1", "LTsw2", "LTmix", "LTham"], 320)]:
        species, totals = read_light_table(LP, pg, cols, xmax)
        names = ["Totals", "n_trees", "area_m2", "ba_m2_ha", "density_ha", "n_species"]
        assert len(totals) == 6, totals
        tot = {n: v for n, (_, v) in zip(names, totals)}
        for c in cols:
            s = sum(v.get(c, 0) for _, v in species)
            nsp = sum(1 for _, v in species if c in v)
            assert abs(s - 100) < 0.1, (c, s)
            assert nsp == tot["n_species"][c], (c, nsp, tot["n_species"][c])
            checks.append(f"Light {SRC_T[c].split()[2]} {c}: RBA sum {s:.2f}, {nsp} species (printed {int(tot['n_species'][c])})")
            ft_rows[c] = dict(forest_type=c, reach=FT_REACH[c], n_trees=int(tot["n_trees"][c]), area_m2=tot["area_m2"][c],
                              ba_m2_ha=tot["ba_m2_ha"][c], density_ha=tot["density_ha"][c], n_species=int(tot["n_species"][c]),
                              rba_sum=round(s, 2), source=SRC_T[c])
            for sp, v in species:
                if c in v:
                    comp.append(dict(level="forest_type (pooled)", transect="all transects + verification plots", forest_type=c,
                                     species=sp, relative_ba_pct=v[c],
                                     basal_area_m2_ha=round(v[c] / 100 * tot["ba_m2_ha"][c], 3),
                                     area_m2=tot["area_m2"][c], source=SRC_T[c],
                                     note="RBA as printed; basal_area_m2_ha = RBA x stand basal area (derived)"))
    # computed from Lewis App. 1
    def add_group(level, tr, ft, tt, area, seg=None, src=""):
        tot = sum(t["ba_m2"] for t in tt)
        by = collections.defaultdict(list)
        for t in tt: by[t["species"]].append(t)
        rba = {}
        for sp in sorted(by, key=lambda s: -sum(t["ba_m2"] for t in by[s])):
            ba = sum(t["ba_m2"] for t in by[sp]); rba[sp] = ba / tot * 100
            comp.append(dict(level=level, transect=tr, forest_type=ft,
                             from_m=seg["fig_from_m"] if seg else None, to_m=seg["fig_to_m"] if seg else None,
                             species=sp, ba_m2=round(ba, 4), area_m2=round(area, 1),
                             basal_area_m2_ha=round(ba / area * 1e4, 3) if area else None,
                             relative_ba_pct=round(ba / tot * 100, 2), density_per_ha=round(len(by[sp]) / area * 1e4, 1) if area else None,
                             n_stems=len(by[sp]), n_trunks=sum(len(t["dbh"]) for t in by[sp]),
                             source=src, note=""))
        return rba
    agree = []
    for tr in ORDER:
        tt = [t for t in trees if t["transect"] == tr and t["canopy"]]
        a = [r for r in tr_rows if r["transect"] == tr][0]["area_m2"]
        p0, p1 = APP1_PAGES[tr]
        add_group("transect", tr, "all", tt, a, src=f"Lewis 2002 App. 1 {chr(65 + ORDER.index(tr))} (PDF pp. {p0}-{p1}); area from Light Table 2")
        fts = []
        for ft in sorted(set(t["forest_type"] for t in tt if t["forest_type"])):
            ss = [s for s in segs if s["transect"] == tr and s["forest_type"] == ft]
            area = sum(s["area_m2"] for s in ss)
            sub = [t for t in tt if t["forest_type"] == ft]
            rba = add_group("transect_forest_type", tr, ft, sub, area,
                            src=f"Lewis 2002 App. 1 (PDF pp. {p0}-{p1}) x Light 2002 Fig. 15 segments (PDF pp. {LIGHT_FIG[tr][0]})")
            reach, cft = classify(rba)
            ok = cft == ft
            agree.append((tr, ft, len(sub), round(area), reach, cft, ok))
            for r in comp:
                if r["level"] == "transect_forest_type" and r["transect"] == tr and r["forest_type"] == ft:
                    r["note"] = (f"Darst Table 2 rules on this group give {reach} / {cft}" + ("" if ok else " (differs from Fig. 15 label)")
                                 + (f"; small sample ({len(sub)} trees, {area:.0f} m2)" if area < 314 or len(sub) < 10 else ""))
        for s in [s for s in segs if s["transect"] == tr]:
            sub = [t for t in tt if t["seg_no"] == s["seg_no"]]
            if sub and s["area_m2"]:
                add_group("transect_segment", tr, s["forest_type"], sub, s["area_m2"], seg=s,
                          src=f"Lewis 2002 App. 1 (PDF pp. {p0}-{p1}) x Light 2002 Fig. 15 segment {s['seg_no']}")
    # MS blh / sw split vs Table 2
    ms = [t for t in trees if t["transect"] == "MS" and t["canopy"]]
    n_blh = sum(1 for t in ms if t["forest_type"] and t["forest_type"].startswith("R"))
    n_sw = sum(1 for t in ms if t["forest_type"] and t["forest_type"].startswith("UT"))
    a_blh = sum(s["area_m2"] for s in segs if s["transect"] == "MS" and s["forest_type"].startswith("R"))
    a_sw = sum(s["area_m2"] for s in segs if s["transect"] == "MS" and s["forest_type"].startswith("UT"))
    checks.append(f"MS riverine (blh) part: {n_blh} trees, {a_blh:.0f} m2 (Table 2: 145, 3,330); upper tidal (sw) part: {n_sw} trees, {a_sw:.0f} m2 (Table 2: 392, 4,189)")

    # forest-type summary
    for ft, (cond, soil, d2, d5, inund, sat, sal) in FT_HYDRO.items():
        r = ft_rows.setdefault(ft, dict(forest_type=ft, reach=FT_REACH[ft]))
        r.update(typical_hydrology=cond, soil_texture=soil, flood_depth_2yr14d=d2, flood_depth_5yr14d=d5,
                 inundation=inund, saturation_months_yr=sal and sat, salinity_in_storm_surge=sal)
        r["saturation_months_yr"] = sat
        el = {k: v[ft] for k, v in APP2.items() if ft in v}
        r["median_elev_m_by_transect"] = "; ".join(f"{k} {v:.2f}" for k, v in el.items())
        tt = [t for t in trees if t["canopy"] and t["forest_type"] == ft]
        r["app1_n_trees"] = len(tt)
        r["app1_transects"] = ",".join(sorted(set(t["transect"] for t in tt), key=ORDER.index))
        r["app1_area_m2"] = round(sum(s["area_m2"] for s in segs if s["forest_type"] == ft), 1)
        r["hydro_source"] = "Darst 2003 Table 4 p.13 (conditions, soil); Darst 2002 Table 10 p.26 (depths, inundation, saturation, salinity); Light 2002 App. II p.101 (elevations)"

    # ---- write
    os.makedirs(outdir, exist_ok=True)
    write(os.path.join(outdir, "light_transects.csv"),
          ["transect", "name", "study_name", "reach", "rkm", "rkm_fig15", "rkm_app1", "length_m", "area_m2", "n_plants",
           "subcanopy_area_m2", "subcanopy_n", "app1_area_m2", "app1_n_canopy", "app1_n_live_lt10", "app1_n_snags",
           "app1_ba_m2_ha", "app1_density_ha", "start_marker", "start_lat_nad27", "start_lon_nad27", "end_marker",
           "end_lat_nad27", "end_lon_nad27", "mmh_m", "mdh_m", "mdl_m", "table10_group", "sat_pct_high_blh_ham",
           "sat_pct_low_blh_mixed", "sat_pct_swamp2", "sat_pct_swamp1", "soil_ec_surface_n", "soil_ec_surface_min",
           "soil_ec_surface_max", "soil_ec_points", "note"], tr_rows)
    write(os.path.join(outdir, "light_forest_segments.csv"),
          ["transect", "seg_no", "fig_from_m", "fig_to_m", "length_m", "forest_type", "reach", "lewis_segment",
           "app1_from_m", "app1_to_m", "area_m2", "n_trees", "ba_m2_ha", "note"],
          [dict(s, source=f"Light 2002 Fig. 15 PDF p. {LIGHT_FIG[s['transect']][0]}") for s in segs])
    write(os.path.join(outdir, "light_forest_composition.csv"),
          ["level", "transect", "forest_type", "from_m", "to_m", "species", "basal_area_m2_ha", "relative_ba_pct",
           "density_per_ha", "n_stems", "n_trunks", "ba_m2", "area_m2", "source", "note"], comp)
    write(os.path.join(outdir, "light_trees.csv"),
          ["transect", "lewis_segment", "dist_m", "fig_m", "seg_no", "forest_type", "code", "species", "dbh_cm",
           "n_trunks", "ba_m2", "live", "canopy", "side", "pdf_page", "note"],
          [dict(transect=t["transect"], lewis_segment=t["segment"], dist_m=t["dist"], fig_m=round(t["fig_m"], 1),
                seg_no=t["seg_no"], forest_type=t["forest_type"], code=t["code"], species=t["species"],
                dbh_cm=";".join(f"{x:g}" for x in t["dbh"]), n_trunks=len(t["dbh"]), ba_m2=round(t["ba_m2"], 5),
                live=t["live"], canopy=t["canopy"], side=t["side"], pdf_page=t["page"], note=t["tnote"]) for t in trees])
    write(os.path.join(outdir, "light_forest_types.csv"),
          ["forest_type", "reach", "n_trees", "area_m2", "ba_m2_ha", "density_ha", "n_species", "rba_sum", "source",
           "typical_hydrology", "soil_texture", "flood_depth_2yr14d", "flood_depth_5yr14d", "inundation",
           "saturation_months_yr", "salinity_in_storm_surge", "median_elev_m_by_transect", "app1_n_trees",
           "app1_transects", "app1_area_m2", "hydro_source"], list(ft_rows.values()))

    # ---- report
    print("\nChecks:")
    for c in checks: print("  " + c)
    print("\nTransect totals (App. 1 live trees with a trunk >= 10 cm vs Light Table 2):")
    for r in tr_rows[:12]:
        print(f"  {r['transect']:3s} n {r['app1_n_canopy']:4d} vs {r['n_plants']:4d}   area {r['app1_area_m2']:7.1f} vs {r['area_m2']:6d}"
              f"   (+{r['app1_n_live_lt10']} live < 10 cm, {r['app1_n_snags']} snags)")
    print("\nDarst Table 2 rules applied to each transect x forest type (App. 1 trees):")
    for a in agree: print(f"  {a[0]:3s} {a[1]:7s} n={a[2]:4d} area={a[3]:6d} -> {a[4]:12s} {a[5]:7s} {'ok' if a[6] else 'DIFFERS'}")
    print(f"  agreement {sum(a[6] for a in agree)}/{len(agree)}")
    for tr in ORDER:
        tt = [t for t in trees if t["transect"] == tr and t["canopy"]]
        un = sum(1 for t in tt if not t["forest_type"])
        if un: print(f"  {tr}: {un} canopy trees with no forest type")
    return 0


def APP2_KEY(tr):
    return {"KN": "KN & KI", "KI": "KN & KI", "LK": "LK & DM", "DM": "LK & DM", "SN": "SN", "SH": "SH"}.get(tr, tr)


if __name__ == "__main__":
    a = sys.argv[1:]
    if not a:
        sys.exit(__doc__)
    sys.exit(main(*a))
