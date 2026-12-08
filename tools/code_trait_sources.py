#!/usr/bin/env python3
"""Code published tolerance ratings into data/trait_sources.csv.

Sources coded here (all published):
  USDA_PLANTS       USDA PLANTS characteristics API (Salinity, Shade, Anaerobic
                    Tolerance; the API's shade scale is reversed, High =
                    intolerant, and is coded accordingly). Salinity is the manuscript's salinity source
                    (Supp. Table 3). Shade and anaerobic tolerance are recorded
                    as USDA_PLANTS_extra: not a manuscript source for those axes,
                    so build_trait_ranges.R reports but does not use them.
  GilmanWatson1994 / Gilman2018
                    UF/IFAS EDIS tree fact sheets (ST series). One sheet per
                    species; only the current revision is online. Sheets last
                    revised in 2018 are coded as Gilman2018, others as
                    GilmanWatson1994 (note gives the revision year).
                    Shade <- "Light requirement"; flood <- "Soil tolerances"
                    (extended flooding = 3; wet / occasionally wet = 2; only
                    well-drained = 1). "Aerosol salt tolerance" is salt spray,
                    not soil salinity: recorded as Gilman_aerosol_extra, unused.
  McKnight1981      Table 2.3 (shade and flood tolerance), read from the PDF.
  Wilhite           Silvics of North America, Juniperus silicicola.
  Jones2006         Wetlands 26:830-844, flood only; relative ranking of 12
                    species. Morella/Salix ("responded more positively to
                    flooding") = tolerant; Magnolia/Ilex/Persea ("less
                    flood-tolerant" swamp species, above all upland species) =
                    intermediate.
  Stoffella2010     Appl. Veg. Sci. 13:439-449, flood only. Table 1 slope (b1)
                    of survival on relative elevation, limestone islands: low
                    slope = low sensitivity to flooding. The 8 species split at
                    a gap (<= 0.07 vs >= 0.18): low group = tolerant, high
                    group (with the upland Ficus, Bursera) = intolerant.
Not coded (no copy available): Theriot 1993.

Raw downloads are cached in data/raw_traits/ (not committed).
Run from the project root:  python3 tools/code_trait_sources.py
"""
import csv, html, json, os, re, time, urllib.parse, urllib.request
from http.cookiejar import CookieJar

ROOT = "data"
RAW = os.path.join(ROOT, "raw_traits")
OUT = os.path.join(ROOT, "trait_sources.csv")
CODED = {"Stoffella2010", "USDA_PLANTS", "USDA_PLANTS_extra", "GilmanWatson1994", "Gilman2018",
         "Gilman_aerosol_extra", "McKnight1981", "Wilhite", "Jones2006"}

NAMES = {"acerub": "Acer rubrum", "betnig": "Betula nigra", "caraqu": "Carya aquatica",
         "carcar": "Carpinus caroliniana", "cellae": "Celtis laevigata",
         "cepocc": "Cephalanthus occidentalis", "corfoe": "Cornus foemina", "crafla": "Crataegus flava",
         "cravir": "Crataegus viridis", "diovir": "Diospyros virginiana", "foracu": "Forestiera acuminata",
         "fracar": "Fraxinus caroliniana", "frapro": "Fraxinus profunda", "gleaqu": "Gleditsia aquatica",
         "ilecas": "Ilex cassine", "junsil": "Juniperus virginiana", "liqsty": "Liquidambar styraciflua",
         "magvir": "Magnolia virginiana", "myrcer": "Myrica cerifera", "nysaqu": "Nyssa aquatica",
         "nysbif": "Nyssa biflora", "perpal": "Persea palustris", "plaaqu": "Planera aquatica",
         "quelau": "Quercus laurifolia", "quelyr": "Quercus lyrata", "quevir": "Quercus virginiana",
         "sabpal": "Sabal palmetto", "salcar": "Salix caroliniana", "taxdis": "Taxodium distichum",
         "ulmame": "Ulmus americana"}

# EDIS ST fact sheets that exist for study species (found by scanning ST001-ST720 titles).
# Sabal palmetto ST575 has been rewritten without the Gilman fields, so it is not used.
EDIS = {"acerub": "ST041", "betnig": "ST094", "carcar": "ST120", "cellae": "ST138", "diovir": "ST231",
        "ilecas": "ST299", "junsil": "ST326", "liqsty": "ST358", "magvir": "ST384", "quelau": "ST549",
        "quevir": "ST564", "taxdis": "ST620", "ulmame": "ST649"}

# McKnight et al. 1981, Table 2.3: (shade, flood) wording as printed; page = report page.
MCK = {
    "fracar": ("intermediate", "tolerant", "Carolina ash; shade 'Intermediate, seedlings moderately tolerant'"),
    "frapro": ("intermediate", "tolerant", "Pumpkin ash"),
    "betnig": ("intolerant", "moderately tolerant", "River birch"),
    "cepocc": ("tolerant", "tolerant", "Common buttonbush"),
    "taxdis": ("intermediate", "tolerant", "Baldcypress"),
    "ulmame": ("tolerant", "moderately tolerant", "American elm"),
    "plaaqu": ("tolerant", "tolerant", "Water elm (Planera aquatica)"),
    "liqsty": ("intolerant", "moderately tolerant", "Sweetgum"),
    "nysbif": ("intermediate", "tolerant", "Swamp tupelo (N. sylvatica var. biflora)"),
    "nysaqu": ("intolerant", "tolerant", "Water tupelo"),
    "cellae": ("very tolerant", "moderately tolerant to intolerant", "Hackberry and sugarberry (C. occidentalis and C. laevigata, one entry)"),
    "crafla": ("intermediate to intolerant", "moderately tolerant", "Hawthorn (Crataegus spp., genus-level entry)"),
    "cravir": ("intermediate to intolerant", "moderately tolerant", "Hawthorn (Crataegus spp., genus-level entry)"),
    "caraqu": ("intermediate", "moderately tolerant", "Water hickory"),
    "carcar": ("very tolerant", "weakly tolerant", "American hornbeam"),
    "gleaqu": ("intolerant", "moderately tolerant", "Waterlocust"),
    "perpal": ("tolerant", "moderately tolerant", "Swamp bay (Persea borbonia var. pubescens = P. palustris)"),
    "magvir": ("moderately tolerant", "moderately tolerant", "Sweetbay"),
    "acerub": ("tolerant", "moderately tolerant", "Red maple"),
    "quelau": ("intermediate to intolerant", "moderately tolerant to weakly tolerant", "Laurel oak; flood 'Moderately to weakly tolerant'"),
    "quevir": ("intolerant", "weakly tolerant to intolerant", "Live oak"),
    "quelyr": ("intolerant to intermediate", "moderately tolerant", "Overcup oak; shade printed 'Moderately intolerant', coded as intolerant-intermediate"),
    "diovir": ("tolerant", "moderately tolerant", "Common persimmon"),
    "foracu": ("tolerant", "tolerant", "Swamp-privet"),
}
MCK_NA = {"corfoe": "not in Table 2.3 (only C. florida, C. drummondii)",
          "salcar": "not in Table 2.3 (only Salix nigra, S. exigua)",
          "ilecas": "not in Table 2.3 (only Ilex opaca, I. decidua)",
          "myrcer": "not in Table 2.3", "junsil": "not in Table 2.3", "sabpal": "not in Table 2.3"}

JONES = {"myrcer": ("tolerant", "Morella cerifera; among the most flood-tolerant (Annona > Morella > Salix)"),
         "salcar": ("tolerant", "among the most flood-tolerant (Annona > Morella > Salix)"),
         "magvir": ("intermediate", "'less flood-tolerant' swamp species; ranked above all upland species"),
         "ilecas": ("intermediate", "'less flood-tolerant' swamp species; ranked above all upland species"),
         "perpal": ("intermediate", "tested as 'Persea borbonia L. (Red Bay)' from Everglades tree islands; lowest-ranked swamp species")}

STOFFELLA = {"acerub": ("tolerant", "Table 1 limestone b1 = 0.04 (P < 0.05); peat 0.03 NS"),
             "ilecas": ("tolerant", "Table 1 limestone b1 = 0.03 (P < 0.01); peat 0.006 NS"),
             "myrcer": ("tolerant", "Morella cerifera; Table 1 limestone b1 = 0.07 (P < 0.01); 'low sensitivity to flooding'"),
             "perpal": ("intolerant", "Table 1 limestone b1 = 0.20 (P < 0.01), peat 0.04 (P < 0.01); same slope as upland Bursera/Ficus")}


def get_json(url):
    for i in range(4):
        try:
            return json.load(urllib.request.urlopen(url, timeout=60))
        except Exception as e:
            err = e
            time.sleep(2 * (i + 1))
    raise err


def usda(code):
    f = os.path.join(RAW, "usda", code + ".json")
    if os.path.exists(f):
        return json.load(open(f))
    B = "https://plantsservices.sc.egov.usda.gov/api/"
    nm = NAMES[code]
    res = get_json(B + "PlantSearch?searchText=" + urllib.parse.quote(nm))
    sp = [r["Plant"] for r in res if r["Plant"]["Rank"] == "Species"
          and nm.lower() in re.sub("</?i>", "", r["Plant"]["ScientificName"]).lower()]
    p = get_json(B + "PlantProfile?symbol=" + sp[0]["Symbol"])
    acc = p["AcceptedId"] or p["Id"]
    d = {"profile": {k: p[k] for k in ("Id", "Symbol", "ScientificName", "AcceptedId", "HasCharacteristics")},
         "characteristics": get_json(B + f"PlantCharacteristics/{acc}")}
    os.makedirs(os.path.dirname(f), exist_ok=True)
    json.dump(d, open(f, "w"), indent=1)
    return d


def edis(code, st):
    f = os.path.join(RAW, "edis", f"{code}_{st}.html")
    if not os.path.exists(f):
        op = urllib.request.build_opener(urllib.request.HTTPCookieProcessor(CookieJar()))
        op.addheaders = [("User-Agent", "Mozilla/5.0")]
        os.makedirs(os.path.dirname(f), exist_ok=True)
        open(f, "wb").write(op.open(f"https://ask.ifas.ufl.edu/en/publication/{st}", timeout=60).read())
    t = open(f, encoding="utf8", errors="ignore").read()
    t = re.sub(r"<script.*?</script>|<style.*?</style>", " ", t, flags=re.S)
    t = html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", t)))
    stop = r"(?=\s(?:Soil tolerances|Drought tolerance|Aerosol salt tolerance|Soil salt tolerance|Other|Roots|Light requirement|Winter interest)\b)"
    g = lambda k: (m.group(1).strip() if (m := re.search(k + r":\s*(.*?)" + stop, t)) else None)
    yrs = sorted({int(y) for y in re.findall(r"(?:Original publication date|Revised|Reviewed)[^.]{0,40}?((?:19|20)\d\d)", t)})
    return {"light": g("Light requirement"), "soil": g("Soil tolerances"),
            "aerosol": g("Aerosol salt tolerance"), "years": yrs}


def gilman_light(s):
    s = s.lower()
    if "shade tolerant" in s or re.fullmatch(r"(partial )?shade", s):
        return 3
    if "shade" in s or "partial sun" in s:
        return 2
    return 1 if "full sun" in s else None


def gilman_flood(s):
    s = s.lower()
    if "extended flooding" in s:
        return 3, "extended flooding"
    if "wet" in s:
        return 2, "wet (" + "; ".join(x for x in s.split("; ") if "wet" in x) + ")"
    return 1, "well-drained only"


def main():
    rows = []
    add = lambda sp, tr, src, rating, score, note: rows.append(
        dict(species=sp, trait=tr, source=src, rating=rating or "", score="" if score is None else score, note=note))
    for code in NAMES:
        d = usda(code)
        ch = {c["PlantCharacteristicName"]: c["PlantCharacteristicValue"]
              for c in d["characteristics"] if c["CultivarName"] is None}
        sym = d["profile"]["Symbol"]
        url = f"https://plants.usda.gov/plant-profile/{sym}/characteristics"
        if not ch:
            for tr in ("salinity", "shade", "flood"):
                add(code, tr, "USDA_PLANTS" if tr == "salinity" else "USDA_PLANTS_extra", "", None,
                    f"{sym}: no characteristics data in PLANTS")
        else:
            add(code, "salinity", "USDA_PLANTS", ch.get("Salinity Tolerance"), None, f"{sym} Salinity Tolerance; {url}")
            lv = {"Low": 1, "Medium": 2, "High": 3}
            # The API's Shade Tolerance runs opposite to the website's wording
            # (High = Intolerant): e.g. BENI, LIST2, NYAQ2 are 'High' in the API,
            # 'Intolerant' on the website and in every other source. Coded reversed.
            add(code, "shade", "USDA_PLANTS_extra", ch.get("Shade Tolerance"),
                {"High": 1, "Medium": 2, "Low": 3}.get(ch.get("Shade Tolerance")),
                f"{sym} Shade Tolerance; API value reversed (High = intolerant); not a manuscript shade source")
            add(code, "flood", "USDA_PLANTS_extra", "anaerobic " + str(ch.get("Anaerobic Tolerance")),
                {"None": 1, **lv}.get(ch.get("Anaerobic Tolerance")),
                f"{sym} Anaerobic Tolerance; not a manuscript flood source")
        if code in EDIS:
            st = EDIS[code]
            e = edis(code, st)
            src = "Gilman2018" if 2018 in e["years"] else "GilmanWatson1994"
            rev = f"EDIS {st}, revisions {','.join(map(str, e['years'])) or 'undated'}; current version only"
            add(code, "shade", src, e["light"], gilman_light(e["light"]), f"{rev}; Light requirement")
            fs, fr = gilman_flood(e["soil"])
            add(code, "flood", src, fr, fs, f"{rev}; Soil tolerances: {e['soil']}")
            add(code, "salinity", "Gilman_aerosol_extra", "aerosol " + str(e["aerosol"]), None,
                f"{rev}; Aerosol (spray) salt tolerance, not soil salinity; not used")
        if code in MCK:
            sh, fl, note = MCK[code]
            add(code, "shade", "McKnight1981", sh, None, "Table 2.3: " + note)
            add(code, "flood", "McKnight1981", fl, None, "Table 2.3: " + note)
        else:
            for tr in ("shade", "flood"):
                add(code, tr, "McKnight1981", "", None, MCK_NA.get(code, "not in Table 2.3"))
        if code in JONES:
            add(code, "flood", "Jones2006", JONES[code][0], None, "relative ranking; " + JONES[code][1])
    for code, (r, note) in STOFFELLA.items():
        add(code, "flood", "Stoffella2010", r, None, "derived from survival slopes; " + note)
    add("junsil", "shade", "Wilhite", "intolerant", None,
        "J. silicicola: 'classed as intolerant to very intolerant of shade'")
    add("junsil", "flood", "Wilhite", "fairly tolerant", None,
        "J. silicicola: 'fairly tolerant of salt spray, wind, and flooding'")

    # keep any rows for sources this script does not code (e.g. Theriot, Stoffella entered by hand)
    keep = []
    if os.path.exists(OUT):
        keep = [r for r in csv.DictReader(open(OUT)) if r["source"] not in CODED]
    allr = sorted(keep + rows, key=lambda r: (r["species"], r["trait"], r["source"]))
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["species", "trait", "source", "rating", "score", "note"])
        w.writeheader()
        w.writerows(allr)
    print(f"Wrote {OUT}: {len(rows)} coded rows, {len(keep)} other rows kept")


if __name__ == "__main__":
    main()
