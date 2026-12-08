"""All USDA PLANTS characteristics for every species in the resurvey and in
Lewis et al.'s 12 transects (data/trees.csv codes via tools/code_trait_sources.NAMES,
plus data/light_trees.csv code/species pairs).

Same lookup as tools/code_trait_sources.py (PlantSearch on the scientific name,
species rank, then PlantCharacteristics of the accepted record), cached per
species in data/raw_traits/usda/<code>.json; existing cache files are reused.

Writes data/usda_characteristics.csv: species, scientific_name, usda_symbol,
usda_name, category, characteristic, value (base records only, not cultivars;
one row per species x characteristic x value).

Usage: python3 tools/fetch_usda_characteristics.py
       CFF_USDA_OFFLINE=1 uses the cache only (the PLANTS API returned HTTP 500,
       "Failed to generate SSPI context", for every request on 2026-12-08).
"""
import csv, json, os, re, sys, time, urllib.parse, urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join("data", "raw_traits", "usda")
B = "https://plantsservices.sc.egov.usda.gov/api/"


def get_json(url):
    err = None
    for i in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0", "Accept": "application/json"})
            return json.load(urllib.request.urlopen(req, timeout=60))
        except Exception as e:
            err = e
            time.sleep(2 * (i + 1))
    raise err


def usda(code, nm):
    f = os.path.join(RAW, code + ".json")
    if os.path.exists(f):
        return json.load(open(f))
    if os.environ.get("CFF_USDA_OFFLINE"):
        raise LookupError("not cached (CFF_USDA_OFFLINE set)")
    res = get_json(B + "PlantSearch?searchText=" + urllib.parse.quote(nm))
    sp = [r["Plant"] for r in res if r["Plant"]["Rank"] == "Species"
          and nm.lower() in re.sub("</?i>", "", r["Plant"]["ScientificName"]).lower()]
    if not sp:
        raise LookupError(f"{code}: no species-rank match for {nm}")
    p = get_json(B + "PlantProfile?symbol=" + sp[0]["Symbol"])
    acc = p["AcceptedId"] or p["Id"]
    d = {"profile": {k: p[k] for k in ("Id", "Symbol", "ScientificName", "AcceptedId", "HasCharacteristics")},
         "characteristics": get_json(B + f"PlantCharacteristics/{acc}")}
    os.makedirs(RAW, exist_ok=True)
    json.dump(d, open(f, "w"), indent=1)
    return d


def main():
    from code_trait_sources import NAMES
    names = dict(NAMES)
    with open(os.path.join("data", "light_trees.csv")) as fh:
        for r in csv.DictReader(fh):
            names.setdefault(r["code"], r["species"].strip())
    rows = []
    names.pop("snag", None)                       # dead stems in App. 1, not a species
    for code in sorted(names):
        try:
            d = usda(code, names[code])
        except Exception as e:
            print(f"  {code} ({names[code]}): {e}")
            continue
        sym = d["profile"]["Symbol"]; un = re.sub("</?i>", "", d["profile"]["ScientificName"] or "")
        ch = [c for c in d["characteristics"] if c.get("CultivarName") is None]
        if not ch:
            print(f"  {code} ({names[code]}, {sym}): no characteristics in PLANTS")
        for c in ch:
            rows.append([code, names[code], sym, un, c.get("PlantCharacteristicCategory"),
                         c["PlantCharacteristicName"], c.get("PlantCharacteristicValue")])
    with open(os.path.join("data", "usda_characteristics.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["species", "scientific_name", "usda_symbol", "usda_name", "category", "characteristic", "value"])
        w.writerows(rows)
    print(f"{len(names)} species; {len({r[0] for r in rows})} with characteristics; wrote data/usda_characteristics.csv")


if __name__ == "__main__":
    main()
