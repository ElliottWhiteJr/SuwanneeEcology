#!/usr/bin/env bash
## Download the public range data used by R/build_range_maps.R and R/build_fia_ranges.R. Run from the repository root.
##  - Little (1971-78) range maps: digitised USGS shapefiles as GeoJSON (github.com/wpetry/USTreeAtlas) -> data/little_ranges/
##  - USFS FIA DataMart PLOT and TREE tables for FL, GA, AL, SC -> data/fia/ (TREE filtered to live stems of the study species)
set -euo pipefail
mkdir -p data/little_ranges data/fia
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
git clone -q --depth 1 https://github.com/wpetry/USTreeAtlas "$tmp/atlas"
for lc in $(tail -n +2 tools/little_species_map.csv | cut -d, -f2 | grep -v '^$' | sort -u); do
  if [ -f "$tmp/atlas/geojson/$lc.geojson" ]; then cp "$tmp/atlas/geojson/$lc.geojson" data/little_ranges/; else echo "no map: $lc"; fi
done
SP=316,373,401,391,403,461,5432,6862,521,548,545,551,7455,591,67,68,611,653,7845,691,694,693,701,6511,721,131,722,820,822,827,838,912,922,925,221,222,971,972,973,500
for s in FL GA AL SC; do
  curl -sS -f --retry 4 -o data/fia/${s}_PLOT.csv https://apps.fs.usda.gov/fia/datamart/CSV/${s}_PLOT.csv
  curl -sS -f --retry 4 https://apps.fs.usda.gov/fia/datamart/CSV/${s}_TREE.csv | python3 -I tools/fia_filter_trees.py data/fia/${s}_tree_sel.csv.gz "$SP"
  echo "FIA $s done"
done
