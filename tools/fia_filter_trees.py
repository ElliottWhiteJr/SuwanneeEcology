## Stream an FIA DataMart TREE.csv on stdin; keep live stems (STATUSCD 1) of the listed SPCD codes.
## Usage: curl .../<ST>_TREE.csv | python3 -I tools/fia_filter_trees.py <out.csv.gz> <spcd,spcd,...>
import sys, csv, gzip
keep = {int(x) for x in sys.argv[2].split(",")}
r = csv.reader(sys.stdin)
h = next(r); ix = [h.index(c) for c in ("PLT_CN", "INVYR", "SPCD", "STATUSCD", "DIA")]
with gzip.open(sys.argv[1], "wt") as o:
    o.write("PLT_CN,INVYR,SPCD,DIA\n")
    for row in r:
        try:
            if row[ix[3]] == "1" and int(float(row[ix[2]])) in keep:
                o.write(",".join([row[ix[0]], row[ix[1]], str(int(float(row[ix[2]]))), row[ix[4]]]) + "\n")
        except (ValueError, IndexError):
            pass
