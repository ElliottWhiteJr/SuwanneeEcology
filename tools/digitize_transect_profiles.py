"""Extract land-surface elevation profiles from the vector figures in
Lewis et al. (USGS Open-File Report 01-410): Figure 15 (MS = Upper),
Figure 21 (TK = Middle), Figure 28 (LK = Lower).

The profiles are drawn as one vector polyline per figure, so the vertices
are read exactly from the PDF drawing commands (no image tracing). Axis
calibration uses the tick marks on each figure (page coordinates, points;
y grows downward). Elevations are metres above NGVD 1929; distance is from
the beginning of the transect (upland end at MS and TK, riverbank at LK),
as in the report. Dashed "estimated elevation" segments, which lie off the
surveyed line (river banks), are not used.

It also reads the marker tables (Tables 5, 8, 12: marker number, distance
from the beginning of the transect, latitude and longitude, NAD27) from the
PDF text layer.

Usage: python3 tools/digitize_transect_profiles.py REPORT.pdf data/transect_elevation.csv [data/transect_markers.csv]
Needs pdfplumber.
"""
import sys, csv, re
import pdfplumber

# page, x of 0 m, points per metre, y of 0 m, points per metre, transect length (m)
CAL = {
    "Upper":  dict(page=26, x0=114.2, xs=(534.3 - 75.9) / 1200.0, y0=202.6, ys=(202.6 - 78.6) / 3.0, length=1009.0),
    "Middle": dict(page=31, x0=160.7, xs=(565.1 - 115.7) / 500.0, y0=598.5, ys=(598.5 - 452.6) / 1.5, length=411.9),
    "Lower":  dict(page=38, x0=138.6, xs=(542.5 - 138.6) / 160.0, y0=557.3, ys=(557.3 - 362.6) / 2.0, length=145.5),
}

MARKER_TABLES = {"Upper": ("Table 5. Marker locations on MS", 67, 94),
                 "Middle": ("Table 8. Marker locations on TK", 126, 140),
                 "Lower": ("Table 12. Marker locations on LK", 160, 165)}
ROW = re.compile(r"^\s*(\d{2,3})\s+([\d.]+)\s+(?:[\d.]+|-)\s+(\d+)º\s*(\d+)′\s*([\d.]+)″\s+(\d+)º\s*(\d+)′\s*([\d.]+)″")

def markers(pdf):
    out = []
    for tr, (title, lo, hi) in MARKER_TABLES.items():
        page = next(p for p in pdf.pages if title in (p.extract_text() or ""))
        for line in page.extract_text(layout=True).splitlines():
            m = ROW.match(line)
            if m and lo <= int(m.group(1)) <= hi:
                v = m.groups()
                lat = int(v[2]) + int(v[3]) / 60 + float(v[4]) / 3600
                lon = -(int(v[5]) + int(v[6]) / 60 + float(v[7]) / 3600)
                out.append((tr, int(v[0]), float(v[1]), round(lat, 6), round(lon, 6)))
        n = sum(1 for r in out if r[0] == tr)
        assert n == hi - lo + 1, f"{tr}: read {n} markers, expected {hi - lo + 1}"
    return out

def main(pdf_path, out_path, markers_path=None):
    rows = []
    with pdfplumber.open(pdf_path) as pdf:
        for tr, c in CAL.items():
            p = pdf.pages[c["page"] - 1]
            solid = [o for o in p.curves if not o.get("dash") or not o["dash"][0]]
            prof = max(solid, key=lambda o: len(o["pts"]))
            pts = [((x - c["x0"]) / c["xs"], (c["y0"] - y) / c["ys"]) for x, y in prof["pts"]]
            pts.sort()
            # marker squares (filled black rects ~2 pt wide) -> marker positions, for checking
            marks = sorted(((r["x0"] + r["x1"]) / 2 - c["x0"]) / c["xs"] for r in p.rects
                           if r.get("fill") and abs((r["x1"] - r["x0"]) - 2.2) < 0.3 and r["non_stroking_color"] in ((0, 0, 0, 1), (0.0, 0.0, 0.0, 1.0)))
            print(f"{tr}: {len(pts)} vertices, {pts[0][0]:.1f} to {pts[-1][0]:.1f} m (transect {c['length']} m); "
                  f"elevation {min(z for _, z in pts):.2f} to {max(z for _, z in pts):.2f} m; {len(marks)} markers")
            for d, z in pts:
                rows.append((tr, round(d, 2), round(z, 3)))
    with open(out_path, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["transect", "dist_m", "z_ngvd29_m"]); w.writerows(rows)
    print("Wrote", out_path)
    if markers_path:
        with pdfplumber.open(pdf_path) as pdf:
            mk = markers(pdf)
        with open(markers_path, "w", newline="") as f:
            w = csv.writer(f); w.writerow(["transect", "marker", "dist_m", "lat_nad27", "lon_nad27"]); w.writerows(mk)
        print("Wrote", markers_path, f"({len(mk)} markers)")

if __name__ == "__main__":
    main(*sys.argv[1:4])
