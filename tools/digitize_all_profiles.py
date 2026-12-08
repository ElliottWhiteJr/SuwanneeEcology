"""Land-surface elevation profiles and marker tables for all 12 Lewis et al. transects
(USGS OFR 01-410, Figs. 7, 10, 12, 15, 17, 18, 21, 23, 24, 25, 28, 29), on the
distance axis of the report's Appendix 1 tree list (data/light_trees.csv).

Each profile is one or two solid vector polylines per figure (dashed "estimated
elevation" lines are not used), read exactly from the PDF drawing commands as in
tools/digitize_transect_profiles.py, whose axis calibration is reused unchanged for
MS, TK and LK. For the other figures the x axis is calibrated on the tick marks under
the distance labels and the y axis on the tick marks beside the elevation labels
(linear fits; residuals printed). Elevations are metres above NGVD 1929 ("sea level"
in the report, p. vi).

KI correction: Lewis Fig. 18 (KI) plots the KI line 1.00 m lower than every other source:
Light et al. 2002 Fig. 15 draws the same polyline 0.995 m higher (IQR 0.993-0.996; the
other 11 transects agree with Lewis within 1 cm), KI starts on KN between markers 106 and
107 where KN is ~1.0 m (Lewis Fig. 17; Fig. 18 has 0.22 m), and Light App. II gives a
median of 1.57 m for KN & KI UTblh (Fig. 18: 0.58 m). Fig. 18's elevation labels are taken
to be 1 m too low and Z_CORRECTION adds 1.00 m to KI (set it to {} for the figure as printed).

Distances: the figures plot "distance from beginning of transect" (riverbank origin at
CF, FK, KN, LK, DM, ...); App. 1 and the marker tables give distance from the
beginning of the transect, or of the segment at CF and FK, and run opposite to the
figure axis at KN and in the CF West and FK West segments. Per transect segment,
app1 = s * (fig - c) with s = +-1 from the marker order; c is the median offset of
the marker squares on the figure from the tabulated marker distances, except where
the figure and table share their origin (s = +1, first marker at 0 m on both), where
c = 0 so that MS, TK and LK reproduce data/transect_elevation.csv.

Usage: python3 tools/digitize_all_profiles.py data/Lewis_transects.pdf \
           data/light_transect_elevation.csv data/light_transect_markers.csv
Needs pdfplumber. Reuses tools/digitize_transect_profiles.py (calibration of MS, TK,
LK) and tools/transcribe_light_forest.py (axis-label runs, marker table parser).
"""
import sys, os, csv, re, statistics
import pdfplumber

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import digitize_transect_profiles as D
import transcribe_light_forest as T

OLD_CAL = {"MS": D.CAL["Upper"], "TK": D.CAL["Middle"], "LK": D.CAL["Lower"]}
# Lewis segments (markers): CF p. 8, FK p. 15; elsewhere one segment named "" as in light_trees.csv
SEGMENTS = {"CF": {"West": range(1, 8), "East": range(8, 22)},
            "FK": {"East": range(52, 59), "West": range(59, 67)}}
for _tr, (_lo, _hi) in T.MARKERS.items():
    SEGMENTS.setdefault(_tr, {"": range(_lo, _hi + 1)})
Z_CORRECTION = {"KI": 1.00}   # m; see docstring
FIG_NO = {"CF": 7, "LL": 10, "FK": 12, "MS": 15, "KN": 17, "KI": 18, "TK": 21, "SN": 23,
          "SH": 24, "BC": 25, "LK": 28, "DM": 29}


MROW = re.compile(r"(?<![\d.])(\d{1,3})\s+(-?[\d.]+)\s+(?:[\d.]+|-)\s+(\d+)º\s*(\d+)\s*′?\s*([\d.]+)\s*″?"
                  r"\s+(\d+)º\s*(\d+)\s*′?\s*([\d.]+)\s*″?")


def read_marker_coords(pdf):
    """Marker tables 2-13 -> {marker: (dist_m, lat, lon)} (NAD27). As T.read_marker_coords, but
    tolerant of a space before the minute/second signs (marker 124, Table 7)."""
    found = {}
    for i in range(5, 40):
        for line in (pdf.pages[i].extract_text(layout=True) or "").splitlines():
            for m in MROW.finditer(line):
                g = m.groups()
                found.setdefault(int(g[0]), (float(g[1]), round(int(g[2]) + int(g[3]) / 60 + float(g[4]) / 3600, 6),
                                             round(-(int(g[5]) + int(g[6]) / 60 + float(g[7]) / 3600), 6)))
    return found


def linfit(pairs):
    n = len(pairs); mx = sum(a for a, _ in pairs) / n; my = sum(b for _, b in pairs) / n
    b = sum((a - mx) * (v - my) for a, v in pairs) / sum((a - mx) ** 2 for a, _ in pairs)
    a = my - b * mx
    return a, b, max(abs(a + b * x - v) for x, v in pairs)


def calibrate(p, tr):
    """-> (fx, fy, info): page x -> figure metres, page y -> m NGVD29."""
    pg, row = T.LEWIS_FIG[tr]
    runs = T.axis_runs(p)
    ax = [r for r in runs if r["row"] == row][0]
    prev_y = max([r["y"] for r in runs if r["row"] < row] + [0])
    # y axis: numeric labels left of the plot with a short horizontal tick just right of them
    ticks = [l for l in p.lines if abs(l["top"] - l["bottom"]) < 0.1 and l["x1"] - l["x0"] < 12]
    yp = []
    for w in p.extract_words():
        if not re.match(r"^\d(\.\d)?$", w["text"]): continue
        cy = (w["top"] + w["bottom"]) / 2
        if not (prev_y < cy < ax["y"]) or not (ax["x0"] - 140 < w["x1"] < ax["x0"] - 5): continue
        t = [l for l in ticks if abs(l["top"] - cy) < 4 and 0 < l["x0"] - w["x1"] < 15]
        if t: yp.append((min(t, key=lambda l: abs(l["top"] - cy))["top"], float(w["text"]), round(t[0]["x0"])))
    col = statistics.mode(x for _, _, x in yp)          # the y-axis tick column
    yp = [(y, v) for y, v, x in yp if x == col]
    ya, yb, yres = linfit(yp)
    info = dict(x_res_m=ax["res"], y_res_m=yres, y_labels=sorted(v for _, v in yp), band=(prev_y, ax["y"]),
                xlo=ax["xlo"], xhi=ax["xhi"])
    if tr in OLD_CAL:
        c = OLD_CAL[tr]
        info["generic_vs_old"] = dict(
            dx_m_at_0=(ax["a"] + ax["b"] * c["x0"]), dx_m_at_end=(ax["a"] + ax["b"] * (c["x0"] + c["xs"] * c["length"])) - c["length"],
            dz_m_at_0=(ya + yb * c["y0"]), dz_m_at_top=(ya + yb * (c["y0"] - c["ys"] * 1.0)) - 1.0)
        return (lambda x, c=c: (x - c["x0"]) / c["xs"]), (lambda y, c=c: (c["y0"] - y) / c["ys"]), info
    return (lambda x: ax["a"] + ax["b"] * x), (lambda y: ya + yb * y), info


def marker_squares(p, tr, fx, info):
    """Filled marker squares in the figure (legend square excluded) -> [(fig_m, label or None)],
    label = the nearest marker number within 20 pt."""
    lo, hi = T.MARKERS[tr]; y0, y1 = info["band"]
    ws = p.extract_words()
    labs = [w for w in ws if w["text"].isdigit() and lo <= int(w["text"]) <= hi and y0 < w["top"] < y1 - 3]
    legend = [w for w in ws if w["text"] == "MARKERS" and y0 < w["top"] < y1]
    sq = [r for r in p.rects if r.get("fill") and 1 < r["width"] < 4 and 1 < r["height"] < 4
          and y0 < r["top"] < y1 and info["xlo"] - 15 < r["x0"] < info["xhi"] + 15]
    out = []
    for s in sq:
        cx, cy = (s["x0"] + s["x1"]) / 2, (s["top"] + s["bottom"]) / 2
        if any(abs(T.mid(w) - cy) < 6 and 0 < w["x0"] - s["x1"] < 40 for w in legend): continue
        lab = None
        if labs:
            l = min(labs, key=lambda w: ((w["x0"] + w["x1"]) / 2 - cx) ** 2 + (T.mid(w) - cy) ** 2)
            if (((l["x0"] + l["x1"]) / 2 - cx) ** 2 + (T.mid(l) - cy) ** 2) ** .5 < 20: lab = int(l["text"])
        out.append((fx(cx), lab))
    return out


def solid_paths(p, fx, fy, info):
    y0, y1 = info["band"]
    out = []
    for o in p.curves:
        if o.get("dash") and o["dash"][0]: continue
        if (o.get("linewidth") or 0) < 0.9: continue
        xs = [x for x, _ in o["pts"]]; ys = [y for _, y in o["pts"]]
        if max(xs) - min(xs) < 2: continue          # stray stub (SH at 0 m)
        if not (y0 < min(ys) and max(ys) < y1 and info["xlo"] - 20 < min(xs) and max(xs) < info["xhi"] + 20): continue
        out.append(sorted((fx(x), fy(y)) for x, y in o["pts"]))
    return out


def main(pdf_path, out_path, markers_path):
    prof_rows, mk_rows, report = [], [], []
    with pdfplumber.open(pdf_path) as pdf:
        coords = read_marker_coords(pdf)
        old = T.read_marker_coords(pdf)
        assert all(coords[k] == v for k, v in old.items() if k in coords), "marker parser disagrees with transcribe_light_forest"
        for tr in T.ORDER:
            pg, row = T.LEWIS_FIG[tr]
            p = pdf.pages[pg - 1]
            fx, fy, info = calibrate(p, tr)
            sq = marker_squares(p, tr, fx, info)
            paths = solid_paths(p, fx, fy, info)
            used = set()
            for seg, mrange in SEGMENTS[tr].items():
                ms = [m for m in mrange]
                missing = [m for m in ms if m not in coords]
                assert not missing, (tr, seg, missing)
                d0 = [coords[m][0] for m in ms]
                # orientation and offset from the labelled squares (median: robust to a few mislabels)
                pairs = [(coords[lab][0], f) for f, lab in sq if lab in ms]
                s = 1 if statistics.correlation([d for d, _ in pairs], [f for _, f in pairs]) > 0 else -1
                c_fit = statistics.median(f - s * d for d, f in pairs)
                # figure origin = beginning of the transect: a marker at 0 m (s = +1) or the
                # segment's far-end marker (s = -1; CF East marker 21, KN marker 121)
                if s == 1 and min(d0) == 0.0 and abs(c_fit) < 1.0: c = 0.0
                elif s == -1 and abs(c_fit - max(d0)) < 1.0: c = max(d0)
                else: c = c_fit
                to_app1 = lambda f, s=s, c=c: s * (f - c)
                fig_lo, fig_hi = sorted((c + s * min(d0), c + s * max(d0)))
                mine = [i for i, pth in enumerate(paths) if min(pth[-1][0], fig_hi + 5) - max(pth[0][0], fig_lo - 5) > 0]
                used.update(mine)
                pts = sorted((to_app1(f), z) for i in mine for f, z in paths[i])
                for d, z in pts:
                    prof_rows.append((tr, seg, round(d, 2), round(z + Z_CORRECTION.get(tr, 0.0), 3)))
                # each marker <- the nearest square (by position) within 5 m; label agreement recorded
                segsq = [(to_app1(f), lab) for f, lab in sq if fig_lo - 5 <= f <= fig_hi + 5]
                resid, mislab = [], 0
                for m in ms:
                    near = [(abs(d - coords[m][0]), d, lab) for d, lab in segsq if abs(d - coords[m][0]) < 5]
                    if near:
                        _, d, lab = min(near); resid.append(d - coords[m][0]); mislab += lab is not None and lab != m
                        mk_rows.append((tr, seg, m, coords[m][0], coords[m][1], coords[m][2], round(d, 2), "" if lab is None else lab))
                    else:
                        mk_rows.append((tr, seg, m, coords[m][0], coords[m][1], coords[m][2], "", ""))
                report.append(dict(tr=tr, seg=seg, fig=FIG_NO[tr], page=pg, s=s, c=c, c_fit=c_fit, n_paths=len(mine),
                                   n_pts=len(pts), d_lo=pts[0][0], d_hi=pts[-1][0], seg_lo=min(d0), seg_hi=max(d0),
                                   zmin=min(z for _, z in pts) + Z_CORRECTION.get(tr, 0.0), zmax=max(z for _, z in pts) + Z_CORRECTION.get(tr, 0.0),
                                   n_sq=len(resid), n_mk=len(ms), mislab=mislab,
                                   resid_med=statistics.median(resid), max_abs_resid=max(abs(r) for r in resid), rms_resid=(sum(r * r for r in resid) / len(resid)) ** .5,
                                   **{k: v for k, v in info.items() if k in ("x_res_m", "y_res_m", "y_labels", "generic_vs_old")}))
            unused = [i for i in range(len(paths)) if i not in used]
            if unused: print(f"  {tr}: {len(unused)} solid path(s) outside every segment, not used")
    prof_rows.sort(key=lambda r: (T.ORDER.index(r[0]), r[1], r[2]))
    with open(out_path, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["transect", "lewis_segment", "dist_m", "z_ngvd29_m"]); w.writerows(prof_rows)
    with open(markers_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["transect", "lewis_segment", "marker", "dist_m", "lat_nad27", "lon_nad27", "fig_dist_m", "fig_label"])
        w.writerows(mk_rows)
    for r in report:
        g = r.get("generic_vs_old")
        print(f"{r['tr']:2s} {r['seg']:4s} Fig {r['fig']:2d} p{r['page']}: s={r['s']:+d} c={r['c']:.2f} (fit {r['c_fit']:.2f}); "
              f"{r['n_paths']} path(s), {r['n_pts']} vertices, {r['d_lo']:.1f}..{r['d_hi']:.1f} m (markers {r['seg_lo']}..{r['seg_hi']}); "
              f"z {r['zmin']:.2f}..{r['zmax']:.2f}{' (incl. +%.2f m correction)' % Z_CORRECTION[r['tr']] if r['tr'] in Z_CORRECTION else ''}; squares {r['n_sq']}/{r['n_mk']} ({r['mislab']} label mismatch), marker resid median {r['resid_med']:+.2f} max {r['max_abs_resid']:.2f} rms {r['rms_resid']:.2f} m; "
              f"axis fit resid x {r['x_res_m']:.2f} m, y {r['y_res_m']:.3f} m"
              + (f"; generic-vs-old cal dx {g['dx_m_at_0']:.2f}/{g['dx_m_at_end']:.2f} m dz {g['dz_m_at_0']:.3f}/{g['dz_m_at_top']:.3f} m" if g else ""))
    print(f"Wrote {out_path} ({len(prof_rows)} rows), {markers_path} ({len(mk_rows)} rows)")


if __name__ == "__main__":
    if len(sys.argv) != 4: sys.exit(__doc__)
    main(*sys.argv[1:4])
