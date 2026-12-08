#!/usr/bin/env python3
"""Transcription of Light et al. (2002, USGS Professional Paper 1656-A), Appendix III:
field observations of soil moisture, water-surface elevation and flow at transects,
1996-99. Pages 106 (D, MS = Upper), 108 (F, TK = Middle) and 112 (J, LK = Lower, and DM).

Read by eye from page images rendered at 170 dpi, column assignments checked against
the PDF text layer. Distances share the origin of Lewis et al. (OFR 01-410) and of
data/transect_elevation.csv. Elevations are m above sea level (NGVD29).

Writes:
  data/light_app3_obs.csv     one row per observation
      site, transect, date, dist_m, kind (soil / wse / river_stage / flow_obs),
      soil (dry / sat / inun), wse_m, time (local), flow (as printed), note
  data/light_app3_visits.csv  one row per site visit
      site, transect, date, daily_stage_m, daily_stage_kind, flow_cms, flow_basis

Soil moisture refers to the upper 6 cm of soil: inun = standing water, sat = water
squeezed from a handful of soil, dry = neither (report p. 5).

Usage: python3 tools/transcribe_light_app3.py [outdir]   (default data/)
"""
import csv, os, sys

TRANSECT = {"MS": "Upper", "TK": "Middle", "LK": "Lower", "DM": "Demory"}

SITES = {
 "MS": {
  "dates": ["1997-01-16","1997-01-17","1997-07-01","1997-09-08","1997-10-20",
            "1998-10-07","1999-03-24","1999-04-20","1999-06-29","1999-09-08"],
  # soil: dist -> {column (1-based): class}
  "soil": [
   (0.0,   {5:"dry",6:"sat",7:"sat",8:"sat",9:"sat",10:"dry"}),
   (36.7,  {5:"sat",6:"inun"}),
   (48.2,  {5:"dry",6:"inun",7:"dry",8:"dry",9:"dry",10:"dry"}),
   (102.6, {5:"dry",6:"sat",7:"dry",8:"dry",9:"dry",10:"dry"}),
   (150.5, {c:"dry" for c in range(5,11)}),
   (200.0, {c:"dry" for c in range(5,11)}),
   (225.9, {10:"sat"}),
   (238.1, {5:"sat",6:"inun",7:"sat",8:"sat",9:"sat",10:"sat"}),
   (261.0, {5:"sat",6:"inun",7:"sat",8:"sat",9:"sat",10:"sat"}),
   (291.5, {5:"sat",6:"inun",7:"sat",8:"sat",9:"sat",10:"sat"}),
   (325.4, {6:"inun",9:"sat",10:"sat"}),
   (358.7, {6:"inun",9:"sat",10:"sat"}),
   (391.7, {6:"inun",9:"sat",10:"sat"}),
   (416.2, {6:"inun",10:"inun"}),
   (420.7, {6:"inun",9:"sat",10:"sat"}),
   (452.7, {6:"inun",9:"dry",10:"dry"}),
   (453.2, {10:"inun"}), (454.2, {10:"inun"}), (458.2, {10:"inun"}), (461.2, {10:"inun"}),
   (475.4, {6:"inun",9:"sat",10:"sat"}),
   (515.4, {6:"inun",9:"sat",10:"sat"}),
   (533.4, {10:"sat"}),
   (553.1, {6:"inun",9:"dry",10:"dry"}),
   (590.7, {6:"inun",9:"sat",10:"dry"}),
   (626.2, {10:"sat"}),
   (639.2, {6:"inun",9:"dry",10:"dry"}),
   (676.2, {6:"inun",9:"sat",10:"sat"}),
   (704.0, {6:"inun",9:"dry",10:"sat"}),
   (737.8, {6:"inun",9:"sat",10:"sat"}),
   (770.0, {10:"sat"}),
   (774.0, {6:"inun",9:"sat",10:"dry"}),
   (804.3, {6:"inun",9:"dry",10:"dry"}),
   (845.0, {6:"inun",9:"dry",10:"dry"}),
   (889.5, {6:"dry",9:"dry",10:"dry"}),
   (917.4, {6:"dry",9:"dry",10:"dry"}),
   (931.4, {10:"sat"}),
   (945.4, {10:"sat"}),
   (970.1, {6:"inun",9:"sat",10:"dry"}),
   (1003.7,{6:"dry",9:"dry"}),
  ],
  # wse: (dist, column, wse_m or None, time, flow, note)
  "wse": [
   (307.9,3,0.996,"17:35","",""), (307.9,5,0.801,"17:45","",""),
   (307.9,6,1.880,"12:17","flowing",""), (307.9,7,0.968,"16:20","",""),
   (307.9,8,0.926,"11:50","",""), (307.9,9,0.968,"13:04","",""),
   (307.9,10,0.837,"9:50","",""),
   (755.0,1,1.045,"15:30","",""), (755.0,2,1.029,"15:05","",""),
   (755.0,4,0.873,"15:30","",""), (755.0,6,1.877,"13:43","",""),
   (755.0,9,0.840,"13:35","",""), (755.0,10,0.798,"10:50","",""),
   (932.0,1,1.107,"14:00","",""), (932.0,2,1.108,"11:00","",""),
   (932.0,4,0.927,"16:50","",""), (932.0,6,1.913,"14:38","",""),
   (932.0,9,0.768,"14:15","",""), (932.0,10,None,"11:30","","no water"),
  ],
  "river": [(1,1.112,"12:15",""),(2,0.777,"17:35",""),(4,0.748,"17:35",""),
            (6,1.942,"15:00",""),(9,0.801,"14:31","")],
  "daily_stage": [1.05,0.84,0.89,0.82,0.56,1.92,0.73,0.63,0.71,0.76],
  "daily_stage_kind": "mean daily stage, interpolated between gages",
  "flow": [232,176,190,170,105,402,148,122,143,155],
  "flow_basis": "Branford-Fort White, from transect stage-discharge rating",
  "hummock": set(), "creek_note": {},
 },
 "TK": {
  "dates": ["1997-04-02","1997-04-03","1997-09-09","1997-10-21","1998-01-28",
            "1998-09-09","1999-02-19","1999-03-24","1999-06-28","1999-09-07"],
  "soil": [
   (-2.7,  {4:"dry"}),
   (0.0,   {4:"sat",6:"sat",7:"sat",8:"sat",9:"sat",10:"sat"}),
   (29.6,  {4:"sat",6:"inun",7:"inun",8:"sat",9:"sat",10:"inun"}),
   (42.1,  {1:"inun"}),
   (54.6,  {4:"sat",6:"inun",7:"inun",8:"sat",9:"sat",10:"inun"}),
   (84.3,  {4:"sat",6:"inun",7:"inun",8:"sat",9:"sat",10:"sat"}),
   (110.5, {4:"sat",6:"inun",7:"inun",8:"sat",9:"sat",10:"inun"}),
   (125.5, {1:"inun",6:"inun"}),
   (140.4, {6:"inun",7:"inun",9:"sat",10:"sat"}),
   (173.1, {1:"sat",6:"inun",7:"inun",9:"sat",10:"inun"}),
   (205.9, {6:"sat",7:"sat",9:"sat",10:"inun"}),
   (241.4, {6:"sat",7:"sat",9:"inun",10:"inun"}),
   (262.0, {2:"inun",9:"inun"}),
   (271.0, {6:"sat",7:"sat",9:"inun",10:"inun"}),
   (305.8, {2:"inun",6:"inun",7:"inun",9:"inun",10:"inun"}),
   (333.0, {6:"sat",7:"sat",9:"sat",10:"sat"}),
   (361.1, {6:"inun",7:"inun",9:"sat",10:"inun"}),
   (392.2, {6:"inun",7:"inun",9:"sat",10:"inun"}),
   (411.9, {6:"sat",7:"sat",9:"sat",10:"sat"}),
  ],
  "soil_flow": {(262.0,9):"flow out"},
  "wse": [
   (95.0,1,0.720,"16:05","no flow",""),
   (95.0,2,0.705,"9:45","",""), (95.0,2,0.699,"15:35","",""),
   (95.0,3,0.583,"15:22","",""), (95.0,4,0.516,"16:55","",""),
   (95.0,5,0.885,"14:35","sheet flow",""),
   (95.0,6,0.825,"10:53","sheet flow",""), (95.0,6,0.809,"13:39","sheet flow",""),
   (95.0,7,0.801,"15:34","no flow",""), (95.0,8,0.702,"14:04","",""),
   (95.0,9,0.635,"14:30","",""), (95.0,10,0.760,"14:01","",""),
   (285.5,2,None,"11:15","flow in",""), (285.5,2,None,"11:45","slack tide",""),
   (285.5,2,0.689,"12:50","flow out",""), (285.5,2,0.612,"14:50","flow out",""),
   (285.5,3,0.484,"11:29","flow out",""),
   (285.5,3,1.258,"12:34","flow out","as printed; out of line with 0.484 and 0.377 the same day and river 0.18-0.21 m"),
   (285.5,3,0.377,"14:45","flow out",""),
   (285.5,4,0.359,"16:35","flow out",""),
   (285.5,6,0.506,"12:09","flow out",""), (285.5,6,0.484,"13:23","flow out",""),
   (285.5,7,0.771,"15:45","flow in",""),
   (285.5,9,0.802,"14:50","",""), (285.5,9,0.817,"15:05","flow in",""),
   (285.5,10,0.884,"14:12","flow in",""),
  ],
  "river": [(2,0.652,"14:20",""),(3,0.208,"13:55",""),(3,0.185,"14:08",""),
            (3,0.181,"14:16",""),(4,0.289,"16:45",""),(6,0.290,"12:43",""),
            (7,0.792,"15:54",""),(9,0.810,"15:00","flow in"),(10,0.893,"14:26","")],
  "daily_stage": [0.59,0.80,0.77,0.64,1.13,0.93,None,None,0.82,0.89],
  "daily_stage_kind": "daily high stage",
  "flow": [328,328,151,94,520,144,192,139,77,80],
  "flow_basis": "Branford-Fort White, lagged 5 days",
  "visit_note": {1:"additional observations in field notes",2:"additional observations in field notes",
                 4:"additional observations in field notes",6:"additional observations in field notes",
                 9:"additional observations in field notes"},
  "hummock": set(), "creek_note": {},
 },
 "LK": {
  "dates": ["1996-11-13","1996-12-11","1997-04-29","1997-04-30","1999-01-11",
            "1999-06-28","1999-09-08","1999-10-19"],
  "soil": [
   (0.0,   {1:"sat",2:"inun",5:"sat",6:"sat",7:"sat",8:"sat"}),
   (3.0,   {7:"sat"}),
   (28.7,  {1:"sat",2:"inun",5:"sat",6:"sat",7:"sat",8:"sat"}),
   (43.0,  {6:"sat",7:"sat"}),
   (61.0,  {1:"sat",2:"inun",5:"sat",6:"sat",7:"inun",8:"sat"}),
   (64.0,  {5:"dry",6:"sat",7:"sat",8:"sat"}),
   (82.0,  {6:"sat",7:"dry"}),
   (93.5,  {1:"sat",2:"inun",5:"sat",6:"sat",7:"sat"}),
   (106.0, {6:"sat"}),
   (117.4, {1:"sat",2:"inun",5:"sat",6:"inun",7:"sat"}),
   (145.5, {1:"sat",2:"inun",5:"sat",6:"inun",7:"sat"}),
  ],
  "hummock": {3.0,43.0,64.0,82.0,106.0},
  "wse": [],
  # tidal creek a few metres north of the end of the transect: flow only
  "creek": [(2,"~10:00","flow out"),(4,"16:00","no flow"),(5,"~13:30-14:00","flow out"),(6,"","flow in")],
  "river": [(3,0.137,"13:05",""),(3,0.172,"13:20",""),(3,0.392,"17:15",""),
            (4,0.424,"9:40",""),(4,0.161,"16:56",""),(5,None,"~11:20","no water"),
            (6,0.466,"11:30",""),(6,0.743,"13:26",""),(6,0.752,"13:34",""),
            (7,0.448,"10:23",""),(7,0.444,"10:17",""),(8,0.421,"10:56","")],
  "daily_stage": [0.5,0.72,0.46,0.51,None,0.75,0.8,None],
  "daily_stage_kind": "daily high stage",
  "flow": [190,134,176,171,125,77,80,86],
  "flow_basis": "Branford-Fort White, lagged 6 days",
 },
 "DM": {
  "dates": ["1996-11-13","1996-12-11","1997-04-29","1997-04-30","1999-01-11",
            "1999-06-28","1999-09-08","1999-10-19"],
  "soil": [
   (0.0,   {1:"sat",2:"inun",3:"inun",5:"sat",6:"inun"}),
   (13.3,  {1:"sat",2:"inun",3:"inun",5:"sat",6:"inun"}),
   (31.34, {1:"sat",2:"inun",3:"inun",5:"sat"}),
   (53.22, {1:"sat",2:"inun",3:"inun",5:"sat",6:"inun"}),
  ],
  "hummock": set(), "wse": [], "river": [],   # river stage and flow are listed once, under LK
  "daily_stage": None, "flow": None,
 },
}


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "data"
    obs, visits = [], []
    for site, s in SITES.items():
        d = s["dates"]; tr = TRANSECT[site]
        def row(col, **kw):
            r = dict(site=site, transect=tr, date=d[col-1], dist_m="", kind="", soil="",
                     wse_m="", time="", flow="", note="")
            r.update({k: ("" if v is None else v) for k, v in kw.items()}); obs.append(r)
        for dist, cols in s["soil"]:
            for c, cls in sorted(cols.items()):
                row(c, dist_m=dist, kind="soil", soil=cls,
                    flow=s.get("soil_flow", {}).get((dist, c), ""),
                    note="hummock top" if dist in s["hummock"] else "")
        for dist, c, w, t, fl, note in s["wse"]:
            row(c, dist_m=dist, kind="wse", wse_m=w, time=t, flow=fl, note=note)
        for c, t, fl in s.get("creek", []):
            row(c, kind="flow_obs", time=t, flow=fl, note="tidal creek a few m north of end of transect")
        for c, w, t, note in s["river"]:
            row(c, kind="river_stage", wse_m=w, time=t, note=note)
        if s.get("flow"):
            for i, date in enumerate(d):
                visits.append(dict(site=site, transect=tr, date=date,
                    daily_stage_m="" if s["daily_stage"][i] is None else s["daily_stage"][i],
                    daily_stage_kind=s["daily_stage_kind"], flow_cms=s["flow"][i],
                    flow_basis=s["flow_basis"], note=s.get("visit_note", {}).get(i+1, "")))
    os.makedirs(out, exist_ok=True)
    for name, rows in (("light_app3_obs.csv", obs), ("light_app3_visits.csv", visits)):
        with open(os.path.join(out, name), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    from collections import Counter
    print(Counter((r["site"], r["kind"]) for r in obs))
    print(Counter((r["site"], r["soil"]) for r in obs if r["kind"] == "soil"))


if __name__ == "__main__":
    main()
