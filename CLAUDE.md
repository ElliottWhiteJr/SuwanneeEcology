# CFF Environmental Tolerance Filter — Analysis Project

## What this project is

Statistical analysis for a manuscript on coastal floodplain forests (CFF) along the
lower Suwannee River, Florida. The manuscript proposes a conceptual model
(its Figure 1) and this code tests it with a tree resurvey dataset.

**The conceptual model**

- **Panel A:** A common pool of CFF tree species spans the riverine-to-tidal
  gradient. Three species-level tolerances (flood, shade, salinity) act as
  sequential environmental filters of unknown selectivity. Filtering produces
  three community assemblages: Riverine, Transition, Tidal.
- **Panel B:** The dominant filter changes with distance from the river mouth.
  Shade/flood tolerance dominates upstream and salinity dominates at the coast.
  As conditions change, sites follow successional pathways toward the more
  stress-tolerant (tidal) assemblage, and the transition zone moves upstream.

The goal is an analysis in which this figure is a hypothesis the data can
reject. Do not use descriptive summaries that can only confirm it.

## Study system facts the code depends on

| Transect | River km | Length (m) | Wells | Notes |
|---|---|---|---|---|
| Upper | 42 | 1009 | yes (2017–2018) | Located in a state park beside a first-magnitude spring |
| Middle | 20 | 411 | **none** | Hindcast transferred from the Lower wells, checked against Light et al. 1997–99 observations |
| Lower | 5 | 145.5 | yes (2016–2018) | Only site with original soil conductivity data |

Survey and environmental data:

- **Sampled stretch:** Upper trees were sampled from 140 m onward only; its belt runs to the end of the line (1009 m). Middle and Lower over their full length.
- **Belt transects:** Lower 10 m wide (5 m each side of the centre line); Middle (Turkey Island) 5 m on the west side only. Upper varies: 10 m (both sides) at 5.3–413 m and 825.6–902.2 m, 5 m west side only at 413–825.6 m and 902.2–1009 m (the `belt` table in `R/build_geometry.R`). Sampled area: Upper 0.607 ha, Middle 0.206 ha, Lower 0.146 ha. The old single-script workflow on `main` still assumes a uniform width per transect (`belt_width_m` in `transects`). Stems are mapped by distance along the line; side is recorded only at Middle.
- **Size threshold:** stems ≥10 cm DBH and ≥3 m tall. Multi-stemmed trees were excluded in the manuscript.
- **Surveys:** original survey 1996 at all three transects (t1); resurvey 2017 at Upper and Lower, 2019 at Middle (t2).
- **Tree fates:** survivor, dead, or recruit (ingrowth past 10 cm). Trees that could not be relocated were scored dead.
- **Species and tolerances:** 30 species, each with literature-derived ordinal tolerance scores: shade and flood on 1–3, salinity on 1–4. Flood is nearly invariant (one intolerant species) and salinity is skewed (only three species score above "low", one "high"), so these axes rest on very few species.
- **Hydrology:** daily hindcast water levels for 1990–2018 (`R/build_hydro_csv.R`), using land-surface profiles (m NGVD29) digitized from Lewis et al. (USGS OFR 01-410) Figs 15, 21, 28 (`tools/digitize_transect_profiles.py`). Daily water-surface elevation is interpolated between the two wells (flat beyond them) and compared with the profile; `wl_cm` is the profile-mean depth, `frac_flooded` the share of the line flooded. Lower: HL1 near marker 161 (28.7 m) and HL2 near marker 165 (145.5 m, inland end), ground elevation from the profile; each well regressed on detrended Gopher River stage (before 2007-10 reconstructed from Wilcox discharge plus Cedar Key anomaly, R² 0.92), plus local sea level rise (2.13 ± 0.18 mm/yr). Middle: no wells. Its swamp holds water above the river's daily mean (Light et al. 2002 app. III: pool at 95 m 0.52–0.89 m while the river mean was 0.31–0.65 m), so it is driven by the river's daily *high* at rkm 19.8. Following Light et al. (table 4), that is interpolated between the nearest tidal gages, Fowlers Bluff (rkm 24.5, USGS 02323590, 15-min 2009–16; weight 0.695) and Gopher River (0.305), each detrended and gap-filled, plus SLR. Fowlers Bluff has no published datum; it is set (−7.2 cm NGVD29, `CFF_FB_DATUM_CM`) so the 1990–99 median daily high at TK equals Light's 0.78 m (app. I). The check is Light's median monthly high, 0.964 m against 0.96 m. Against Light's daily highs on 8 TK visits the RMS error is 10 cm, against 17 cm for the earlier Wilcox–Gopher River interpolation (`CFF_MIDDLE_RIVER=wilcox`). It also separates Light's inundated from saturated soil points better (AUC 0.92 vs 0.81). The floodplain response is a retention curve fitted at the Lower wells (depth below ground vs local daily high minus ground; spline, 1,382 well-days, R² 0.80, SD 4.5 cm), applied at Middle's median ground (0.759 m), plus an offset from Light's 10 pool readings at 95 m (+5.2 ± 2.4 cm; `CFF_MIDDLE_OFFSET_CM` overrides; 0 without `data/light_app3_obs.csv`). Check against Light: pool RMS error 7 cm (leave-one-out 8 cm; was 24 cm with the river daily mean); Light's soil points, not used in the fit, have hindcast median −1 cm where inundated, −10 cm saturated, −28 cm dry. Middle 1990–2018: −5.1 ± 8.7 cm, hydroperiod 21%. The Gopher River gage datum is not published and is estimated (−8.2 cm NGVD29, from low-flow agreement with Cedar Key MSL; `CFF_GR_DATUM_CM` overrides); it gives median daily high / low 0.70 / −0.13 m, against Light's 0.68 / −0.16 m (app. I). Daily highs come from the 15-min Gopher River record (2007-10 onward) and are reconstructed before that from Wilcox discharge and Cedar Key daily high and mean anomalies (R² 0.94, leave-one-year-out RMSE 4.5 cm; within ~5 cm of Light's recorded daily highs on visit days). Cedar Key gaps (440 days, 1995–98, 2000, 2003–04) fall back to discharge alone (SD ~17 cm, `driver_reconstructed`). Upper: MS1 near marker 72 (238.1 m) and MS2 near marker 93 (970.1 m), ground 1.07 / 1.09 m from the profile; each well regressed on Wilcox stage. With the profile ground the hindcast sat 10–11 cm above all 18 of Light's 1997–99 pool readings (app. III; 307.9, 755, 932 m), at every stage from low flow to the 1998 flood, and neither discharge as the driver nor removing bad stage days changed that. The wells have no surveyed elevation and the ground within 10 m of them varies by 0.1–0.45 m, so this is treated as a datum error at the wells: their ground is lowered by the mean pool residual (−11.1 ± 1.0 cm, to 0.959 / 0.979 m; `CFF_UPPER_OFFSET_CM` overrides, 0 restores the profile ground), applied to hindcast and observed well WSE alike, so it adds no trend. It is confounded with a real 1990s-to-2017 rise in the water table relative to Wilcox stage, which these data cannot rule out. Check: pool RMS error 4 cm (leave-one-out 4.4; was 11); Light's soil points, not used in the fit, have hindcast median +84 cm inundated, −14 cm saturated, −87 cm dry, and 27 of 28 inundated points are above ground. Wilcox stage for 1999-09-01 to 09-28 is published ~0.7 m below the rating at steady flow (Light's stage at Upper that month is normal) and is replaced from the rating. Upper's relief (block means 0.76–2.64 m) makes the profile-mean depth a poor flooding summary (hydroperiod 22% of days; half the line flooded on 36% of days); use `frac_flooded` or block-level depth. The Upper water table averages 1.15 m NGVD29 against 1.27 m at Wilcox. Water levels: 0 = soil surface, negative = below ground; hydroperiod = share of days with `wl_cm` > 0. Daily means miss tidal high-water flooding at Lower: the wells (median −5 / −1 cm) match Light's "saturated", and Light's "inundated" is tidal. Lower's flooding measure is therefore the day's high tide (water = max(WSE, river daily high), river daily high = Gopher River high − 5 cm, `CFF_LK_HI_OFFSET_CM`): every point Light found inundated is flooded at high tide. `hydro_daily.csv` carries it as `wl_hi_cm` / `frac_flooded_hi`, and the workflow's Stage 2 uses it for Lower. In the block summaries it fills `hydroperiod`, `hydroperiod_gs`, `area_flooded` and `max_run_days` for Lower (`hydro_measure`). Area-weighted, Lower blocks flood on ~61% of days 1996–2017 at high tide vs 9% on daily means. `CFF_LOWER_HYDRO=mean` restores daily means everywhere. `CFF_SLR_CM_YR=0.405` gives the observed 1990–2018 Cedar Key rate.
- **River gages:** discharge at Wilcox. Salinity at Gopher River (rkm 9.1) covers 1999–2015; at West Pass at Suwannee (USGS 291930083082800, ~0.7 km from Lower) 1995-08 to 2000-10, overlapping Gopher River for ~16 months (473 days). West Pass stage (USGS 291842083085100, 1995–2000) does not overlap the wells or Gopher River stage and is tide-dominated, so it is not used in the water-level hindcast.
- **Sea level:** the Cedar Key tide gage (NOAA station 8727520) supplies the sea level anomaly.

## Repository layout

```
CLAUDE.md                          this file
R/cff_tolerance_filter_workflow.R  full annotated pipeline (single script)
R/build_*.R, R/fetch_gage_data.R  build the input CSVs from the raw files
R/geometry_defs.R                  transect lengths, sampled start and belt widths (shared)
R/build_geometry.R                 Stage 0: marker blocks, block elevation, stem and well placement
R/build_block_hydro.R              daily flooding per block (after R/build_hydro_csv.R)
R/build_storm_events.R             tropical cyclones near the study boundary (HURDAT2)
R/build_hydro_events.R             long-record discharge regime and pulse events (Stage 2d)
R/test_filter_sequence.R           sequential vs combined maxent filters; Figure 1B across Light's 12 transects
R/build_full_hydro.R               river-stage inundation per tree at all 12 Light transects
R/build_full_resurvey.R            theoretical 2017 resurvey of all 12 transects from the resurvey demography
R/usda_trait_pca.R                 PCA and clustering of 13 USDA PLANTS tolerance / life-history variables
tools/fetch_usda_characteristics.py  USDA PLANTS characteristics for all scored and Light species
tools/digitize_transect_profiles.py  transect elevation profiles and marker tables from the USGS report PDF
data/                              input CSVs (not committed; see data contract)
cff_outputs/                       generated tables, figures, results .rds
```

## How to run

```bash
# Fast smoke test on simulated data (~1–2 min); salinity filter planted
CFF_QUICK=TRUE Rscript R/cff_tolerance_filter_workflow.R

# Same, but no salinity filter: a dominant salt-tolerant species gains by succession
CFF_QUICK=TRUE CFF_SCENARIO=succession CFF_OUT=cff_outputs/succession Rscript R/cff_tolerance_filter_workflow.R

# Full run (several minutes; slowest step is Stage 7c refits)
Rscript R/cff_tolerance_filter_workflow.R
```

- **Spatial unit:** with real data the workflow runs on the survey-marker blocks by default (`CFF_UNIT=block`; Upper 24, Middle 14, Lower 5, from `tree_geometry.csv` and `transect_blocks.csv`, unit area = block sampled area). `CFF_UNIT=segment` restores equal 30 m segments; simulated data always use segments. With blocks, Stage 7d reruns the composition tests on 20, 30 and 50 m segments.
- **Real data:** `CFF_SIMULATE=FALSE Rscript R/cff_tolerance_filter_workflow.R` (or set `SIMULATE` in section 0), with the CSVs in `data/`. Build them first: `R/build_trees_csv.R`, `R/fetch_gage_data.R`, `R/build_wells_csv.R`, `R/build_geometry.R`, `R/build_hydro_csv.R`, `R/build_block_hydro.R`, `R/build_storm_events.R`, `R/build_hydro_events.R`.
- **Required packages:** dplyr, tidyr, ggplot2, glmmTMB, emmeans, mclust (plus readxl for `R/build_trees_csv.R`; DHARMa optional).
- **Tested environment:** R 4.3.3, dplyr 1.1.4, glmmTMB 1.1.8, emmeans 1.10.0.
- **Written out in base R, no package needed:** beta-diversity partitioning, Mann–Kendall/Sen trend tests, trait null models, and the maximum-entropy (CATS) model. This keeps every step visible. Don't swap in betapart, modifiedmk, or FD without checking that the results match.

## Data contract (files in `data/`)

**`trees.csv`** — one row per stem ever recorded.

| Column | Contents |
|---|---|
| `tree_id` | unique stem ID |
| `transect` | `Upper` / `Middle` / `Lower` |
| `species` | species code |
| `dist_m` | distance along the centre line (m); NA if not recorded (the tree is then used at transect level only) |
| `side` | `E` / `W`, or NA where not recorded (Upper, Lower) |
| `dbh1` | DBH at t1 in cm (NA for recruits) |
| `dbh2` | DBH at t2 in cm (NA if dead) |
| `status` | `survivor` / `dead` / `recruit` |
| `reloc_ambiguous` | TRUE if scored dead because the tree could not be found; NA if not recorded (current workbook) |
| `multistem` | TRUE / FALSE |
| `wb_multistem`, `wb_row` | optional, from the build script: whether the matched workbook stem was part of a multi-stem entry, and its workbook row |

**`traits.csv`** — one row per species.

| Column | Contents |
|---|---|
| `species` | species code (must match `trees.csv`) |
| `shade`, `flood`, `salinity` | ordinal tolerance scores (integers within 1–4; currently 1–3 for shade and flood) |
| `salinity_usda`, `salinity_darst_group` | manuscript (USDA) salinity score before the Darst floor; Darst 2002 field group (none / low / high, NA if not listed) |
| `shade_min`, `shade_max`, `flood_min`, `flood_max`, `salinity_min`, `salinity_max` | plausible score range where sources disagree |

**`hydro_daily.csv`** — `date`, `transect`, `wl_cm` (cm; 0 = ground surface, negative = below ground; profile-mean depth, or at Upper the well mean), `wl_se` (prediction SE), `frac_flooded`, `wse_m` (mean water-surface elevation, m NGVD29), `wl_observed_cm` (observed equivalent on well days), `driver_reconstructed` (river stage gap-filled that day), `wl_basis` (`profile`, `transfer` (Middle) or `wells`), `wl_hi_cm`, `frac_flooded_hi` (Lower only: the same at the day's high tide), `driver_extrapolated` (driver outside the range the well curves were calibrated on: Upper 10.1% of days, mostly 1999–2002, 2007, 2011–12 low flow and the largest floods; Lower 0.1%; Middle: daily high outside the Lower retention-curve range, 0% of days). Built by `Rscript R/build_hydro_csv.R` from `data/Water.csv` (columns 1–7 only: Lower wells HL1/HL2, Upper wells MS1/MS2, and their means), `data/gage_daily.csv` and `data/transect_elevation.csv`. Reads well positions from `data/well_positions.csv` (`R/build_geometry.R`). Also writes `data/hydro_wse_daily.csv` (`well1`, `d1_m`, `wse1_m`, `well2`, `d2_m`, `wse2_m`: water-surface elevation at each well, for depth at any position; `river_hi_m`: river daily high at the transect, Middle and Lower) and `data/hydro_model_summary.csv`, whose `lag1_resid_ar` the workflow reads as `hindcast_ar1` per transect and whose `well_ground_adj_cm` (Upper datum adjustment) `R/build_block_hydro.R` applies to observed well WSE.

**`transect_elevation.csv`** — `transect`, `dist_m` (from the start of the transect as in the report: upland end at Upper and Middle, riverbank at Lower), `z_ngvd29_m`. Built by `python3 tools/digitize_transect_profiles.py data/Lewis_transects.pdf data/transect_elevation.csv`; the vertices are read from the PDF's vector paths. Marker positions match the report's tables within 0.3 m at Middle and Lower; at Upper (MS) the figure's marker squares sit a median 0.45 m short of the tables (marker 83 2.4 m), within the same calibration the profile already uses, so the analysis is unaffected.

**`transect_markers.csv`** — `transect`, `marker`, `dist_m`, `lat_nad27`, `lon_nad27`, from the report's Tables 5, 8, 12 (third argument of the digitize tool). The tree workbook's marker rows match these distances exactly, so `trees.csv` positions share the report's origin.

**`well_locations.csv`** — `transect`, `well` (HL1, HL2, MS1, MS2), `water_col` (column in `Water.csv`), `lat`, `lon` (decimal degrees), `coord_datum` (`WGS84`, `NAD83` or `NAD27`), `dist_m` (optional: entered directly, or as a check on the GPS), `notes`. The wells have no surveyed elevation. Entered by hand; `R/build_geometry.R` writes an empty template.

**`block_hydro_daily.csv`**, **`block_hydro_annual.csv`**, **`block_hydro_summary.csv`**, **`block_hydro_calibration.csv`** — written by `Rscript R/build_block_hydro.R` from `hydro_wse_daily.csv`, the profile and `transect_blocks.csv`. Daily per block: `depth_cm` (belt-width-weighted mean depth on a 0.25 m grid; ground across the belt taken as the line elevation), `frac_flooded` (belt-area share with depth > 0), `p_flooded` (same allowing for WSE uncertainty, mean of pnorm(depth/se) with se = `wl_se`), `depth_low_cm` (lowest point), `wse_se_cm`, `driver_reconstructed`, `driver_extrapolated`, and for Lower `depth_hi_cm` / `frac_flooded_hi` (at the day's high tide). Annual and period summaries (`all` 1990–2018; `between_surveys` 1996–t2, Middle truncated at 2018): mean/SD depth, `hydroperiod` (days with block-mean depth > 0), `hydroperiod_gs` (growing season, `CFF_GS_MONTHS`, default 3–11), `area_flooded`, `p_area_flooded`, `any_flooded` (lowest point wet), `max_run_days`, counts of reconstructed and extrapolated days, `hydroperiod_hi`, `hydroperiod_gs_hi`, `area_flooded_hi`, `max_run_days_hi` (Lower). `hydro_measure` says which measure fills the headline columns (`hydroperiod`, `hydroperiod_gs`, `area_flooded`, `max_run_days`): `high_tide` at Lower by default, `daily_mean` elsewhere; the daily-mean values are always kept as `*_mean`. The calibration file compares each block on well-observed days using observed vs hindcast WSE. Summing blocks reproduces `frac_flooded` in `hydro_daily.csv` within 0.01 at Lower and Middle (Upper differs because its belt narrows to 5 m). **Upper caveat:** observed drawdowns below ground came in May at ordinary stage and the stage curve cannot produce them; on calibration days (with the well ground adjustment) the low blocks MS_B03–B11 were flooded 25–96% of days observed vs 24–100% hindcast (same mean depth), but observed minimum depths of −41 to −67 cm vs +6 to −18 cm hindcast. These blocks sit within a few cm of the water table, so their hydroperiods (1990–2018: 0.38–0.65, MS_B10 1.00) swing with the ±1 cm offset SE and the 11 cm adjustment itself (0.81–1.00 without it); block mean depth or `p_area_flooded` is the more stable summary.

**`transect_markers_gps.csv`** — written by `R/build_geometry.R`: each marker's NAD27 coordinates (report), NAD83 coordinates (NADCON5 grid, 0.15 m; the shift here is ~30 m, about one block), UTM 17N easting/northing and profile elevation. The grid is cached in `data/proj/`, downloaded from `cdn.proj.org` (allowed in the SuwanneeEcology environment); the script stops if the transform would not use it. Marker coordinates agree with the tabulated distances within 3.4 m per interval (0.1″ rounding).

**`well_positions.csv`** — written by `R/build_geometry.R` once wells are entered: each well snapped to the marker polyline in UTM, its distance interpolated between the two markers of that interval (the tree-distance scale), offset from the line and side, block, and ground elevation taken from the profile at that distance. Wells more than 15 m off the line are flagged.

**`transect_blocks.csv`**, **`tree_geometry.csv`** — written by `Rscript R/build_geometry.R`. Blocks are the intervals between consecutive markers within the sampled stretch (Upper 24, Middle 14, Lower 5). Upper was sampled from 140 m onward only: the line before 140 m is dropped and the 140–150.5 m stub joins the next block (marker 69 → 71, 140–200 m); Upper's 5.3 m tail past marker 94 joins the last block. Each block has its sampled area (integrating the belt width, so blocks spanning a width change get a mixed area), mean `belt_width_m`, a `belt` description, profile elevation mean/min/max/sd and stem counts. `tree_geometry.csv` gives each stem's `block_id` and ground elevation from the profile.

**`species_clusters.csv`** (optional) — `species`, `cluster` (1 = Riverine … 3 = Tidal), `label`: the published cluster memberships (Fig. X2). When present, Stages 6f and 7e use them instead of the algorithmic partition. HCPC on the current scores does **not** reproduce them (it gives 9/15/6 species; published 14/13/3; ARI 0.35).

**`gage_daily.csv`** — `date`, `Q_cms` (Wilcox discharge), `stage_wr_cm` (Wilcox stage), `stage_gr_cm` (Gopher River stage, daily mean of 15-min values, 2007-10 onward), `stage_gr_hi_cm` / `stage_gr_lo_cm` (its daily max / min), `stage_fb_cm`, `stage_fb_hi_cm`, `stage_fb_lo_cm` (Fowlers Bluff, USGS 02323590, 2009-10 to 2016-09, gage datum) and `stage_ms_*` (Manatee Springs, USGS 02323567, beside Upper, same period; not yet used), `sl_hi_cm` / `sl_lo_cm` (Cedar Key daily max / min hourly height), `sal_gr_ppt` (Gopher River salinity, NA outside its record), `sal_wp_ppt`, `sal_wp_n` (West Pass at Suwannee salinity, mean of sensors, 1995–2000), `sl_cm` (Cedar Key daily mean water level, MSL). Built by `Rscript R/fetch_gage_data.R` from USGS 02323500 (discharge), USGS 02323592 (salinity 00480 and specific conductance 00095, mean of top and bottom sensors) and NOAA 8727520 (daily mean of hourly heights, MSL datum). Needs network access to `waterservices.usgs.gov`, `nwis.waterservices.usgs.gov` (historical instantaneous values) and `api.tidesandcurrents.noaa.gov` (the SuwanneeEcology cloud environment allows both); raw downloads are cached in `data/raw_gage/`.

**`wilcox_q_long.csv`** — `date`, `Q_cms`: Wilcox daily discharge over the whole record (1930-10-01 to 2019-12-31), written by `R/fetch_gage_data.R` beside `gage_daily.csv` (which it leaves unchanged; the 1990–2018 overlap is checked to match exactly). Discharge only; stage, salinity and tides stay 1990–2018.

**`storm_events.csv`**, **`storm_tracks.csv`** — `Rscript R/build_storm_events.R`: tropical cyclones whose track passes within 50, 100, 150 or 200 statute miles of the full study boundary (convex hull of all 169 Lewis et al. markers, 12 transects), from NHC HURDAT2 (`www.nhc.noaa.gov`, allowed in the SuwanneeEcology environment; cached in `data/raw_storms/`, `CFF_HURDAT2_FILE` names the file), as NOAA's Historical Hurricane Tracks tool does. Tracks interpolated at 15 min, great-circle distance to the hull (0 inside). Per storm: closest approach (distance, time, wind, pressure, category, status), strongest wind and category within each filter, `buffer_mi` (smallest filter passed), first/last time within 200 mi, largest Cedar Key daily high and Wilcox discharge around the passage. `storm_tracks.csv` holds those storms' best-track fixes for mapping.

**`discharge_regime.csv`**, **`transect_hydro_events.csv`**, **`block_hydro_events.csv`** — `Rscript R/build_hydro_events.R` (after the two above and `R/build_block_hydro.R`), read by workflow Stage 2d. Real-record precondition (Seavey et al. 2011): Wilcox discharge in the pre-t1 and between-survey windows (t1 to t2−1, n years each) against 1931–1994 (Q10 136, Q90 530 m³/s): mean/median, share of days below Q10 / above Q90, low-flow months per year (monthly mean > 1 SD below the reference mean for that month), longest low-flow run, rank of the window mean among all equal-length windows, Wilcoxon p for low-flow months, and storms and hurricanes per decade within each filter. Currently 1996–2016: mean 216 vs 299 m³/s, 38% of days below the reference Q10 (8% in 1975–95), 4.8 low-flow months/yr vs 1.0 (p = 2×10⁻⁵), third-driest of 58 21-year windows (the two drier ones overlap it). Pulse events per transect × window (Stage 2a's 6-year windows plus `between_surveys`): largest Cedar Key daily high and date, longest low-flow run, river salinity index (Stage 2c Gopher River bridge) largest 30-day mean and longest run above the observed 90th percentile, observed Gopher River / West Pass 30-day maxima, and storms within each filter (cumulative counts, hurricanes, strongest, names). Per block × window: deepest water and date, depth on the surge day, longest flooded and longest dry run (Lower at high tide unless `CFF_LOWER_HYDRO=mean`), extrapolated days. The three largest daily highs 1990–2018 are 2016-09-02 (2.34 m, Hermine, 72 mi, Cat 1), 1996-10-07 (2.11 m, Josephine, 40 mi) and 1993-03-13 (2.05 m, the March 1993 storm, not tropical). At fixed discharge and sea level, Gopher River salinity has no detectable trend over 1999–2015 (+0.3 ± 0.2 %/yr, autocorrelation-adjusted), so the oyster-reef-loss mechanism (Seavey) is not added. Upper dry runs in the low blocks are lower bounds (stage-only curve). Irma (2017-09-11, crossed the study boundary, TS there and Cat 1 within 100 mi) came after the 2017 resurvey of Upper and Lower (confirmed), so it is correctly outside their between-survey window; it falls inside Middle's 1996–2019 interval.

**`filter_sequence.csv`**, **`filter_sequence_orders.csv`**, **`filter_sequence_gradient.csv`** — `Rscript R/test_filter_sequence.R` (`CFF_N_PERM`, default 999; ~18 min). Sequential vs combined filters (Figure 1A) with the Stage 4b maximum-entropy model, on the 6 resurvey communities and Light et al.'s 12 transects of 1996 (live trees with a trunk ≥ 10 cm, basal area; 98.3% of it in scored species), each set with its own pool and prior, for the current salinity scores and `salinity_usda`. Per community: combined fit (R_full, lambdas), R for every subset, Shapley shares (order-free attribution, summing to R_full), frozen stagewise fits in all 6 orders (each filter acts on the previous prediction without re-adjusting; drawn order flood > shade > salinity) and the gap R_full − R_seq, and a joint trait-shuffle null. Gradient: Spearman of shares and lambdas with river km across the 12 transects. Current results (Darst floor; USDA similar): no community's combined fit beats shuffled scores at p < 0.05 (lowest KN, p = 0.07); 2 of 54 Shapley shares do (CF salinity, LL flood), about what chance gives. The frozen sequence recovers ~95% of the combined information in every order (median gap 4.5% for the drawn order, 4.5–8.3% across orders; max 23%), so the filters are nearly separable and composition cannot tell sequential from simultaneous filtering or identify the order (drawn order ranks first in 6 of 18 communities; 3 expected). Figure 1B is not supported: flood share is larger upstream (rho +0.54, p = 0.07), shade share larger toward the mouth (−0.48, p = 0.12), salinity share flat (+0.01); the salinity lambda is larger UPSTREAM (+0.62, p = 0.03), driven by *Taxodium*-dominated CF (rkm 104, salinity share 0.88), so the salinity score is acting as a swamp proxy there; shade lambda rises toward the mouth (−0.71, p = 0.01).

**`full_river_wse_daily.csv`**, **`full_tree_hydro.csv`** — `Rscript R/build_full_hydro.R`: a river-stage inundation index built the same way at all 12 Light transects and for every tree (resurvey trees included), so models fitted on the resurvey transfer. River water surface is interpolated linearly in rkm between Branford (122.5; USGS 02320500 stage + 4.81 ft), Bell (90.9; 02323000), Wilcox (53.8; stage − 0.53 ft, bad 1999-09 window and gaps from the rating), TK (19.8) and LK (5.1) river daily highs from `hydro_wse_daily.csv`; daily mean above Wilcox, daily high below. Depth = WSE − ground (Light trees: `light_transect_elevation.csv` by transect and segment at the App. 1 distance; 2,613 of 2,629 placed). Per tree × window (`pre_t1` 1990–95, `between` 1996–2016): hydroperiod, growing-season hydroperiod, mean depth, longest flooded run. Light tree IDs are `L_<transect>_<seq>`. Ignores floodplain storage and rain; the calibrated block hydrology stays the measure at the three resurvey transects. Check, 1990s median against Light App. I median daily high: MS +4.1, KN/KI +3.7, TK +0.3 (not independent), SN −3.9, SH −4.4 cm.

**`full_resurvey_*.csv`** — `Rscript R/build_full_resurvey.R` (after the above): glmmTMB mortality (cloglog, offset log interval) and growth (annual log DBH ratio) fitted on the resurvey trees, chosen by AIC, then simulated (1000 draws, new species and site effects from N(0, σ) where unseen) on Light's 1996 trees to give a theoretical 2017 resurvey of all 12 transects. Selected mortality model: `dead ~ ld_c + hp_c + fl_c:hp_c + (1|species) + (1|site)` (ld = log DBH, hp = river-stage hydroperiod 1996–2016, fl = flood score); hp +2.34 (p 5e-4), hp × flood −2.36 (p 0.003), i.e. wet sites kill flood-intolerant species; sd(species) 0.84, sd(site) 0.18. Growth: size only (hydroperiod n.s.). No recruitment, so projected composition is survivors only. Files: `_transects` (stem mortality, basal-area change with 95% intervals, cluster shares 1996 vs 2017), `_species`, `_models`, `_loto` (leave-one-resurvey-transect-out check). Results: projected stem mortality 0.35–0.58, not related to rkm (rho −0.18); basal-area loss larger toward the mouth (rho with rkm +0.80, p 0.002; DM −0.44, LK −0.39, SN −0.33). Leave-one-out: mortality is within the interval at all three (MS 0.42 vs 0.47 obs, TK 0.58 vs 0.45, LK 0.50 vs 0.57), basal-area change is off by 0.16–0.22, and predicted composition beats a no-change forecast only at LK (Bray–Curtis 0.26 vs 0.38; MS 0.20 vs 0.15, TK 0.26 vs 0.24). Treat the projections as what the resurvey demography implies, not as observations.

**`usda_characteristics.csv`** — `python3 tools/fetch_usda_characteristics.py`: every USDA PLANTS characteristic (long format) for the scored species and the Light species, same lookup as `code_trait_sources.py` (`CFF_USDA_OFFLINE=1` reads the cache only). Currently 29 species; the 13 Light-only species are missing because the API returned HTTP 500 (server side). Rerun when it recovers.

**`usda_trait_matrix.csv`**, **`usda_pca_loadings.csv`**, **`usda_pca_scores.csv`**, **`usda_pca_summary.csv`** — `Rscript R/usda_trait_pca.R`: PCA (correlation matrix) of 13 author-chosen USDA variables: anaerobic, shade (API scale reversed, coded as tolerance), salinity, drought and CaCO3 tolerance, pH min / max, coarse / fine texture, growth rate, lifespan, seedling vigor, log mature height. Clusters by the workflow method (Ward then k-means, k = 3) on the parallel-analysis PCs, the PCs to 70%, and all variables, with an independent-shuffle structure test and ARI against the published and 3-score clusters. Results (29 species): weak structure, PC1 22% (CaCO3, pH max, drought vs height, growth: an upland/calcareous vs tall swamp-tree axis), PC2 17% (coarse soil vs fine soil, lifespan, anaerobic); parallel analysis keeps only PC1–2. Clusters on PC1–2 are no stronger than shuffled data (p 0.42); on all variables p 0.02. Agreement with the published clusters is at chance (ARI 0.04–0.09), and with the 3-score clusters too (0.05–0.08). PC1 correlates with the manuscript salinity score (rho +0.42, p 0.02) and weakly with shade (+0.35, p 0.07); none with flood.

**`light_trees.csv`**, **`light_forest_segments.csv`**, **`light_forest_composition.csv`**, **`light_forest_types.csv`**, **`light_transects.csv`**, **`light_transect_markers.csv`**, **`light_transect_elevation.csv`** — Light et al. / Lewis et al. 1996 data for all 12 transects (`tools/transcribe_light_forest.py`, `tools/digitize_all_profiles.py`): App. 1 tree list (2,629 trees ≥ 10 cm), mapped forest-type segments with reach, transect rkm and App. I stage statistics, markers and elevation profiles (KI raised 1.00 m to match Light's Fig. 15; 16 trees lie past the drawn profile ends, 7 at the start of FK East, and get no elevation).

**`block_forest_types.csv`**, **`light_segment_forest_types.csv`**, **`block_forest_cluster_check.csv`** — `Rscript R/build_forest_types.R`: Darst 2003 table 2 relative-basal-area categories and rules, applied to our blocks (t1, t2), Upper's reach parts, and Light's 76 segments; compared with the dominant trait cluster. Darst's own reach rules match Light's mapped reach on 82% of Light's segments but only ~50% of our small blocks, so Light's reach is used. Trait clusters track forest type poorly: ARI 0.02–0.20; the published cluster dominating a segment agrees with its reach on 31–46% (algorithmic 48–58%). Across the 12 transects the published Riverine cluster does not decline toward the mouth (MS 45%, KI 91%, SN 38% of basal area).

**`upper_boundary_test.csv`** — `Rscript R/test_upper_boundary.R`: within-Upper test of a moving swamp/hardwood boundary. z50, the elevation where swamp species hold half the basal area, 1.190 → 1.203 m (+1.3 cm; within-block permutation null 95% −4.6 to +6.3 cm, p 0.88; block bootstrap −4.9 to +4.4 cm). Swamp share in t1 hardwood blocks 0.169 → 0.174 (p 0.69). Mortality swamp 47%, hardwood 46%. No detectable upslope movement.

**`light_app3_obs.csv`**, **`light_app3_visits.csv`** — Light et al. 2002 (USGS PP 1656-A) Appendix III, 1996–99 field observations at MS (Upper), TK (Middle), LK (Lower) and DM: soil moisture of the top 6 cm (dry / sat / inun) along each line, pool and creek water-surface elevations with times, river stage, daily stage and flow per visit. Written by `python3 tools/transcribe_light_app3.py`. Used for the Middle offset (TK pool at 95 m), the Upper well ground adjustment (MS pools) and as the hindcast check (soil points).

**`wells_daily.csv`** — `date`, `transect`, `sal_ppt` (daily mean groundwater salinity in ppt, mean of the two wells at opposite ends of the transect; days with only one well are dropped). Built by `Rscript R/build_wells_csv.R` from `data/Salinity.csv`. Lower: 2016-07-12 to 2018-07-17; Upper: 2017-05-18 to 2018-07-17.

**`traits.csv`** in `data/` is encoded from the manuscript's Supp. Tables 2–3 (shade/flood: intolerant 1, intermediate 2, tolerant 3; salinity: none 1, low 2, medium 3, high 4). The `*_min`/`*_max` ranges come from two steps:
- `python3 tools/code_trait_sources.py` codes the published sources into `data/trait_sources.csv` (`species`, `trait`, `source`, `rating`, `score`, `note`), caching downloads in `data/raw_traits/`. It keeps any rows for sources it does not code; all cited sources are now coded.
  - USDA PLANTS API (`plantsservices.sc.egov.usda.gov`): salinity class for 29 species (*Crataegus flava* has no characteristics). It matches Supp. Table 3 exactly. USDA shade and anaerobic tolerance are stored as `USDA_PLANTS_extra` (not a manuscript source for those axes; unused in ranges). The API's shade scale is reversed relative to the website (High = intolerant) and is coded that way.
  - UF/IFAS EDIS ST fact sheets (`ask.ifas.ufl.edu`, cookie needed): 13 species. Only the current revision is online; sheets revised in 2018 are coded `Gilman2018`, others `GilmanWatson1994`. Shade from "Light requirement"; flood from "Soil tolerances" (extended flooding 3, wet/occasionally wet 2, well-drained only 1). EDIS gives aerosol (salt-spray) tolerance only, stored as `Gilman_aerosol_extra` and unused. ST575 (*Sabal*) was rewritten without these fields.
  - McKnight et al. 1981 Table 2.3 (24 species, read from the PDF images), Wilhite (*J. silicicola*), and Jones et al. 2006 (flood ranking of 5 study species: *Morella*, *Salix* tolerant; *Magnolia*, *Ilex*, *Persea* intermediate), and Stoffella et al. 2010 (flood, 4 study species, from the Table 1 survival-elevation slopes on limestone islands: b1 ≤ 0.07 tolerant, ≥ 0.18 intolerant, a natural gap) are coded in the script with page notes.
  - Theriot 1993 (WRP-DE-6; flood only): Flood Tolerance Index from Table E1 (trees stratum; shrub/sapling stratum for *Planera*, *Magnolia*, *Myrica*). FTI integers map to Hook's classes (2 most … 6 least), collapsed 2–3 → 3, 4 → 2, 5–6 → 1. The ERDC PDF holds only the cover pages; values come from the Internet Archive OCR of DTIC ADA270151 (cached in `data/raw_traits/theriot/`). Theriot's *Juniperus* is *J. virginiana* and his *Persea* is *P. borbonia*. Genus- or variety-level entries are noted (McKnight *Crataegus* spp.; *Celtis* combined; swamp bay = *P. palustris*; Jones "*Persea borbonia*").
- `Rscript R/build_trait_ranges.R` maps wording to scores (`vocab`; "A to B" counts as both classes), sets each range to min/max over the manuscript sources for that axis plus the consensus, and writes `data/trait_ranges_report.csv` (n_sources, disagreeing, consensus outside every source).
- Darst et al. 2002 (WRIR 02-4027, table 13) field groups are applied in `R/build_trait_ranges.R` as **minimum salinity scores**: none 1, low 2, high 3 ("high" = lower tidal sites downstream of Gopher River, surface soils ~4.5 mmhos/cm, USDA's "medium" band; `CFF_DARST_HIGH=4` maps it to 4). Where USDA is lower the score is raised (8 species: *Acer rubrum*, *Diospyros*, *Juniperus*, *Persea palustris*, *Ulmus* → 3; *Gleditsia*, *Liquidambar*, *Planera* → 2), and `salinity_min` with it. `salinity_usda` keeps the manuscript score and `salinity_darst_group` the group; `CFF_SALINITY_FLOOR=none` keeps USDA alone. The groups record where species grow, so they are partly circular for testing a salinity filter; compare results with `salinity_usda`.
- Current state: shade ranges for 15 species, flood 17, salinity 0 (before the Darst floor). Consensus lies outside all coded sources for *Ilex cassine* shade (Gilman 2), *Persea palustris* shade (McKnight 3) and *Cornus foemina* flood (only source Theriot, FTI 5.50 → 1).

Source years differ between the Methods and the supplement (Theriot 1992 vs 1993; Wilhite 1990 vs n.d.; USDA 2013 vs 2018). *Juniperus* is coded `junsil` (J. silicicola; USDA record JUVI).

The script runs integrity checks with `stopifnot` right after loading. Keep those checks.

**Building `trees.csv`:** `Rscript R/build_trees_csv.R` (needs `readxl`). Species, DBH and fate come from `data/newDBH.csv`, the analysis set behind the manuscript's Table 1 (it reproduces Table 1's counts exactly). Positions (`dist_m`) come from the field workbook `data/Trees_Unaltered.xlsx`: each tree is matched to a workbook stem with the same transect, species and both DBHs. In the current files, 7 original-survey trees have no match and **none of the 61 recruits has a position**; supply `data/recruit_positions.csv` (`tree_id, dist_m, side`) to fill them in. Writes `data/trees.csv`, `data/trees_build_anomalies.csv` and `data/trees_build_summary.csv`.

## Pipeline map (stage → claim tested)

| Stage | What it does | Claim |
|---|---|---|
| A | Baselga Sørensen partition (turnover vs nestedness), between transects and t1→t2 | A1: common pool |
| 2 | Flood metrics in equal pre-t1 / pre-t2 windows; 2d: long-record Wilcox discharge regime and pulse events (surges, storms within 50–200 mi, low-flow and dry runs, salinity pulses) from `R/build_hydro_events.R`; when hindcast and gage record disagree, the gage record decides. with Monte Carlo hindcast uncertainty; Mann–Kendall/Sen trends; salinity-exposure indices (Gopher River and West Pass) bridged through discharge and sea level, with an out-of-sample check of the Gopher River bridge against pre-1999 West Pass salinity | Precondition for B2: did the environment change? |
| 3 | Variance of each tolerance across the pool; permutation Spearman tests of the trade-offs; species carrying each axis (3c); manuscript species clustering (PCA + Ward, k = 3) with an independent-shuffle structure test and adjusted-Rand stability under score draws (3d) | Are the filter axes usable? Are "tolerance assemblages" real? |
| 4a | Community-weighted means and functional dispersion vs trait-shuffle nulls (standardised effect sizes), per segment and per transect | A2, B1 |
| 4b | Maximum-entropy model with the pooled-abundance prior; lambdas = filter selectivity | A2 ("selectivity unknown") |
| 5 | Tree-level glmmTMB models: mortality (cloglog link, offset log interval), growth (relative growth rate), recruitment (negative binomial). Tolerance × transect interactions via `emtrends`, plus a coast-minus-upstream contrast. 5d (blocks only): flood × block hydroperiod (growing season, between surveys; Lower at high tide) with transect fixed, so the flood filter is estimated within transects | Core test of A2, B1 |
| 6 | Gaussian mixtures (1–4 clusters, BIC) on segment trait profiles; moving-block bootstrap; state transition matrix; block sign-flip tests on change vectors; 3!-permutation ordering test; Upper negative control (6e); manuscript Riverine:Tidal IV ratio with block-bootstrap CI and cluster-label permutation null (6f) | A3, B2 |
| 7 | Sensitivity: relocation handling, including multi-stemmed trees, tolerance-score draws, segment length (20 / 50 m), leave-one-species-out (7e) | Robustness |

## Framing decisions (author, settled)

- **Reaches:** use Light et al. (2002) reach classes, per mapped segment. Upper is riverine bottomland hardwood in four segments (5–210, 553–583, 818–923, 940–1004 m; ~414 m in all, Darst 2003 table 1) with upper tidal swamp between; Middle and Lower are lower tidal. It is **not** "the first 414 m riverine". The purely riverine transects (CF, LL, FK) were not resurveyed.
- **Upper sampled from 140 m by design**, to leave the upland forest out of the original study.
- **Filters:** test both sequential and combined filtering (`R/test_filter_sequence.R`).
- **Clusters:** keep the tolerance-score clusters, and use the Darst rules to judge how useful trait-based clusters are (`R/build_forest_types.R`).
- **Limited transects:** extend to all 12 Light transects and project a theoretical full resurvey (`R/build_full_hydro.R`, `R/build_full_resurvey.R`).
- **When a model and a real record disagree, the real record decides.** The Stage 2 precondition rests on the observed gage record (Stage 2d), not on the hindcast alone.
- **Salinity:** Darst field groups are minimum salinity scores.

## Design constraints — do not overclaim

- **Only three transects and two surveys.** Transect is a fixed 3-level factor. Models can show that filter strength differs among the three positions, but cannot separate environment from site identity. Never treat transect-level environmental variables as continuous predictors with real replication.
- **Ordering tests have a floor.** Continuum-ordering tests have a minimum attainable p of 1/6 ≈ 0.17. Report it as is.
- **Blocks and segments are spatially autocorrelated.** Use block resampling and block sign-flips; segment-level p-values are otherwise optimistic.
- **The Lower transect yields only 5 blocks** (and ~5 segments at 30 m). Report that imbalance. Blocks differ in area (sampled area varies with belt width and marker spacing), so block-level community statistics carry unequal sampling effort.
- **Trees without positions** (all recruits in the current data) are left out of segments, crowding and the tree-level models, so segment-level t2 communities contain survivors only, and recruitment is modelled as species × transect counts with no segment effect. The script prints how many trees this affects.
- **Upper had zero recruits** in the real data, so it is dropped from the recruitment model to avoid complete separation. There are about 60 recruits in total, so treat recruitment results as weak evidence.
- **The salinity index is relative exposure**, not absolute groundwater salinity. Middle has no groundwater index; do not borrow one from another transect.
- **Alternative explanations the analysis must acknowledge:**
  - post-logging stand development (self-thinning), partly absorbed by the crowding covariate;
  - storm-surge disturbance between surveys (Hurricane Hermine, 2016), which two surveys cannot separate from gradual change;
  - spring influence at the Upper transect;
  - a dominant salt-tolerant species (*Taxodium distichum*) gaining at all transects through succession, which moves every salinity statistic in the predicted direction without any salinity filter. Stages 6e, 6f and 7e test this.

## Implementation notes and gotchas

- **Transect order matters:** `lev <- c("Upper","Middle","Lower")` runs upstream to coast. Contrasts and ordering tests assume this order.
- **`emtrends` needs `nesting = NULL`.** The offset variable (`interval_yr`) is constant within transect, so emmeans would otherwise detect spurious nesting and fail.
- **dplyr splicing:** functions returning named vectors are passed to `summarise()` as `as.data.frame(t(f(...)))` so the columns splice. `as.list()` does not work.
- **Crowding covariate:** lateral position is approximated as ±2.5 m by side, because the survey records side, not offset; where side is NA, trees sit on the centre line. End-of-transect edge effects are not corrected.
- **Maxent prior:** pooled across all communities, including the focal one, with a small epsilon so no observed species has zero prior. A leave-one-transect-out prior would be stricter (TODO).
- **Simulated data:** two scenarios (`CFF_SCENARIO`). `salinity` plants a salinity filter strengthening toward the coast: expect a negative `sal_c` mortality slope that steepens Upper → Lower and a positive 6e contrast. `succession` plants no salinity filter; one dominant, high-salinity-score species (SP01) survives better everywhere: expect a null `sal_c` contrast, 6e near zero, and 7e showing that dropping SP01 removes the composition signal. The mixture model may pick fewer than 3 clusters; that shows the assemblage test can fail.
- **Survey years:** confirmed (t1 1996 everywhere; t2 2017 Upper/Lower, 2019 Middle), so `years_confirmed <- TRUE`. Mortality and recruitment use each transect's own interval.
- **Hindcast AR(1):** `hindcast_ar1` defaults to 0.9 and, with real data, is read per transect from `data/hydro_model_summary.csv` (currently Upper 0.91, Middle 0.70 from the Gopher River rating residuals, Lower 0.69).
- **Species-cluster labels:** 1 = lowest mean salinity score ("Riverine"), k = highest ("Tidal"). The 6f ratio is cluster 1 : cluster k.

## TODO (next steps)

0. Branch `geometry-workflow`: the workflow now runs on marker blocks (`CFF_UNIT=block`, default with real data) with block hydroperiod as the Stage 5d flood driver. Still to do: split into stage files with a driver. Upper hindcast cannot produce dry-season drawdowns (stage-only curve, 2016–18 calibration): decide whether to add a rainfall/ET or seasonal term (a seasonal harmonic alone cut month-out CV error only from 12.5 to 11.4 cm at MS2), and how to bound the curve outside its calibrated stage range (it turns up below S ≈ 52 cm and overshoots Wilcox at the largest floods).

1. Recruit positions (`data/recruit_positions.csv`).
2. The Gopher River gage datum (estimated). A sub-daily (high-tide) flooding metric for Lower from 15-min stage.
3. Full (non-quick) real-data run once inputs are settled. Add residual diagnostics (DHARMa) for the glmmTMB models.
5. Optional: leave-one-transect-out maxent prior; transect-end edge correction for crowding; year-block bootstrap for the salinity bridge models.
6. Consider splitting the single script into stage files under `R/` with a `run_all.R` driver once the analysis is stable.

## Confidentiality

This folder holds only analysis code and the methods context needed to run it.
Do not add peer-review comments, reviewer identities, co-author comments,
manuscript text, or unpublished data files to version control.
