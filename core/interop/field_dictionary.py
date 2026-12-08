# -*- coding: utf-8 -*-
# QEHT - QGIS Engineering Hydrology Toolkit
# Licensed under the GNU General Public License v2 or later.
"""Field dictionary for the QEHT -> HEAS exchange package (schema qeht-heas-1).

This list is the contract. The writer creates the layers from it, the
validator checks against it, and it is written verbatim into the
`qeht_field_dictionary` table of every exchange GeoPackage so the file
documents itself.

Additive evolution only: new fields may be appended under qeht-heas-1.
Renaming or removing a field requires qeht-heas-2 (see heas_exchange.py).

Each entry: (field, type, unit, meaning, method, heas_target)
type is one of "text", "int", "real".
"""

SCHEMA_VERSION = "qeht-heas-1"
SCHEMA_MAJOR = 1

_LINK = [
    ("link_method", "text", "-", "how this feature was linked to its crossing",
     "'pour_point' = generated from that crossing in this run; 'spatial' / "
     "'manual' reserved for reconciled layers", "link registry"),
    ("link_confidence", "real", "0-1", "confidence of the link",
     "1.0 for pour_point links", "link registry"),
    ("link_note", "text", "-", "free-text note on the link", "", "link registry"),
]

_STATUS = [
    ("status", "text", "-", "existing = an input crossing of the run (a pour point or an accepted "
     "candidate; it does not say a structure is on site, see structure_on_site); proposed = found "
     "by the coverage check and delineated in this run, not yet adopted", "coverage check (A2/A3)", "crossing status"),
    ("proposed_reason", "text", "-", "uncovered_stream / sag_point (proposed crossings only)", "",
     "crossing status"),
    ("nearest_uid", "text", "-", "nearest existing crossing (proposed crossings only)",
     "by chainage", "QA"),
    ("nearest_m", "real", "m", "chainage distance to nearest_uid", "", "QA"),
]

CROSSINGS = [
    ("outlet_uid", "text", "-", "stable crossing/outlet identifier; identical on the "
     "crossing, its catchment and its longest flow path",
     "assigned once per run (see qeht_run_metadata id_scheme)", "link key"),
    ("crossing_id", "text", "-", "crossing identifier (default = outlet_uid; editable)",
     "", "crossing ID"),
    ("outlet_id", "int", "-", "pour-point feature id in the input layer - NOT stable, "
     "kept for backward compatibility only", "QGIS feature.id()", "none"),
    ("source_id", "text", "-", "value of the user-selected ID attribute, if any",
     "", "provenance"),
    ("input_x", "real", "m", "pour point as supplied (DEM CRS)", "", "QA"),
    ("input_y", "real", "m", "pour point as supplied (DEM CRS)", "", "QA"),
    ("outlet_x", "real", "m", "snapped outlet (cell centre, DEM CRS)",
     "nearest stream cell within the snap radius", "QA"),
    ("outlet_y", "real", "m", "snapped outlet (cell centre, DEM CRS)", "", "QA"),
    ("snap_dist_m", "real", "m", "distance moved by snapping", "", "QA"),
    ("acc_at_outlet_km2", "real", "km2", "contributing area at the snapped outlet "
     "read from the accumulation raster (equals area_km2 for full catchments)",
     "(accumulation + 1 cell) x cell area; QEHT accumulation excludes the cell itself",
     "QA"),
    ("stream_order", "int", "-", "Strahler order at the outlet (if a stream-order "
     "raster was supplied)", "Strahler", "info"),
    ("chainage_m", "real", "m", "position along the road alignment (from the crossing-"
     "candidate tool; empty for hand-placed pour points)", "linear referencing",
     "crossing chainage"),
    ("structure_on_site", "text", "-", "yes / no / unknown: whether a drainage structure exists "
     "on the ground at this crossing, as recorded by the user; independent of status, which "
     "only says whether the crossing was an input of the run or proposed by QEHT",
     "pour-point or candidate attribute on_site (or a chosen field); anything not recognisably "
     "yes or no is unknown; never inferred (1.3)", "structure record"),
    ("structure_ref", "text", "-", "the user's reference for the structure on site (inventory "
     "or culvert number), if given", "pour-point or candidate attribute site_ref (or a chosen "
     "field) (1.3)", "structure record"),
] + _LINK + _STATUS + [
    # erosion block at the crossing (v0.14, WP-F)
    ("ero_lnspi_max3x3", "real", "ln(m)", "highest ln(SPI) in the 3x3 cells at the outlet", "",
     "gully potential"),
    ("ero_lnspi_app_p50", "real", "ln(m)", "median ln(SPI) on the approach channel",
     "channel cells up to 10 D8 steps upstream", "gully potential"),
    ("ero_lnspi_app_p90", "real", "ln(m)", "90th percentile ln(SPI) on the approach channel", "",
     "gully potential"),
    ("ero_slope_pct", "real", "%", "local slope, 3x3 mean", "Horn, raw DEM", "info"),
    ("ero_ls_local", "real", "-", "local LS, 3x3 mean", "", "info"),
    ("ero_twi_local", "real", "ln(m)", "local TWI, 3x3 mean", "", "info"),
    ("ero_spi_class", "text", "-", "SPI class of ero_lnspi_max3x3", "erosion metadata scheme",
     "erosion"),
    ("ero_spi_score", "int", "1-5", "severity score of ero_spi_class", "", "MCDMA"),
    ("ero_worst_score_3x3", "int", "1-5", "worst combined severity score in the 3x3 window", "",
     "erosion"),
    ("ero_composite", "real", "1-5", "hydrodynamic impact score",
     "0.4 SPI + 0.3 RUSLE + 0.3 sediment score (Akello & Omosa 2025; weights in metadata)",
     "MCDMA"),
    ("ero_impact", "text", "-", "impact level", "<= 2.0 Low, <= 3.0 Moderate, <= 4.0 High, "
     "else Severe", "MCDMA"),
    ("ero_mitigation", "text", "-", "indicative mitigation for the impact level", "", "MCDMA"),
    # v0.15 - STI advisory R1/R2 (empty without an erosion folder)
    ("ero_sti_local", "real", "-", "overland sediment transport capacity index, 3x3 mean",
     "(A_s/22.13)^0.6 (sin b/0.0896)^1.3 (Moore & Wilson 1992), overland cells only; "
     "NULL on channel cells; relative, not LS", "info"),
    ("ero_spi_app_near", "real", "m", "median SPI on the main channel 0 - near m upstream",
     "near/far in erosion_json deposition (default 100 / 500 m)", "deposition screening"),
    ("ero_spi_app_far", "real", "m", "median SPI on the main channel near - far m upstream", "",
     "deposition screening"),
    ("ero_dep_ratio", "real", "-", "ero_spi_app_near / ero_spi_app_far",
     "below 1 = transport capacity falls into the crossing", "deposition screening"),
    ("ero_dep_flag", "text", "-", "deposition-prone / neutral / scour-prone",
     "ratio < 0.7 / 0.7-1.3 / > 1.3 (editable, in erosion_json)", "deposition screening"),
    ("ero_slope_app_near_pct", "real", "%", "channel slope of the near reach",
     "drop / length on the raw DEM", "deposition screening"),
    ("ero_slope_app_far_pct", "real", "%", "channel slope of the far reach", "",
     "deposition screening"),
    ("ero_dep_note", "text", "-", "why no ratio was computed (e.g. channel too short)", "", "QA"),
    # v0.15 - approach / exit channel slopes (A5)
    ("ch_slope_us", "real", "m/m", "approach channel slope upstream of the crossing",
     "drop / length over ch_slope_dist_m along the main stem (largest-accumulation donor), raw DEM",
     "approach channel slope"),
    ("ch_slope_ds", "real", "m/m", "exit channel slope downstream of the crossing",
     "drop / length over ch_slope_dist_m along the D8 path, raw DEM", "exit channel slope"),
    ("ch_len_us_m", "real", "m", "length actually used upstream (shorter near the divide)", "",
     "provenance"),
    ("ch_len_ds_m", "real", "m", "length actually used downstream (shorter at the grid edge)", "",
     "provenance"),
    ("ch_slope_dist_m", "real", "m", "requested approach / exit length", "default 200 m",
     "provenance"),
    # floodplain width indicator at large crossings (v0.18, A4) - terrain only, not a flood level
    ("fp_w_0p5_m", "real", "m", "width along the road with ground below bed + 0.5 m",
     "alignment profile (raw DEM) around the lowest ground within 50 m of the crossing; ends "
     "interpolated", "floodplain width"),
    ("fp_w_1p0_m", "real", "m", "width along the road below bed + 1.0 m", "as fp_w_0p5_m",
     "floodplain width"),
    ("fp_w_2p0_m", "real", "m", "width along the road below bed + 2.0 m", "as fp_w_0p5_m",
     "floodplain width"),
    ("fp_ch_from_m", "real", "m", "start chainage of the bed + 1.0 m extent", "", "floodplain width"),
    ("fp_ch_to_m", "real", "m", "end chainage of the bed + 1.0 m extent", "", "floodplain width"),
    ("fp_z_bed_m", "real", "m", "lowest ground on the profile within 50 m of the crossing", "",
     "floodplain width"),
    ("fp_hand_w_0p5_m", "real", "m", "width along the road with HAND below 0.5 m",
     "height above nearest drainage along the D8 path (stream threshold), nearest cell at "
     "each station", "floodplain width"),
    ("fp_hand_w_1p0_m", "real", "m", "width with HAND below 1.0 m", "", "floodplain width"),
    ("fp_hand_w_2p0_m", "real", "m", "width with HAND below 2.0 m", "", "floodplain width"),
    ("fp_method", "text", "-", "profile or profile+HAND (empty: crossing below the area limit "
     "or no road)", "see run metadata fp_params_json", "provenance"),
    ("fp_note", "text", "-", "truncation at the end of the profile or NoData (width is a lower "
     "bound)", "", "QA"),
    # approach / exit channel cross-section (v0.19, F5) - terrain only, indicative
    ("xs_dist_m", "real", "m", "distance downstream of the outlet to the section",
     "along the D8 receivers (cell or cell x sqrt 2 per step) until xs_params_json dist_m is "
     "reached; shorter where the grid edge or NoData stops the walk", "provenance"),
    ("xs_bed_m", "real", "m", "bed level at the section",
     "lowest raw-DEM sample (bilinear) within one cell of the section centre", "channel section"),
    ("xs_bed_offset_m", "real", "m", "offset of the bed low point from the section centre",
     "positive on the right looking downstream", "channel section"),
    ("xs_bankfull_w_m", "real", "m", "bank-full width (break of slope)",
     "width below the lower bank top, ends interpolated; bank top = sharpest break where the "
     "slope over the next two cells is below xs bank_slope or under half the slope behind",
     "channel section"),
    ("xs_bankfull_d_m", "real", "m", "bank-full depth", "lower bank top - xs_bed_m",
     "channel section"),
    ("xs_w_0p5_m", "real", "m", "channel width below bed + 0.5 m",
     "contiguous run of the transect around the bed, ends interpolated", "channel section"),
    ("xs_w_1p0_m", "real", "m", "channel width below bed + 1.0 m", "as xs_w_0p5_m",
     "channel section"),
    ("xs_w_2p0_m", "real", "m", "channel width below bed + 2.0 m", "as xs_w_0p5_m",
     "channel section"),
    ("xs_side_slope_l", "real", "H:V", "left side slope looking downstream",
     "least squares of offset on height, bed to bank top (bed + 1 m without a bank)",
     "channel section"),
    ("xs_side_slope_r", "real", "H:V", "right side slope looking downstream", "as xs_side_slope_l",
     "channel section"),
    ("xs_station_elev_json", "text", "m", "transect as [[station, z], ...] (JSON)",
     "raw DEM bilinear every half cell from -half to +half width (default 150 m), perpendicular "
     "to the local flow direction (D8 path 2 cells up to 2 cells down); 0.01 m", "channel section"),
    ("xs_quality", "text", "-", "high / medium / low",
     "low: bank-full width under 3 cells or no bank found; medium: one bank only, or the "
     "transect or the walk cut by NoData or the grid edge", "QA"),
    ("xs_note", "text", "-", "why the quality was lowered; widths that are lower bounds", "", "QA"),
    # time of concentration by five methods (v0.22, F10) - all reported, none chosen
    ("tc_kirpich_min", "real", "min", "Tc by Kirpich (1940)",
     "0.0195 L^0.77 S^-0.385; L = lfp_length_m, S = lfp_slope_1085", "time of concentration"),
    ("tc_kerby_kirpich_min", "real", "min", "Tc by Kerby (1959) overland + Kirpich channel",
     "1.44 (L_ov N)^0.467 S_ov^-0.235 on lfp_overland_m / _slope + Kirpich on lfp_channel_m / "
     "_slope; N along the overland path from the land-cover lookup (PROXY unless a user CSV)",
     "time of concentration"),
    ("tc_scs_lag_min", "real", "min", "Tc by the SCS / NRCS lag equation (NEH 630 ch. 15)",
     "lag = l^0.8 (S+1)^0.7 / (1900 Y^0.5) (l ft, S = 1000/CN - 10, Y % = catch_slope_horn); "
     "Tc = lag / 0.6; CN = cn_ii", "time of concentration"),
    ("tc_tr55_min", "real", "min", "Tc by TR-55 segments (sheet + shallow + channel)",
     "sheet 0.007 (nL)^0.8 / (P2^0.5 s^0.4) over <= 30 m; shallow 16.1345 s^0.5 ft/s (unpaved); "
     "channel Manning on the F5 bank-full section; NULL without a user P2", "time of concentration"),
    ("tc_bransby_williams_min", "real", "min", "Tc by Bransby-Williams",
     "14.6 L / (A^0.1 S^0.2); L km, A km2, S m/km from lfp_slope_1085", "time of concentration"),
    ("tc_kirpich_flag", "text", "-", "within / outside the Kirpich calibration range",
     "A 0.004-0.45 km2, slope 3-10 % (tc_params_json)", "QA"),
    ("tc_kerby_kirpich_flag", "text", "-", "within / outside the Kerby range",
     "overland length <= 365 m", "QA"),
    ("tc_scs_lag_flag", "text", "-", "within / outside the SCS lag range", "A <= 8 km2, CN 50-95",
     "QA"),
    ("tc_tr55_flag", "text", "-", "within / outside (channel section quality low)",
     "sheet flow capped at 30 m", "QA"),
    ("tc_bransby_williams_flag", "text", "-", "'rural catchments' (no hard limit)", "", "QA"),
    ("tc_basis_json", "text", "-", "inputs used by each method (JSON)", "", "hand check"),
    ("tc_note", "text", "-", "why a method is empty (missing input)", "", "QA"),
    # check against mapped drainage (v0.24, F12) - empty without a mapped waterways layer
    ("map_river_dist_m", "real", "m", "distance from the outlet to the nearest mapped waterway",
     "point-to-polyline, package CRS", "mapped drainage check"),
    ("map_river_name", "text", "-", "name of that waterway (name field, if given)", "",
     "mapped drainage check"),
    ("map_agrees", "int", "0/1", "1 when the outlet is within the tolerance of a mapped waterway",
     "tolerance in mapped_drainage_json (default 60 m); NULL beyond 1 km or below the "
     "comparison threshold", "mapped drainage check"),
    ("map_note", "text", "-", "why map_agrees is 0 or NULL", "", "QA"),
    # DEM-error sensitivity (v0.27, F15) - empty unless the Monte Carlo was run
] + [(f"unc_{q}_{s}", "real", u if s != "cv" else "-",
      (f"coefficient of variation of the {name}" if s == "cv" else f"{s} of the {name}")
      + " over the DEM-error realisations",
      "correlated Gaussian error added to the raw DEM, re-routed per realisation "
      "(uncertainty_json)", "DEM uncertainty")
     for q, name, u in (("area", "catchment area", "km2"), ("lfp", "longest flow path length", "m"),
                        ("s1085", "10-85 slope", "m/m"), ("tc", "Kirpich Tc", "min"))
     for s in ("p10", "p50", "p90", "cv")] + [
    ("unc_lost_pct", "real", "%", "share of realisations where the outlet lost its stream",
     "no stream cell within the snap radius", "DEM uncertainty"),
    ("unc_switch_pct", "real", "%", "share of realisations where the area moved by more than 25 %",
     "against the deterministic run; a sign of catchment switching", "DEM uncertainty"),
    ("unc_n", "int", "-", "number of realisations", "", "provenance"),
    ("unc_note", "text", "-", "lost outlet or switching, in words", "", "QA"),
]

CATCHMENTS = [
    ("outlet_uid", "text", "-", "link key (see crossings)", "", "link key"),
    ("catchment_id", "text", "-", "catchment identifier (default = outlet_uid)", "",
     "catchment ID"),
    ("outlet_id", "int", "-", "pour-point feature id - NOT stable", "", "none"),
    ("catchment_mode", "text", "-", "'full' = entire upstream area (overlapping); "
     "'local' = non-overlapping local area", "", "provenance"),
    ("area_km2", "real", "km2", "contributing area", "cell count x cell area",
     "area_km2"),
    ("cells", "int", "-", "number of DEM cells in the catchment", "", "QA"),
    ("truncated", "int", "-", "1 = the catchment reaches the DEM edge or NoData away from its "
     "outlet: it may continue beyond the DEM and area_km2 is a lower bound (1.0.2)",
     "valid-boundary cells in the catchment, outlet 3x3 excluded", "QA"),
    ("truncated_cells", "int", "-", "catchment cells on the DEM edge or next to NoData, outlet "
     "3x3 excluded (1.0.2)", "", "QA"),
    ("elev_max_m", "real", "m", "highest elevation", "raw DEM", "provenance"),
    ("elev_min_m", "real", "m", "lowest elevation", "raw DEM", "provenance"),
    ("elev_mean_m", "real", "m", "mean elevation", "raw DEM", "provenance"),
    ("relief_m", "real", "m", "elev_max_m - elev_min_m", "raw DEM", "provenance"),
    ("catch_slope_horn", "real", "m/m", "mean terrain slope over the catchment",
     "Horn 3x3 on the raw DEM, cell mean", "catchment_slope"),
    ("catch_relief_ratio", "real", "m/m", "relief ratio (basin-steepness index)",
     "relief_m / LFP length (Schumm variant: LFP length, not basin length); not a Tc input",
     "catchment relief ratio"),
    ("lfp_length_km", "real", "km", "longest flow path length (planimetric)",
     "diagonal-weighted D8 path", "flow_path_km"),
    ("slope_mean", "real", "m/m", "LEGACY alias of catch_slope_horn (removed in a "
     "later release)", "", "alias"),
    ("slope_relief_ratio", "real", "m/m", "LEGACY alias of catch_relief_ratio "
     "(removed in a later release)", "", "alias"),
    # basin shape and network indices (v0.15, F6) - information only
    ("perimeter_km", "real", "km", "catchment outline length",
     "3x3-smoothed mask contoured at 0.5 (marching squares); not the cell-edge staircase",
     "morphometry"),
    ("form_factor", "real", "-", "form factor A / L^2", "Horton (1932); L = LFP length",
     "morphometry"),
    ("elongation_ratio", "real", "-", "elongation ratio (2/L) sqrt(A/pi)",
     "Schumm (1956); L = LFP length", "morphometry"),
    ("circularity_ratio", "real", "-", "circularity ratio 4 pi A / P^2", "Miller (1953)",
     "morphometry"),
    ("drainage_density", "real", "km/km2", "channel length / area",
     "channel cells at stream_threshold_cells; length along D8 links", "morphometry"),
    ("stream_frequency", "real", "1/km2", "channel links / area",
     "a link runs from a source or confluence to the next confluence or the outlet",
     "morphometry"),
    ("max_strahler", "int", "-", "highest Strahler order in the catchment",
     "stream-order raster if given, else computed at the stream threshold", "morphometry"),
] + _LINK + _STATUS + [
    # soil block (v0.11, WP-C) - empty when no soil dataset was supplied
    ("soil_sand_pct", "real", "%", "topsoil sand", "area-weighted over soil units; "
     "component-weighted within a unit; depth-weighted over soil_depth_cm", "sediment/CN input"),
    ("soil_silt_pct", "real", "%", "topsoil silt", "as soil_sand_pct", "sediment/CN input"),
    ("soil_clay_pct", "real", "%", "topsoil clay", "as soil_sand_pct", "sediment/CN input"),
    ("soil_oc_pct", "real", "%", "topsoil organic carbon", "as soil_sand_pct (SOTWIS TOTC g/kg / 10)",
     "sediment input"),
    ("soil_cfrag_pct", "real", "vol %", "coarse fragments", "as soil_sand_pct", "MUSLE CFRG input"),
    ("soil_bulk_gcm3", "real", "g/cm3", "bulk density", "as soil_sand_pct", "info"),
    ("soil_texture", "text", "-", "USDA texture class of the weighted texture", "USDA triangle",
     "info"),
    ("soil_drain_class", "text", "-", "FAO drainage class with the largest share "
     "(E, S, W, M, I, P, V)", "", "info"),
    ("soil_hsg_proxy", "text", "-", "hydrologic soil group PROXY (A-D) from texture and "
     "drainage - not a measured infiltration class", "see core/soils/usle_k.py", "CN input (proxy)"),
    ("usle_k", "real", "t.ha.h/(ha.MJ.mm)", "USLE/RUSLE K (SI)", "Williams/EPIC per component "
     "(f_csand coefficient 0.0256) x 0.1317, then weighted", "MUSLE K"),
    ("usle_k_dg", "real", "t.ha.h/(ha.MJ.mm)", "alternative K from geometric mean particle "
     "diameter", "Renard et al. 1997", "alternative K"),
    ("usle_cfrg", "real", "-", "coarse-fragment factor", "exp(-0.053 x soil_cfrag_pct)", "MUSLE CFRG"),
    ("soil_coverage_pct", "real", "%", "share of the catchment covered by soil units with data",
     "", "QA"),
    ("soil_dominant_unit", "text", "-", "soil unit covering the largest share", "", "provenance"),
    ("soil_units", "int", "-", "number of soil units with data in the catchment", "", "QA"),
    ("soil_ttr_main", "text", "-", "taxotransfer rule class of the dominant unit's main "
     "profile (SOTWIS TTRmain; confidence indicator)", "", "QA"),
    ("soil_dataset", "text", "-", "soil dataset and version", "", "provenance"),
    ("soil_depth_cm", "text", "cm", "depth interval the soil values describe (default 0-20, D6)",
     "", "provenance"),
    ("soil_hsg", "text", "-", "hydrologic soil group with the largest share (A-D)",
     "direct HSG input (e.g. HYSOGs250m) where given, else the per-cell texture/drainage proxy; "
     "see soil_hsg_source", "CN input"),
    ("hsg_pct_a", "real", "%", "share of the catchment in HSG A", "of cells with a known group",
     "CN input"),
    ("hsg_pct_b", "real", "%", "share in HSG B", "", "CN input"),
    ("hsg_pct_c", "real", "%", "share in HSG C", "", "CN input"),
    ("hsg_pct_d", "real", "%", "share in HSG D, including dual groups (A/D, B/D, C/D)",
     "dual groups counted as D (undrained)", "CN input"),
    ("hsg_pct_dual", "real", "%", "share in dual groups (high runoff unless drained)",
     "part of hsg_pct_d", "CN input"),
    ("soil_hsg_source", "text", "-", "source of the HSG values", "direct dataset or "
     "'proxy: texture and drainage class'", "provenance"),
    ("usle_k_source", "text", "-", "source of usle_k", "direct K input, or Williams/EPIC "
     "from the soil dataset", "provenance"),
] + [
    # curve number and Rational C (v0.15, F1) - empty without a land-cover raster
    ("cn_ii", "real", "-", "area-weighted curve number, AMC II",
     "per cell: land cover x hydrologic soil group lookup (default TR-55 Table 2-2 matched to "
     "WorldCover - a PROXY; see cn_lookup_id and run metadata runoff_json)", "CN"),
    ("cn_amc", "text", "-", "antecedent moisture condition of cn_export (I, II, III)", "",
     "provenance"),
    ("cn_export", "real", "-", "curve number at cn_amc",
     "cn_ii converted: CN_III = 23 CN/(10 + 0.13 CN), CN_I = 4.2 CN/(10 - 0.058 CN) "
     "(Chow et al. 1988)", "CN"),
    ("cn_coverage_pct", "real", "%", "share of the catchment with a CN (known cover and HSG)",
     "", "QA"),
    ("rational_c", "real", "-", "area-weighted Rational runoff coefficient",
     "user lookup only (no default values ship)", "runoff coefficient"),
    ("rc_coverage_pct", "real", "%", "share of the catchment with a Rational C", "", "QA"),
    ("lc_pct_tree", "real", "%", "tree cover share", "WorldCover 10", "land cover"),
    ("lc_pct_shrub", "real", "%", "shrubland share", "WorldCover 20", "land cover"),
    ("lc_pct_grass", "real", "%", "grassland share", "WorldCover 30", "land cover"),
    ("lc_pct_crop", "real", "%", "cropland share", "WorldCover 40", "land cover"),
    ("lc_pct_built", "real", "%", "built-up share", "WorldCover 50", "land cover"),
    ("lc_pct_bare", "real", "%", "bare / sparse vegetation share", "WorldCover 60", "land cover"),
    ("lc_pct_water", "real", "%", "permanent water share", "WorldCover 80", "land cover"),
    ("lc_pct_wetland", "real", "%", "herbaceous wetland and mangrove share", "WorldCover 90, 95",
     "land cover"),
    ("lc_pct_other", "real", "%", "snow / ice and moss / lichen share", "WorldCover 70, 100",
     "land cover"),
    ("cn_lookup_id", "text", "-", "CN lookup name and version", "full table in runoff_json",
     "provenance"),
    ("lc_dataset", "text", "-", "land-cover dataset", "", "provenance"),
] + [
    # rainfall zone and mean annual rainfall (v0.17, F3) - empty without rainfall inputs
    ("rain_zone", "text", "-", "rainfall zone with the largest share of the catchment",
     "zone polygons rasterised on the DEM grid (cell centre); ties -> name sorting first",
     "rainfall zone"),
    ("rain_zone_pct", "real", "%", "share of the catchment in rain_zone",
     "of cells covered by a zone; a warning below the QA threshold (default 80 %)",
     "rainfall zone"),
    ("rain_zones_json", "text", "-", "share of every zone, % (JSON)", "", "provenance"),
    ("rain_zone_coverage_pct", "real", "%", "share of the catchment covered by a zone", "",
     "QA"),
    ("map_mm", "real", "mm/yr", "mean annual rainfall over the catchment",
     "raster resampled bilinear to the DEM grid, mean of cells with data", "rainfall"),
    ("map_coverage_pct", "real", "%", "share of the catchment with rainfall data", "", "QA"),
    ("map_dataset", "text", "-", "rainfall dataset", "", "provenance"),
    ("rusle_r", "real", "MJ mm/(ha h yr)", "RUSLE R ESTIMATED from mean annual rainfall",
     "per cell from a published R-P relation, then the mean (see rusle_r_method); an "
     "erosivity raster is preferable", "erosion"),
    ("rusle_r_method", "text", "-", "R-P relation used for rusle_r", "", "erosion provenance"),
] + [
    # erosion block (v0.14, WP-F) - empty when no erosion inputs were supplied
    ("ero_mode", "text", "-", "RUSLE, or LS-only when R, K or C was not supplied",
     "no factor is ever invented", "erosion provenance"),
    ("ero_a_mean_tha", "real", "t/ha/yr", "mean RUSLE soil loss over the catchment",
     "A = R K LS C P", "MUSLE / sediment"),
    ("ero_a_p90_tha", "real", "t/ha/yr", "90th percentile of RUSLE soil loss", "", "erosion"),
    ("ero_ls_mean", "real", "-", "mean LS factor", "Moore & Burch or Desmet & Govers "
     "(ero metadata)", "MUSLE LS"),
    ("ero_ls_p90", "real", "-", "90th percentile LS", "", "erosion"),
    ("ero_lnspi_ch_p90", "real", "ln(m)", "90th percentile ln(SPI) on channel cells",
     "SPI = A_s tan(beta)", "gully potential"),
    ("ero_k_mean", "real", "t ha h/(ha MJ mm)", "area-weighted K", "mean over catchment cells",
     "MUSLE K"),
    ("ero_c_mean", "real", "-", "area-weighted C", "see erosion metadata for proxy flags",
     "MUSLE C"),
    ("ero_p_mean", "real", "-", "area-weighted P", "", "MUSLE P"),
    ("ero_pct_s1", "real", "%", "share of cells with combined severity score 1 (lowest)",
     "D7 matrix on SPI and RUSLE (or LS) scores", "erosion"),
    ("ero_pct_s2", "real", "%", "share with combined score 2", "", "erosion"),
    ("ero_pct_s3", "real", "%", "share with combined score 3", "", "erosion"),
    ("ero_pct_s4", "real", "%", "share with combined score 4", "", "erosion"),
    ("ero_pct_s5", "real", "%", "share with combined score 5 (most severe)", "", "erosion"),
    ("ero_rusle_class", "text", "-", "RUSLE class of the mean soil loss", "erosion metadata "
     "scheme", "erosion"),
    ("ero_rusle_score", "int", "1-5", "severity score of ero_rusle_class", "", "MCDMA"),
    ("ero_gross_t_yr", "real", "t/yr", "gross soil loss", "ero_a_mean_tha x area (ha)",
     "sediment"),
    ("ero_sdr", "real", "-", "sediment delivery ratio", "0.565 A_km2^-0.125, capped at 1 (FAO)",
     "sediment"),
    ("ero_sy_t_yr", "real", "t/yr", "sediment yield to the crossing", "gross x SDR", "sediment"),
    ("ero_sy_m3_yr", "real", "m3/yr", "sediment volume to the crossing",
     "yield x 1000 / bulk density", "sediment"),
    ("ero_bulk_kgm3", "real", "kg/m3", "bulk density used for the volume",
     "soil block when present, else the tool value", "sediment"),
    ("ero_sy_class", "text", "-", "sediment volume impact class", "<1,000 / 5,000 / 15,000 m3/yr",
     "MCDMA"),
    ("ero_sy_score", "int", "1-5", "severity score of ero_sy_class", "", "MCDMA"),
    # check against mapped drainage (v0.24, F12)
    ("map_precision", "real", "0-1", "share of the DEM stream length in the catchment within the "
     "tolerance of a mapped waterway", "DEM streams at the comparison threshold; D8 link lengths",
     "mapped drainage check"),
    ("map_recall", "real", "0-1", "share of the mapped waterway length in the catchment within the "
     "tolerance of a DEM stream", "mapped lines sampled every half cell", "mapped drainage check"),
    ("map_f1", "real", "0-1", "harmonic mean of map_precision and map_recall", "2PR / (P + R)",
     "mapped drainage check"),
    # automatic corridor clip (v0.25, F13) - empty when the DEM was not auto-clipped
    ("clip_edge", "int", "0/1", "1 when the catchment touches the edge of the automatic clip "
     "(grid edge or NoData outside the clip mask): enlarge the margin and run again",
     "catchment cells 8-adjacent to the grid edge or NoData", "QA"),
    # land-cover scenario (v0.26, F14) - empty without a scenario raster
    ("scenario_name", "text", "-", "name of the land-cover scenario", "", "land-cover scenario"),
    ("cn_ii_scn", "real", "-", "area-weighted curve number (AMC II) under the scenario",
     "same lookup and hydrologic soil groups as cn_ii; only land cover changes",
     "land-cover scenario"),
    ("cn_export_scn", "real", "-", "scenario curve number at cn_amc", "as cn_export",
     "land-cover scenario"),
    ("d_cn", "real", "-", "change in curve number", "cn_ii_scn - cn_ii", "land-cover scenario"),
    ("rational_c_scn", "real", "-", "Rational C under the scenario (user lookup only)", "",
     "land-cover scenario"),
    ("d_rational_c", "real", "-", "change in Rational C", "rational_c_scn - rational_c",
     "land-cover scenario"),
] + [(f"lc_pct_{g}_scn", "real", "%", f"{g} share under the scenario", "as lc_pct_" + g,
      "land-cover scenario") for g in ("tree", "shrub", "grass", "crop", "built", "bare", "water",
                                       "wetland", "other")] + [
    ("ero_c_mean_scn", "real", "-", "mean C under the scenario",
     "WorldCover -> C lookup of the erosion tool", "land-cover scenario"),
    ("ero_a_mean_tha_scn", "real", "t/ha/yr", "mean RUSLE soil loss under the scenario",
     "per cell A x C_scn / C (R, K, LS, P unchanged); cells with C = 0 skipped",
     "land-cover scenario"),
    ("d_ero_a_mean_tha", "real", "t/ha/yr", "change in mean soil loss",
     "scenario minus baseline over the same cells", "land-cover scenario"),
]

FLOWPATHS = [
    ("outlet_uid", "text", "-", "link key (see crossings)", "", "link key"),
    ("flowpath_id", "text", "-", "flow path identifier (default = outlet_uid)", "",
     "flow path ID"),
    ("outlet_id", "int", "-", "pour-point feature id - NOT stable", "", "none"),
    ("lfp_length_km", "real", "km", "longest flow path length", "planimetric, "
     "diagonal-weighted", "flow_path_km"),
    ("lfp_length_m", "real", "m", "longest flow path length", "", "provenance"),
    ("lfp_elev_max_m", "real", "m", "highest elevation on the path", "raw DEM",
     "provenance"),
    ("lfp_elev_min_m", "real", "m", "lowest elevation on the path", "raw DEM",
     "provenance"),
    ("lfp_drop_m", "real", "m", "lfp_elev_max_m - lfp_elev_min_m",
     "highest - lowest raw-DEM elevation on the path; equals headwater - outlet on a "
     "monotonic path (see lfp_nonmonotonic)", "provenance"),
    ("lfp_slope", "real", "m/m", "whole-path slope", "lfp_drop_m / lfp_length_m",
     "flow_path_slope"),
    ("lfp_slope_1085", "real", "m/m", "10-85 slope along the LFP",
     "(z85 - z10) / (L85 - L10), L measured from the OUTLET; elevations "
     "interpolated linearly along the path (QEHT <= 0.8.3 measured from the divide)",
     "flow_path_slope_10_85"),
    ("lfp_L10_m", "real", "m", "distance of the 10% point from the outlet",
     "0.10 x lfp_length_m", "hand check"),
    ("lfp_L85_m", "real", "m", "distance of the 85% point from the outlet",
     "0.85 x lfp_length_m", "hand check"),
    ("lfp_z10_m", "real", "m", "elevation at the 10% point", "raw DEM, interpolated",
     "hand check"),
    ("lfp_z85_m", "real", "m", "elevation at the 85% point", "raw DEM, interpolated",
     "hand check"),
    ("lfp_z_head_m", "real", "m", "raw-DEM elevation of the first (headwater) path cell", "",
     "hand check"),
    ("lfp_z_outlet_m", "real", "m", "raw-DEM elevation of the last (outlet) path cell", "",
     "hand check"),
    ("lfp_nonmonotonic", "int", "0/1", "1 when lfp_drop_m exceeds lfp_z_head_m - lfp_z_outlet_m "
     "by more than 0.5 m (spike or pit on the path; lfp_slope slightly overstated)", "", "QA"),
    ("area_km2", "real", "km2", "area of the catchment this path belongs to", "",
     "provenance"),
    # overland / channel split (v0.15, F2)
    ("lfp_overland_m", "real", "m", "divide -> channel head length",
     "channel head = first path cell with accumulation >= lfp_threshold_km2",
     "Kerby overland length"),
    ("lfp_overland_slope", "real", "m/m", "slope of the overland part",
     "(z head - z channel head) / lfp_overland_m, raw DEM", "Kerby overland slope"),
    ("lfp_channel_m", "real", "m", "channel head -> outlet length",
     "lfp_overland_m + lfp_channel_m = lfp_length_m", "Kirpich / Kerby channel length"),
    ("lfp_channel_slope", "real", "m/m", "slope of the channel part",
     "(z channel head - z outlet) / lfp_channel_m", "Kirpich / Kerby channel slope"),
    ("lfp_channel_slope_1085", "real", "m/m", "10-85 slope of the channel part",
     "outlet-referenced, as lfp_slope_1085", "channel slope (10-85)"),
    ("lfp_sheet_m", "real", "m", "sheet-flow part of the overland length",
     "min(lfp_overland_m, sheet cap; default 100 m, TR-55 practice)", "TR-55 sheet flow"),
    ("lfp_shallow_m", "real", "m", "shallow concentrated part of the overland length",
     "lfp_overland_m - lfp_sheet_m", "TR-55 shallow flow"),
    ("lfp_threshold_km2", "real", "km2", "channel threshold used for the split",
     "stream threshold x cell area", "provenance"),
    ("lfp_no_channel", "int", "0/1", "1 when no path cell reaches the threshold "
     "(whole path overland)", "", "QA"),
] + _LINK + _STATUS

LAYERS = {
    "crossings": ("POINT", CROSSINGS,
                  "Crossing / outlet points (snapped location)"),
    "catchments": ("MULTIPOLYGON", CATCHMENTS,
                   "One catchment per crossing, with morphometry"),
    "flowpaths": ("LINESTRING", FLOWPATHS,
                  "Longest flow path per crossing, digitised divide -> outlet"),
}

# Optional layers (additive; written only when their input was given). Listed
# in qeht_field_dictionary so the package still documents itself.
OPTIONAL_LAYERS = {
    "alignment_profile": ("POINT", [
        ("align_name", "text", "-", "alignment identifier", "", "info"),
        ("chainage_m", "real", "m", "station chainage", "start chainage + distance along the "
         "alignment, every alignment_step_m", "crossing chainage"),
        ("x", "real", "m", "station easting (package CRS)", "", "info"),
        ("y", "real", "m", "station northing (package CRS)", "", "info"),
        ("z_dem_m", "real", "m", "raw DEM ground at the station", "bilinear between cell centres",
         "ground profile"),
        ("z_fill_m", "real", "m", "filled DEM at the station (empty without a filled DEM)",
         "bilinear", "ground profile"),
        ("pond_depth_m", "real", "m", "depth the fill raised the ground (ponding)",
         "max(z_fill_m - z_dem_m, 0)", "ground profile"),
        ("acc_km2", "real", "km2", "contributing area at the station",
         "largest (accumulation + 1) x cell area within 1 cell", "ground profile"),
        ("stream", "int", "0/1", "1 at the station nearest a D8 stream crossing",
         "exact stream link x alignment intersection at the stream threshold", "ground profile"),
        ("strahler", "int", "-", "Strahler order of that stream (if an order raster was given)",
         "", "info"),
        ("slope_long_pct", "real", "%", "longitudinal ground slope, positive = rising chainage",
         "centred difference of z_dem_m (one-sided at part ends)", "ground profile"),
        ("alignment_part", "int", "-", "part of a multi-part alignment", "", "info"),
    ], "Ground profile along the road alignment (stations)"),
    "coverage_check": ("POINT", [
        ("issue", "text", "-", "missing_crossing / sag_point / flat_stretch / small_area", "",
         "coverage QA"),
        ("chainage_m", "real", "m", "location (start of a stretch)", "", "coverage QA"),
        ("chainage_to_m", "real", "m", "end of a flat stretch", "", "coverage QA"),
        ("area_km2", "real", "km2", "contributing area (sag: local area against the embankment)",
         "", "coverage QA"),
        ("uid", "text", "-", "outlet_uid of the proposed (or flagged) crossing", "", "coverage QA"),
        ("nearest_uid", "text", "-", "nearest existing crossing", "", "coverage QA"),
        ("nearest_m", "real", "m", "chainage distance to it", "", "coverage QA"),
        ("note", "text", "-", "plain-language finding", "", "coverage QA"),
    ], "Drainage coverage findings along the road (A2/A3; flat stretches at their mid-point)"),
    "sag_points": ("POINT", [
        ("chainage_m", "real", "m", "chainage of the low point", "", "relief / equaliser"),
        ("z_dem_m", "real", "m", "ground level", "", "relief / equaliser"),
        ("sag_depth_m", "real", "m", "depth of the sag (prominence of the smoothed minimum)",
         "smoothing over sag_params_json smooth_m", "relief / equaliser"),
        ("sag_area_km2", "real", "km2", "local area draining to the sag (larger side)",
         "D8 on the filled DEM with the centreline as a wall", "relief / equaliser"),
        ("sag_area_left_km2", "real", "km2", "area on the left of the alignment", "", "info"),
        ("sag_area_right_km2", "real", "km2", "area on the right", "", "info"),
        ("side", "text", "-", "contributing side (left / right of increasing chainage)", "", "info"),
        ("pond_depth_m", "real", "m", "fill depth at the station", "", "info"),
        ("uid", "text", "-", "proposed crossing created for the sag (if any)", "", "info"),
    ], "Low points of the ground profile along the road"),
    "flat_stretches": ("LINESTRING", [
        ("chainage_m", "real", "m", "start", "", "nominal reliefs"),
        ("chainage_to_m", "real", "m", "end", "", "nominal reliefs"),
        ("length_m", "real", "m", "length", "", "nominal reliefs"),
        ("slope_long_pct", "real", "%", "mean |longitudinal slope|", "", "nominal reliefs"),
        ("crossfall_pct", "real", "%", "mean cross-fall (steeper side) over crossfall_m", "",
         "nominal reliefs"),
        ("n_crossings_within", "int", "-", "existing crossings inside the stretch", "", "QA"),
        ("uids_within", "text", "-", "their outlet_uids", "", "QA"),
    ], "Flat / floodplain stretches where relief culverts for sheet flow may be needed"),
    "rasters": (None, [
        ("name", "text", "-", "raster id", "", "quicklook"),
        ("title", "text", "-", "display title", "", "quicklook"),
        ("png", "text", "-", "quicklook PNG, relative to the package", "downsampled; classes by "
         "nearest neighbour, continuous by block mean", "quicklook"),
        ("world_file", "text", "-", "world file (.pgw) of the PNG, relative to the package", "",
         "quicklook"),
        ("legend_json", "text", "-", "legend: classes and colours, or ramp and stretch", "",
         "quicklook"),
        ("crs_epsg", "text", "-", "EPSG code of the PNG georeference", "", "quicklook"),
        ("xmin", "real", "m", "extent", "", "quicklook"),
        ("ymin", "real", "m", "extent", "", "quicklook"),
        ("xmax", "real", "m", "extent", "", "quicklook"),
        ("ymax", "real", "m", "extent", "", "quicklook"),
        ("px_size_m", "real", "m", "PNG pixel size", "", "quicklook"),
        ("source_tool", "text", "-", "tool that wrote the full-resolution raster", "", "provenance"),
        ("source_raster", "text", "-", "full-resolution GeoTIFF", "", "provenance"),
        ("kind", "text", "-", "classified or continuous", "", "quicklook"),
    ], "Raster quicklooks (PNG + world file + legend) for viewing outside a GIS"),
    "xs_transects": ("LINESTRING", [
        ("outlet_uid", "text", "-", "link key (see crossings)", "", "link key"),
        ("xs_dist_m", "real", "m", "distance downstream of the outlet to the section", "",
         "provenance"),
        ("xs_station_elev_json", "text", "m", "transect as [[station, z], ...] (JSON); station "
         "positive on the right looking downstream", "raw DEM bilinear", "channel section"),
        ("xs_quality", "text", "-", "high / medium / low (see crossings)", "", "QA"),
    ], "Channel cross-section transects downstream of each crossing (F5; indicative)"),
    "drainage_divergence": ("LINESTRING", [
        ("length_m", "real", "m", "length of the divergent run", "D8 link lengths",
         "mapped drainage check"),
        ("cells", "int", "-", "stream cells in the run", "at least the minimum in "
         "mapped_drainage_json", "QA"),
        ("area_km2", "real", "km2", "area flowing down the run", "(accumulation + 1) x cell area at "
         "its first cell", "mapped drainage check"),
        ("rejoins", "int", "0/1", "1 when the run returns to the mapped course", "", "QA"),
        ("from_x", "real", "m", "first cell of the run (where the DEM leaves the map)", "", "info"),
        ("from_y", "real", "m", "", "", "info"),
    ], "DEM stream runs that leave the mapped waterway (where catchments may switch crossings)"),
    "mapped_rivers_used": ("LINESTRING", [
        ("name", "text", "-", "waterway name (name field, if given)", "", "info"),
        ("length_m", "real", "m", "length inside the DEM extent", "", "info"),
    ], "Mapped waterways used for the check, clipped to the DEM extent"),
    "corridor_sti": ("LINESTRING", [
        ("ch_start", "real", "m", "reach start chainage", "reaches of 'Sample erosion along "
         "alignment' (runs of equal worst erosion class; bounds half-way between stations)",
         "side-drain siltation"),
        ("ch_end", "real", "m", "reach end chainage", "", "side-drain siltation"),
        ("length_m", "real", "m", "reach length", "", "side-drain siltation"),
        ("n_stations", "int", "-", "stations in the reach", "", "QA"),
        ("sti_p90_lhs", "real", "-", "90th percentile of the station sti_p90 on the left side "
         "(looking up-chainage)", "station sti_p90 = 90th percentile of overland STI over the "
         "corridor cells whose D8 path reaches the road strip without entering a channel",
         "side-drain siltation"),
        ("sti_p90_rhs", "real", "-", "as sti_p90_lhs, right side", "", "side-drain siltation"),
        ("sti_max_lhs", "real", "-", "highest station sti_p90 on the left side", "",
         "side-drain siltation"),
        ("sti_max_rhs", "real", "-", "highest station sti_p90 on the right side", "",
         "side-drain siltation"),
        ("sti_class_lhs", "text", "-", "relative transport capacity of the reach, left side "
         "(low / moderate / high / very high; not a severity)",
         "sti_p90_lhs against the 50 / 75 / 90th percentiles of this corridor's station values "
         "(both sides; breaks in corridor_sti_params_json)", "side-drain siltation"),
        ("sti_class_rhs", "text", "-", "as sti_class_lhs, right side", "", "side-drain siltation"),
        ("siltation_len_lhs_m", "real", "m", "length of the reach flagged for siltation, left side",
         "stations with class high or very high and |longitudinal ground slope| below "
         "drain_slope_pct (default 1 %); screening only", "side-drain siltation"),
        ("siltation_len_rhs_m", "real", "m", "as siltation_len_lhs_m, right side", "",
         "side-drain siltation"),
    ], "Side-drain siltation indicator per side along the road (STI R3; screening, relative)"),
}

METADATA_KEYS = [
    # key, meaning
    ("schema_version", "exchange schema (qeht-heas-<major>)"),
    ("qeht_version", "QEHT plugin version that wrote the file"),
    ("run_utc", "UTC time of the run (ISO 8601)"),
    ("crs_epsg", "EPSG code of the (projected, metric) CRS of every layer"),
    ("crs_name", "CRS description"),
    ("cell_size_m", "DEM cell size (x, y)"),
    ("dem_path", "flow-direction / conditioned DEM used for routing"),
    ("raw_dem_path", "DEM used for reported elevations and slopes"),
    ("dem_sha256", "SHA-256 of the raw DEM file (or size+mtime above the hash limit)"),
    ("dem_source", "user description of the DEM (e.g. ALOS 30 m, LiDAR)"),
    ("dem_prep", "preparation record of the raw DEM (QEHT_DEM_PREP tag from 'Prepare DEM for "
     "hydrology'; empty when not prepared there)"),
    ("conditioning", "how the DEM was conditioned (user-declared)"),
    ("flat_method", "flat resolution used for flow direction (user-declared)"),
    ("tie_rule", "D8 tie-break rule"),
    ("stream_threshold_cells", "snap-to-stream threshold in cells"),
    ("stream_threshold_km2", "snap-to-stream threshold as area"),
    ("snap_radius_cells", "pour-point snap radius in cells"),
    ("snap_strategy", "nearest_stream | max_accumulation | none"),
    ("catchment_mode", "full (overlapping) | local (non-overlapping)"),
    ("id_scheme", "sequential | attribute"),
    ("id_prefix", "prefix used for outlet_uid"),
    ("id_order", "numbering order for sequential ids"),
    ("id_attribute", "pour-point attribute used for ids (attribute scheme)"),
    ("lfp_1085_reference", "outlet (v0.9+) | divide (<= 0.8.3)"),
    ("crossing_source", "pour points | crossing candidates | relinked package"),
    ("chainage_start_m", "start chainage of the road alignment, if one was used"),
    ("relinked_from", "package this one was renumbered/relinked from (D3)"),
    ("soil_dataset", "soil dataset used for the soil block (empty = none)"),
    ("soil_depth_cm", "topsoil depth interval of the soil block"),
    ("soil_hsg_source", "source of the hydrologic soil groups (direct dataset or texture proxy)"),
    ("runoff_json", "curve number / Rational C inputs: land-cover dataset, condition, AMC, "
     "proxy flag and the full lookups (empty = no runoff block)"),
    ("soil_k_source", "source of K in the soil block (direct K or Williams/EPIC)"),
    ("rainfall_json", "rainfall inputs: zone layer and field, zones, tie rule, QA threshold, "
     "rainfall dataset, R-P relation and estimate flag (empty = no rainfall block)"),
    ("conditioning_burn", "summary of the breach log when one was supplied (layer burn_log)"),
    ("erosion_json", "erosion inputs: mode, factor provenance (source, proxy flags), LS method, "
     "class schemes, MCDMA weights, SDR model (empty = no erosion block)"),
    ("sheet_cap_m", "sheet-flow cap used for lfp_sheet_m (m)"),
    ("channel_slope_m", "approach / exit channel length for ch_slope_us / ch_slope_ds (m)"),
    ("alignment_source", "road alignment layer used for chainage and the ground profile"),
    ("alignment_step_m", "station spacing of alignment_profile (m)"),
    ("fp_params_json", "floodplain width indicator settings: area limit, dz values, bed window, "
     "HAND on/off (empty = no road)"),
    ("quicklook_params_json", "raster quicklook settings: folder, maximum size (empty = none)"),
    ("uncertainty_json", "DEM-error sensitivity: N, sigma and its source (preset), correlation "
     "length, seed, threshold, timing, correlation-length sensitivity (empty = not run)"),
    ("scenario_json", "land-cover scenario: name, dataset, lookups, erosion relation (empty = none)"),
    ("autoclip_json", "automatic corridor clip of the raw DEM (QEHT_AUTOCLIP tag): window, coarse "
     "factor, road buffer, margin, mode, memory estimate (empty = not clipped)"),
    ("mapped_drainage_json", "check against mapped drainage: source, name field, comparison "
     "threshold, tolerance, overall precision / recall / F1 (empty = not run)"),
    ("tc_params_json", "time of concentration settings: validity ranges and sources, P2 and its "
     "source, channel n, sheet n and Kerby N lookups (PROXY flags), CN used"),
    ("corridor_sti_params_json", "side-drain siltation indicator settings: station step, half "
     "width, offset step, road strip, drain slope limit, class breaks, slope source "
     "(empty = not run)"),
    ("xs_params_json", "channel cross-section settings: distance downstream, half width, station "
     "step, bank slope, stages (empty = not run)"),
    ("coverage_params_json", "coverage check, sag and flat-stretch settings (empty = not run)"),
    ("n_proposed", "number of proposed crossings added by the coverage check"),
    ("n_crossings", "number of crossings written"),
    ("parameters_json", "full parameter dictionary of the run"),
]

FIELD_DICTIONARY_COLUMNS = ("layer", "field", "type", "unit", "meaning",
                            "method", "heas_target", "downstream_use", "heas_field")

# Plain-language "downstream use" for each heas_target term (v0.15, §0 of the
# feature recommendations): the package is for spreadsheets, reports or any
# design software, not only HEAS. heas_target stays as it was (HEAS reads it;
# the table is additive under qeht-heas-1); heas_field names the HEAS input
# only where the target is one.
DOWNSTREAM_USE = {
    "link key": "joins crossings, catchments and flow paths",
    "link registry": "how the feature was linked to its crossing",
    "crossing ID": "crossing label in schedules and reports",
    "catchment ID": "catchment label in schedules and reports",
    "flow path ID": "flow path label in schedules and reports",
    "crossing chainage": "crossing position along the road",
    "none": "not for linking (unstable feature id)",
    "provenance": "record of how the value was produced",
    "QA": "quality check",
    "info": "information for the report",
    "hand check": "lets a reviewer check the value by hand",
    "alias": "old name kept for one release",
    "area_km2": "catchment area for any design flood method",
    "catchment_slope": "mean catchment slope (runoff coefficient / CN tables)",
    "catchment relief ratio": "basin-steepness index (morphometry; not a Tc input)",
    "flow_path_km": "time of concentration: flow path length",
    "flow_path_slope": "time of concentration: flow path slope (drop / length)",
    "flow_path_slope_10_85": "time of concentration: 10-85 flow path slope",
    "sediment/CN input": "soil texture for CN and sediment calculations",
    "sediment input": "soil property for sediment calculations",
    "CN input (proxy)": "hydrologic soil group for curve numbers (texture proxy)",
    "CN input": "hydrologic soil group for curve numbers",
    "CN": "SCS curve number (when the engineer accepts it)",
    "runoff coefficient": "Rational method runoff coefficient",
    "land cover": "land-cover share for the report and CN / C checks",
    "floodplain width": "floodplain width along the road: split of the check flood between the "
                        "main structure and relief culverts (terrain indicator, not a flood level)",
    "quicklook": "picture of a raster for viewing without a GIS (not for analysis)",
    "rainfall zone": "design rainfall zone of the catchment (zone-based storm methods)",
    "rainfall": "mean annual rainfall for the report and erosivity checks",
    "crossing status": "existing vs proposed crossing (adopt or delete proposed ones)",
    "structure record": "whether a structure exists on site and its reference; existing status alone does not say so",
    "coverage QA": "missing culverts, sags and flat stretches along the road",
    "relief / equaliser": "relief culvert / equaliser at a low point (designed downstream)",
    "nominal reliefs": "nominal relief culverts for sheet flow (placed and sized downstream)",
    "deposition screening": "sediment deposition tendency at the culvert inlet (screening)",
    "approach channel slope": "approach channel slope (floodplain level, barrel comparison)",
    "exit channel slope": "exit channel slope (tailwater rating)",
    "side-drain siltation": "side-drain siltation screening (low-gradient drain fed by a high "
                            "transport-capacity slope)",
    "DEM uncertainty": "range of a catchment value under DEM error (P10-P90; switching)",
    "land-cover scenario": "change in runoff and soil loss from a land-cover scenario (same "
                           "lookups and soils)",
    "mapped drainage check": "independent check that the DEM drainage follows the mapped "
                             "waterways",
    "time of concentration": "time of concentration by one published method (all methods side "
                             "by side; the engineer chooses)",
    "channel section": "approach / exit channel section for tailwater and waterway checks "
                       "(indicative)",
    "MUSLE K": "soil erodibility for RUSLE / MUSLE",
    "MUSLE LS": "slope length-steepness factor for RUSLE / MUSLE",
    "MUSLE C": "cover factor for RUSLE / MUSLE",
    "MUSLE P": "support practice factor for RUSLE / MUSLE",
    "MUSLE CFRG": "coarse-fragment factor for MUSLE",
    "MUSLE CFRG input": "coarse fragments for MUSLE",
    "MUSLE / sediment": "soil loss for sediment calculations",
    "alternative K": "alternative soil erodibility",
    "gully potential": "gully / scour potential at the crossing",
    "erosion": "erosion severity",
    "erosion provenance": "how the erosion values were produced",
    "sediment": "sediment yield to the crossing",
    "MCDMA": "multi-criteria erosion impact score",
    "ground profile": "ground profile along the road (provisional levels, DEM check)",
    "morphometry": "basin shape / network index for the report (information only)",
    "Kerby overland length": "time of concentration: overland (Kerby) length",
    "Kerby overland slope": "time of concentration: overland (Kerby) slope",
    "Kirpich / Kerby channel length": "time of concentration: channel length",
    "Kirpich / Kerby channel slope": "time of concentration: channel slope",
    "channel slope (10-85)": "time of concentration: 10-85 channel slope",
    "TR-55 sheet flow": "segmental Tc: sheet-flow length",
    "TR-55 shallow flow": "segmental Tc: shallow concentrated flow length",
}

# heas_target terms that are HEAS input names (written to heas_field)
HEAS_FIELDS = {"area_km2", "catchment_slope", "flow_path_km", "flow_path_slope",
               "flow_path_slope_10_85"}


def downstream_use(target):
    return DOWNSTREAM_USE.get(target, target)


def field_names(layer):
    return [f[0] for f in LAYERS[layer][1]]


def dictionary_rows():
    """Rows for the qeht_field_dictionary table, in contract order."""
    rows = []
    for layer, (_, fields, _) in LAYERS.items():
        for name, ftype, unit, meaning, method, target in fields:
            rows.append((layer, name, ftype, unit, meaning, method, target,
                         downstream_use(target), target if target in HEAS_FIELDS else ""))
    for layer, (_, fields, _) in OPTIONAL_LAYERS.items():
        for name, ftype, unit, meaning, method, target in fields:
            rows.append((layer, name, ftype, unit, meaning, method, target,
                         downstream_use(target), ""))
    for key, meaning in METADATA_KEYS:
        rows.append(("qeht_run_metadata", key, "text", "-", meaning, "", "provenance",
                     downstream_use("provenance"), ""))
    return rows
