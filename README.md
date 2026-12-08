# QEHT — QGIS Engineering Hydrology Toolkit v1.3.0

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23393476.svg)](https://doi.org/10.5281/zenodo.23393476)
[![tests](https://github.com/EdmondAkello/qeht/actions/workflows/tests.yml/badge.svg)](https://github.com/EdmondAkello/qeht/actions/workflows/tests.yml)

> **Terrain and road-drainage hydrology in QGIS, from the DEM to a design hydrology package for every road crossing, computed entirely in-process with NumPy and QGIS's own GDAL: no subprocesses, nothing to install.**

<p align="center">
  <img src="docs/images/road_catchments.jpg" alt="Demonstration road with existing and proposed crossings, their catchments and longest flow paths over the relief" width="31%">
  <img src="docs/images/catchment_flow_path.jpg" alt="One crossing's catchment, longest flow path, 10 % and 85 % points and channel head" width="38%">
</p>
<p align="center">
  <img src="docs/images/erosion_classes.jpg" alt="SPI and RUSLE soil loss classes around the demonstration road" width="70%">
</p>
<p align="center"><sub>One pipeline run on the synthetic demonstration site of the user guide: crossings, catchments and longest flow paths along 22 km of road · one crossing's catchment and flow path · SPI and RUSLE classes (illustrative factors).</sub></p>

**Highlights**

- **The full terrain chain:** fill, D8 flow direction, accumulation, streams and Strahler order, catchments from pour points, longest flow paths and catchment characteristics (four slope domains, reported separately), with the same class of tools as commercial GIS hydrology extensions.
- **Built for road drainage:** road–stream crossing candidates with chainage, culvert burning through embankments, a drainage coverage check (missing crossings, sags, flat stretches), time of concentration by five published methods side by side, RUSLE erosion and a side-drain siltation indicator, and Monte Carlo DEM uncertainty at each crossing.
- **Checked against references:** at 16 road crossings on a real DEM, catchment areas match a reference hydrology toolset's production output at a median ratio of 1.009 and longest flow paths at 0.999; the flat methods are benchmarked against TauDEM and RichDEM ([BENCHMARK.md](BENCHMARK.md)); 764 checks on synthetic analytic DEMs.
- **Outputs for review:** one self-describing GeoPackage per run (crossings, catchments, flow paths), an HTML run report, a review register and one sheet per crossing, KMZ for Google Earth and an Excel workbook.
- **Runs where scripts are blocked:** no `subprocess` anywhere, no SAGA, GRASS or external GDAL scripts, no pip; QGIS 3.22 to 4.x.

[User guide (PDF)](docs/user-guide/QEHT_1.3.0_User_Guide.pdf) · [Tools](#tools) · [Validation](#validation) · [Changelog](CHANGELOG.md)

Author: Edmond Akello · License: GPL-2.0-or-later

**User guide and technical manual:** installed with the plugin and opened offline by the **Help** button of every QEHT tool (at that tool's section), by *Raster › QEHT Engineering Hydrology › User Guide*, by the guide button on the Raster toolbar, or by *User guide (open)* in the toolbox. The PDF edition is [`docs/user-guide/QEHT_1.3.0_User_Guide.pdf`](docs/user-guide/QEHT_1.3.0_User_Guide.pdf). Both are built from a synthetic demonstration site by `tools/guide/build_all.sh`.

## Why it exists

Standard QGIS hydrology routes through providers that spawn child processes:
`gdal:polygonize` shells out to `gdal_polygonize.py`, SAGA algorithms invoke
`saga_cmd.exe`, GRASS algorithms write and execute a batch file. On a managed
workstation with endpoint security, those calls are frequently blocked.

QEHT spawns nothing. Every computation uses NumPy and the GDAL Python bindings,
which are C++ libraries already loaded inside the QGIS process. There is no
`subprocess` import anywhere in the codebase, and no pip installation is required.

QGIS itself has since gained in-process hydrology: a native *Fill sinks (Wang & Liu)*
in 3.44, and native *Flow direction*, *Strahler order*, *Channel network and drainage
basins* and *Upslope area* in 4.4. They cover the routing core, run in-process too, and
are faster than QEHT's NumPy code. They leave flats unrouted unless the fill imposes a
minimum slope, and they have no flow accumulation raster, area-threshold streams,
pour-point snapping, longest flow path or catchment characteristics. QEHT's scope is the
rest: crossings along a road, design catchment parameters, review and uncertainty, on
QGIS 3.22–4.x. BENCHMARK.md compares the two on the 80 Kenyan benchmark tiles: they agree
closely on sloping ground and part on flats, most on whole-metre DEMs.

## Design

    qeht/
      core/                  ← NO QGIS IMPORTS. Pure NumPy + lazy GDAL.
        grid.py              neighbour conventions, standard D8 encode/decode
        raster.py            GDAL I/O, in-process gdal.Polygonize()
        conditioning/fill.py priority-flood depression filling
        flow/direction.py    D8 steepest descent, distance-weighted
        flow/accumulation.py topological accumulation + Strahler
        watershed/delineate.py  streams, snapping, catchments, longest path
        watershed/statistics.py morphometry, the four slope domains, 10-85 slope
        linking/ids.py       outlet_uid generation and uniqueness
        geometry/polygonize.py  cell mask -> polygon (pure NumPy)
        interop/             design hydrology package: field dictionary, GeoPackage writer
        network/             road alignment chainage, crossing candidates, ground profile
        watershed/morphometry.py  flow-path segments, basin shape and network indices
        watershed/channel.py approach / exit channel slopes, deposition indicator
        runoff/curve_number.py   curve number and Rational C per catchment
        conditioning/burn.py breach road embankments at crossings
        soils/               soils from any source (SoilGrid), SOTWIS / table / raster loaders,
                             USLE K, texture, HSG proxy, HYSOGs
        geometry/rasterize.py polygons -> grid (cell-centre rule, pure NumPy)
      processing_provider/   ← the only place QGIS and core meet
      tests/test_core.py     ← runs on bare Python + NumPy
      tests/test_interop.py  ← outlet_uid, slopes, exchange package, golden fixture
      tests/test_crossings.py ← crossing candidates, burn, renumber-and-relink
      tests/test_soils.py    ← USLE K, texture, SOTWIS loader, soil block
      tests/test_flats.py    ← vectorised core == v0.8.3 reference; Barnes == RichDEM port
      tests/test_alignment.py, test_morphometry.py, test_soils_any.py,
      test_runoff.py, test_channel.py  ← v0.15 features
      tests/qgis_smoke.py    ← every Processing tool, run inside QGIS

The core is importable without QGIS. That is what makes the hydrology testable:
28 pure-Python suites (764 checks at 1.2.0) run on bare Python with NumPy, for
example

    python -m qeht.tests.test_core        # analytic surfaces: fill, D8, accumulation, catchments
    python -m qeht.tests.test_interop     # outlet_uid, slopes, the package and its golden fixture

and `tools/dev/run_tests.sh` (in the repository, not the plugin zip) runs every
suite, the QGIS smoke test (`tests/qgis_smoke.py`, 86 checks) and the end-to-end
pipeline test (`tests/qgis_e2e.py`, 25 checks). Run them after any change to the
core, and before trusting any output on a real project.

## Tools

| Tool | Equivalent to |
|---|---|
| Fill depressions | a raster toolset's `Fill` |
| D8 flow direction | a raster toolset's `Flow Direction` (D8) |
| Flow accumulation | a raster toolset's `Flow Accumulation` |
| Stream network and Strahler order | a hydrology toolset's `Stream Definition` + `Stream Order` |
| Delineate catchments from pour points | a hydrology toolset's `Watershed` / `Batch Watershed Delineation` |
| Stream network to polylines | a hydrology toolset's `Drainage Line Processing` |
| Longest flow path | a hydrology toolset's `Longest Flow Path` |
| Catchment and flow path characteristics | a hydrology toolset's `Basin/Longest Flow Path` attributes |
| Build design hydrology package | — (one self-describing GeoPackage of crossings, catchments and flow paths; see below) |
| Renumber and relink exchange package | — (re-issue IDs after editing crossings) |
| Road crossing candidates | — (road × drainage crossings with chainage, clustering) |
| Burn crossings through embankments | a DEM-reconditioning "burn culverts" step |
| Soil, rainfall and runoff parameters for catchments | zonal soil statistics, USLE K, HSG shares, curve number, rainfall zone, mean annual rainfall |
| Erosion indices and RUSLE soil loss | SPI, TWI, LS, RUSLE and severity classes |
| Sample erosion along alignment | — (erosion stations and reaches along a road) |
| Alignment ground profile | — (ground, fill, area and stream crossings every 10 m along a road) |
| Drainage coverage check along a road | — (missing crossings, sag points, flat stretches) |
| Run hydrology pipeline (one click) | — (the whole chain into one output folder, with a run report) |
| Run report from a design hydrology package | — (HTML report and characteristics table for any package) |
| Prepare DEM for hydrology | merge tiles, reproject bilinear to the local UTM zone, audit (v0.21) |
| Export package to KMZ / XLSX | Google Earth file and a spreadsheet workbook (v0.23) |
| Clip DEM to the road's contributing area | read only the window that drains to the road (v0.25) |
| DEM uncertainty at crossings | Monte Carlo ranges of area, flow path, slope and Tc (v0.27) |
| Review fill depressions | — (one polygon per filled depression: depth, area, volume, deep fills at or near the road; 1.2) |
| Review register and crossing sheets | — (every finding of a package in one table, one review page per crossing; 1.2) |
| Crossing sensitivity table | — (area and flow path per crossing under the other flat method, snap radius and stream threshold; 1.2) |
| User guide (open) | — (opens the user guide installed with the plugin; 1.3) |

For Pairwise Intersect, use the built-in `native:intersection` — it is C++ and
never spawns anything. There is no reason to wrap it.

## Catchment characteristics

The "Catchment and flow path characteristics" tool delineates each catchment and
its longest flow path, and writes the morphometry a design flood calculation
needs.

Every catchment and its flow path carry **`outlet_uid`**, a text identifier
assigned once per run: taken from a pour-point attribute you choose (e.g.
existing culvert numbers), or sequential with your prefix (`X001`, `X002` ...,
`001` = most downstream). `outlet_id` (the pour-point feature id) is still
written but is not stable — it changes when the layer is edited or re-saved —
so never join on it.

**Catchment polygon fields**

| Field | Meaning |
|---|---|
| `outlet_uid` | stable identifier shared with the flow path |
| `area_km2` | contributing area |
| `elev_max_m` / `elev_min_m` | highest and lowest ground in the catchment |
| `relief_m` | elev_max - elev_min |
| `catch_slope_horn` | mean terrain gradient, Horn 3x3 (a standard slope algorithm) |
| `catch_relief_ratio` | relief / longest flow path length (variant of Schumm's relief ratio, which uses basin length) |
| `lfp_length_km` | longest flow path length |
| `slope_mean`, `slope_relief_ratio` | v0.8 names of the two slopes above, kept as aliases for this release |

**Flow path line fields**

| Field | Meaning |
|---|---|
| `outlet_uid` | stable identifier shared with the catchment |
| `lfp_length_km` | planimetric length |
| `lfp_elev_max_m` / `lfp_elev_min_m` | elevation at the divide and the outlet |
| `lfp_drop_m` | drop along the path |
| `lfp_slope` | drop / length over the whole path |
| `lfp_slope_1085` | slope between the points at 10% and 85% of the length, measured from the outlet |
| `lfp_L10_m`, `lfp_L85_m`, `lfp_z10_m`, `lfp_z85_m` | where those points are and their elevations, for a hand check |

### Four slope domains, never merged

QEHT reports four slopes under four names, and none substitutes for another:
`catch_slope_horn` (mean terrain gradient), `catch_relief_ratio` (relief ÷ LFP
length), `lfp_slope` (drop ÷ length along the LFP) and `lfp_slope_1085` (10–85
along the LFP).

### Two catchment slopes, deliberately

`catch_slope_horn` and `catch_relief_ratio` are both commonly called "catchment
slope" and they are not interchangeable. On the Site A catchments they differ
by a factor of 1.2 to 4.5:

| Outlet | catch_slope_horn | catch_relief_ratio | ratio |
|---|---|---|---|
| 22528 | 0.1769 | 0.0438 | 4.0x |
| 23238 | 0.0506 | 0.0387 | 1.3x |
| 24055 | 0.1762 | 0.0689 | 2.6x |

Runoff coefficient and curve number tables generally assume the mean terrain
gradient. Time-of-concentration formulas (Kirpich, Bransby-Williams, TRRL) take
the slope along the longest flow path, `lfp_slope` or `lfp_slope_1085`, not
either catchment slope. The relief ratio is a basin-steepness index. Picking the
wrong slope changes a design discharge substantially. **State which you used.**

> **Re-running a design dataset.** Two changes since 0.8.3 can move design
> inputs: the 10–85 slope is measured from the outlet since 0.9.0 (values a
> median 6 % lower on steep 30 m terrain), and Barnes is the default flat method
> since 0.13.0 (flow paths and catchments can move on flat terrain). To re-run:
> 1. re-run Longest flow path and Catchment characteristics;
> 2. compare old and new `lfp_slope_1085` (`path_slope_10_85_v083()` gives the
>    old value for the same path);
> 3. check the outlets flagged `flat_sensitive`;
> 4. record the QEHT version and flat method in the design report (both are
>    printed in the tool log and stored in `qeht_run_metadata`).

`lfp_slope_1085` = (z85 − z10) / (L85 − L10), where L10 and L85 are 10% and
85% of the path length **measured from the outlet upstream**. It excludes the
flat bottom 10% and the steep top 15% of the path. Elevations are interpolated
linearly along the path at exactly those distances. It is required by several
UK and TRRL methods and is usually the more defensible design figure.

**Changed in 0.9.** QEHT 0.8.3 and earlier measured the 10% and 85% points from
the divide (i.e. 90% and 15% from the outlet) and took the next cell's elevation.
On concave profiles the conventional definition gives a lower slope: over 40
longest flow paths on a steep 30 m test area the 0.9 value was a
median 6% lower (range −20% to +5%) than the 0.8.3 value. Re-run QEHT before
reusing 10–85 slopes from ≤ 0.8.3 outputs.

### Supply the raw DEM for elevations

Routing uses the conditioned DEM; reported elevations should come from the raw
one, or heights inside filled depressions read as fill surface rather than
ground. The tool takes both and warns if the raw DEM is omitted.

## Design hydrology package

**Build design hydrology package** (called "Build HEAS exchange package" up to
0.14; the algorithm id `buildheasexchange` is unchanged, so saved models keep
working) writes one self-describing GeoPackage per run (schema `qeht-heas-1`)
for spreadsheets, reports or design software:

| Table | Content |
|---|---|
| `crossings` | snapped outlet points with `outlet_uid`, input and snapped coordinates, snap distance, contributing area, Strahler order, approach / exit channel slopes |
| `catchments` | one polygon per crossing, with all catchment fields |
| `flowpaths` | longest flow path per crossing, with all flow-path fields |
| `qeht_run_metadata` | QEHT version, DEM path and SHA-256, CRS, cell size, thresholds, snapping, ID scheme, full parameters |
| `qeht_field_dictionary` | meaning, unit, method, plain-language downstream use (and the HEAS field, where there is one) of every field |
| optional layers | `road_alignment`, `alignment_profile`, `crossing_candidates`, `burn_log`, `renumber_log` when their inputs are given |

The three layers share `outlet_uid`, so any reader links them by key rather
than by row order or by position. Rules: a projected, metric CRS is required
(a DEM in degrees is refused); duplicate or empty IDs stop the run with a list;
missing values are written as NULL, never 0; schema changes are additive only
(a rename or removal would be `qeht-heas-2`). An optional CSV per layer carries
`outlet_uid` for spreadsheet users. The GeoPackage is written with the Python
standard library and checked against GDAL's GeoPackage validator in the tests.

### Using with HEAS (optional)

HEAS is a separate desktop hydrology–hydraulics design tool that can import
this package directly; it is not required. `tests/fixtures/golden_exchange.gpkg`
is the shared fixture HEAS imports in its own tests (regenerated in 0.15 with
new fields only; no existing value changed).

## Road drainage workflow (v0.10)

1. **Road crossing candidates** — every D8 flow link of the stream network
   near the road is intersected with the centreline (the same segments QEHT's
   stream polylines are made of, so no crossing is lost to a digitising gap).
   Each candidate carries chainage, crossing angle (90 = square), contributing
   area, Strahler order, reach id, the side the flow comes from, and
   `status = candidate`. Streams that run alongside the road inside the
   corridor half-width for at least the minimum parallel length cross the
   centreline many times on a DEM: those candidates share a cluster and the
   stream is written as a *parallel reach* (where a side drain must carry the
   water). In each cluster the most downstream candidate (largest area) is
   `recommended = 1`. Nothing is deleted; set `status` to accepted/rejected.
2. **Burn crossings through embankments** (optional, for DSMs and survey DEMs
   that show the embankment as a dam) — at each crossing, a short straight
   breach across the road from the low point upstream to the low point
   downstream, lowered to a straight grade (never raised). Every breach is
   logged (cells, maximum cut, volume). Then fill, flow direction and
   accumulation on the burned DEM.
3. **Build design hydrology package** on the candidate layer — uses the accepted
   candidates (or the recommended ones), keeps each outlet cell exactly (no
   snapping), numbers `outlet_uid` along the chainage (decision D2), and stores
   the full candidate layer and the road alignment in the package.
4. **Renumber and relink** — after deleting, moving or adding crossings in the
   package, re-sorts them, re-issues gapless IDs, recomputes every catchment
   and flow path, and writes `renumber_log` (old → new, including deleted and
   new, and how far a moved point moved) into a new package.

## Soils (v0.11)

**Soil, rainfall and runoff parameters for catchments** (and the optional soil input on
Build design hydrology package) adds a soil block to every catchment: area-weighted topsoil
sand, silt, clay, organic carbon, coarse fragments and bulk density; USDA
texture; dominant FAO drainage class; **USLE K** (Williams/EPIC, SI units
t·ha·h/(ha·MJ·mm)) plus the Renard Dg-based alternative; the coarse-fragment
factor CFRG; a texture-and-drainage **hydrologic soil group proxy**; and the
share of the catchment covered by soil data.

- **SOTWIS (Kenya preset).** Give the SOTWIS polygons and the SQLite database
  (never the .mdb). Each soil unit's components (up to ten profiles with their
  shares) are depth-weighted over the chosen interval (default 0–20 cm) and K
  is computed per component, then weighted by share, then by catchment area.
  SOTWIS missing values (−1) are left out and the shares renormalised.
- **Other soil maps.** Polygons carrying SOTWIS fields (dominant soil only) or
  plain `sand`, `silt`, `clay`, `oc` (%) [+ `bulk`, `cfrag`, `drain`].
- **Polygons + a soil table (v0.14).** Polygons that carry only a unit code,
  plus a CSV (comma, semicolon or tab) with the unit code and `sand`, `silt`,
  `clay`, `oc` (%) [+ `bulk`, `cfrag`, `drain`]; give the unit field name.
  Duplicate units or missing columns stop the run.
- The Williams f_csand coefficient is 0.0256; the SWAT 2009 theory PDF prints
  0.256, which pins f_csand at 0.2 for sandy soils.
- The soil map is rasterised on the DEM grid by cell centre (identical to
  `gdal.RasterizeLayer` in the tests), so catchments are weighted by the same
  cells as the hydrology. Invalid soil polygons (present in the SOTWIS Kenya
  shapefile) are rasterised as they are and counted in the log.
- Across Kenya, SOTWIS-derived K has a median of 0.029 against 0.022–0.024 for
  the ESDAC global K rasters over the same cells (correlation 0.24–0.40); on
  six steep Rift-valley test catchments it was 0.026–0.038 against 0.027–0.028
  (ESDAC Wischmeier-based K). Treat K as an estimate with that spread.

## Erosion (v0.14)

**Erosion indices and RUSLE soil loss** writes one folder with the terrain
indices, an optional RUSLE soil-loss raster, severity class rasters (with
colours, class names and a QGIS style) and `erosion_run.json`, which records
every factor's source and every setting.

- **Indices.** Slope by Horn on the raw DEM; specific catchment area
  A_s = (upslope cells + 1) × cell area / cell size; SPI = A_s·tan β;
  ln(SPI); TWI = ln(A_s / tan β); LS by Moore & Burch (m = 0.4, or m by slope
  class as in the A14 study) or Desmet & Govers with McCool m and S. tan β is
  floored at 0.001 inside the indices only.
- **RUSLE** A = R·K·LS·C·P (t/ha/yr). Each factor is a raster, a single value
  or a dataset: R from a raster (GloREDa 2023 annual erosivity recommended);
  K from SOTWIS (Williams/EPIC, 0–20 cm) by default; C from ESA WorldCover 2021
  through an editable class lookup, **flagged as a land-cover proxy**; P = 1.0
  unless a raster, value or the WorldCover P lookup is given. Rasters on other
  grids are resampled in-process onto the DEM grid. **If R, K or C is missing,
  no soil loss is computed**: QEHT never invents a factor and falls back to
  LS-only classes labelled "terrain potential".
- **Classes.** SPI by percentiles of the extent (relative) or fixed ln(SPI)
  0 / 5 / 10; RUSLE by 5 / 12 / 25 / 50 or 5 / 10 / 20 / 40 t/ha/yr, or your own
  breaks; the combined class is the higher of the two severity scores unless
  you give a 5 × 5 matrix. `class_extents.csv` gives area per class, split into
  channel and hillslope cells.

**Sample erosion along alignment** reads that folder and a road centreline
(a rough digitised line is fine; chainage is provisional until the geometric
design exists). Stations every 10 m carry max and mean ln(SPI), LS, soil loss
and TWI on each side within a buffer; consecutive stations with the same worst
class form reaches whose lengths add up to the road length. Optional chainage
profile chart.

**Build design hydrology package** takes the folder as an optional input and adds
an erosion block: per catchment the mean and p90 soil loss and LS, channel
ln(SPI) p90, area-weighted K, C and P, class shares, gross soil loss, sediment
delivery ratio (SDR = 0.565·A^−0.125) and sediment volume; per crossing the
ln(SPI) at and above the outlet, local slope, LS and TWI, and the hydrodynamic
impact score 0.4·SPI + 0.3·RUSLE + 0.3·sediment (Low / Moderate / High /
Severe) with an indicative mitigation. The scheme, weights and C lookup follow
the published A14 corridor study (Akello & Omosa 2025), whose tables are the
test anchors.

## v0.15: alignment profile, flow-path segments, soils anywhere, curve numbers

**Alignment ground profile** (Road drainage) stations a road centreline every
10 m: DEM ground (bilinear), the filled-DEM level and the ponding depth the
fill removed, contributing area (largest within one cell), the stream crossings
(the exact D8 link × centreline intersections of Road crossing candidates) with
their Strahler order, and the longitudinal ground slope. Provisional levels
before the geometric design exists, and a check on DEM height bias afterwards.
Build design hydrology package writes the same profile as `alignment_profile`
when a road alignment is given.

**Flow-path segments.** Each longest flow path is split at the channel head
(the first cell reaching the stream threshold): `lfp_overland_m` / `_slope`,
`lfp_channel_m` / `_slope` / `_slope_1085`, and the overland part as sheet flow
(up to a cap, default 100 m) plus shallow concentrated flow — inputs for Kerby
and segmental (TR-55) Tc. `lfp_overland_m + lfp_channel_m = lfp_length_m`.

**Basin shape and network** (information only): `perimeter_km` (smoothed
outline, not the cell staircase), `form_factor`, `elongation_ratio`,
`circularity_ratio`, `drainage_density`, `stream_frequency`, `max_strahler`.

**Channel slopes at every crossing:** `ch_slope_us` along the main stem
upstream and `ch_slope_ds` along the D8 path downstream, over 200 m on the raw
DEM, with the lengths actually used.

**Soils from any source.** Every source becomes the same per-cell description
on the DEM grid, so the catchment soil fields mean the same thing everywhere:

- SOTWIS / SOTER database, polygon attributes, or polygons + CSV (as before;
  results identical to 0.14);
- any soil map: choose its sand, clay and organic carbon fields (OC in % or
  g/kg; silt = 100 − sand − clay when not given);
- a soil unit raster + CSV table (e.g. HWSD v2 mapping units with an exported
  attribute table);
- texture rasters, or a folder of SoilGrids 2.0 files (`sand_0-5cm_mean.tif`
  …), converted from SoilGrids units and depth-weighted over the chosen
  interval;
- a hydrologic soil group raster (HYSOGs250m codes; dual groups A/D, B/D, C/D
  counted as D) or field, and a K raster or field, which override the
  texture-based values. `soil_hsg_source` and `usle_k_source` record which was
  used; `hsg_pct_a` … `hsg_pct_d` give the shares.

**Curve number and Rational C.** With a land-cover raster (ESA WorldCover
classes): per cell land cover × hydrologic soil group → CN from TR-55
Table 2-2 (condition fair / good / poor), averaged over the catchment (`cn_ii`)
and exported at AMC I, II or III (`cn_export`). The WorldCover → TR-55 match is
a **proxy**, flagged in `runoff_json`; replace it with your own lookup CSV.
Rational C comes only from a lookup you supply — none ships. Land-cover shares
`lc_pct_*` are always given.

**Sediment transport and deposition.** The erosion tool also writes
`sti_overland.tif`, the sediment transport capacity index of Moore & Wilson
(1992) on overland cells (channels NoData, A_s capped at 100 m) — a relative
indicator of where slopes deliver sediment, not the RUSLE LS factor and not used
in soil loss, the classes or the composite. In the package each crossing gets a
**deposition indicator**: median SPI on the main channel 0–100 m vs 100–500 m
upstream; a ratio below 0.7 means transport capacity falls into the inlet
(deposition-prone), above 1.3 scour-prone.

## v0.16: drainage coverage check

With a road alignment, **Build design hydrology package** checks the road for drainage that has no crossing, from the DEM alone (the standalone **Drainage coverage check along a road** gives the same findings without delineating):

- **Missing crossings** — a stream of at least the stream-threshold area crosses the centreline with no crossing within 50 m. In the package each becomes a **proposed crossing** (`status = proposed`, `P001…`), delineated and characterised like the existing ones.
- **Sag points** — low points of the ground profile with no stream or crossing nearby. The water ponding against the embankment is measured with the centreline as a wall (open at the crossings). A sag with ≥ 0.05 km² becomes a proposed crossing (equaliser / relief).
- **Flat stretches** — ≥ 300 m flatter than 0.5 % along and across the road: where relief culverts for sheet flow may be needed. QEHT lists them; it does not place or size reliefs.

Adopt a proposed crossing by setting its `status` to `existing`, delete the ones you don't want, then run **Renumber and relink** — proposed ones keep the P prefix, adopted ones join the X sequence.

## v0.17: one-click pipeline, run report, rainfall

**Run hydrology pipeline (one click)** (group Workflow) runs the whole chain and writes one folder:

| Folder | Contents |
|---|---|
| `layers/` | crossings, catchments, flow paths, streams, crossing candidates, coverage findings, sags, flat stretches, alignment profile (GeoPackage each) |
| `rasters/` | filled DEM, flow direction, accumulation, streams, Strahler order, `erosion/` |
| `tables/` | `catchment_characteristics.csv` (one row per crossing: chainage, area, the four slopes, flow-path segments, channel slopes, flat-method check, soils, CN, rainfall, shape, erosion) and one CSV per layer |
| `quicklooks/` | PNG + world file + legend JSON of the relief, accumulation and erosion rasters (v0.18) |
| `report/` | `run_report.html`: summary, schematic plan, crossing schedule, DEM checks, flat-method check, coverage findings, inputs and provenance, warnings, CN lookup |
| `package/` | `design_hydrology.gpkg`, only when *Keep the design hydrology package* is ticked |
| `settings.json` | every parameter of the run |

Steps: DEM checks → fill → D8 (Barnes) → accumulation → streams → candidates (with a road) → optional burn and second routing → erosion → crossings, catchments, flow paths with every optional block → coverage check → flat-method check → tables and report. Each step is the standalone tool, run as a child algorithm, so results are identical to running the tools one by one (the smoke test checks this).

- **Review stop.** *Run = Stop after crossing candidates* writes the candidates and stops. Edit `layers/crossing_candidates.gpkg` (status accepted / rejected, move or add points), then run again with *Re-run from settings* = the run's `settings.json`, *Crossings* = the edited layer and *Run = Full run*.
- **Re-run from settings.** Every parameter comes from the file; a new output folder, Crossings and Run override.
- **Undeclared NoData.** *Treat this DEM value as NoData* writes `rasters/dem_input.tif` with the value declared, and every step uses it.

**Run report from a design hydrology package** writes the same report (and the characteristics CSV) for any package, e.g. one built by hand or relinked.

**Rainfall (F3)**, in *Soil, rainfall and runoff parameters*, the package and the pipeline:

- **Zones:** a polygon layer and its name field. Per catchment `rain_zone` (largest share; ties go to the name that sorts first), `rain_zone_pct`, `rain_zones_json` (every zone's share) and `rain_zone_coverage_pct`. A warning lists catchments whose zone covers less than 80 %: pick their design zone by hand.
- **Mean annual rainfall:** a raster in mm/yr (e.g. a CHIRPS climatology), bilinear to the DEM grid: `map_mm`, `map_coverage_pct`, `map_dataset`. Values that cannot be annual mm (mm/day, tenths of mm, negative) are refused.
- **R estimate (optional):** `rusle_r` per cell from the rainfall with Renard & Freimund (1994) or Lo et al. (1985), then the catchment mean, labelled an ESTIMATE in `rusle_r_method` and the metadata. Neither relation comes from East Africa; an erosivity raster such as GloREDa is better. The erosion tool can use the same estimate when no R raster or value is given.

## v0.18: floodplain width and raster quicklooks

**Floodplain width indicator (A4).** With a road, *Build design hydrology package* (and the pipeline) measures at every crossing of at least 10 km² how wide the valley floor is along the road: the run of the alignment profile around the lowest ground within 50 m of the crossing where the ground is below bed + 0.5, 1 and 2 m (`fp_w_0p5_m`, `fp_w_1p0_m`, `fp_w_2p0_m`, extent `fp_ch_from_m`–`fp_ch_to_m` at 1 m, `fp_z_bed_m`), and the same by height above nearest drainage (`fp_hand_w_*`). A width that runs off the end of the profile or into NoData is a lower bound and says so in `fp_note`. It informs the split of the check flood between the main structure and relief culverts. It is a terrain indicator, not a flood level.

**Raster quicklooks (A6).** Give a quicklooks folder (the pipeline does by default) and the package writes, for the relief (hillshade over elevation), flow accumulation (log stretch) and the erosion class and STI rasters, a downsampled PNG (≤ 4,096 px), its world file (`.pgw`) and a legend JSON, and indexes them in the table `rasters`. Classified rasters keep their class values (nearest neighbour) and the colours of their `.qml` styles; continuous ones state their ramp and stretch. The run report draws its plan over the terrain.

## v0.19: channel sections at crossings

*Build design hydrology package* (and the pipeline) cuts a cross-section of the natural channel 30 m downstream of every crossing, existing and proposed, for the tailwater rating, the bridge waterway and the sediment-continuity check. The section sits on the D8 path and runs perpendicular to the local flow direction (taken from two cells upstream to two cells downstream, which smooths D8's 45° steps). The raw DEM is sampled bilinearly every half cell over ±150 m, offset positive on the right looking downstream.

- `xs_bed_m`: lowest ground within one cell of the section centre (`xs_bed_offset_m`).
- `xs_bankfull_w_m`, `xs_bankfull_d_m`: bank-full width and depth by break of slope. The bank top on each side is where the side slope over the next two cells falls below 1:20 or to less than half the slope behind; the lower bank governs.
- `xs_w_0p5_m`, `xs_w_1p0_m`, `xs_w_2p0_m`: width below bed + 0.5, 1 and 2 m. These hold when there is no clear bank.
- `xs_side_slope_l`, `xs_side_slope_r`: side slopes as H:V, least squares from the bed to the bank top (bed + 1 m without a bank).
- `xs_station_elev_json`: the transect as `[[station, z], …]`, and the layer `xs_transects`.
- `xs_quality`: `low` for a bank-full width under 3 cells or no bank on either side; `medium` for one bank only or a transect cut by NoData or the grid edge; `high` otherwise. `xs_note` says why.

Indicative only; on a 30 m DEM a small channel is below the grid resolution. Use survey where available. On a coarse DEM the break of slope often finds the valley shoulder rather than the channel bank; a bank-full depth of several metres says which. Distance, half width and bank slope are advanced parameters (settings in `xs_params_json`); the section can be switched off. The characteristics table has a "channel section" group, and the run report lists low-quality sections under DEM checks.

## v0.20: side-drain siltation indicator

Side drains silt up where a low-gradient drain is fed by a slope with a high sediment-transport capacity. *Sample erosion along alignment* now measures that per side of the road when you also give the **flow direction** (and, for the flag, the **raw DEM**):

- At each station, the cells sampled on each side (10 … 50 m out) are kept when their D8 path reaches the road strip (5 m either side of the centreline) without entering a channel. Those cells are the slope that feeds the side drain.
- Station fields: `sti_p50_lhs`, `sti_p90_lhs`, `n_lhs` and the same for `rhs` (left / right looking up-chainage), from the overland STI raster of *Erosion indices and RUSLE*; NULL when no cell drains to that side.
- Classes `sti_class_lhs` / `_rhs` (low, moderate, high, very high) come from the 50 / 75 / 90th percentiles of this corridor's own station values. They describe relative transport capacity, not severity.
- `slope_long_pct` is the longitudinal ground slope from the alignment profile, and `siltation_lhs` / `_rhs` = 1 where the class is high or very high and the slope is under 1 %. A screening flag.
- Reach fields: `sti_p90_lhs` / `_rhs` (p90 of the station values), `sti_max_*`, `sti_class_*` and `siltation_len_lhs_m` / `_rhs_m`. The chart gains an LHS / RHS panel.

*Build design hydrology package* writes the same reaches as layer `corridor_sti` when an erosion folder and a road are given (settings and class breaks in `corridor_sti_params_json`). The indicator is not used in the erosion classes, RUSLE or the composite score.

## v0.21: Prepare DEM for hydrology

Most bad runs start before QEHT: a DEM reprojected with nearest neighbour, an export finer than the native grid (repeated rows and columns), or NoData zeros the file does not declare. **Prepare DEM for hydrology** (Terrain and drainage) does the preparation in-process:

1. Merges the tiles of one product into a virtual mosaic.
2. Optionally clips to a polygon layer or an extent, widened by a buffer (default 2,000 m).
3. Reprojects with **bilinear** (default) or cubic resampling. Nearest neighbour is not offered. The output is float32 with NoData −9999 and pixels aligned to the cell size.
4. Audits the input and the output for undeclared NoData, nearest-neighbour repeats and ties, and a vertical storage step that is coarse for the relief (1.0.2). If the *input* already repeats rows or columns, the damage is upstream: get the native product.
5. Writes the DEM source and the preparation record into the GeoTIFF tags. The design hydrology package reads them when its own *DEM source* is blank (metadata `dem_source`, `dem_prep`).

**Target CRS.** By default this is the WGS 84 / UTM zone of the extent centre, anywhere on Earth. Beyond 84° N or 80° S it is UPS North or South, and the Norway (32V) and Svalbard (31X–37X) zone exceptions apply. The log notes an extent that spans several zones. You can also choose any projected CRS, such as a national grid. **Cell size** defaults to the native cell converted to metres (the larger of x and y, to 0.1 m). A JSON log records the inputs, CRS, cell size, resampling, both audits and an estimate of the native grid.

The pipeline can run it as an optional first step (*Prepare the DEM first*, off by default). It takes the DEM or a set of tiles and writes `rasters/dem_prepared.tif`.

## v0.22: time of concentration table

*Build design hydrology package* (and the pipeline) computes the time of concentration of every crossing by five published methods, side by side. **QEHT does not choose one.**

| Field | Method | Inputs |
|---|---|---|
| `tc_kirpich_min` | Kirpich (1940): 0.0195 L^0.77 S^−0.385 | flow-path length, 10–85 slope |
| `tc_kerby_kirpich_min` | Kerby (1959) overland + Kirpich channel | overland and channel lengths and slopes; retardance N |
| `tc_scs_lag_min` | SCS / NRCS lag (NEH 630 ch. 15), Tc = lag / 0.6 | flow-path length, `cn_ii`, Horn catchment slope |
| `tc_tr55_min` | TR-55 segments: sheet (≤ 30 m) + shallow (unpaved) + channel (Manning) | P2, sheet n, overland slope, channel slope, the v0.19 bank-full section, channel n |
| `tc_bransby_williams_min` | Bransby-Williams: 14.6 L / (A^0.1 S^0.2) | length, area, 10–85 slope |

- **Validity flags.** Each method has a `tc_<method>_flag` (`within` / `outside: …`) from its published range: Kirpich A 0.004–0.45 km² and slope 3–10 %; SCS lag A ≤ 8 km² and CN 50–95; Kerby overland ≤ 365 m; TR-55 sheet flow ≤ 30 m; Bransby-Williams "rural catchments". Values are always reported.
- **No invented inputs.** P2 (the 2-year 24-hour rainfall, mm) is your value or raster with no default; without it TR-55 is empty with the note "give P2". Sheet-flow n (TR-55 Table 3-1) and Kerby N are PROXY lookups matched to WorldCover and weighted along the flow path; give your own CSV (`class,value`) to replace them. Channel n defaults to 0.035 (clean natural channel, Chow 1959) and is editable.
- `tc_basis_json` holds the inputs each method used; `tc_params_json` records the ranges with their sources, P2 and the lookups.
- The pipeline writes `tables/time_of_concentration.csv`, the run report has a Tc section, and the characteristics table a "time of concentration" group.

## v0.23: KMZ and XLSX exports

**Export package to KMZ / XLSX** (Workflow) writes a design hydrology package for people without a GIS. The pipeline writes both to `exports/` by default. Both writers are pure Python, so no extra software is needed.

**KMZ (Google Earth).** Coordinates are transformed to WGS 84. The file contains:
- **Crossings**, existing in blue and proposed in orange. Each has a card with location and chainage, the contributing catchment (area, slope, elevations, soil, CN, rain zone), the flow path and channel slopes, the time of concentration by every method with its validity, the channel section and erosion values.
- **Catchments** as translucent polygons with labels.
- **Longest flow paths.**
- **Road** with kilometre posts.
- **Coverage findings**, sag points and flat stretches.
- **Channel sections** and **side-drain siltation** reaches, hidden by default.
- **Relief quicklook** as a terrain overlay, when the package has one.
- A **run record** card, a **legend** and a **title block**. The legend and title block need matplotlib, which ships with QGIS on most installs; without it they are left out.

Icons enlarge and labels highlight on hover.

**XLSX.** Five sheets: *Catchment characteristics*, *Time of concentration*, *Coverage findings*, *Run metadata* and *Field dictionary*. The characteristics sheet runs in design order:
1. ID, status, chainage, easting and northing;
2. area;
3. LFP length and drop;
4. elevations and relief;
5. the four slopes;
6. flow-path segments;
7. channel slopes;
8. Tc by each method;
9. CN, AMC and C;
10. rain zone and MAP;
11. soil texture, HSG and K;
12. floodplain and section widths;
13. flags.

Units are in row 2 and panes are frozen at B3. Every column is always written, so the layout is fixed. The order is one config list (`core/report/xlsx_layout.py`) and can be matched to a house workbook without code changes.

## v0.24: check against mapped drainage

Did the DEM put the river where the map does? Give *Build design hydrology package* (or the pipeline) a line layer of **mapped waterways**: OSM waterways, HydroRIVERS or a national river layer, with an optional name field. QEHT compares it with the DEM streams at a **comparison threshold** matched to the map's scale (default 1 km²; about 10 km² for HydroRIVERS) within a **tolerance** (default 60 m).

- **Network agreement:** precision is the share of DEM stream length on the map; recall is the share of mapped length found by the DEM; F1 combines them. Overall scores go in `mapped_drainage_json`; per-catchment scores in `map_precision`, `map_recall` and `map_f1`.
- **Per crossing:** `map_river_dist_m` (distance to the nearest mapped waterway), `map_river_name` and `map_agrees`. `map_agrees` is 1 within the tolerance and 0 within 1 km. It is empty beyond 1 km, and for a crossing smaller than the comparison threshold, which the map is not expected to show; `map_note` says why.
- **Road:** a mapped river crossing the road with no crossing within 50 m becomes a coverage finding `mapped_river_uncovered`. The designer decides; no crossing is proposed.
- **Divergence:** DEM stream runs that leave the mapped course for at least 10 cells form the layer `drainage_divergence`, with length and the area flowing down them. A large area here is how a catchment that switches between crossings shows up. The mapped lines used are stored as `mapped_rivers_used`.

The run report has a section for it, and the KMZ shows the mapped lines, the divergence reaches and an "on / off the mapped waterway" badge on each crossing.

## v0.25: corridor auto-clip for large DEMs

QEHT holds the whole grid in memory, so a national FABDEM or ALOS mosaic will not fit on a work laptop, and clipping by hand can cut catchments. **Clip DEM to the road's contributing area** (Road drainage), or the pipeline option *Clip the DEM to the road's contributing area first*, finds the area that drains to the road on a coarse copy of the DEM and reads only that window at full resolution:

1. The coarse copy takes the **minimum** of each block, so valleys are kept. The block size is chosen so the copy has at most 4 Mcells.
2. The copy is filled and routed with D8. Every coarse cell that drains to the road buffer (200 m) is kept.
3. That area is widened by a margin (1 km plus 2 coarse cells).
4. The bounding box (or the mask) is read from the full-resolution DEM into `rasters/dem_clip.tif`.

The tool reports the memory estimate before and after. The clipped DEM is tagged, and the design hydrology package then gives every catchment `clip_edge`: 1 when it touches the edge of the clip, with a warning to enlarge the margin. The settings are recorded in `autoclip_json`.

## v0.26: land-cover scenarios and a Graphical Modeler example

**Land-cover scenarios.** Give a second land-cover raster with the same classes (a planned development, a future land-use map) as *Land-cover scenario*, with a name, in *Soil, rainfall and runoff parameters*, the package or the pipeline. It runs through the same lookups and the same hydrologic soil groups as the baseline, so the change comes from land cover only:

- `cn_ii_scn`, `cn_export_scn` and `d_cn`;
- `rational_c_scn` and `d_rational_c`, with a user C lookup;
- `lc_pct_<group>_scn`;
- with an erosion folder, `ero_c_mean_scn` (WorldCover → C lookup), `ero_a_mean_tha_scn` and `d_ero_a_mean_tha`. Soil loss is scaled per cell by C_scn / C, which holds because A = R K LS C P.

`scenario_name` is written on each catchment and the settings in `scenario_json`. The run report has a scenario table.

**Graphical Modeler example.** `examples/qeht_corridor.model3` chains Fill → D8 → accumulation → streams → crossing candidates → Build design hydrology package, with DEM, road and stream threshold as inputs. Open it in the Graphical Modeler (*Model → Open Model*) as a starting point for your own chains. It is built by `tools/dev/build_model.py`, so it stays in step with the parameter names.

## v0.27: DEM uncertainty at crossings

A single catchment area from one DEM hides how much the DEM's error can move it. **DEM uncertainty at crossings** (Road drainage), or the package and pipeline option *DEM uncertainty at crossings*, runs a Monte Carlo:

1. A spatially correlated Gaussian error is added to the raw DEM. Its standard deviation is σ and its correlation is exp(−r²/L²), with correlation length L = 90 m by default.
2. The DEM is filled, routed and accumulated again, and each crossing's pour point is snapped to the stream.
3. Area, longest flow path, 10–85 slope and Kirpich Tc are measured.
4. This repeats for N = 50 realisations (seed 2026, recorded).

Per crossing the run gives P10, P50, P90 and the coefficient of variation of each value (`unc_*`), plus two shares: `unc_lost_pct`, where the outlet lost its stream, and `unc_switch_pct`, where the area moved by more than 25 %, the sign of a catchment that switches between crossings. A crossing with no stream within the snap radius on the deterministic DEM (a proposed sag crossing below the stream threshold, for example) is not assessed: its percentiles stay empty, because a realisation that finds a stream has snapped to another channel. Optionally (*correlation-length sensitivity*, off by default), the run is repeated at 0.5× and 2× the correlation length for the three largest crossings.

**Vertical error, with no default:**
- **AW3D30:** 4.4 m, the 4.40 m RMSE of the JAXA validation (Tadono et al. 2016, 5,121 check points).
- **FABDEM:** 2.5 m, an ESTIMATE from Hawker et al. (2022), whose mean absolute error runs from 1.1 m (built-up) to 2.9 m (forest).
- **Custom:** your own value.

Realisations run several at a time, one per CPU core less one (at most 8, fewer when memory is short), with identical results; set *DEM uncertainty: realisations at the same time* to override. The number of realisations (*DEM uncertainty: realisations*, default 50) and the seed are advanced settings. Run time scales with N, and switching on the correlation-length sensitivity triples it. The time per realisation is reported before the loop. Clip a large DEM to the road's contributing area first. Settings and sources are in `uncertainty_json`; the run report and the KMZ cards show the ranges.

## 1.2: review register, crossing sheets, sensitivity and fill depressions

A run reports its findings in several places: DEM warnings in the log, flags in the characteristics table, truncated catchments in the package issues. The review tools collect them so a reviewer can work through one list.

**Review register.** Every finding gets an ID (R-001 ...), a severity, a category, the crossing and chainage, the evidence and a suggested check. Empty `status` and `response` columns are left for the review itself. Severities:

- **high:** the result at that crossing may be wrong. Examples are a truncated catchment, a catchment on the clip edge, a channel that moves under the other flat method, and a deep fill against the road far from any crossing.
- **medium:** the result depends on a modelling choice or on DEM error. Examples are a flat-method area change, DEM-uncertainty switching, an outlet off mapped drainage, the DEM warnings, and a deep fill near the road.
- **low:** worth noting. Examples are a far snap, Tc outside the calibration range of most methods, a flow path that rises, and missing USLE K.
- **info:** run notes, such as proposed crossings.

**Crossing review sheets.** One printable page per crossing, in chainage order. Each page has a plan (catchment, flow path, road, flagged fills), the characteristics, the checks, the crossing's register findings and a sign-off box.

**Fill depressions.** Filling raises closed depressions to their spill level. A deep fill against an embankment usually means the DEM treats the road as a dam, so a culvert may be missing from the DEM, or missing on the ground. *Review fill depressions* lists every depression as a polygon with its depth, area, volume and deepest point. Given a road, it adds the distance from the centreline, the chainage, whether the depression touches the road and the nearest crossing. Fills at least 1 m deep within the road half-width (15 m) or within 100 m of it are flagged. These defaults are review settings, not design criteria; on whole-metre DEMs raise them.

**Crossing sensitivity.** How much does each crossing's area and longest flow path move when one setting changes? The table re-measures every crossing with:

- the other flat method;
- half and twice the snap radius;
- half and twice the stream threshold;
- the DEM-error P10 and P90, when DEM uncertainty was run.

Proposed crossings are left out, because the coverage check delineates them against the embankment rather than from the routing. The base row is the run's own outlet, so it equals the package. The snap and threshold variants snap the crossing's input point again (or, for a crossing the run kept at a stored cell, such as a reviewed candidate, start from its outlet); the flat-method variant snaps the run's outlet onto the other method's streams. Each row gives the change from the base, whether the outlet moved more than one cell and whether the stream was lost. A summary names each crossing's largest change and the factor behind it. A snap or threshold variant that moves the area by more than 25 % becomes a register finding; the flat method and DEM error already have their own.

The pipeline writes all four: `tables/review_register.csv` (also a sheet in the XLSX), `report/crossing_sheets.html`, `tables/crossing_sensitivity.csv` (also a sheet in the XLSX; switch it off to save one more routing) and `layers/fill_depressions.gpkg`. The run report lists the high and medium findings. With burning on, the depressions are measured on the burned DEM, so the fills left against the road are the ones no crossing explains. For any package, *Review register and crossing sheets* builds the register and sheets. Add the DEM the fill ran on and the filled DEM to include the flat-method check and the depressions.

## 1.3: help button, bundled user guide, faster packages

- **Help everywhere.** The user guide now ships with the plugin. Each tool's **Help** button opens it at that tool's section, offline. A *Raster › QEHT Engineering Hydrology* menu and two Raster-toolbar buttons (the pipeline, with the main tools on its arrow, and the guide) were added; *User guide (open)* is in the toolbox's Help group.
- **Guide updated to 1.3:** review register and crossing sheets, the sensitivity table, the fill-depression review, the vertical-precision audit, moved crossings and flat shares, truncated catchments, and a comparison with the QGIS 4.4 native hydrology tools.
- **Faster on many crossings.** Catchments and longest flow paths reuse one drainage graph per grid, and the flow path is traced on the catchment's own cells: on a 4-million-cell DEM with 60 outlets, 24 s became 2.2 s, with identical results. The pipeline routes each flat method once instead of up to three times.
- **Structure on site.** `status = existing` only says a crossing was an input of the run. New crossing fields `structure_on_site` (yes / no / unknown, never inferred) and `structure_ref` record whether a culvert or bridge is on the ground, from `on_site` / `site_ref` columns in the candidates or pour-point layer (or fields you choose). Reports, sheets, KMZ and the workbook now say *input* and *proposed by QEHT*, and the register notes input crossings without a record.
- **Compared with QGIS 4.4's native hydrology tools** (BENCHMARK.md).
- **Fix:** sensitivity-table variants of a crossing kept at a stored cell (a reviewed candidate) start from its outlet, so they no longer report a change no setting caused.

## Data sources by region

QEHT does not ship data; it reads what you have. Global sources that work
anywhere (national data is better where it exists):

| Input | Global source | Tool input |
|---|---|---|
| DEM | FABDEM, Copernicus GLO-30, ALOS AW3D30 (30 m) | Raw DEM |
| Soil texture | SoilGrids 2.0 (ISRIC, 250 m, six depths) | SoilGrids folder or texture rasters |
| Soil units | HWSD v2.0 (FAO/IIASA, ~1 km) | Soil unit raster + CSV |
| Hydrologic soil group | HYSOGs250m (ORNL DAAC) | HSG raster |
| Land cover | ESA WorldCover 2021 (10 m) | Land cover / WorldCover |
| Rainfall erosivity R | GloREDa (ESDAC) | R raster |
| Soil erodibility K | ESDAC global K, or computed from texture | K raster |

Kenya-specific defaults stay as they were: SOTWIS for soils, the A14 study's
WorldCover C lookup. The default RUSLE class breaks (5 / 12 / 25 / 50 t/ha/yr)
come from East African practice — check them against local guidance or give
your own.

## Flats and performance (v0.12)

**Vectorised core.** Fill, D8 flow direction, both flat resolvers,
accumulation, Strahler order, catchment delineation, longest flow path and
pour-point snapping were per-cell Python loops; they are now whole-array NumPy
operations. The v0.8.3 implementations are kept in `core/flow/_reference.py`
and the tests require identical output (bit for bit; fractional-weight
accumulation to 1e-12). Measured on 30 m clips of about one million cells, the
full chain (fill, flow direction, accumulation, Strahler, catchment, longest
flow path) went from 10.5 s to 2.9 s on steep terrain and from 25.9 s to 4.8 s
on a flat coastal clip; D8 peak memory fell from ~176 to ~59 bytes per cell.

**Barnes resolver fixed.** Up to 0.11 the Barnes option could route two flat
cells into each other; fixed in 0.12.

### 0.13: Barnes is the default flat method (WP-G benchmark)

80 random 15 km areas across Kenya (20 each flat, rolling, hilly,
mountainous), each on ALOS AW3D30 and FABDEM, were routed with QEHT and with
TauDEM, RichDEM, MAS and DDM HydroLogic. Barnes agreed best with the
independent TauDEM (stream F1 0.969 vs 0.948 for toward-lower; 0.870 vs 0.733
on whole-metre flats), and QEHT's Barnes now matches Barnes' own
implementation (RichDEM) cell for cell. The hybrid reproduced Barnes and was
removed; toward-lower stays as an option. The benchmark also fixed flats that
touch the clip edge or NoData, which now drain to it. Details: `BENCHMARK.md`.

## Interoperability

Flow direction is written and read in the standard D8 encoding
(E=1, SE=2, S=4, SW=8, W=16, NW=32, N=64, NE=128; 0 = sink or edge outlet).

This works in both directions. You can feed a flow direction grid produced by
another GIS/hydrology toolset straight into QEHT's accumulation tool — which
is the cleanest way to validate this toolkit against a trusted production
result.

## Known divergences from commercial reference toolsets

Stated explicitly because a drainage report needs them stated:

1. **Flat resolution.** The default (since 0.13) is Barnes 2014, both
   gradients, identical to Barnes' RichDEM implementation; routing toward
   lower terrain only is an option (see `BENCHMARK.md`). On wide flats the
   two give different networks, and commercial reference toolsets may differ
   from both. Filling with a small minimum slope (1e-4)
   largely removes flats before routing.
2. **Tie-breaking.** Where neighbours give identical drop/distance, the fixed
   priority S, W, N, E, SE, SW, NW, NE applies - recovered empirically from a
   reference platform (off-flat agreement 84 % → 91 %). Deterministic.
3. **No tiling.** DEMs are processed whole in memory. Every tool reports an
   estimated peak memory before it runs (measured per-step figures) and warns
   when it approaches the free RAM; clip to your catchment plus a buffer when
   it does — normal practice anyway.

## Validation

**Level 1 — synthetic analytic DEMs.** 28 pure-Python suites, 764 checks at 1.2.0: analytic planes and valleys, the v0.8.3 reference implementations, Barnes against a port of RichDEM, the A14 erosion study's tables and the package against its golden fixture. `tests/qgis_smoke.py` (86 checks) runs every tool inside QGIS 3.34, 3.44 and 4.2, and `tests/qgis_e2e.py` (25 checks) runs the pipeline on a synthetic road site.

**Level 3 — reference hydrology toolset production output, Site A.** 718 x 775
cells @ 30.92 m, EPSG:21037, 16 road-crossing pour points with reference
catchments and longest flow paths.

| Quantity | Result |
|---|---|
| Catchment area, 16 outlets | median ratio **1.009**, 15/16 within ±30% |
| Spatial agreement (IoU) | median **0.84** |
| Longest flow path length | median ratio **0.999**, 15/16 within ±20% |
| Best individual match | 3505.7 m (reference) vs 3503.9 m (QEHT) — 0.05% |
| Flow-direction cycles | 0 |

Two defects were found by this validation and fixed:

1. **Pour-point snapping.** Snapping to maximum accumulation within the radius
   pulled 5 of 16 road crossings off their small tributary onto the adjacent
   trunk stream — one catchment inflated 40x. Fixed by snapping to the NEAREST
   cell of the extracted stream network instead. Set the snap threshold low
   enough to include the tributary the crossing sits on; a threshold of 500
   cells re-broke the case that 200 fixed.
2. **Undeclared NoData.** The Site A DEM had 11.8% of cells at 0.0 with no
   NoData set in the header, while real terrain starts at 1574 m. `audit_nodata()`
   now detects this and warns; the Fill algorithm takes a NoData override.
3. **Nearest-neighbour resampling (0.13.1, Site C road project).** A
   FABDEM clip reprojected with nearest neighbour repeated ~1–2 % of its rows
   and columns; 14 % of cells were exactly tied with a neighbour. One tied cell
   on a river sent ~176 km² to one culvert or the next depending on the flat
   method. Fill and D8 flow direction now warn when rows or columns repeat
   (`audit_resampling()`), and Catchment characteristics reports every
   outlet's area under both flat methods and flags the ones that differ
   (`flat_sensitive`). On a bilinear resample of the same DEM both methods
   agreed at every crossing.

The one remaining outlier (0.65 area ratio) is a genuine hydrological
difference, not a snapping artefact, and is worth inspecting on its own.

### Two validation datasets, two regimes

QEHT has been checked cell-by-cell against a reference hydrology toolset on
two real DEMs, and they bound the expected accuracy:

| Dataset | Terrain | Flat cells | Direction agreement |
|---|---|---|---|
| Site A | steep, Rift floor | ~5% | **98.3%** (aligned grid) |
| Site B | flat, coastal | **34%** | **87.9%** (same-grid, G&M flats, v0.5 tie-break) |

The difference is flats, not resolution - both are ~30 m. Where a third of the
surface fills to a flat, the flat-resolution algorithm rather than steepest
descent decides most directions, and that is where QEHT and the reference
toolset diverge most. On the flat-heavy Site B DEM:

  * Garbrecht & Martz flats: **85.5%** overall, 81.6% on flats, 87.6% off flats
  * Toward-lower-only flats: 81.7% overall, 76.2% on flats

The flat method was chosen in an investigation from v0.5 to v0.8, before the WP-G benchmark; it is kept in [HISTORY.md](HISTORY.md) for the record.

### Cell-by-cell against a reference flow direction grid

The Site A DEM sits inside a larger reference-toolset run on the same grid
(EPSG:21037, 30.9187 m, aligned to the cell). Comparing the 490,148
overlapping cells:

**98.29% identical flow direction.**

Disagreement is not uniform. It concentrates almost entirely in filled
depressions:

| Location | Disagreement rate |
|---|---|
| Inside filled depressions (2.2% of DEM) | **24.03%** |
| Everywhere else | 1.20% |

That 20x concentration is the source of the near-parallel streaks visible when
streams are drawn across flat filled areas: with a single toward-lower gradient,
every cell in a flat inherits nearly the same direction and the flat drains as a
sheet of parallel lines rather than a converging network.

### Flat resolution is a choice, not a default

Measured on Site A against the reference toolset's grid and the 16 reference
catchments:

| Method | Dir. agreement | Catchment area median | Within ±30% |
|---|---|---|---|
| Garbrecht & Martz (two-gradient) | 98.29% | 0.989 | 14/16 |
| Toward lower terrain only | — | 1.009 | 15/16 |
| No flat resolution | 99.26% | 0.005 | 0/16 |

No flat resolution is not an option: 24,938 unrouted cells sever the drainage
network and catchment delineation collapses entirely, even though the cells that
DO get a direction agree slightly better.

Between the two real methods the evidence is mixed — G&M is the theoretically
correct method and should reduce the streak artefact, while the one-sided method
scored marginally better on catchment area on this particular DEM. It is exposed
as a parameter on the Flow Direction algorithm. **Run both on your own DEM and
compare before committing to one for a deliverable.**

**Level 4 — cross-check against an independent reference implementation.** The
reference tool uses bit-identical neighbour ordering, standard D8 codes and
tie-breaking, so flow direction should match cell-for-cell on sloping terrain.
Note the reference tool initialises accumulation to the cell's own weight, so
`reference == QEHT + 1`. Harness supplied separately.

## Licence

GNU General Public License v2 or later.
