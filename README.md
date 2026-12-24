# QEHT — terrain and road-drainage hydrology for QGIS

![QEHT on the synthetic demonstration site of the user guide: a road with its existing and proposed crossings over the drainage network and relief](help/figures/cover_map.jpg)

[![QGIS plugin](https://img.shields.io/badge/QGIS%20plugin-QEHT-589632?logo=qgis)](https://plugins.qgis.org/plugins/qeht/)
[![tests](https://github.com/EdmondAkello/qeht/actions/workflows/tests.yml/badge.svg)](https://github.com/EdmondAkello/qeht/actions/workflows/tests.yml)
![QGIS 3.22 – 4.x](https://img.shields.io/badge/QGIS-3.22%20%E2%80%93%204.x-589632)
[![Release](https://img.shields.io/github/v/release/EdmondAkello/qeht)](https://github.com/EdmondAkello/qeht/releases)
![License GPL-2.0-or-later](https://img.shields.io/badge/license-GPL--2.0--or--later-blue)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23393476.svg)](https://doi.org/10.5281/zenodo.23393476)

QEHT (QGIS Engineering Hydrology Toolkit) takes a DEM and a road to a design hydrology package for
every road crossing, in one run, entirely inside QGIS: the drainage network, the crossings along the
road, each crossing's catchment and longest flow path, the slopes, soils, curve numbers, rainfall,
time of concentration and erosion a design flood needs, the checks a reviewer needs, and a report.
It runs in-process with NumPy and the GDAL bindings that QGIS ships: no SAGA, GRASS, subprocesses
or pip installs, so it works on managed workstations where those are blocked.

**Install:** in QGIS, *Plugins › Manage and Install Plugins*, search **QEHT**
([plugin page](https://plugins.qgis.org/plugins/qeht/)).

| Crossings, catchments and flow paths along a road | One crossing's catchment and longest flow path |
|---|---|
| ![Crossings with their catchments and longest flow paths along 22 km of road](docs/images/road_catchments.jpg) | ![One catchment with its longest flow path, the 10 % and 85 % points and the channel head](docs/images/catchment_flow_path.jpg) |
| **Run report (prints to PDF)** | **Review register** |
| ![Run report summary: crossings, areas, warnings](help/figures/rep_summary.jpg) | ![Review register: every finding with its severity, crossing, chainage and evidence](help/figures/rep_register.jpg) |

All images are from the synthetic demonstration site of the user guide.

## What it does

- **The full terrain chain.** Depression filling, D8 flow direction with two flat-resolution
  methods (Barnes et al. 2014 by default, toward-lower as an option), flow accumulation, streams and
  Strahler order, catchments from pour points, longest flow paths and catchment characteristics.
- **Finds the crossings.** Road–stream crossing candidates with chainage, angle and area; parallel
  reaches where a side drain must carry the water; culverts burned through embankments on DSMs and
  survey DEMs.
- **Checks the drainage coverage.** Streams that cross the road with no crossing, sags that pond
  against the embankment and flat stretches become proposed crossings or findings.
- **Characterises every catchment.** Area, elevations and relief, four slopes kept apart (Horn,
  relief ratio, flow path, 10–85), flow-path segments, channel slopes and a channel section at each
  crossing, basin shape, soils from SOTWIS, SoilGrids, HWSD or any soil map, USLE K, hydrologic soil
  groups, curve number, rainfall zone and mean annual rainfall.
- **Time of concentration by five published methods** side by side (Kirpich, Kerby–Kirpich, SCS
  lag, TR-55 segments, Bransby-Williams), each with its validity range. QEHT does not choose one.
- **Erosion screening.** SPI, TWI, LS, RUSLE soil loss and severity classes, erosion along the road
  and a side-drain siltation indicator. Missing factors are never invented.
- **Shows how far to trust a result.** DEM checks (undeclared NoData, nearest-neighbour resampling,
  coarse vertical storage), every crossing's area under the other flat method, a crossing sensitivity
  table, Monte Carlo DEM uncertainty, truncated and clip-edge catchments, a check against mapped
  rivers, and a review of every filled depression.
- **Puts it in one place for review.** A review register (every finding with a severity and a
  suggested check), one review sheet per crossing with a sign-off box, and a run report.
- **Writes one self-describing package.** A GeoPackage of crossings, catchments and flow paths
  linked by `outlet_uid`, with run metadata and a field dictionary; a characteristics table, an
  Excel workbook and a KMZ for Google Earth.
- **Handles large DEMs.** Prepare DEM merges tiles and reprojects bilinearly; the corridor
  auto-clip reads only the area that drains to the road; each tool estimates its memory first.

## Install

*Plugins › Manage and Install Plugins*, search **QEHT**
([plugins.qgis.org](https://plugins.qgis.org/plugins/qeht/)), or *Install from ZIP* with a
[release](https://github.com/EdmondAkello/qeht/releases) zip. QGIS 3.22 to 4.x; nothing else to
install.

## Where to find it

| Place | What is there |
|---|---|
| **Plugins › QEHT Engineering Hydrology** | Run hydrology pipeline, Prepare DEM, Road crossing candidates, Build design hydrology package, Review register and crossing sheets, Crossing sensitivity table, Change report, DEM uncertainty at crossings, Run report, Export package to KMZ / XLSX, **User Guide** |
| **Plugins toolbar** | The **QEHT** button: a click opens the drop-down of the main tools and the User Guide |
| **Processing Toolbox › QEHT** | All 28 tools (batch mode, Graphical Modeler, `processing.run()`), and *Help › User guide (open)* |
| **Help** button in each dialog | That tool's section of the user guide (installed with the plugin, works offline) |

## Quick start

1. Get a DEM of the area (FABDEM, Copernicus GLO-30, ALOS AW3D30, a LiDAR DTM) and a road
   centreline. Run **Prepare DEM for hydrology** to merge tiles and reproject to the local UTM zone
   with bilinear resampling.
2. Click the **QEHT** button and choose *Run Hydrology Pipeline*. Set the DEM, the road and an output folder;
   add soils, land cover and rainfall if you have them.
3. Review the crossing candidates: run with *Stop after crossing candidates*, edit
   `layers/crossing_candidates.gpkg` (accept, reject, move, add, and record `on_site` where a
   structure exists), then run again from the run's `settings.json`.
4. Open `report/run_report.html` and the review register (`tables/review_register.csv` and
   `report/crossing_sheets.html`) and work through the high findings first.

## Tools

| Tool | Use |
|---|---|
| **Run hydrology pipeline (one click)** | DEM + road → the whole chain, package, tables, report, review register, exports |
| **Prepare DEM for hydrology** | Merge tiles, clip with a buffer, reproject bilinear to UTM, audit the DEM |
| **Clip DEM to the road's contributing area** | Read only the window that drains to the road from a national DEM |
| Fill depressions · D8 flow direction · Flow accumulation | The routing core |
| Stream network and Strahler order · Stream network to polylines | Streams at an area threshold |
| Delineate catchments from pour points · Longest flow path | Catchments and flow paths for any points |
| Catchment and flow path characteristics | Morphometry, the four slopes, flat-method check |
| **Road crossing candidates** | Road × drainage crossings with chainage, clustering and parallel reaches |
| Burn crossings through embankments | Breach the road embankment at each crossing |
| Alignment ground profile · Drainage coverage check along a road | Profile every 10 m; missing crossings, sags, flat stretches |
| **Build design hydrology package** | Crossings, catchments, flow paths and every optional block in one GeoPackage |
| Renumber and relink exchange package | Re-issue IDs and recompute after editing crossings |
| Soil, rainfall and runoff parameters for catchments | Soils, USLE K, HSG, curve number, Rational C, rainfall, land-cover scenarios |
| Erosion indices and RUSLE soil loss · Sample erosion along alignment | SPI, TWI, LS, RUSLE and classes; erosion and siltation along the road |
| **DEM uncertainty at crossings** | Monte Carlo P10–P90 of area, flow path, slope and Tc |
| **Review register and crossing sheets** | Every finding in one table, one review page per crossing |
| **Crossing sensitivity table** | Area and flow path under the other flat method, snap radius and threshold |
| **Change report (compare two runs)** | Crossings added, removed, moved or changed between two packages, and which settings differ |
| Review fill depressions | Every filled depression with depth, area, volume and distance to the road |
| Run report · Export package to KMZ / XLSX | Report, Google Earth file and workbook from any package |

Algorithm ids are kept when tools are renamed, so saved models and scripts keep working.

## Outputs

A pipeline run writes one folder: `layers/` (crossings, catchments, flow paths, streams, candidates,
coverage findings, fill depressions, alignment profile), `rasters/` (filled DEM, flow direction,
accumulation, streams, Strahler order, erosion), `tables/` (characteristics, time of concentration,
review register, crossing sensitivity, one CSV per layer), `quicklooks/`, `report/`
(`run_report.html`, `crossing_sheets.html`), `exports/` (KMZ and XLSX) and `settings.json` (every
parameter, for a re-run). The design hydrology package (schema `qeht-heas-1`) adds
`qeht_run_metadata` (version, DEM checksum, CRS, every setting) and `qeht_field_dictionary` (meaning,
unit, method and downstream use of every field). Schema changes are additive only.

## Validation (summary)

- **Analytic surfaces.** 28 pure-Python suites (768 checks) on synthetic DEMs with known answers,
  the v0.8.3 reference implementations, Barnes against a port of RichDEM, the A14 erosion study's
  tables and the package against its golden fixture. The QGIS smoke test (92 checks) runs every
  tool and the end-to-end test (25 checks) the pipeline, on QGIS 3.44.16, 4.2.3 and 4.4.0.
- **Against a reference toolset.** At 16 road crossings on a real 30 m DEM, catchment areas match a
  commercial hydrology toolset's production output at a median ratio of 1.009 (15 of 16 within
  ±30 %) and longest flow paths at 0.999; flow directions agree on 98.3 % of cells.
- **Flat methods.** 80 stratified tiles across Kenya on ALOS AW3D30 and FABDEM, against TauDEM,
  RichDEM and two QGIS plugins; Barnes agrees best with TauDEM and matches RichDEM cell for cell.
- **QGIS 4.4 native tools.** The same 80 tiles compared with QGIS's native fill and flow direction:
  close agreement on sloping ground, differences on flats, most on whole-metre DEMs.

Details: [BENCHMARK.md](BENCHMARK.md), [DOCUMENTATION.md](DOCUMENTATION.md) (§6) and
[docs/FEATURES.md](docs/FEATURES.md).

## Limits

- **D8 only**, single flow direction; no multiple-flow routing.
- **Flats are a choice.** On flat ground and on DEMs stored in whole metres or resampled with
  nearest neighbour, the flat method can decide where a crossing's catchment ends. QEHT reports the
  other method's area at every crossing and flags the ones that differ: check them.
- **Accuracy is bounded by the DEM.** A 30 m DEM does not see small channels or culverts; channel
  sections and floodplain widths are indicators, not survey. Use survey where it exists.
- **Screening, not design by itself.** Soil, land-cover and erosion factors are proxies where a
  dataset stands in for a measurement, and are labelled so; Tc is given by five methods and the
  designer chooses.
- **No tiling.** Each DEM is processed whole in memory; clip to the road's contributing area.

## Documentation

- **User guide and technical manual**: *Plugins › QEHT Engineering Hydrology › User Guide* in QGIS
  ([HTML](help/user-guide.html), [PDF](docs/user-guide/QEHT_1.3.0_User_Guide.pdf)).
- **Method and equations**: [DOCUMENTATION.md](DOCUMENTATION.md).
- **Feature reference** (fields, settings and behaviour, tool by tool): [docs/FEATURES.md](docs/FEATURES.md).
- **Benchmarks**: [BENCHMARK.md](BENCHMARK.md). **History of the flat-method investigation**: [HISTORY.md](HISTORY.md).
- **Changes**: [CHANGELOG.md](CHANGELOG.md).

## Development

    qeht/
      core/                  NumPy + GDAL only, no QGIS imports (testable without QGIS)
        conditioning/        fill, burn          flow/        direction, flats, accumulation, sensitivity
        watershed/           streams, snapping, catchments, longest flow path, morphometry, channel
        network/             alignment, crossing candidates, profile, coverage check
        soils/, runoff/, erosion/   soils, rainfall, curve number, erosion
        interop/             the design hydrology package and its field dictionary
        review/, report/     register, sheets, sensitivity, run report, KMZ, XLSX
      processing_provider/   the only place QGIS and core meet
      plugin.py              Plugins menu, the QEHT toolbar button, user guide
      help/                  the user guide shipped with the plugin
      tests/                 pure suites + qgis_smoke.py, qgis_e2e.py      tools/dev/   test runners

`PY=python3 bash tools/dev/ci_pure.sh` runs the 28 pure suites; `bash tools/dev/run_tests.sh` adds
the QGIS smoke and end-to-end tests (needs QGIS). GitHub Actions runs the pure suites, both QGIS
tests on QGIS 3.44, 4.2 and 4.4, Bandit and a check of `CITATION.cff` on every pull request.

## Citation

Akello, E. (2026). *QEHT: QGIS Engineering Hydrology Toolkit* (version 1.3.0) [Software]. Zenodo.
https://doi.org/10.5281/zenodo.23393476

The concept DOI above always resolves to the latest release. `CITATION.cff` gives the same in
BibTeX / APA through GitHub's *Cite this repository*.

Copyright (C) 2026 Edmond Akello. Licensed under the GNU General Public License, version 2 or (at
your option) any later version; see [LICENSE](LICENSE). Author: Edmond Akello
([ORCID 0009-0009-5901-4574](https://orcid.org/0009-0009-5901-4574)).
