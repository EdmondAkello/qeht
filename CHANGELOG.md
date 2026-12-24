# Changelog

All notable changes to QEHT are recorded here. Versions follow the
development history of the numerical core and Processing tools.

## [Unreleased]
### Added
- **Crossing sensitivity: would the size change?** A variant whose area is at least 1.6 times the run's, or at most 1/1.6 of it, is marked `size_change` in the sensitivity table. It is a screening on area alone. The summary names the variants, the review register lists the crossing as medium, and the crossing sheet shows it.
- **Crossing sensitivity: where did the channel go?** When a variant moves the outlet or loses the stream, the table gives the stream within 150 m whose area is closest to the run's, with its distance and area (`channel_dist_m`, `channel_area_km2`). The register's moved-channel findings and the crossing sheets show it. Up to 1.3 there was only a flag.
- **Flats after filling.** The vertical-precision audit says nothing about continuous elevations. When 10 % or more of the cells have no lower neighbour after filling, Fill depressions and the pipeline now add a DEM check. The precision audit also reports the ratio with the median drop beside the mean-based one, and Prepare DEM logs both.
### Changed
- **Review register severities.** A fill against the road counts as high only when it is deeper than one storage step of the DEM; on a whole-metre DEM a single 1 m fill is now medium. A crossing that QEHT proposed at a sag, where no channel is expected, gets a note instead of a high "channel runs elsewhere" finding, and the pipeline's warning leaves it out.
- Crossing sheets say that the Barnes and toward-lower areas are the largest within one cell of the outlet, so they can differ slightly from the catchment area. A lost outlet reads *lost* in the sensitivity table.
### Fixed
- **Road stored as pieces out of order.** Every tool that reads a road chained its parts in layer order, without a warning. When the layer stored the pieces in another order, or some of them digitised backwards, chainages were wrong and the ground profile jumped between pieces, which also gave false sag points. Parts whose ends meet within 1 m are now joined end to end, in the direction most of the length was drawn in, and a warning says so. Parts that do not touch, two carriageways that meet at both ends, and places where three or more parts meet keep the layer order. Gaps and junctions are now reported (`order_parts` in `core/network/alignment.py`). A layer that is already in order gives the same result as before.
- **Coverage check: crossings proposed twice.** A crossing covered a stream only when its chainage was within the search distance (50 m) of the place where the stream crosses the centreline. A crossing whose outlet had snapped farther along the road could therefore get a proposed crossing on its own outlet cell. A stream is now also covered when an existing outlet is on the same cell, or within the search distance along the flow path with no other stream joining in between (`cover_by_outlets`). The log names each stream covered this way.
- **Coverage check: two stream points on one cell.** When two uncovered stream points snapped to the same cell, none of the missing stream crossings in the run was proposed. They now give one proposed crossing, and both findings name it.
- Messages about proposed crossings showed an internal ID (`__tmp00001`). They now show the crossing's ID.
- `CITATION.cff`: the schema version had been changed to 1.3.0 with the plugin version, which made the file invalid. It is 1.2.0 again.
- `tools/dev/run_tests.sh` left out three of the 28 pure suites (`review`, `dem_inputs`, `dem_precision`) and did not scan `tools/` with Bandit. It now runs every `tests/test_*.py` and scans what CI scans.
### Tests
- Continuous integration runs the QGIS smoke test, the end-to-end test and the pure suites inside QGIS 3.44.16, 4.2.3 and 4.4.0, and validates `CITATION.cff`.
### Documentation
- `LICENSE` holds the full text of the GNU General Public License version 2, so that GitHub and other services recognise it. The licence is unchanged: version 2 or any later version, as each release has stated.
- Support notes in `.github/SUPPORT.md`; test counts brought up to date in CONTRIBUTING, DOCUMENTATION and `docs/FEATURES.md`.
### New tool
- **Change report (compare two runs)** (`qeht:changereport`): compares two design hydrology packages, for example from two DEMs or two alignments. Crossings are matched by location along the road, one to one, never by ID, and reported as added, removed, moved, changed or unchanged with the old and new area, flow path, slope, Tc and curve number. Ambiguous matches are marked and name the other candidates. The report also lists every setting that differs, whether the DEM file is the same and how far apart the two roads are. HTML report, CSV and point layer. Packages in different CRS are refused.
### Fixed in the review register
- "Outlet snapped far from the input point" was never reported: the cell size is recorded as "30 x 30" and was read as missing. The rule (more than 2.5 cells) now works, so a register can show new low-severity findings.

## [1.3.0] — 2026-12-09
### Added
- **Help button and bundled user guide.** The user guide and technical manual ship with the plugin (`help/user-guide.html`, figures as JPEG). Every tool's **Help** button opens it offline at that tool's section (`processing_provider/guide.py`; `helpUrl()` in the shared base). New *User guide (open)* tool (group Help), a *Plugins › QEHT Engineering Hydrology* menu with the main tools and the guide, and a QEHT button on the Plugins toolbar whose drop-down lists the same (the LandXML plugin's layout). In a browser the guide reads as a centred page (the print layout is unchanged). Without the `help` folder (a development checkout) Help opens the online documentation.
- **Structure on site.** `status = existing` means an input crossing of the run (a pour point or an accepted candidate), not a structure on the ground. Crossings gain `structure_on_site` (yes / no / unknown; never inferred) and `structure_ref`, read from `on_site` / `site_ref` (or `structure_on_site` / `structure_ref`) in the pour-point or candidates layer, or from fields chosen in *Build design hydrology package* (*Structure on site attribute*, *Structure reference attribute*). Crossing candidates carry empty `on_site` / `site_ref` columns for the review; relink keeps both. Crossing sheets, KMZ cards, the run report schedule, the characteristics table and the workbook (two columns appended at the end, so earlier columns keep their place) show them, and labels now read *input crossing* / *proposed by QEHT*. The review register adds one info line listing input crossings without a record. Additive under `qeht-heas-1` (`golden_diff`: two fields added, none removed or changed).
- **Comparison with the QGIS 4.4 native hydrology tools** on the 80 benchmark tiles (BENCHMARK.md, `tools/dev/compare_qgis_native.py`).
- User guide updated to 1.3: a new Part G (review register and crossing sheets, crossing sensitivity table, fill-depression review), the vertical-precision audit, moved crossings and flat shares, truncated catchments, input crossings and structures on site, the help entry points, the QGIS 4.4 comparison; Appendix A now lists the Review tools. PDF: `docs/user-guide/QEHT_1.3.0_User_Guide.pdf`.
### Changed
- **Faster catchments and flow paths on many crossings.** Delineation and the longest flow path share one drainage graph (receivers and the reverse graph, `DrainageGraph` in `core/watershed/delineate.py`) per grid instead of rebuilding it for every crossing, the longest flow path is traced on the catchment's own cells, and the perimeter is measured on the catchment's bounding box. On a 4-million-cell DEM with 60 outlets, catchments and flow paths took 2.2 s instead of 24.3 s and the flat-method check 10.6 s instead of 32.2 s; the demonstration pipeline run 9.0 s instead of 13.6 s. Results are identical (250 catchments and flow paths on the demonstration DEM and synthetic whole-metre and NoData surfaces, against 1.2; golden fixture unchanged before the two new fields).
- **Each flat method is routed once per pipeline run.** The flat-method check reuses the run's own flow direction and hands the other method's routing to the sensitivity table, which routed both methods again up to 1.2.
### Fixed
- **Sensitivity table: crossings kept at a stored cell.** The snap-radius and threshold variants re-snapped the crossing's input point. For a crossing the run did not snap from that point (a reviewed road-crossing candidate keeps its outlet cell), re-snapping with the run's own settings could land a cell or more away, and the table reported a change that no setting caused (on the demonstration road, +0.05 % at X014 for every variant; in the new test, 37 %). These variants now start from the run's outlet when snapping the input point does not reproduce it.
### Tests
- `tests/test_review.py`: stored-cell variants report no change; the structure-record info line. `tests/test_interop.py`: `site_status()` and the structure fields on crossings. Golden fixture regenerated (two crossing fields added). QGIS smoke: the help anchors of every tool, the User guide tool, the plugin menu tools, structure on site from an auto-detected and a chosen field (27 algorithms).
- Tested: 28 pure suites (768 checks); QGIS smoke 92/92 and end-to-end 25/25 on QGIS 3.44.16, 4.2.3 and 4.4.0; Bandit clean on the whole repository as CI scans it (`tools/dev/compare_qgis_native.py` now uses a private temporary folder instead of a fixed `/tmp` path, Bandit B108).

### Plugin repository checks
- Qt6 check: the toolbar button's popup mode uses the scoped enum `QToolButton.ToolButtonPopupMode.MenuButtonPopup` only (the unscoped fallback is gone). Lint: lambdas assigned to names became small functions (`burn.py`, `coverage.py`, `alg_coverage.py`, `alg_renumber_relink.py`, `base.py`), and the erosion corridor's slope lookup no longer redefines `slope_at` (E731, F811). No change in behaviour.

### Documentation
- README rewritten in the layout of the other plugins: cover, badges, what it does, install, where to find it, quick start, tools, outputs, validation summary, limits, documentation, development and citation. The detailed per-feature notes it carried moved unchanged to `docs/FEATURES.md`. DOCUMENTATION.md header updated to 1.3.0.
- README front page: a one-line summary, figures from the demonstration site and the highlights before the details. The v0.5–v0.8 flat-resolution investigation moved to `HISTORY.md`.

## [1.2.0] — 2026-11-10
### Changed
- **Faster depression filling.** The frontier relaxation in `fill_depressions` now expands the pending cells in water-level order (the lowest part of the pending set first, at least 4,096 cells or 5 % of it per pass), so most cells are lowered once instead of about ten times. The fixed point is unique and the output is unchanged, bit for bit. On the synthetic benchmark: 4 Mcells 8.7 s → 3.9 s, 16 Mcells 68 s → 15.5 s. Every tool that fills benefits, the DEM-uncertainty Monte Carlo most.
- **Less memory in flat resolution.** Barnes and toward-lower flat routing no longer build a link graph with int64 indices: the breadth-first searches read neighbours from an int32 grid index, equal-elevation links are stored once per pair for the connected-components step, and the full-grid label, mask and direction copies are gone. Results are identical (RichDEM and v0.8.3 oracles; 320 direction grids from 80 FABDEM and 80 ALOS clips, both methods). Peak memory on the flat-heavy benchmark: Barnes 358 → 126 bytes per cell, toward-lower 284 → 109. A 16 Mcell run that ran out of memory on a 7 GB machine now completes (Barnes 25 s).
- **Memory estimate** (`core/memory.py`) re-measured on the new code. Up to 1.1 it understated the flat-resolution step about twofold on flat-heavy DEMs.
- **DEM uncertainty runs several realisations at a time.** The Monte Carlo routes realisations in parallel threads, one per CPU core less one (at most 8), and fewer when free memory is short. The error fields are still drawn in order from the one seeded generator, so the results are identical to a serial run for any number of threads. NumPy releases the interpreter lock during the array work, so the threads overlap: on a 2-core test machine, 8 realisations at 1 Mcell took 13.5 s instead of 20.7 s. New advanced setting *DEM uncertainty: realisations at the same time* (0 = automatic). The thread count is recorded in `uncertainty_json`. It also applies to the correlation-length sensitivity. Tests: two new checks in `tests/test_uncertainty.py` (threaded results equal serial); pure suites 750; QGIS 4.2.3 smoke 85/85, end-to-end 25/25.
- **Correlation-length sensitivity is now off by default** in DEM uncertainty at crossings, the package tool and the pipeline. Switch it on (*DEM uncertainty: correlation-length sensitivity*) to repeat the run at 0.5× and 2× the correlation length for the three largest crossings; it adds 2 × N realisations. Settings files that set it keep their value.
### Added
- **Review register.** Every finding of a run in one table: ID (R-001 ...), severity (high / medium / low / info), category, crossing, chainage, evidence and a suggested check, with empty `status` and `response` columns for the review. It collects truncated catchments, catchments on the clip edge, crossings whose area or channel depends on the flat method, DEM-uncertainty switching, outlets off mapped drainage, far snaps, Tc outside the calibration range of most methods, rising flow paths, missing USLE K, DEM warnings, deep fills at the road and proposed crossings (`core/review/register.py`). The pipeline writes `tables/review_register.csv`, adds a *Review register* sheet to the XLSX and lists the high and medium findings in the run report.
- **Crossing review sheets.** One printable page per crossing in chainage order: a plan of the catchment, flow path, road and flagged fills, the characteristics, the checks (flat method, DEM uncertainty, mapped drainage), its register findings and a sign-off box (`core/review/sheets.py`; pipeline: `report/crossing_sheets.html`).
- **Fill-depression review.** One polygon per filled depression with cells, area, maximum and mean depth, volume and the deepest point. Given a road, each also gets its distance from the centreline, chainage, whether it touches the road and the nearest crossing; fills at least 1 m deep against or within 100 m of the road are flagged (`core/review/depressions.py`; pipeline: `layers/fill_depressions.gpkg`, measured on the burned DEM when burning is on). The pipeline has two advanced settings for the listing and flag depths.
- **Crossing sensitivity table.** For each crossing, its catchment area and longest flow path under the other flat method, half and twice the snap radius, half and twice the stream threshold, and the DEM-error P10 / P90 when DEM uncertainty was run. The change from the run, whether the outlet moved more than one cell, and whether the stream was lost are all reported. The base row is the run's own outlet, so it equals the package; proposed crossings are left out, because the coverage check delineates them against the embankment (`core/review/sensitivity.py`). The pipeline writes `tables/crossing_sensitivity.csv` and a summary per crossing (largest change and the factor behind it), adds a *Sensitivity* sheet to the XLSX and shows the rows on each crossing sheet; it can be switched off. In the register, a snap-radius or threshold variant that moves the area by more than 25 % or loses the stream is a medium finding.
- New tools in a *Review* group: **Review fill depressions**, **Review register and crossing sheets** (any package; give the DEM and filled DEM to add the flat-method check, the sensitivity table and the depressions) and **Crossing sensitivity table**.
- `tools/dev/bench_core.py`: times the audits, fill, both flat methods and accumulation on a seeded synthetic DEM (repository only, not in the plugin zip).
- Test: the ordered fill against the heap reference on surfaces larger than one batch, with and without epsilon (`tests/test_flats.py`, 1b).
- Tests: new suite `tests/test_review.py` (52 checks); four QGIS smoke checks (pipeline review outputs, the three review tools; the provider now has 26 algorithms). Pure suites 762 checks; QGIS 4.2.3 smoke 86/86, end-to-end 25/25.

### Fixed
- **QGIS 3.x test runs exit cleanly.** The stand-alone smoke and end-to-end tests segfaulted on QGIS 3.34 and 3.44 (exit code 139) when QGIS and Processing were torn down at interpreter exit, after every check had passed. Buffered output had made it look like a crash part-way through the suite. Both now flush and leave without that teardown. The plugin itself was not affected.
### Removed
- Unused link-graph helpers `_csr` and `_bfs` in `core/flow/flats.py`, no longer called since the flat-resolution memory change.
### Tests
- Tested: 28 pure suites (764 checks); QGIS smoke 86/86 and end-to-end 25/25 on QGIS 3.34, 3.44.15 and 4.2.3, each exiting with code 0; Bandit clean.

## [1.1.0] — 2026-11-10
### Added
- **Vertical precision audit.** Prepare DEM, Fill, Flow direction and the pipeline now read the elevation storage step (whole metres for ALOS AW3D30 and SRTM, 1 cm for FABDEM, none for a continuous DEM) and the mean steepest drop per cell, and warn when their ratio is below 1, the adequacy criterion of Gyasi-Agyei et al. (1995), or add a caution below 10 (Walker and Willgoose, 1999, found the criterion necessary rather than sufficient). Prepare DEM logs the step, mean drop and ratio (`core/raster.py`: `vertical_quantum`, `mean_steepest_drop`, `precision_stats`, `audit_precision`).
- **Flat-method check: moved crossings and flat shares.** Besides the area under each flat method, every crossing now gets `flat_area_ratio` (toward / Barnes), `flat_moved` (1 when one method has a stream within one cell of the outlet and the other has none, so the crossing position itself depends on flat routing), `flat_catch_share_pct` and `flat_lfp_share_pct` (share of the catchment and of its longest flow path on cells whose direction the flat method chose). Catchment characteristics and the pipeline pass their stream threshold, warn about moved crossings, and the run report, characteristics table and workbook show the new values. Five new checks in `tests/test_flats.py`.
- **Truncated-catchment flag.** A catchment that reaches the DEM edge or NoData away from its outlet may continue beyond the DEM. Catchments now carry `truncated` (0/1) and `truncated_cells`, the exchange package and run report list each one as an issue ("area is a lower bound"), and Catchment characteristics writes the flag (`catchment_truncation()` in `core/watershed/statistics.py`; the outlet's 3 × 3 cells are ignored).
- Continuous integration: GitHub Actions runs the 25 pure test suites (NumPy and GDAL, no QGIS) and a Bandit scan on every push to `main` and every pull request (`.github/workflows/tests.yml`, `tools/dev/ci_pure.sh`). `.github/` is left out of the plugin zip.
### Fixed
- **Nearest-neighbour reprojection onto a rotated grid.** The resampling audit missed nearest-neighbour reprojection from geographic to UTM, which copies cells without repeating whole rows or columns. It now also warns when more than 2 % of neighbour pairs on sloping ground are exactly tied (`sloped_tied_share`), for continuous DEMs and storage steps of 1 cm or finer. Ties inside flat patches are not counted.
- **Layers without a CRS are refused.** A shapefile without its `.prj` loads with no CRS; reprojecting from it put every feature in the wrong place, so soil factors, joins and pour points came out empty or wrong without an error (on one road run, K was empty and erosion fell back to LS-only silently). Road, pour-point, soil-polygon, rainfall-zone, catchment, burn-log, mapped-drainage, crossing and clip layers are now checked, and a factor raster without a CRS is refused by `warp_to_grid`, each with a message saying how to assign the CRS.
- **Empty factors are reported.** *Erosion indices and RUSLE* warns when a soil source gives no K anywhere on the DEM, and when R, K, C or P has no data on part of the DEM (soil loss is empty there); the run record gains `factor_coverage_pct`. *Soil and runoff parameters* lists the catchments that got no K. The exchange package adds an issue for each catchment without K when a soil source was given.
### Tests
- New suites `tests/test_dem_precision.py` (20 checks) and `tests/test_dem_inputs.py` (9 checks); five new checks in `tests/test_flats.py`; two new QGIS smoke checks (truncated field; pour points without a `.prj` refused). The golden exchange fixture was regenerated; only the two new catchment fields differ.
- Tested: 27 pure suites (710 checks); QGIS 4.2.3 smoke 82/82 and end-to-end 25/25; Bandit clean.

## [1.0.1] — 2026-10-09
### Fixed
- **Coverage check beside a river.** Where a road runs alongside a stream, the D8 stream crosses the centreline several times and *Road crossing candidates* puts those intersections in one cluster. The coverage check counted the cluster's other intersections as missing crossings and proposed crossings on them (in the demonstration run, three proposed crossings of about 70 km² next to the recommended one). They are now covered by the crossing used for the cluster (`cluster_cover()`), in *Build design hydrology package*, the pipeline and *Drainage coverage check along a road*. Hand-placed pour points are unaffected.
- **Moved candidates.** A crossing candidate moved by the user after review kept its stored outlet cell, so the move had no effect. A candidate more than two cells from its stored outlet is now snapped from its new position and its chainage taken from the road, like a point added to the layer (`candidate_moved()`).
- **DEM uncertainty at small crossings.** A crossing is not assessed (percentiles, CV and switching empty, `unc_note` says why) when the unperturbed DEM has no stream within the snap radius, or when the snapped stream drains more than 25 % more or less than the crossing's own area. Both cases arise at proposed sag crossings below the stream threshold, where the realisations that found a stream had snapped to another channel and reported its values.
- **Plugin repository scan.** Two fallback branches in `processing_provider/base.py` used Qt5-only enum names (`QgsProcessingParameterDefinition.FlagAdvanced`, `QVariant.Type.*`); they now use the forms that also exist under Qt6. The plugin zip no longer ships `tests/`, and the tests themselves are Bandit-clean (no `assert` in helpers, NumPy's generator for test data).
### Added
- **User guide and technical manual** (`docs/user-guide/`), built from a synthetic demonstration site (`tools/guide/`).
### Changed
- README and DOCUMENTATION brought up to date for 1.0: tool list (23 algorithms), test counts, architecture, the history of the flat-method investigation marked as superseded.
- Tested on QGIS 3.34.4 and 4.2.3: 25 pure suites (676 checks), smoke 80/80 on both, end-to-end 25/25; Bandit clean.

## [1.0.0] — 2026-10-08 (first stable release)
### Changed
- **Stable release.** The `experimental` flag is off. Every tool from 0.9 to 0.27 is included unchanged.
- **Synthetic example DEM.** `examples/example_dem.tif` was real terrain. It is now generated by `tools/dev/make_example_dem.py`: 760 × 720 cells at 30 m in EPSG:32737 at an invented origin, with a volcanic cone and crater, dendritic valleys carved by QEHT's own accumulation, a low-relief plain stored in whole metres (real flats), and an undeclared NoData strip. The QGIS smoke test runs on it (80 checks).
- **Plugin metadata** rewritten for the QGIS plugin repository (description, about, tags).
- Tested on QGIS 3.34.4 and 4.2.3: 25 pure suites (669 checks), smoke 80/80 on both, end-to-end synthetic site 25/25.

## [0.27.1] — unreleased (final check of 0.19-0.27)
### Added
- `tests/qgis_e2e.py`: every 0.19-0.27 feature through QGIS Processing on a fully synthetic site (trapezoidal channel with a thalweg on a 2 m grid, road, mapped waterway, land cover, soil groups, scenario). Expected values come from the generator geometry or are recomputed with the core functions from the package's own fields; 25 checks, run by `tools/dev/run_tests.sh`.
- Package parameters for values that were fixed in code: side-drain corridor half-width, sampling interval, road strip and drain slope limit (`CSTI_*`), the mapped-drainage comparison limit (`MAPPED_FAR`, 1 km); uncovered mapped rivers use the coverage search distance (`COV_SEARCH`).

### Changed
- DEM uncertainty: catchment area from the accumulation and the longest flow length of every cell in one topological pass, instead of a delineation per crossing per realisation (identical lengths; about 8x faster per realisation at 33 crossings on 4 Mcells). The run log says the correlation-length check adds 2 x N realisations.
- Auto-clip warns when the DEM is already under the coarse-grid limit (the clip then costs a full run); the coarse limit is an advanced parameter.
- Package dialog: mapped waterways, P2 and DEM uncertainty grouped after the data inputs; mapped-waterway source advanced. Pipeline: DEM tiles next to *Prepare*; help lists the 0.19-0.27 steps. README: *Data sources by region* is its own section again.
- Tests: test_uncertainty 13 (+2: one-pass lengths equal `longest_flow_path`).

## [0.27.0] — unreleased (DEM-error sensitivity per crossing)
### Added
- **DEM uncertainty at crossings** (F15, group Road drainage, id `demuncertainty`), also a package and pipeline option (*UNC*, off by default):
  - Monte Carlo over N realisations (50) of a correlated Gaussian DEM error (σ; correlation exp(−r²/L²), L = 90 m; FFT convolution; seed 2026, recorded);
  - fill, D8 and accumulation per realisation, with the pour point snapped to the stream.
- Per crossing: P10 / P50 / P90 / CV of area, longest flow path, 10–85 slope and Kirpich Tc (`unc_*`), `unc_lost_pct`, `unc_switch_pct` (area moved by more than 25 %), `unc_n`, `unc_note`. Metadata `uncertainty_json`.
- Correlation-length sensitivity (0.5× and 2×) for the three largest crossings; time per realisation reported before the loop.
- σ presets with their sources: AW3D30 4.4 m (Tadono et al. 2016, 4.40 m RMSE) and FABDEM 2.5 m (ESTIMATE from Hawker et al. 2022, MAE 1.1–2.9 m by land cover), or a custom value. There is no default; the run stops without one.
- Run report section, KMZ card rows, characteristics group.
- Tests: test_uncertainty 11 (new); smoke 80 (+3; 23 algorithms). Golden fixture regenerated: twenty crossing fields and one metadata key added, no existing value changed.

## [0.26.0] — unreleased (land-cover scenarios, Modeler example)
### Added
- **Land-cover scenarios** (F14) in *Soil, rainfall and runoff parameters*, the package and the pipeline: *Land-cover scenario* raster and *Scenario name*. Same lookups and HSG as the baseline. Catchment fields:
  - `scenario_name`, `cn_ii_scn`, `cn_export_scn`, `d_cn`, `rational_c_scn`, `d_rational_c`;
  - `lc_pct_<group>_scn`;
  - with erosion: `ero_c_mean_scn`, `ero_a_mean_tha_scn` (A × C_scn / C per cell), `d_ero_a_mean_tha`.

  Metadata `scenario_json`; run report table; characteristics group.
- **Graphical Modeler example** (F16): `examples/qeht_corridor.model3` (Fill → D8 → accumulation → streams → crossing candidates → package; inputs DEM, road, stream threshold), built by `tools/dev/build_model.py`.
- Tests: test_scenario 11 (new); smoke 77 (+3). Golden fixture regenerated: fifteen catchment fields and one metadata key added, no existing value changed.

## [0.25.0] — unreleased (corridor auto-clip)
### Added
- **Clip DEM to the road's contributing area** (F13, group Road drainage, id `autoclip`): coarse copy by block minimum (k for at most 4 Mcells), fill and D8 on it, everything draining to the road buffer (200 m) by pointer jumping, margin 1 km plus 2 coarse cells, bounding box or mask, full-resolution window read (`gdal.Translate srcWin`), tag `QEHT_AUTOCLIP`, memory estimate before and after.
- Pipeline option *AUTO_CLIP* (off by default) writing `rasters/dem_clip.tif`.
- Package: catchment field `clip_edge` (touches the grid edge or NoData of a clipped DEM) with a warning; metadata `autoclip_json`.
- Tests: test_autoclip 14 (new); smoke 74 (+2; 22 algorithms). Golden fixture regenerated: one catchment field and one metadata key added, no existing value changed.

## [0.24.0] — unreleased (check against mapped drainage)
### Added
- **Check against mapped drainage** (F12) in the package and the pipeline: mapped waterways (lines, optional name field and source text), comparison threshold (default 1 km²), tolerance (60 m), shortest divergence run (10 cells).
  - Network precision, recall and F1, overall (`mapped_drainage_json`) and per catchment (`map_precision`, `map_recall`, `map_f1`).
  - Per crossing `map_river_dist_m`, `map_river_name`, `map_agrees` and `map_note`.
  - Mapped rivers crossing the road with no crossing within 50 m as `mapped_river_uncovered` coverage findings.
  - Layers `drainage_divergence` and `mapped_rivers_used`.
- Run report section; KMZ mapped lines, divergence reaches and a map badge on each crossing; characteristics group "mapped drainage"; downstream-use term "mapped drainage check".
- Tests: test_mapped 22 (new); smoke 72 (+1). Golden fixture regenerated: four crossing fields, three catchment fields and one metadata key added, no existing value changed.

## [0.23.0] — unreleased (KMZ and XLSX exports)
### Added
- **Export package to KMZ / XLSX** (F11, group Workflow, id `exportpackage`); the pipeline writes `exports/design_hydrology.kmz` and `.xlsx` by default (*EXPORTS*).
- **KMZ** in pure Python:
  - crossings (existing blue, proposed orange) with an HTML card each: location, catchment, flow path and channel slopes, Tc by every method with validity, channel section, erosion;
  - translucent labelled catchments, longest flow paths, road with kilometre posts, coverage findings, sags and flat stretches;
  - channel sections and side-drain siltation (hidden by default);
  - relief quicklook as a `gx:LatLonQuad` ground overlay;
  - run record, legend and title block (matplotlib when installed);
  - normal / highlight style maps, LookAt over the crossings.
- **XLSX** in pure Python: Catchment characteristics in design order (one config list, `core/report/xlsx_layout.py`), Time of concentration, Coverage findings, Run metadata, Field dictionary; units row, frozen panes at B3, column widths, number formats.
- Tests: test_exports 25 (new; KML parsed back, coordinates against an OSR round trip, escaping; XLSX parts parse, values round-trip); smoke 71 (+2; 21 algorithms). No package field changed.

## [0.22.0] — unreleased (time of concentration table)
### Added
- **Time of concentration** (F10) on every crossing in the package and the pipeline, by five methods side by side: `tc_kirpich_min`, `tc_kerby_kirpich_min`, `tc_scs_lag_min`, `tc_tr55_min`, `tc_bransby_williams_min`, each with `tc_*_flag` from its published calibration range, plus `tc_basis_json` (inputs per method) and `tc_note` (missing inputs). QEHT does not choose a method.
- Inputs: P2 as a user value or raster (no default; TR-55 empty with "give P2" without it); sheet-flow n (TR-55 Table 3-1) and Kerby N as PROXY lookups matched to WorldCover, weighted along the flow path, replaceable by user CSVs; channel n 0.035 (editable); TR-55 channel velocity by Manning on the F5 bank-full section. Metadata `tc_params_json`; downstream-use term "time of concentration".
- Pipeline: `tables/time_of_concentration.csv`, P2 parameter (the `TC_` package parameters pass through); run report section; characteristics group.
- Tests: test_tc 28 (new); smoke 69 (+1). Golden fixture regenerated: twelve crossing fields and one metadata key added, no existing value changed.

## [0.21.0] — unreleased (Prepare DEM for hydrology)
### Added
- **Prepare DEM for hydrology** (F9, group Terrain and drainage, id `preparedem`): tile mosaic (`gdal.BuildVRT`), optional clip to polygons or an extent with a buffer (default 2,000 m), warp to the target CRS (bilinear or cubic; nearest refused; float32, NoData −9999, target-aligned pixels), NoData override, NoData and resampling audits on input and output, a JSON log with a native-grid estimate, and GeoTIFF tags `QEHT_DEM_SOURCE` / `QEHT_DEM_PREP`.
- Automatic target CRS for any location: the WGS 84 / UTM zone of the extent centre with the Norway and Svalbard exceptions, UPS North / South beyond 84° N / 80° S, and a note when the extent spans several zones. Any projected CRS can be chosen instead.
- The design hydrology package takes `dem_source` from the DEM tags when the parameter is blank; new metadata key `dem_prep`.
- Pipeline: optional first step *Prepare the DEM first* (off by default) with optional DEM tiles; writes `rasters/dem_prepared.tif` and its log.
- Tests: test_prepare_dem 20 (new; GDAL); smoke 68 (+2; 20 algorithms). Golden fixture regenerated: one metadata key added, no existing value changed.

## [0.20.0] — unreleased (side-drain siltation indicator)
### Added
- **Side-drain siltation indicator** (STI advisory R3) in *Sample erosion along alignment*, with the new optional inputs *Flow direction* and *Raw DEM* (advanced: road strip half-width 5 m, drain slope limit 1 %). Per station and side (LHS / RHS looking up-chainage) the overland STI over the corridor cells whose D8 path reaches the road strip without entering a channel: `sti_p50_lhs`, `sti_p90_lhs`, `n_lhs`, `sti_p50_rhs`, `sti_p90_rhs`, `n_rhs`, relative classes `sti_class_lhs` / `_rhs` from the corridor's own 50 / 75 / 90th percentiles, `slope_long_pct` from the alignment profile and `siltation_lhs` / `_rhs` (class high or very high on a slope under 1 %). Reach fields `sti_p90_*`, `sti_max_*`, `sti_class_*`, `siltation_len_*_m`. An LHS / RHS panel on the chart.
- *Build design hydrology package*: optional layer `corridor_sti` (reaches with those fields) when an erosion folder and a road are given; metadata `corridor_sti_params_json`; downstream-use term "side-drain siltation". Not used in the erosion classes, RUSLE or the composite.
- Tests: test_corridor_sti 23 (new); smoke 66 (+2). Golden fixture regenerated: one metadata key added, no existing value changed.

## [0.19.0] — unreleased (channel sections at crossings)
### Added
- **Approach-channel cross-section** (F5) at every crossing, existing and proposed, in *Build design hydrology package* and the pipeline (on by default; advanced parameters *distance downstream* 30 m, *half width* 150 m, *bank slope* 0.05, and an off switch). The section is 30 m down the D8 receivers, perpendicular to the flow direction over two cells up and down, sampled bilinearly from the raw DEM every half cell. Fields on crossings: `xs_dist_m`, `xs_bed_m`, `xs_bed_offset_m`, `xs_bankfull_w_m`, `xs_bankfull_d_m` (break of slope, lower bank governs), `xs_w_0p5_m`, `xs_w_1p0_m`, `xs_w_2p0_m`, `xs_side_slope_l`, `xs_side_slope_r` (H:V), `xs_station_elev_json`, `xs_quality` (high / medium / low) and `xs_note`. Optional layer `xs_transects`; metadata `xs_params_json`; downstream-use term "channel section". Labelled indicative.
- Characteristics table group "channel section"; the run report lists low-quality sections under DEM checks.
- Tests: test_section 33 (new); smoke 64 (+2). Golden fixture regenerated: thirteen crossing fields and one metadata key added, no existing value changed (golden_diff).

## [0.18.0] — unreleased (floodplain width, raster quicklooks)
### Added
- **Floodplain width indicator** (A4) in *Build design hydrology package* and the pipeline, with a road: at crossings ≥ 10 km² (advanced parameter) the width along the road below bed + 0.5 / 1 / 2 m from the alignment profile (bed = lowest ground within 50 m of the crossing; ends interpolated), the 1 m extent and bed level, and the same widths by HAND (height above nearest drainage, pointer-jumping along D8 to the stream threshold; optional, on by default). Fields `fp_w_0p5_m`, `fp_w_1p0_m`, `fp_w_2p0_m`, `fp_ch_from_m`, `fp_ch_to_m`, `fp_z_bed_m`, `fp_hand_w_0p5_m`, `fp_hand_w_1p0_m`, `fp_hand_w_2p0_m`, `fp_method`, `fp_note` on crossings (proposed ones too); metadata `fp_params_json`. In the characteristics table.
- **Raster quicklooks** (A6): PNG (pure-Python writer) + world file + legend JSON for the relief, flow accumulation, SPI / RUSLE / LS / combined classes and STI; classified rasters by nearest neighbour with their colour table and class names, continuous by block mean with a stated ramp and stretch; table `rasters` in the package (paths relative to the package); metadata `quicklook_params_json`. Package parameters *Raster quicklooks folder* and size; pipeline option (on by default) writing `quicklooks/`.
- **Run report plan over the terrain**: the pipeline embeds a 1,400 px relief quicklook under the schematic plan.
- Tests: test_floodplain 19 and test_quicklooks 14 (new); smoke 62 (+2). Golden fixture regenerated: eleven crossing fields and two metadata keys added, no existing value changed.

## [0.17.0] — unreleased (one-click pipeline, run report, rainfall)
### Added
- **Run hydrology pipeline (one click)** (F7, group Workflow). Runs DEM checks → fill → D8 → accumulation → streams → crossing candidates → (burn + second routing) → erosion → package → coverage check → flat-method check, each step as the standalone tool (child algorithm). Fixed output folder `layers/`, `rasters/`, `tables/`, `report/`, `settings.json`; the design hydrology package is kept only when asked (`package/`).
  - Review stop after the candidates (D3), resumed with the edited layer as *Crossings*.
  - *Re-run from settings*: every parameter from `settings.json`; output folder, Crossings and Run override.
  - *Treat this DEM value as NoData*: a declared-NoData copy (`rasters/dem_input.tif`) used by every step.
  - Main layers loaded into a group when finished.
- **Catchment characteristics table** (§0): `tables/catchment_characteristics.csv`, one row per crossing joined on `outlet_uid` (crossings, catchments, flow paths, flat-method check), ordered by chainage; optional groups only when filled.
- **Run report** (F8): `report/run_report.html` from the package only (nothing recalculated): summary cards, schematic plan (catchments, flow paths, road, crossings, sags; scale bar, north arrow), crossing schedule, DEM checks, flat-method check (flagged crossings), coverage findings, inputs and provenance with PROXY / ESTIMATE labels, warnings, CN lookup, output files. Standalone tool **Run report from a design hydrology package** (also writes the characteristics CSV).
- **Rainfall zone and mean annual rainfall per catchment** (F3) in *Soil, rainfall and runoff parameters for catchments* (renamed; id `soilparameters` unchanged), the package and the pipeline: `rain_zone`, `rain_zone_pct`, `rain_zones_json`, `rain_zone_coverage_pct`, `map_mm`, `map_coverage_pct`, `map_dataset`, `rusle_r`, `rusle_r_method`; metadata `rainfall_json`. Zone QA warning below 80 % (editable). Rainfall rasters are range-checked (mm/day, tenths of mm and negative values refused).
- **R estimate from rainfall**: Renard & Freimund (1994) or Lo et al. (1985), per cell then averaged, labelled ESTIMATE. Also in *Erosion indices and RUSLE* as a fallback when no R raster or value is given (factor basis "estimate from rainfall").
- Tests: test_rainfall 35 checks and test_report 15 (new); smoke 60 (+9; 19 algorithms). Golden fixture regenerated: nine catchment fields and `rainfall_json` added, no existing value changed (golden_diff).

### Fixed
- The package read the burn log with the geometry-validity filter, so a breach skipped at NoData (logged as a zero-length line) stopped the run. The log is now read as written.

## [0.16.0] — unreleased (drainage coverage check, sags, flat stretches, proposed crossings)
### Added
- **Drainage coverage check** (A2), in "Build design hydrology package" when a road alignment is given (on by default) and as the standalone tool **Drainage coverage check along a road** (Road drainage).
  - Every stream at least the stream-threshold area that crosses the centreline with no crossing within 50 m of chainage is reported.
  - In the package each one becomes a **proposed crossing** (`status = proposed`, `proposed_reason = uncovered_stream`, IDs `P001…` gapless along the chainage). It is delineated and characterised like the existing ones (slopes, soils, CN, erosion …), so a designer can adopt it without another QEHT run.
  - Existing crossings smaller than 0.01 km² are flagged for review.
- **Sag points** (A3). Low points of the ground profile (smoothed over 30 m; depth = prominence, at least 0.3 m) with no stream or crossing within 50 m.
  - The water ponding against the embankment is measured with the centreline as a wall on the filled DEM, open at existing and stream crossings. Only cells where the water stops count, so a river running alongside the road is not taken for ponding.
  - A sag with at least 0.05 km² becomes a proposed crossing (`proposed_reason = sag_point`), delineated on the walled routing.
- **Flat stretches** (A3). Runs flatter than 0.5 % along the road and in cross-fall over 100 m, longer than 300 m, listed with the crossings inside them: where relief culverts for sheet flow may be needed. QEHT does not place or size them.
- **Package additions.** Layers `coverage_check`, `sag_points`, `flat_stretches`. Fields `status`, `proposed_reason`, `nearest_uid`, `nearest_m` on crossings, catchments and flow paths (existing crossings: `status = existing`). Metadata `coverage_params_json`, `n_proposed`. All thresholds are advanced parameters.
- **Renumber and relink keeps the status.**
  - Crossings still proposed keep the proposed prefix (gapless P…).
  - Adopted ones (status set to existing / adopted) join the X sequence.
  - Sag-point crossings are recomputed with the embankment as a wall.
- Tests: test_coverage 21 checks (new); smoke 51 (+2; 17 algorithms). Golden fixture regenerated: the four status fields and two metadata keys added, no existing value changed.

### Notes
- On the Site C corridor (16 km, candidates ≥ 0.5 km²) the check proposes 9 crossings for 0.19–0.50 km² streams and finds 3 profile sags, one ponding 0.044 km² (ch 7,360). The run took 62 s for 5.8 M cells, of which about 20 s is the walled routing.

## [0.15.1] — unreleased (fixes from the Site C test run)
### Fixed
- **Vector outputs honour the file extension.** Choosing `.shp` (or `.geojson` …) wrote a GeoPackage under that name, which other software could not open. All vector writers now pick the OGR driver from the extension (GeoPackage otherwise) and set fields by index, so 10-character shapefile names work.
- **Candidate layers saved as shapefiles are read back.** Truncated field names (`recommende`, `outlet_row` …) are matched, so "Build design hydrology package" no longer stops with "No candidate is accepted or recommended".
- **Run metadata records layer files, not project layer ids** (`parameters_json`), and empty inputs as ''.

### Added
- **RUSLE factor range checks.** A land-cover class raster given as the C (or P) raster is refused with a hint to use the WorldCover input. That was the mistake behind C ≈ 30 and soil loss two orders too high in the test run. Also refused: C or P outside 0–1, K in US units (with the 0.1317 factor), negative values, R out of range. R below 200 MJ·mm/(ha·h·yr) gives a warning. Single values are labelled "user value" in `erosion_run.json`.
- **Rasters record how they were made.** Fill writes `QEHT_CONDITIONING` and D8 flow direction writes `QEHT_FLAT_METHOD` as GeoTIFF metadata. The package fills `conditioning` and `flat_method` from them when the fields are left blank. `dem_source` defaults to the DEM file name.
- **Automatic merge of near-duplicate crossings.** Consecutive candidates closer than two cell diagonals whose areas agree within 5 % (one stream crossing a winding centreline twice, 1.8 m apart on the corridor) share a cluster, so only one is recommended.
- **Catchment characteristics takes a crossing-candidate layer** (recommended / accepted outlets, no snapping), like the package.
- The flat-method check reads the largest area within one cell of each outlet under each method, so a drainage line routed one cell apart is not reported as a change.
- Tests: crossings 45 (+2), erosion 50 (+6), smoke 49 (+5).

### Notes
- On the Site C DEM (FABDEM reprojected with nearest neighbour: 1.5 % repeated rows, 14 % tied neighbours) the flat-method check still flags every crossing; toward-lower routing moves the main river between crossings. This is the 0.13.1 Site C finding again. Re-export the DEM with bilinear resampling, or use native-resolution FABDEM, before relying on flat-sensitive areas.

## [0.15.0] — unreleased (alignment profile, flow-path segments, soils anywhere, curve numbers)
### Changed
- **"Build HEAS exchange package" is now "Build design hydrology package".** The algorithm id `buildheasexchange` and the schema `qeht-heas-1` are unchanged, so saved models and HEAS imports keep working. The field dictionary gains `downstream_use` (plain language) and `heas_field` columns; `heas_target` stays. README: HEAS moves to one optional section.
- "Soil parameters for catchments" is shown as "Soil and runoff parameters for catchments" (id unchanged); its soil polygons are now optional (other sources below).

### Added
- **Alignment ground profile** (Road drainage): stations every 10 m with raw and filled DEM (bilinear), ponding depth, contributing area, exact D8 stream crossings with Strahler order and longitudinal slope; CSV and chart. The package writes the same profile as layer `alignment_profile` when a road is given (optional `FILLED`, `PROFILE_STEP`).
- **Flow-path segments (F2):** `lfp_overland_m` / `_slope`, `lfp_channel_m` / `_slope` / `_slope_1085`, `lfp_sheet_m` (cap, default 100 m), `lfp_shallow_m`, `lfp_threshold_km2`, `lfp_no_channel`, split at the stream threshold.
- **Basin shape and network (F6):** `perimeter_km` (smoothed outline), `form_factor`, `elongation_ratio`, `circularity_ratio`, `drainage_density`, `stream_frequency`, `max_strahler`.
- **Soils from any source (G1–G4):** one per-cell soil model (`core/soils/sources.py`) for SOTWIS / SOTER, polygon fields chosen by name (OC % or g/kg), polygons + CSV, a soil unit raster + CSV (e.g. HWSD v2), texture rasters or a SoilGrids 2.0 folder (unit conversion, depth weighting), plus HSG (HYSOGs250m codes, dual groups as D) and K overrides. New catchment fields `soil_hsg`, `hsg_pct_a`…`d`, `hsg_pct_dual`, `soil_hsg_source`, `usle_k_source`. Unit sources reproduce the 0.14 block exactly.
- **Curve number and Rational C (F1):** land cover (WorldCover) × HSG per cell → CN from TR-55 Table 2-2 (condition fair/good/poor; a proxy match, flagged), `cn_ii`, `cn_export` at AMC I/II/III, coverage, land-cover shares `lc_pct_*`; user CN lookup CSV; Rational C from a user lookup only (none ships). Metadata `runoff_json`.
- **Sediment transport (STI advisory R1, R2):** `sti_overland.tif` from the erosion tool (Moore & Wilson 1992, overland cells, A_s capped at 100 m; not used in soil loss, classes or composite); per crossing `ero_sti_local` and the deposition indicator `ero_spi_app_near` / `_far`, `ero_dep_ratio`, `ero_dep_flag` (0.7 / 1.3), reach slopes, `ero_dep_note`.
- **Approach / exit channel slopes (A5):** `ch_slope_us` (main stem) and `ch_slope_ds` (D8 path) over 200 m on every crossing, with the lengths used.
- README "Data sources by region" (global DEM, soil, HSG, land cover, R and K sources); help text no longer assumes Kenyan data.
- Tests: test_alignment 15, test_morphometry 22, test_soils_any 18, test_runoff 17, test_channel 16 (new); smoke test 44 (+7). Golden fixture regenerated — new fields and metadata keys only, no existing value changed.

### Notes
- The TR-55 → WorldCover match and the WorldCover → C lookup are proxies for review. Rational C needs your table (e.g. RDM Part II rows).
- Not yet: drainage coverage check, sag points and flat stretches (A2, A3), rainfall zones (F3), floodplain width (A4), cross-sections (F5), one-click pipeline and run report (F7, F8), raster quicklooks (A6), corridor STI (R3).

## [0.14.0] — unreleased (WP-F erosion; slope review)
### Changed
- Documentation: the relief ratio is described as a basin-steepness index (QEHT divides by LFP length, a variant of Schumm's basin-length ratio) and no longer as the Kirpich slope. Kirpich, Bransby-Williams and TRRL use the flow-path slope (`lfp_slope` / `lfp_slope_1085`). Statistics docstring, README, tool help, DOCUMENTATION.md and field dictionary aligned. No values change.
- Build HEAS exchange package and Catchment characteristics print one run line: QEHT version · flat method · 10–85 reference. README gains a "Re-running a design dataset" box.

### Added
- `lfp_z_head_m`, `lfp_z_outlet_m`, `lfp_nonmonotonic` on flow paths: `lfp_drop_m` is highest − lowest raw-DEM elevation on the path; the flag marks a spike or pit (> 0.5 m) that makes it exceed headwater − outlet (additive; schema still `qeht-heas-1`).
- **Erosion indices and RUSLE soil loss** (Soils and erosion group): slope, A_s, SPI, ln(SPI), TWI and LS (Moore & Burch with m = 0.4 or m by slope class; Desmet & Govers); RUSLE A = R·K·LS·C·P with each factor from a raster, a value or a dataset (K from SOTWIS; C from ESA WorldCover 2021 through an editable lookup, flagged as a proxy), resampled in-process to the DEM grid; LS-only "terrain potential" when R, K or C is missing. Severity classes (D7 and the A14 2025 schemes, or custom breaks; 5 × 5 combination matrix) as uint8 rasters with colour table, attribute table and `.qml`; `class_extents.csv`; `erosion_run.json`.
- **Sample erosion along alignment**: stations every 10 m with left/right statistics, reaches by worst class, optional chainage chart.
- **Erosion block in the HEAS exchange package** (optional erosion folder): per-catchment soil loss, LS, ln(SPI), K/C/P, class shares, gross loss, SDR (0.565·A^−0.125) and sediment volume; per-crossing ln(SPI), local terrain and the hydrodynamic impact score 0.4·SPI + 0.3·RUSLE + 0.3·sediment (Akello & Omosa 2025). Additive (`ero_*` fields, `erosion_json` metadata); schema still `qeht-heas-1`.
- `core/erosion/` (terrain, rusle, classes, summary, corridor, io); `core.raster.warp_to_grid`.
- **Breach log in the exchange package**: Build HEAS exchange package takes the log from Burn crossings; stored as layer `burn_log`, summarised in `conditioning` and the new metadata key `conditioning_burn`.
- **Soil table loader**: soil polygons with only a unit code plus a CSV of sand, silt, clay, oc [bulk, cfrag, drain], joined on the unit field (`core.soils.sotwis.load_csv_units`), on every tool with soil inputs.
- Tests: test_interop 77 (+3), test_soils 33 (+2), test_erosion 44 (analytic plane and valley; the A14 paper's Tables 4–9 and the 14 composite scores of Table 14), smoke test 37.

### Notes
- The WorldCover → C lookup is a draft for review; edit `core/erosion/rusle.WORLDCOVER_C` or supply a C raster.

## [0.13.1] — unreleased (real-road review follow-ups)
Found on Site C, a road project (old-tool outputs vs 0.13; report kept outside the repo).
### Added
- **DEM QA: nearest-neighbour resampling.** Fill and D8 flow direction warn when rows or columns exactly repeat their neighbour (`core.raster.resampling_stats` / `audit_resampling`, threshold 0.2 %). On the project DEM (FABDEM reprojected with nearest neighbour) 1.9 % of rows and 1.2 % of columns repeated and 14 % of cells were tied; one tied cell on a river moved ~176 km² between two culverts depending on the flat method.
- **Flat-method check in Catchment characteristics** (on by default, tolerance 10 %): `area_barnes_km2`, `area_toward_km2`, `flat_sensitivity_pct`, `flat_sensitive`, plus a warning listing flagged outlets (`core/flow/sensitivity.py`). On the project it flagged exactly the four unstable crossings; none on a bilinear resample.
- Tests: test_flats 36 checks (+5); smoke test 30 checks (+2).

### Changed
- **ID prefix applies to sequential IDs only.** With an ID attribute the default prefix "X" is no longer prepended (it turned NS1 into XNS1 in Catchment characteristics and Build HEAS exchange package). The core `assign_uids(scheme="attribute", prefix=...)` keeps an explicit prefix for scripted use.

### Notes
- An Earth Engine FABDEM export at 0.000269° (finer than the native 1″) repeats about one row and column in 33; every FABDEM benchmark clip in WP-G carries this (see BENCHMARK.md). ALOS clips were native.

## [0.13.0] — unreleased (WP-G benchmark, QGIS 4)
### Changed
- **Barnes 2014 is the default flat method** (D8 flow direction and `core.flow.direction.d8_direction`). Decided on the WP-G benchmark: 80 stratified random 15 km areas across Kenya (flat, rolling, hilly, mountainous), each on ALOS AW3D30 and FABDEM, against TauDEM, RichDEM, MAS 1.2.1 and DDM HydroLogic 2.3. Toward-lower and Barnes are not interchangeable; Barnes agrees best with the independent TauDEM (mean stream F1 0.969 vs 0.948; 0.870 vs 0.733 on whole-metre flats). Design, tables and decision in `BENCHMARK.md`.
- **Toward lower terrain** remains as an option (enum index unchanged, so saved models keep their method).
- `cells_still_unrouted` no longer counts boundary outlets; new stat `boundary_outlets`.

### Removed
- **Hybrid flat method** (and the FLAT_WEIGHT / SMALL_FLATS parameters): it reproduced Barnes (stream F1 ≥ 0.99 in every stratum). `core/flow/flats.resolve_flats(w=…)` keeps w for research.

### Fixed
- **Flats touching the grid edge or NoData stayed unrouted** (all methods). Boundary cells without descent are now outlets and such flats drain to them, as in TauDEM and RichDEM — relevant for clips and coastlines.
- **Barnes departed from the published algorithm at the flat's low edge**: a cell there could run along the rim before leaving; the neighbour scan order also differed. 0.12 Barnes agreed with RichDEM on 78 % of flat cells (one flat ALOS area); 0.13 matches RichDEM cell for cell on all 160 benchmark runs.

### Added
- `core/flow/_reference.reference_barnes_richdem`: per-cell port of RichDEM's Barnes code, the new test oracle (exact match on 80 random surfaces with NoData). Tests: edge/NoData drainage, Barnes default, hybrid refused (test_flats 31 checks; smoke 28).
- `BENCHMARK.md`.

### Compatibility
- **QGIS 4.2.2** (Qt 6): all unit suites and the 28-check smoke test pass headless on the official Debian trixie packages; the plugin loads, registers 13 algorithms and unloads. Also tested on QGIS 3.34.4. `qgisMaximumVersion=4.99`.

## [0.12.0] — unreleased (WP-E flats and performance)
### Fixed
- **Barnes flat resolution could create flow loops.** Its outlet rule for local-minimum flat cells accepted an equal-elevation neighbour assigned earlier in the same pass, which could point two cells at each other. The loops are small but sit on main channels and cut them off from their upstream area (on a 30 m flat coastal clip the largest accumulation was 40,117 cells; 794,103 with the fix). The exit now goes only to a lower neighbour or one routed before flat resolution. Toward-lower (the default) was not affected. The earlier Barnes-vs-reference comparison on coastal flats (stream IoU 0.19) used the faulty code and should be repeated.

### Added
- **Hybrid flat resolution**: `flat_mask = w·toward + (flat_height − away)`, w > 1 (w = 2 is Barnes), with an optional size switch (toward gradient only below N cells). New options on D8 flow direction. Loop-free for every w > 1 (tested); on broad real flats w changes little — tie rules among equally short paths matter more.
- **Memory estimate** (`core/memory.py`) from measured per-step peaks, reported by every heavy tool before it runs, with a warning when it nears the free RAM.
- `core/flow/_reference.py`: the v0.8.3 per-cell algorithms, kept verbatim as test oracles. `tests/test_flats.py` (24 checks).

### Changed
- **Vectorised core**: fill (frontier relaxation of the priority-flood solution, with and without min_slope), D8 flow direction (streamed over the 8 directions: ~176 → ~59 bytes per cell), toward-lower and Barnes flats, accumulation, Strahler, catchment delineation, longest flow path (FIFO order reproduced so equal-length ties choose the same branch) and nearest-stream snapping. Outputs identical to v0.8.3 (except the Barnes fix above; fractional-weight accumulation to 1e-12). Full chain on ~1-megapixel 30 m clips: 10.5 s → 2.9 s (steep), 25.9 s → 4.8 s (flat coastal).
- Documentation corrected: the D8 tie rule is the fixed priority S, W, N, E, SE, SW, NW, NE (not lowest index).

## [0.11.0] — unreleased (WP-C soils)
### Added
- **Soil parameters for catchments** (new "Soils and erosion" group) and an optional soil input on **Build HEAS exchange package**: a soil block on every catchment — topsoil sand, silt, clay, organic carbon, coarse fragments, bulk density, USDA texture, FAO drainage class, USLE K (Williams/EPIC, SI) and the Renard Dg-based K, CFRG, a texture/drainage hydrologic-group proxy, coverage %, dominant unit, TTR class, dataset and depth. Optional USLE K and soil-unit rasters.
- **SOTWIS preset** (standard-library `sqlite3`, never the .mdb): full unit composition, depth-weighted over a chosen interval (default 0–20 cm), K per component then weighted. Also reads polygons with SOTWIS fields (dominant soil) or plain sand/silt/clay/oc fields.
- `core/soils/` (usle_k, sotwis, catchment), `core/geometry/rasterize.py` (pure-NumPy polygon rasteriser, identical to `gdal.RasterizeLayer` on 1.44 M test cells).
- Exchange schema: 18 soil fields on `catchments` and `soil_dataset` / `soil_depth_cm` in the metadata (additive, still `qeht-heas-1`; empty when no soil data is given).
- Tests: `tests/test_soils.py` (31 checks); QGIS smoke test extended (26 checks).

### Notes
- The Williams f_csand coefficient is 0.0256 (the SWAT 2009 theory PDF misprints 0.256).
- The SOTWIS Kenya shapefile contains invalid polygons; the soil tools read them without QGIS's validity check (which would abort) and report how many were rasterised as-is.

## [0.10.0] — unreleased (WP-A crossings, WP-D burn, D3 relink)
### Added
- **Road crossing candidates** (new "Road drainage" group): intersects every D8 flow link of the stream network near a road centreline with the alignment. Candidates carry chainage (from a start value, optionally reversed; multi-part roads chained in layer order), crossing angle, contributing area, Strahler order, reach id, flow side (L/R), road azimuth and `status = candidate`. Streams running alongside the road within the corridor for at least the minimum parallel length form one cluster and are exported as `parallel_reaches` (side-drain hints); an optional merge distance also clusters candidates by chainage. In each cluster the most downstream candidate is `recommended = 1` (D3). Nothing is deleted.
- **Burn crossings through embankments**: a short straight breach across the road at each crossing, lowered to a straight grade between the upstream and downstream low points (never raised), with a per-crossing log (cells, maximum cut, volume). Takes a candidate layer (road direction stored on each candidate) or points plus the road.
- **Renumber and relink exchange package** (D3): re-sorts edited crossings (by chainage, else downstream-first), re-issues gapless `outlet_uid`s, recomputes catchments and flow paths and writes a `renumber_log` table (old → new, unchanged / renumbered / new / deleted, distance moved) into a new package.
- **Build HEAS exchange package** accepts a candidate layer: uses the accepted candidates (else the recommended ones), keeps each outlet cell (no snapping), fills `chainage_m`, numbers IDs along the chainage and stores `crossing_candidates` and `road_alignment` in the package. Optional road alignment gives chainages to hand-placed points. New metadata keys `crossing_source`, `chainage_start_m`, `relinked_from` (additive, still `qeht-heas-1`).
- `core/network/alignment.py` (linear referencing, intersections), `core/network/crossings.py`, `core/conditioning/burn.py`, `core/linking/relink.py`.
- Tests: `tests/test_crossings.py` (43 checks); `tests/qgis_smoke.py` extended to the road workflow (23 checks, QGIS 3.34.4).

### Changed
- "Sequential numbering order" in Build HEAS exchange package now defaults to *Automatic* (along the chainage when known, else downstream first).

## [0.9.0] — unreleased (WP-B, HEAS interoperability)
### Added
- **Build HEAS exchange package** (new "Interoperability" group): one GeoPackage per run, schema `qeht-heas-1`, with `crossings`, `catchments` and `flowpaths` layers linked by `outlet_uid`, plus `qeht_run_metadata` (QEHT version, DEM path and SHA-256, CRS, cell size, thresholds, snapping, ID scheme, full parameters) and `qeht_field_dictionary` (meaning, unit, method and HEAS target of every field). Refuses a geographic CRS. Duplicate or empty IDs stop the run with a list. Optional CSV per layer.
- **`outlet_uid`**: a stable text identifier assigned once per run: from a chosen pour-point attribute, or sequential with a prefix (`X001` ...; downstream-first by default, or in pour-point order). Written by the characteristics, longest-flow-path and delineation tools as well. `outlet_id` (feature id) is still written but documented as not stable.
- Flow-path fields `lfp_L10_m`, `lfp_L85_m`, `lfp_z10_m`, `lfp_z85_m` so the 10–85 slope can be checked by hand.
- Catchment fields `catch_slope_horn` and `catch_relief_ratio` (the four slope domains are now `catch_slope_horn`, `catch_relief_ratio`, `lfp_slope`, `lfp_slope_1085`). `slope_mean` and `slope_relief_ratio` are still written as aliases for this release.
- `core/geometry/polygonize.py`: pure-NumPy mask-to-polygon tracer (OGC-valid output, identical to `gdal.Polygonize` + union in the tests). `core/interop/gpkg.py`: standard-library GeoPackage 1.2 writer/reader.
- Tests: `tests/test_interop.py` (74 checks, bare Python), golden exchange fixture in `tests/fixtures/`, and `tests/qgis_smoke.py` running every Processing tool inside QGIS (passes on QGIS 3.34.4).

### Changed
- **`lfp_slope_1085` now uses the conventional outlet-referenced definition**: points at 10% and 85% of the path length measured from the outlet, elevations interpolated linearly along the path. **Values from 0.8.3 and earlier are divide-referenced** (points at 10% and 85% from the divide, next-cell elevation). On concave profiles the new value is lower: across 40 longest flow paths on steep 30 m terrain it was a median 6% lower (range −20% to +5%). Re-run before reusing old 10–85 slopes. The old computation is kept as `path_slope_10_85_v083()` for comparison only.
- "Non-overlapping (local) catchments" in the characteristics tool are now computed upstream-first (ascending contributing area), so the result no longer depends on the order of the pour-point layer.
- Missing values (NaN) are written as NULL in the characteristics outputs instead of 0.

### Fixed
- **Catchment polygons with overlapping catchments** (characteristics tool, default full-upstream mode): catchments were burned into one label grid first-come-first-served, so a downstream catchment listed after an upstream one lost the upstream cells from its polygon, and a crossing listed after a downstream catchment that contained it got no polygon at all. The attribute values were correct. Each catchment is now traced from its own mask.
- NoData cells of the raw DEM could enter the elevation statistics as a real height (e.g. −9999 as the catchment minimum). They are now excluded.

## [0.8.3]
### Changed
- **QGIS 4 / PyQt6 compatibility: fixed all "QT6 Check" enum-scoping findings** reported by the plugin repository's `pyqgis4-checker` across `alg_watershed.py`, `alg_longest_flowpath.py`, `alg_fill.py`, `alg_characteristics.py`, `alg_streams.py`, and `alg_streamlines.py`. PyQt6 requires fully-scoped enum access (e.g. `QgsProcessing.SourceType.TypeVectorPoint`, `QgsProcessingParameterNumber.Type.Integer`, `QgsProcessingParameterNumber.Type.Double`) where PyQt5 accepted the legacy unscoped form; this check is informational rather than blocking for repository approval, but fixed anyway so the plugin loads cleanly under QGIS 4 without relying on PyQt6's temporary backward-compatibility shims.

## [0.8.2]
### Changed
- Documentation pass: replaced project-identifying site names with generic
  labels throughout `README.md`, `DOCUMENTATION.md`, `CHANGELOG.md`, and
  code docstrings ahead of public distribution. No functional changes.
- Added a second, synthetic example DEM (`examples/synthetic_dem.tif`) with
  no real-world correspondence, alongside the existing real-world sample
  (renamed to `examples/example_dem.tif`); `examples/README.md` now
  documents both.
- Terminology pass: replaced named-product comparisons (ArcGIS, ArcHydro,
  Spatial Analyst, ESRI) with generic descriptions ("a reference GIS
  platform", "a reference hydrology toolset", "standard D8") throughout
  the documentation and in code identifiers/docstrings (`encode_esri`/
  `decode_esri`/`ESRI_CODE` renamed to `encode_d8`/`decode_d8`/`D8_CODE`),
  ahead of public distribution. All validation numbers, percentages, and
  methodology are unchanged; the full 48-check test suite
  (`python -m qeht.tests.test_core`) still passes with zero regressions.
- Cleared the `experimental` flag for the initial public release, now that
  the plugin has been installed and exercised in live QGIS 3.44.6.

## [0.8.1]
### Changed
- Packaging pass for public distribution: finalized author/contact metadata,
  repository/tracker/homepage links, and license attribution ahead of
  submission to the official QGIS plugin repository and GitHub. No changes
  to the numerical core or Processing algorithms; the full 48-check test
  suite (`python -m qeht.tests.test_core`) still passes.

## [0.8.0]
### Added
- Iterated Barnes 2014 convergent flat resolver, verified against a
  synthetic saddle test (interior converges to a single outlet, no false
  sinks, monotonic downstream accumulation); resolves ~98% of flat cells
  in two iterations on real terrain.
- Flat-resolution method selector on the Flow Direction algorithm
  (toward-lower default; Barnes convergent optional).
- Saddle convergence regression test (test suite now 48 checks).
### Changed
- Documented the central empirical finding: on flat coastal terrain the
  canonical Barnes result disperses flow and matches the reference
  toolset's accumulation less well than the toward-lower method (stream
  IoU 0.19 vs 0.63); toward-lower retained as the validated default.
### Fixed
- Flat low-edge detection unified (adjacent to lower terrain OR to an
  equal-elevation draining cell) and exit-routing added so a flat's
  minimum-mask cell drains out instead of becoming a false sink.

## [0.7.1]
### Fixed
- Stale help text claiming Garbrecht & Martz as the default when the code
  ran toward-lower.
- Packaging: removed stray brace-expansion directories and a `.bak` file.
### Added
- Isolation validation: reference-platform flow direction into QEHT
  accumulation reproduces the reference platform's accumulation to
  99.31% exact over 9,000,000 cells, localising all flat-terrain
  discrepancy to flow direction.

## [0.7.0]
### Changed
- Validated flat resolution against a reference hydrology toolset's
  accumulation (stream IoU 0.60-0.67 on the flat Site B DEM); corrected
  earlier over-emphasis on raw per-cell direction agreement.
- Retired a broken experimental flat option from the UI.

## [0.5.0]
### Added
- Empirically recovered standard D8 tie-breaking rule (S > W > N > E,
  diagonals after), raising off-flat agreement with the reference
  toolset from ~84% to ~91% with no regression on steep terrain.

## [0.4.0]
### Added
- Catchment and flow-path characteristics tool (area, elevations, relief,
  mean terrain slope, relief ratio, longest-flow-path length/drop/slope,
  10-85 slope).

## [0.3.0]
### Added
- Stream-network vectorisation into polyline reaches with Strahler order,
  length, drop and slope.
- Multi-outlet longest flow path (one path per pour point, each bounded
  by its catchment; local/nested option).

## [0.2.0]
### Added
- Stream-based pour-point snapping (fixes catchment inflation from naive
  snap-to-maximum-accumulation).
- Undeclared-NoData audit and NoData override on Fill.
### Changed
- Level 3 validation against a reference hydrology toolset's Site A
  outputs (area median ratio ~0.99).

## [0.1.0]
### Added
- Initial release: Fill depressions, D8 flow direction, flow
  accumulation, stream network with Strahler ordering, catchment
  delineation, longest flow path. QGIS-independent numerical core with
  48 analytic tests; in-process GDAL I/O and polygonize.
