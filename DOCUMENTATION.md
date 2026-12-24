# QEHT — QGIS Engineering Hydrology Toolkit

## Technical Documentation

**Version:** 1.3.0
**Type:** QGIS Processing plugin for DEM-based terrain and drainage analysis
**Licence:** GNU General Public License v2 or later
**Implementation:** Python, NumPy, GDAL Python bindings, QGIS Processing API

---

## 1. Purpose and design philosophy

QEHT is a QGIS Processing plugin that takes a digital elevation model (DEM) and produces the terrain and drainage quantities an engineering hydrology study needs: conditioned elevations, flow direction, flow accumulation, stream networks, catchments, longest flow paths, and the morphometric characteristics that feed a design-flood calculation.

Three commitments shape the whole design.

**In-process computation, no subprocesses.** Every calculation runs inside the QGIS Python process using only NumPy and the GDAL Python bindings that ship with QGIS. QEHT never spawns a child process — it does not call `gdal_polygonize.exe`, `saga_cmd.exe`, or the GRASS batch wrappers, and it requires no `pip` installation. This is a practical requirement, not an aesthetic one: on managed or endpoint-secured workstations, GUI applications that spawn hidden child processes are frequently blocked or flagged, and the standard QGIS hydrology providers (GDAL scripts, SAGA, GRASS) all route through exactly that mechanism. QEHT was built to work where those tools cannot.

**Separation of the numerical core from the GIS layer.** The `qeht.core` package contains no QGIS imports. It operates on NumPy arrays and file paths, and can be imported and tested from a bare Python interpreter with only NumPy present. The QGIS Processing layer (`qeht.processing_provider`) is the only place where QGIS and the core meet: it resolves parameters, reads and writes rasters through GDAL, and adapts progress reporting. This boundary is what makes the hydrology independently testable and what allows QEHT to be compared against a reference GIS platform's hydrology toolset without conflating interface behaviour with numerical algorithms.

**Explicit, documentable numerical decisions.** DEM conditioning is a visible step, not a side effect of routing. Flow direction is a separate algorithm from accumulation. "Catchment slope" is reported under two distinct, named definitions rather than a single ambiguous value. Every choice that affects a design discharge is exposed and recorded, because the output is intended to be defensible in an engineering review.

---

## 2. Architecture

```
qeht/
  __init__.py            plugin entry point (classFactory)
  plugin.py              registers the Processing provider; nothing else
  metadata.txt           QGIS plugin metadata
  icon.svg

  core/                  NO QGIS IMPORTS - pure NumPy + lazy GDAL
    grid.py              neighbour conventions, D8 encode/decode, receivers
    raster.py            GDAL I/O, in-process gdal.Polygonize(), NoData and resampling audits
    memory.py            peak-memory estimates per step
    conditioning/        fill.py (priority flood), burn.py (breach embankments),
                         prepare.py (Prepare DEM), autoclip.py (corridor clip)
    flow/                direction.py (D8, tie rule), flats.py (toward-lower, Barnes 2014),
                         accumulation.py (topological, Strahler), streamlines.py (reaches),
                         sensitivity.py (flat-method check), _reference.py (v0.8.3 oracles)
    watershed/           delineate.py (streams, snapping, catchments, longest flow path),
                         statistics.py (morphometry, 10-85 slope), morphometry.py (LFP segments,
                         shape, network), channel.py (channel slopes, deposition indicator),
                         section.py (channel cross-sections), uncertainty.py (DEM-error Monte Carlo)
    linking/             ids.py (outlet_uid), relink.py (renumber_log)
    geometry/            polygonize.py (cell mask -> valid polygon), rasterize.py (cell-centre rule)
    soils/               usle_k.py, sotwis.py, sources.py (SoilGrid: any source), catchment.py
    runoff/              curve_number.py, rainfall.py, scenario.py, tc.py (five Tc methods)
    erosion/             terrain.py, rusle.py, classes.py, summary.py, corridor.py,
                         side_drain.py (siltation indicator), io.py
    network/             alignment.py, crossings.py, profile.py, coverage.py, floodplain.py,
                         mapped.py (check against mapped drainage)
    interop/             field_dictionary.py (the qeht-heas-1 contract), gpkg.py (standard-library
                         GeoPackage writer), heas_exchange.py (package, validator, CSV)
    report/              characteristics.py, run_report.py, quicklooks.py, kmz.py, xlsx.py,
                         xlsx_layout.py

  processing_provider/   the only QGIS-aware code
    provider.py          registers the 28 algorithms
    base.py              shared base class and helpers (pour points, IDs)
    alg_*.py             one file per algorithm

  tests/                 test_*.py: 28 pure suites (768 checks at 1.3.0), runnable without QGIS
    fixtures/            golden_exchange.gpkg + .json (shared with HEAS)
    qgis_smoke.py        every Processing tool run inside QGIS (92 checks)
    qgis_e2e.py          the pipeline on a synthetic road site (25 checks)
```

The dependency direction is strict and one-way: `processing_provider` imports `core`; `core` never imports `processing_provider` or `qgis`. GDAL imports inside `core` are function-local and lazy, so the numeric modules remain importable where GDAL is absent.

---

## 3. Processing algorithms

QEHT registers 28 algorithms under the "Engineering Hydrology" provider. The plugin also adds a *Plugins › QEHT Engineering Hydrology* menu and a QEHT button on the Plugins toolbar; both list the main tools and the user guide.

| Algorithm | Commercial reference analogue |
|---|---|
| Fill depressions | a reference raster toolset's `Fill` |
| D8 flow direction | a reference raster toolset's `Flow Direction` (D8) |
| Flow accumulation | a reference raster toolset's `Flow Accumulation` |
| Stream network and Strahler order | a reference hydrology toolset's `Stream Definition` + `Stream Order` |
| Stream network to polylines | a reference hydrology toolset's `Drainage Line Processing` |
| Delineate catchments from pour points | a reference hydrology toolset's `Watershed` / `Batch Watershed Delineation` |
| Longest flow path | a reference hydrology toolset's `Longest Flow Path` |
| Catchment and flow path characteristics | a reference hydrology toolset's basin/LFP attribute tools |
| Build design hydrology package (formerly "Build HEAS exchange package") | none — one self-describing GeoPackage of crossings, catchments and flow paths (Section 5.1) |
| Renumber and relink exchange package | none — gapless re-issue of IDs after edits (Section 5.2) |
| Road crossing candidates | none — road × drainage crossings (Section 4.11) |
| Burn crossings through embankments | DEM reconditioning at culverts (Section 4.12) |
| Soil, rainfall and runoff parameters for catchments | zonal soil statistics, USLE K, HSG shares, curve number, rainfall (Sections 4.13, 4.17, 4.18, 4.21) |
| Erosion indices and RUSLE soil loss | terrain indices, RUSLE and severity classes (Section 4.14) |
| Sample erosion along alignment | none — erosion stations and reaches along a road (Section 4.14) |
| Alignment ground profile | none — ground, fill, area and stream crossings along a road (Section 4.15) |
| Drainage coverage check along a road | none — missing crossings, sags, flat stretches (Section 4.20) |
| Run hydrology pipeline (one click) | none — the whole chain, one output folder, run report (Section 4.22) |
| Run report from a design hydrology package | none — HTML report and characteristics table (Section 4.22) |
| Prepare DEM for hydrology | none — mosaic, clip, bilinear reprojection to the local UTM zone, audits (Section 4.26) |
| Export package to KMZ / XLSX | none — Google Earth file and workbook (Section 4.28) |
| Clip DEM to the road's contributing area | none — corridor window of a large DEM (Section 4.30) |
| DEM uncertainty at crossings | none — Monte Carlo DEM-error ranges (Section 4.32) |
| Review fill depressions | none — depression table and road flags (Section 4.33) |
| Review register and crossing sheets | none — consolidated findings and per-crossing pages (Section 4.33) |
| Crossing sensitivity table | none — one-at-a-time sensitivity of area and flow path (Section 4.33) |
| Change report (compare two runs) | none — crossings and settings of two packages compared (Section 4.34) |
| User guide (open) | none — opens the user guide installed with the plugin (Section 3.1) |

### 3.1 Help and the bundled user guide (1.3)

The user guide and technical manual ship inside the plugin as `help/user-guide.html` with its figures, so it opens offline. Every algorithm's `helpUrl()` points at its own section of that file (the map is `SECTIONS` in `processing_provider/guide.py`), so the **Help** button of each dialog opens the guide at the right place; the smoke test checks that every anchor exists. *User guide (open)* (group Help), the menu entry and the toolbar button open it at the start. When the file is missing (a development checkout without a build) the online documentation opens instead. `tools/guide/build_all.sh` rebuilds the guide, its figures (as JPEG, to keep the plugin zip small) and the PDF.

Each is a `QgsProcessingAlgorithm` registered through a `QgsProcessingProvider`. Exposing the tools this way — rather than as bespoke dialogs — means they gain input validation, batch mode, the Graphical Modeler, the history log, and `processing.run()` scriptability at no additional cost. Chaining tools in the Modeler is much of a commercial hydrology extension's practical value, and this design reproduces it.

---

## 4. Algorithms and equations

### 4.1 Depression filling

Filling uses the priority-flood algorithm (Barnes, Lehman & Mulla 2014): the DEM is flooded inward from its boundary using a priority queue keyed on elevation, and each cell is raised to the maximum of its own elevation and the spill level at which water reaches it. Complexity is O(N log N), a single pass, in contrast to the O(N²) behaviour of iterative neighbourhood-scanning fills.

Conditioning is deliberately a standalone step producing only a conditioned elevation surface — it does not emit flow directions. An optional minimum slope may be imposed across filled flats (an epsilon increment per traversal step) to give routing a defined gradient. An optional fill-depth raster is produced as a QA product: large contiguous fill depths typically mark a road embankment, dam, or culvert the DEM treats as a barrier, and signal that breaching or stream burn-in may be more appropriate than filling.

**NoData auditing.** QEHT inspects the DEM for undeclared NoData — for example a large block of cells at exactly 0.0 while genuine terrain begins far above it, with no NoData value set in the header. Treated as valid terrain, such a block becomes a spurious flat sink that the whole catchment drains into. The audit warns; the Fill algorithm accepts a NoData override so the user can mask it. (This was not hypothetical: it was found on a real project DEM with 11.8% of cells at 0.0 and real terrain starting at 1574 m.)

**Inputs without a CRS (1.0.2).** Every vector input (road, pour points, soil polygons, rainfall zones, catchments, burn log, mapped drainage, crossings, clip layer) and every factor raster must carry a coordinate reference system. A shapefile without its `.prj` is refused rather than reprojected from an unknown CRS, which used to place it nowhere and leave factors empty without an error. Partial factor coverage is reported per factor (`factor_coverage_pct` in the erosion run record); QEHT never fills a missing factor.

**Truncated catchments (1.0.2).** A catchment whose cells touch the raster edge or a NoData area anywhere except around its outlet may extend beyond the DEM, so its area is a lower bound. `truncated` and `truncated_cells` are written for every catchment and the package lists each truncated one as an issue. The usual cause is a DEM clipped too tightly or a border (a road near a national boundary on a country-clipped DEM): extend the DEM upstream and run again.

**Resampling audit (v0.13.1).** A DEM regridded or reprojected with nearest neighbour repeats whole source rows and columns wherever the output grid is finer than the source. The repeats are exact, so they create artificial flats and exactly tied neighbours, and flow routing across them is decided by the flat method rather than the terrain. Fill and D8 flow direction count rows and columns that repeat their neighbour over ≥ 99 % of their overlapping valid cells (constant rows excluded) and warn above 0.2 %. Calibration: nearest-neighbour reprojections showed 0.45–3 %; native and bilinear grids 0 %; whole-metre DEMs (ALOS) have many tied cells but no repeated rows and are not flagged. Note that a FABDEM export at a scale slightly finer than its native 1″ grid (e.g. an Earth Engine export at 0.000269°) repeats about one row and column in 33 — export in the native projection and scale, or resample bilinearly.

**Ties on sloping ground (1.0.2).** Reprojecting with nearest neighbour onto a rotated or shifted grid (geographic to UTM, for example) copies source cells without repeating whole rows or columns, so the row test above misses it. The copies still show as exactly tied neighbours on sloping ground, where a continuous surface has almost none. The audit therefore also counts tied neighbour pairs whose cells both differ from some other neighbour by more than 0.1 m, and warns above 2 % of pairs. Ties inside flat patches (lakes, flattened areas) are not counted. The test runs only when the elevations are continuous or stored in steps of 1 cm or finer; coarser steps make ties of their own and are covered by the precision audit. Checked on FABDEM clips reprojected to UTM: nearest neighbour gave a few per cent of such ties, bilinear and cubic almost none.

**Vertical precision audit (1.0.2).** QEHT reads the storage step of the elevations (`vertical_quantum()`: whole metres for ALOS AW3D30 and SRTM even when stored as float, 1 cm for FABDEM, none after bilinear resampling) and the mean steepest drop from each cell to its lowest neighbour (`mean_steepest_drop()`, the "average drop per pixel"). Gyasi-Agyei et al. (1995) proposed that vertical resolution is adequate for drainage-network extraction when the ratio of the two exceeds 1; Walker and Willgoose (1999) found that condition necessary rather than sufficient and note that the threshold was fixed only to within a factor of ten. `audit_precision()` warns below a ratio of 1 and adds a caution below 10, recommending the flat-method sensitivity output and a floating-point DEM. The message also gives the ratio with the median drop: a few steep slopes can lift the mean of a DEM that is mostly level, and the median shows the typical cell. The mean decides, as in the paper. Prepare DEM, Fill, Flow direction and the pipeline run the audit; Prepare DEM also writes the step, both drops and both ratios to its log.

**Flats after filling (Unreleased).** The audit above has nothing to say about continuous elevations, yet a floating-point DEM of a plain can be as flat after filling as a coarse one: noise makes pits, and filling turns them into flats. When the precision audit gave no warning, Fill and the pipeline therefore count the interior cells of the filled DEM with no lower neighbour (`filled_flat_share()`; cells beside NoData or the grid edge are left out) and add a DEM check from 10 % of them upwards (`audit_filled_flats()`). The 10 % is a review setting, the same as the Flow direction tool's warning on cells without descent, and not a published limit. Lakes and flattened areas count as well.

- Gyasi-Agyei, Y., Willgoose, G., De Troch, F.P. (1995). Effects of vertical resolution and map scale of digital elevation models on geomorphological parameters used in hydrology. *Hydrological Processes* 9(3–4), 363–382. https://doi.org/10.1002/hyp.3360090310
- Walker, J.P., Willgoose, G.R. (1999). On the effect of digital elevation model accuracy on hydrology and geomorphology. *Water Resources Research* 35(7), 2259–2268. https://doi.org/10.1029/1999WR900034

**Flat-method sensitivity (v0.13.1).** Catchment characteristics routes the conditioned DEM with both flat methods and reports each outlet's contributing area under each (`area_barnes_km2`, `area_toward_km2`, `flat_sensitivity_pct`); `flat_sensitive = 1` above a tolerance (default 10 %). A flagged catchment is decided by flats or ties, not terrain, and needs checking against mapped drainage or on site. On Site C (a road project) the check flagged exactly the four crossings on the section built from a nearest-neighbour DEM (areas differing by 40–100 %) and none of the six stable ones; on a bilinear resample it flagged none.

**Moved crossings and flat shares (1.1).** A crossing can fail in two ways under flat routing: its area changes, or the channel itself runs somewhere else so that no stream reaches the crossing point at all. `flat_moved = 1` marks the second case: one method has a stream (at the run's stream threshold) within one cell of the outlet and the other has none. Such a crossing needs its position checked, not only its area. `flat_area_ratio` is the toward / Barnes area. `flat_catch_share_pct` and `flat_lfp_share_pct` give the share of the catchment and of its longest flow path (Barnes routing) on cells with no downhill neighbour after filling, whose direction the flat method chose: a high share means the catchment shape owes more to flat routing than to the terrain.

### 4.2 D8 flow direction

Flow direction selects the neighbour of steepest descent, weighted by distance:

```
S_k = (z_i - z_k) / d_k
```

with `d_k = cellsize` for orthogonal neighbours and `d_k = cellsize·√2` for diagonals. The neighbour with the largest positive `S_k` is chosen. Distance weighting matters: choosing the largest absolute drop instead of the largest drop-per-distance biases routing toward diagonals and changes both flow paths and contributing areas.

Directions are stored internally as indices 0–7 and written in the standard D8 encoding (E=1, SE=2, S=4, SW=8, W=16, NW=32, N=64, NE=128; 0 for sinks and edge outlets). The encoder and decoder are both provided, so a flow-direction grid interchanges with a reference GIS platform's hydrology tools in **both** directions — which is also how QEHT is cross-validated against a trusted production grid.

### 4.3 Tie-breaking

Low-relief DEMs contain many cells with two or more neighbours at equal drop-per-distance. Empirically, on such terrain, this accounts for essentially all off-flat disagreement with the reference toolset. QEHT applies a fixed tie priority, recovered empirically from a reference hydrology toolset's grid:

```
S > W > N > E > SE > SW > NW > NE
```

with a relative tolerance of 1e-6 for treating gradients as tied. Applying this rule raised off-flat agreement with the reference toolset from ~84% to ~91% across four independent windows, with no regression on steep terrain. This is described as an *empirically recovered* interoperability rule, not a proof of the reference platform's undocumented internal behaviour.

### 4.4 Flat resolution

After steepest-descent routing, cells in filled flats have no downhill neighbour. Since v0.13 QEHT provides two methods; Barnes is the default (WP-G benchmark, see `BENCHMARK.md`). Flats that touch the grid edge or NoData drain to it (boundary cells without descent are outlets), as in TauDEM and RichDEM.

**Method A — toward-lower BFS (option; default up to v0.12).** Flat cells are seeded from their outlets and a breadth-first distance is propagated inward; each flat cell routes toward decreasing distance-to-outlet. This is the toward-lower component of the Garbrecht & Martz conceptual approach.

**Method B — Barnes 2014 convergent resolver (default since v0.13).** Barnes' two-gradient method, reproducing his own RichDEM implementation cell for cell (tested against a per-cell port of RichDEM's code and against RichDEM itself on 160 benchmark runs): label each flat from its low edges; build a gradient *away* from high edges and a gradient *toward* low edges; combine them as `flat_mask = 2·toward + (flat_height − away)`; route each flat cell to the same-flat neighbour of lowest combined value; cells on a flat's low edge leave the flat directly (in RichDEM the routed low-edge cells carry the lowest value of all); neighbours are scanned W, NW, N, NE, E, SE, S, SW with cardinal preferred on ties. QEHT adds iteration to convergence — repeating the pass so nested flats drain in hierarchy order, since a flat whose outlet is itself a lower flat can only resolve once that lower flat has drained. The method passes synthetic saddle tests (interior converges to a single outlet, no false sinks, monotonic downstream accumulation) and resolves ~98% of flat cells in two iterations on real terrain.

**History: why toward-lower was the default up to v0.12.** On a flat coastal DEM (34% of cells flat), the canonical Barnes result *disperses* flow and matches the reference toolset's accumulation **less** well than the simpler toward-lower method:

| Method | Stream IoU @1000 | p99 accum (reference 9,071) | cells > 1000 (reference 56,119) |
|---|---|---|---|
| Toward-lower | 0.63 | 6,324 | 51,974 |
| Barnes iterated | 0.19 | 642 | 14,428 |

**Correction (v0.12).** The Barnes figures above were produced with the ≤ 0.11 code, whose outlet rule for local-minimum cells could point two cells at each other (it accepted neighbours assigned earlier in the same pass). The resulting two-cell loops sit on main channels and cut them off from their upstream area — consistent with the collapsed p99 accumulation (642 against 9,071). On a 30 m flat coastal clip the fix raised the largest accumulation from 40,117 to 794,103 cells. The comparison must be repeated with the fixed resolver before any conclusion about Barnes against the reference platform is drawn. Toward-lower was never affected.

**Removed in v0.13 — hybrid.** The WP-G benchmark showed it reproduces Barnes (stream F1 ≥ 0.99 in every stratum); it is no longer offered. `core/flow/flats.resolve_flats(w=…)` keeps the parameter for research. Original description (v0.12): `flat_mask = w·toward + (flat_height − away)`, w > 1. w = 2 is Barnes; as w → ∞ the away term only breaks ties and every cell follows a shortest path to its outlet (tested). A cell only flows to a neighbour with strictly lower flat_mask, so no loop is possible for any w; for w > 1 every cell with toward distance t > 1 has a neighbour at t − 1 whose value is lower by at least w − 1, so only low-edge cells can be local minima, and those exit to lower or pre-routed neighbours. For w ≤ 1 interior false sinks are possible and the value is refused. On a broad coastal flat w changes little (stream IoU vs toward-lower 0.394–0.399 for w = 1.5 … 10⁶, ~44 % of flat cells routed differently from toward-lower at every w): among equally short paths, Barnes' tie rules (same flat, cardinal first) and toward-lower's (first in E, SE, S … order) differ, and that choice dominates on large flats. An optional size switch applies the toward gradient alone to flats below N cells (no seams, tested); with the vectorised code it saves no measurable time.

**WP-G benchmark (v0.13).** 80 stratified random 15 km areas across Kenya (flat, rolling, hilly, mountainous; 20 each), each on ALOS AW3D30 and FABDEM, compared with TauDEM, RichDEM, MAS 1.2.1 and DDM HydroLogic 2.3. Toward-lower and Barnes are not interchangeable (their difference exceeds the TauDEM–RichDEM difference in every stratum); Barnes agrees best with the independent TauDEM (mean stream F1 0.969 vs 0.948; 0.870 vs 0.733 on whole-metre flats). Full design, tables and decision in `BENCHMARK.md`.

**Implementation (v0.12).** The resolvers are vectorised: flat edges by neighbour shifts, flats labelled by union-find with pointer jumping over equal-elevation links, BFS by whole frontiers over a compact adjacency list, assignment in the same neighbour order and tie rules. Toward-lower reproduces v0.8.3 bit for bit; Barnes reproduces it everywhere except the corrected exit cells (tests on random surfaces with plateaus, terraces, filled noise and NoData).

### 4.5 Flow accumulation

Accumulation is a topological traversal of the receiver graph. Each cell's in-degree (number of upstream contributors) is counted; cells of in-degree zero are queued; each cell is popped once, its load passed to its receiver, and the receiver's in-degree decremented and enqueued when it reaches zero. This is O(N) after flow direction is established and uses no recursion (a recursive downstream walk overflows the stack on any real DEM).

By default accumulation follows the standard D8 convention, excluding the cell's own contribution (a ridge cell reads 0). A weight raster may be supplied for contributing area or weighted accumulation. Cells trapped in a cycle — which a valid drainage tree never contains — are reported explicitly rather than silently dropped.

**Validation of the engine in isolation.** Fed the reference platform's own flow-direction grid, QEHT's accumulation reproduces its accumulation raster to **99.31% exact cell agreement** over 9,000,000 cells, with stream IoU of 0.99 / 0.98 / 0.95 at thresholds of 100 / 1000 / 5000 and zero cycles. This isolates the accumulation, thresholding, and Strahler code as correct, and localises all flat-terrain discrepancy to flow direction alone.

### 4.6 Strahler ordering

Strahler order is computed on the *extracted stream network*, not on every DEM cell — these are different quantities and are routinely conflated. A stream cell with no upstream stream cells is order 1; where the maximum upstream order occurs once, it is retained; where two or more equal maxima meet, the order increments. Non-stream cells are 0.

### 4.7 Stream extraction and vectorisation

Streams are extracted by an accumulation threshold, expressible as a cell count or as a contributing area. Area thresholds are preferable in engineering documentation because they are physically interpretable and survive a change of DEM resolution. Vectorisation traces the raster network into polyline **reaches** — one feature per segment between sources, junctions, and outlets — each carrying its Strahler order, length, elevation drop, and slope. This is the same concept as a commercial hydrology toolset's "Drainage Line", not a cell-by-cell polygonisation.

### 4.8 Catchment delineation and pour-point snapping

Catchments are delineated by reverse traversal of the receiver graph from each pour point, in O(N). Pour points are snapped to the drainage network first, because a surveyed culvert or outfall coordinate rarely lands exactly on the DEM-derived channel. Snapping moves each point to the nearest stream cell (ties broken by accumulation), which preserves the tributary it sits on. Validation against a reference hydrology toolset showed that naive snap-to-maximum-accumulation pulls road crossings onto the adjacent trunk stream and inflates catchments by up to 40×; nearest-stream snapping fixed 15 of 16 test catchments.

### 4.9 Longest flow path

The longest flow path is found by propagating cumulative downstream distance upward through the receiver tree, taking the maximum, and walking back down. Distances use true diagonal weighting, so the result is a real planimetric length rather than a cell count. One path is produced per pour point, each bounded by its own catchment, with an option for non-overlapping (local) catchments versus full upstream areas. Length and slope along this path are the direct inputs to the Kirpich, Bransby-Williams, and TRRL time-of-concentration methods.

### 4.10 Catchment and flow-path characteristics

For each catchment the tool reports area, highest/lowest/mean elevation, relief, and two distinct slopes; for each longest flow path it reports length, endpoint elevations, drop, whole-path slope, and 10–85 slope. Both carry `outlet_uid` (Section 5.1).

**Four slope domains, never merged.** `catch_slope_horn` is the mean terrain gradient over every cell by Horn's 3×3 method (the algorithm behind most commercial GIS `Slope` tools), which runoff-coefficient and curve-number tables assume. `catch_relief_ratio` is relief divided by longest-flow-path length. On the Site A catchments these two differ by factors of 1.2 to 4.5; they are not interchangeable and the report must state which was used. Along the flow path, `lfp_slope` is the drop over the whole length and `lfp_slope_1085` the 10–85 slope. Time-of-concentration methods use the flow-path slopes; `catch_relief_ratio` divides by LFP length (a variant of Schumm's basin-length relief ratio) and is reported for morphometry, not as a Tc input. `lfp_drop_m` is the highest minus the lowest raw-DEM elevation on the path; `lfp_z_head_m` / `lfp_z_outlet_m` give the end points and `lfp_nonmonotonic` flags a spike or pit (> 0.5 m) that makes the two differ. The v0.8 names `slope_mean` and `slope_relief_ratio` are written as aliases for one release.

**10–85 slope.** S₁₀₋₈₅ = (z₈₅ − z₁₀) / (L₈₅ − L₁₀), with L₁₀ = 0.10 L and L₈₅ = 0.85 L measured from the outlet upstream along the path, and z interpolated linearly between cell centres at exactly those distances. `lfp_L10_m`, `lfp_L85_m`, `lfp_z10_m` and `lfp_z85_m` are exported so the value can be checked by hand. Up to v0.8.3 the points were measured from the divide (90 % and 15 % from the outlet) with next-cell elevations; on concave profiles that gives a steeper value (median +6 % over 40 longest flow paths on a steep 30 m test area, range −5 % to +24 % relative to the 0.9 value). The test suite includes an analytic concave profile z = a·d² on which the two conventions give exactly 0.95·aL and 1.05·aL.

**Polygons.** Each catchment is traced from its own cell mask (`core/geometry/polygonize.py`), so overlapping full-upstream catchments each keep their full area. The tracer's output is OGC-valid and identical to `gdal.Polygonize` followed by a union (checked on ~3,000 random masks and on real 30 m catchments).

### 4.11 Road crossing candidates

**Alignment.** The road centreline is linearly referenced: chainage = start chainage + planimetric distance along the parts (gaps between parts not counted; optional reverse). Parts are first put in road order: two parts are joined where exactly two part ends meet within 1 m, a part drawn against the others is reversed, and a joined run keeps the direction most of its length was drawn in. Parts that touch nothing, closed rings (two carriageways) and places where three or more parts meet keep the layer order. Moved or reversed parts, gaps and junctions give a warning. Offsets are signed, positive to the left of increasing chainage.

**Intersections.** For every stream cell within the corridor, the D8 link from its centre to its receiver's centre is intersected with the alignment segments (parameter conventions make a link through a shared vertex count once). The D8 network is continuous, so this finds every crossing that intersecting QEHT's stream polylines would find, with no near-miss problem. Per candidate: crossing point and chainage; `crossing_angle_deg` = the acute angle between the flow link and the road (90 = square); `acc_km2` = (accumulation + 1) × cell area at the upstream cell of the link, which is also the outlet cell used later; Strahler order; reach id; `side_in`/`side_out` (L/R of the chainage direction); road azimuth.

**Parallel flow and clusters.** Stream cells with |offset| ≤ corridor half-width are traced downstream into runs (a run stops where it leaves the corridor or joins an earlier run). A connected set of runs with at least one run ≥ the minimum parallel length is a parallel system: its runs are exported as `parallel_reaches`, and every candidate touching it joins one cluster. Candidates closer than the merge distance in chainage are also joined (union-find). In each cluster the candidate with the largest contributing area is `recommended = 1` (decision D3: most downstream).

### 4.12 Burning crossings through embankments

At each crossing the breach runs perpendicular to the road between two points `half_length` either side of the centreline. Each end moves to the lowest valid cell within the search radius **on its own side of the centreline**; the higher end is upstream. Cells on the 8-connected line between the ends are lowered to z = min(z, grade), where the grade falls linearly from the upstream to the downstream end elevation (at least `min_grade` = 1e-4 so the breach drains). Nothing is raised and nothing outside the breach changes. A crossing where no ground stands above the grade (no embankment in the DEM) is reported with 0 cells. On a synthetic valley dammed by a 5 m embankment, burning removes the pond completely and the flow passes through the culvert cell.

### 4.13 Soil parameters and USLE K

**Data.** SOTWIS: `SOTERunitComposition` (NEWSUID → up to ten profiles PRID with shares), `SOTERparameterEstimates` (per profile and depth layer: sand SDTO, silt STPC, clay CLPC %, organic carbon TOTC g/kg, bulk density, coarse fragments vol %, FAO drainage), read with the standard-library `sqlite3`. Per profile, properties are depth-weighted by the overlap of each layer with the chosen interval (default 0–20 cm, decision D6); shallow first layers (e.g. 0–10 cm) are used as they are. SOTWIS missing values (−1) are excluded and component shares renormalised; `share_with_data` records the loss.

**K.** Williams/EPIC per component: K = f_csand · f_cl-si · f_orgc · f_hisand with f_csand = 0.2 + 0.3 exp[−0.0256 SAN (1 − SIL/100)], f_cl-si = (SIL/(CLA+SIL))^0.3, f_orgc = 1 − 0.25C/(C + exp(3.72 − 2.95C)), f_hisand = 1 − 0.7SN1/(SN1 + exp(−5.51 + 22.9SN1)), SN1 = 1 − SAN/100, C = organic carbon %. SI K = 0.1317 × US K. Because the equation is non-linear, K is computed per component and then weighted — not computed from weighted texture. Alternative: Renard et al. (1997) K from the geometric-mean particle diameter. CFRG = exp(−0.053 × rock %) is reported separately.

**Proxies.** USDA texture from the weighted fractions. Hydrologic soil group proxy: A (sand, loamy sand), B (sandy loam, loam, silt loam, silt), C (sandy clay loam), D (clay loams, clays); poorly/very poorly drained → D, imperfectly drained moves A/B to C. It is labelled a proxy wherever it appears.

**Aggregation.** The soil polygons are rasterised on the DEM grid by cell centre (even-odd rule — the default of `gdal.RasterizeLayer`, reproduced exactly on 1.44 million test cells), and each catchment value is the cell-weighted mean over units with data. `soil_coverage_pct` gives the covered share; the values describe that share only.

**Kenya check.** All 397 SOTWIS units give a K (median 0.029, range 0.009–0.051). Over the country's cells the median is 16–20 % above the ESDAC global K rasters with correlation 0.24–0.40; on six steep Rift-valley catchments, 0.026–0.038 against 0.027–0.028 (ESDAC Wischmeier-based). The two products are independent estimates at very different resolutions (1:1 M soil map vs 1 km model); report which one was used.

### 4.14 Erosion indices, RUSLE and erosion along a road

**Indices.** On the raw DEM (filling would zero the slope in depressions): Horn slope β; A_s = (upslope cells + 1)·cell area / cell size (D8 flow width = cell size); SPI = A_s·tan β; TWI = ln(A_s/tan β). tan β is floored at 0.001 inside the indices only; the slope raster is not floored. LS: Moore & Burch (1986) (A_s/22.13)^m·(sin β/0.0896)^1.3 with m = 0.4, or m by percent-slope class (0–1 % 0.2 … > 30 % 0.6, after Renard 1997 and McCool 1987, as in the A14 study); or Desmet & Govers (1996) per cell with McCool m and S. The A14 study used flow accumulation × cell size for A_s; QEHT adds the cell itself so headwater cells are not zero.

**RUSLE.** A = R·K·LS·C·P (t/ha/yr; R in MJ·mm/(ha·h·yr), K in SI). Every factor is a `Factor` with a source and a proxy flag. C from WorldCover is the mean of the A14 study's class ranges (tree 0.001–0.05, shrub 0.01–0.05, grass 0.01–0.15, crop 0.1–0.4, built-up 0.05–0.2, bare 0.4–0.6; water and wetlands from Panagos 2015 / Linard 2014) and is labelled a land-cover proxy. If R, K or C is missing no soil loss is computed and the classes use LS percentiles ("terrain potential").

**Classes.** A scheme is breaks, names and a severity score on a common 1–5 scale, so schemes with four and five classes combine. Shipped: SPI percentiles 50/75/90/97 (relative to the extent, D7) or fixed ln(SPI) 0/5/10 (A14); RUSLE 5/12/25/50 (D7) or 5/10/20/40 t/ha/yr (A14, after Watene et al. 2021); sediment volume 1,000/5,000/15,000 m³/yr. Combined = D7 matrix on the two scores (default: the higher). Class rasters are uint8, NoData 0, with a colour table, an attribute table (value, class, score) and a `.qml`.

**Catchment and crossing blocks.** Gross soil loss = mean A × area; SDR = 0.565·A_km²^−0.125 (FAO, capped at 1); sediment volume = yield × 1000 / bulk density (soil block, else the tool value). At the crossing: ln(SPI) max in the 3×3 outlet window and p50/p90 on the approach channel (up to 10 D8 steps), and composite = 0.4·SPI + 0.3·RUSLE + 0.3·sediment score with levels ≤ 2.0 Low, ≤ 3.0 Moderate, ≤ 4.0 High, else Severe (Akello & Omosa 2025). The test suite reproduces the paper's Table 14 composite scores and levels for all 14 crossings.

**Corridor.** Stations every Δs along the chainage; samples on perpendicular offsets to the half-width each side (nearest cell); per side max and mean of ln(SPI), LS, A and TWI; worst combined score in the buffer; reaches are runs of equal worst score with boundaries half-way between stations, so reach lengths sum to the sampled length.

### 4.15 Alignment ground profile (v0.15)

Stations every Δs (default 10 m) from the start chainage, plus the end. z_dem and z_fill by bilinear interpolation between cell centres (NaN next to NoData); pond depth = max(z_fill − z_dem, 0). Contributing area = largest (accumulation + 1)·cell area within one cell of the station. Stream crossings are the exact intersections of D8 stream links (cell centre to receiver centre, at the stream threshold) with the centreline — the method of 4.11 without a minimum area; each flags the nearest station, which takes the crossing's area if larger and its Strahler order. Longitudinal slope = centred difference of z_dem, one-sided at the ends and within each part of a multi-part alignment. Tested exact on a plane (z, ±2 % with direction, 1.9 % on an oblique line).

### 4.16 Flow-path segments and basin shape (v0.15)

**Segments.** Walking the LFP from the divide, the channel head is the first cell with accumulation ≥ the stream threshold. lfp_overland_m = distance to that cell, lfp_channel_m = the rest (they sum to lfp_length_m); slopes are end-point drops on the raw DEM over each length; lfp_channel_slope_1085 applies 4.10 to the channel part. The overland part is reported as sheet flow up to a cap (default 100 m, TR-55 practice) plus shallow concentrated flow. No channel cell → whole path overland, lfp_no_channel = 1.

**Shape.** perimeter_km from the catchment mask smoothed with a 3×3 mean and contoured at 0.5 by marching squares with interpolation (within ~1 % of a disc's circumference and ~1.5 % of a square's; the cell-edge staircase overstates a round outline by 27 %). form_factor = A/L² (Horton), elongation_ratio = (2/L)√(A/π) (Schumm), circularity_ratio = 4πA/P² (Miller), L = LFP length. drainage_density = channel length along D8 links inside the catchment / A; stream_frequency = links / A with links = sources + confluence cells (Shreve links); max_strahler from the stream-order raster or computed at the threshold.

### 4.17 Soils from any source (v0.15)

Every source is turned into a `SoilGrid`: per-cell sand, silt, clay, organic carbon, bulk density, coarse fragments, K (SI), Dg-K, drainage class and hydrologic soil group on the DEM grid. Unit sources (SOTWIS / SOTER database, polygon attributes or user-named fields, polygons + CSV, unit raster + CSV) paint each unit's description — K still computed per component, then weighted — onto its cells; the catchment block is then identical to 4.13 (tested field by field). Texture rasters give per-cell values with K, texture and HSG proxy computed per cell (vectorised versions of the 4.13 functions, tested equal on 5,000 random textures). SoilGrids 2.0 values are divided by ISRIC's factors (sand/silt/clay g/kg ÷ 10 → %, soc dg/kg ÷ 100 → %, bdod cg/cm³ ÷ 100 → g/cm³, cfvo ‰ ÷ 10 → vol %); depth layers are weighted by their overlap with the chosen interval, per cell over the layers present. Overrides: a hydrologic soil group raster (HYSOGs250m codes 1–4 = A–D, 11–14 = dual groups counted as D, 255 NoData) or polygon field replaces the proxy where known; a K raster or field replaces the computed K where finite. The catchment block adds soil_hsg (largest share), hsg_pct_a…d, hsg_pct_dual, soil_hsg_source and usle_k_source.

### 4.18 Curve number and Rational C (v0.15)

Per cell, land cover (WorldCover, nearest-neighbour onto the DEM grid) × HSG (4.17) → CN (AMC II) from a lookup: by default USDA TR-55 (1986) Table 2-2 with each WorldCover class matched to one cover (tree → woods, shrub → brush, grass → pasture/grassland/range, crop → row crops straight row, built-up → commercial 85 % impervious, bare → fallow bare soil, water → 100; wetland, mangroves, snow and moss have no default), for the chosen condition (fair/good/poor; row crops have no 'fair' row and use 'good'). The match is a proxy and is flagged in `runoff_json`; a user CSV (class, A, B, C, D) replaces it. cn_ii is the cell mean over cells with a CN (cn_coverage_pct reports the rest); cn_export converts it to AMC I or III with CN_I = 4.2CN/(10 − 0.058CN), CN_III = 23CN/(10 + 0.13CN) (Chow, Maidment & Mays 1988). Rational C works the same way from a user lookup only. Land-cover shares are given whenever a land-cover raster is.

### 4.19 STI, deposition at crossings, channel slopes (v0.15)

**STI** (sediment transport capacity index, Moore & Wilson 1992) = (A_s/22.13)^0.6 (sin β/0.0896)^1.3 — the 4.14 LS form with m = 0.6 (tested identical) — on overland cells only, channels NoData and A_s capped at 100 m. A relative indicator; never used in soil loss, classes or the composite.

**Deposition indicator.** The main stem upstream of a crossing is followed by taking, at each cell, the donor with the largest accumulation. On channel cells, median SPI over 0–100 m (near) and 100–500 m (far) upstream; ero_dep_ratio = near / far; below 0.7 deposition-prone, above 1.3 scour-prone (editable). Both reach slopes (drop / length) are exported, because over a short reach the ratio is mostly the slope break — unless the area grows fast along it, which the ratio then includes. Null with a note when the channel upstream is shorter than 90 % of the far distance.

**Channel slopes.** ch_slope_us along the main stem upstream and ch_slope_ds along the D8 receivers downstream, each over 200 m (or less at the divide or grid edge, reported in ch_len_us_m / ch_len_ds_m), from raw-DEM end-point elevations.

### 4.19a Side-drain siltation indicator (v0.20, STI R3)

Stations every `step` m of chainage, as in the corridor sampler (4.14). For station i with point p_i and left unit normal n_i (left looking up-chainage, the sign of the alignment's signed offset), the cells containing p_i ± o n_i for o = offset_step … half_width (10 … 50 m) are sampled on each side. The road strip is the set of cells touched by the centreline offset by −r … +r (r = 5 m) at quarter-cell spacing; strip cells are the road and are not sampled. A sampled cell is kept when its D8 receiver chain reaches a strip cell within ⌈half_width / cell⌉ + 1 steps without entering a channel cell (the erosion folder's channel mask) or leaving the grid. Each kept cell counts once per station and side.

Per station and side: sti_p50 and sti_p90 are the 50th and 90th percentiles (linear interpolation) of the overland STI (4.19) over the kept cells with a value, and n is their count; both are NULL when n = 0. The class breaks B₅₀, B₇₅, B₉₀ are the percentiles of every station sti_p90 in the corridor, both sides pooled, so the classes are relative to the corridor and unchanged when all STI values are scaled: low (v ≤ B₅₀), moderate (≤ B₇₅), high (≤ B₉₀), very high (> B₉₀). siltation = 1 where the class is high or very high and |slope_long_pct| < 1 % (the A1 longitudinal ground slope, centred difference of the raw DEM profile, joined at the nearest profile station); NULL without a slope or a class.

Reaches are the corridor sampler's runs of equal worst erosion score. Per reach and side: sti_p90 is the 90th percentile and sti_max the maximum of the station sti_p90 values in the reach, sti_class its class against the corridor breaks, and siltation_len the summed station spacing (half-way bounds) of flagged stations.

The indicator screens where a side drain is likely to silt; it does not size the drain or estimate a sediment load, and it is kept out of the erosion classes, RUSLE and the composite score (advisory rule R4).

### 4.20 Drainage coverage check (v0.16)

From the alignment profile (4.15). **Missing crossings:** stations with stream = 1 and area ≥ the minimum (default the stream threshold) merged within 30 m into one point at the largest area; uncovered when no existing crossing lies within 50 m of chainage and none has its outlet on the same drainage line: the same cell after snapping, or within 50 m along the D8 path up- or downstream with no side inflow of at least the minimum area joining in between. Uncovered points that snap to one cell are one crossing. The package builds each uncovered point as a proposed crossing (snapped within 2 cells to the stream) with the full pipeline (4.8–4.19), IDs P001… gapless along the chainage, `nearest_uid` / `nearest_m` recorded. **Sags:** local minima of the profile smoothed by a 30 m moving average whose prominence (the lower of the highest smoothed ground on each side before the profile drops below the minimum again) is ≥ 0.3 m, with no stream station or crossing within 50 m. On the filled DEM the centreline cells are raised 1,000 m (diagonal gaps closed; wall removed within one cell of existing and stream crossings) and D8 is computed without refilling; the sag area on each side is the largest accumulation among pit cells (no receiver) within two cells of a point 1.5 cells off the centreline. Sags of ≥ 0.05 km² become proposed crossings delineated on that walled routing. **Flat stretches:** runs of stations with |longitudinal slope| and the steeper cross-fall over 100 m both below 0.5 %, boundaries half-way between stations, ≥ 300 m long.

### 4.21 Rainfall zone, mean annual rainfall and R estimate (v0.17)

**Zones.** The zone polygons are rasterised on the DEM grid by the cell-centre rule (as the soil map; where polygons overlap the later one wins), polygons with the same name forming one zone. Per catchment, each zone's share is its cell count over the cells covered by any zone; `rain_zone` is the largest, ties going to the name that sorts first (case-insensitive), so the result does not depend on the order of the layer. `rain_zone_coverage_pct` is the covered share of the catchment.

**Mean annual rainfall.** Resampled bilinearly to the DEM grid; `map_mm` is the mean over cells with data. A raster whose 99.5th percentile is below 20 mm/yr (mm/day or a monthly mean), above 13,000 mm/yr (tenths of mm or a NoData problem) or with negative values is refused; below 100 mm/yr gives a warning.

**R estimate.** Per cell from the rainfall P (mm/yr), then the catchment mean (R is not linear in P, so this differs from R of the mean P):

- Renard & Freimund (1994): R = 0.0483 P^1.61 for P ≤ 850 mm, R = 587.8 − 1.219 P + 0.004105 P² above (the branches meet within 0.2 % at 850 mm);
- Lo et al. (1985): R = 38.46 + 3.48 P;

in MJ mm ha⁻¹ h⁻¹ yr⁻¹. Neither was derived in East Africa. The value is labelled an estimate in `rusle_r_method`, `rainfall_json` and, when the erosion tool uses it, the factor basis "estimate from rainfall".

### 4.22 One-click pipeline and run report (v0.17)

The pipeline runs the standalone tools as child algorithms with the parameters below, so it introduces no numerical code of its own: Fill (min slope 0) → D8 (chosen flat method) → accumulation → streams (threshold = km² ÷ cell area, rounded) → crossing candidates (with a road and no crossing layer) → Burn crossings and the four routing steps again on the burned DEM (when asked) → stream polylines → Erosion indices (channel threshold = stream threshold; R from the R raster, else the value, else the rainfall estimate) → Build design hydrology package (snap 5 cells to the stream threshold for pour points; candidates keep their outlets; road, coverage check, soils, CN, rainfall, erosion folder and burn log passed through). After the package, the flat-method sensitivity (4.4, v0.13.1) is computed at every crossing outlet on the filled DEM. The package layers are copied to `layers/` with in-process GDAL `VectorTranslate`, the tables to `tables/`, and the characteristics table and report are built from the package.

The **characteristics table** joins crossings, catchments and flow paths on `outlet_uid` (core columns always; groups for flow-path segments, channel slopes, channel section, flat check, soils, CN, rainfall, shape and erosion when at least one crossing has a value) and orders rows by chainage when present. The **run report** reads `qeht_run_metadata` and the layers only. Both are pure Python (`core/report`).

### 4.23 Floodplain width indicator (v0.18, A4)

At crossings whose contributing area (acc_at_outlet_km2) is at least the limit (10 km²) and that have a chainage, from the alignment profile (4.15; raw DEM, bilinear, stations every 10 m): z_bed is the lowest z_dem_m within 50 m of the crossing's chainage, at station i₀. For each Δz in 0.5, 1, 2 m the run of stations around i₀ with z ≤ z_bed + Δz is extended both ways; each end is interpolated linearly between the last station inside and the first outside, so a linear bank is measured exactly (a trapezoid with a 40 m floor and 1:20 banks gives 60 / 80 / 120 m). A NoData station or the end of the profile stops the run, and fp_note says the width is a lower bound.

HAND (Rennó et al. 2008; Nobre et al. 2011) is z minus the elevation of the first stream cell (accumulation ≥ the stream threshold) on the cell's D8 path, computed for the whole grid by pointer jumping (each pass doubles the path length followed, so a path of n cells takes log₂ n passes); cells whose path ends without reaching a stream are NoData. HAND is read at the station's cell, and the same contiguous run is taken with HAND ≤ Δz around the station of least HAND within 50 m. HAND follows the drainage, so on a valley that slopes along the road the two methods differ; report both.

### 4.24 Raster quicklooks (v0.18, A6)

Each raster is downsampled by the integer factor k = ⌈long side / limit⌉: classified rasters take the cell nearest each block centre (class values preserved), continuous ones the mean of the block's finite cells. Classified rasters are coloured from their GDAL colour table (the same colours as their .qml) with their category names in the legend; flow accumulation uses a blue ramp on log₁₀(1 + cells) from 0 to the maximum; STI a yellow–red ramp over the 2nd–98th percentile; the relief is a hypsometric tint (2nd–98th percentile of elevation) multiplied by 0.35 + 0.65 × hillshade (Horn, azimuth 315°, altitude 45°). The PNG is RGBA with NoData transparent. The world file holds the pixel size and the centre of the upper-left pixel of the downsampled grid.

### 4.25 Approach-channel cross-sections (v0.19, F5)

For every crossing (existing and proposed) at outlet cell (r, c):

1. **Location.** Follow the D8 receivers from the outlet, adding the cell width or the cell diagonal per step, until the distance reaches `dist_m` (30 m); the walk stops early at the grid edge, NoData or a cell with no receiver, and `xs_dist_m` is the distance reached. The section centre is the centre of that cell.
2. **Direction.** The flow vector runs from the centre of the cell k = 2 steps upstream on the walked path to the cell 2 steps further down the receivers (whatever exists of them). The transect direction is the flow vector turned 90° clockwise, so offsets are positive on the right looking downstream.
3. **Transect.** Stations s = −h … +h (h = 150 m) every Δs = half a cell; z(s) is the raw DEM, bilinear between cell centres (4.15), NaN outside the grid or next to NoData.
4. **Bed.** z_bed is the lowest z within one cell of the centre (ties to the station nearest the centre), at station i₀.
5. **Bank tops.** Walking outward from i₀ on each side, at station j the slope behind, g_b = (z_j − z_{j−n}) / |s_j − s_{j−n}|, uses the station n = 2 cells / Δs towards the bed (not past i₀), and the slope ahead, g_a = (z_{j+n} − z_j) / |s_{j+n} − s_j|, the station n outward. Station j is a break when g_b ≥ S_b and (g_a < S_b or g_a < 0.5 g_b), with S_b = 0.05 (1:20). The bank top is the station with the largest g_b − g_a in the first contiguous run of breaks; looking at the drop rather than the first break puts it on the corner of a trapezoid exactly instead of half a baseline early. No break before the end of the transect (or NoData) means no bank on that side.
6. **Bank-full.** d = min(z_top,L, z_top,R) − z_bed over the banks found. The width is the contiguous run around i₀ with z ≤ z_bed + d, its ends interpolated linearly between the last station inside and the first outside (`run_width`, 4.23). The same run at z_bed + 0.5, 1 and 2 m gives `xs_w_*`. A run that reaches NoData or the grid edge is a lower bound and lowers the quality; one that reaches the planned transect end is a lower bound and is noted.
7. **Side slopes.** On each side, the samples with z_bed + 0.01 d < z ≤ z_top (z_top = z_bed + 1 m without a bank) are fitted by least squares as |s − s_i₀| = a + m z; m is the side slope H:V.
8. **Quality.** low: no bank on either side, or a bank-full width under 3 cells (a sub-grid channel). medium: a bank on one side only, or the walk, the bank search or a width cut by NoData or the grid edge. high: otherwise.

On the analytic test channel (1 m grid; 6 m bed, 1:2 banks 2 m high, 1:20 floodplain) the bed level, the 14 m bank-full width, the 2 m depth and the 2.0 side slopes are exact; on the same channel running NE–SW the widths agree within a station step except at the bank-top corner, which bilinear interpolation rounds off across the diagonal (0.5 m on a 14 m width). A single-cell notch on a 10 m grid returns a 20 m bilinear V and quality low.

The method is terrain only. On a 30 m DEM a channel narrower than about three cells is not resolved, and the first break of slope is often the valley shoulder: a bank-full depth of several metres means the valley, not the channel bank, was found. Use survey where available. Fields `xs_*` on crossings, layer `xs_transects`, metadata `xs_params_json`.

### 4.26 Prepare DEM for hydrology (v0.21, F9)

`gdal.BuildVRT` builds an in-memory mosaic of the tiles, which must share one CRS. When a NoData override is given, it is the source NoData of the mosaic and of the warp. The target CRS is either the user's (geographic CRSs are refused) or automatic: the extent centre (of the clip when given, else of the mosaic) is transformed to WGS 84 longitude λ and latitude φ, and

- zone = ⌊(λ + 180) / 6⌋ + 1, with zone 32 for 56° ≤ φ < 64° and 3° ≤ λ < 12° (Norway), and zones 31, 33, 35 and 37 for 72° ≤ φ ≤ 84° and λ in [0, 9), [9, 21), [21, 33) and [33, 42) (Svalbard);
- EPSG 32600 + zone north of the equator, 32700 + zone south of it;
- UPS North (EPSG:32661) for φ > 84° and UPS South (EPSG:32761) for φ < −80°.

When the four corners of the extent fall in different zones, the log says so; the centre's zone is used.

The default cell size is max(Δλ · m_λ(φ), Δφ · m_φ(φ)) rounded to 0.1 m for a geographic input, where m_λ and m_φ are the WGS 84 lengths of a degree at the centre latitude (series in cos 2φ, cos 4φ …). For a projected input it is the input cell size. The clip bounds are transformed to the target CRS with densified edges (21 points per side) and widened by the buffer. `gdal.Warp` then writes float32 with NoData −9999, `targetAlignedPixels` and the chosen resampling (bilinear or cubic; nearest is refused).

`audit_nodata` and `audit_resampling` (§4.4, 0.13.1) run on the mosaic (a central window of 16 Mcells when larger) and on the output. The native-grid estimate is the input cell divided by (1 − share of repeated rows or columns). On an input with partial repeats it is a lower bound. The output carries the tags `QEHT_DEM_SOURCE` and `QEHT_DEM_PREP`.

### 4.27 Time of concentration (v0.22, F10)

All five methods are computed for each crossing with a flow path. A method missing an input is NULL with the reason in `tc_note`.

- **Kirpich (1940):** Tc = 0.0195 L^0.77 S^−0.385 min, with L = lfp_length_m and S = lfp_slope_1085 (m/m). This is the metric form of 0.0078 L_ft^0.77 S^−0.385 (they agree within 0.5 %).
- **Kerby (1959) + Kirpich:** t_ov = 1.44 (L_ov N)^0.467 S_ov^−0.235 min on lfp_overland_m and lfp_overland_slope, plus Kirpich on lfp_channel_m and lfp_channel_slope. This is the metric form of 0.83 (L_ft N / √S)^0.467 (within 1 %). N is the length-weighted lookup value of the land-cover classes along the overland part of the flow path (from the divide). It defaults to a PROXY matched to WorldCover: built-up 0.02, bare 0.10, crop 0.20, grass and shrub 0.40, tree 0.60; water, wetland, snow and moss have no value.
- **SCS / NRCS lag (NEH 630 ch. 15):** lag = ℓ^0.8 (S + 1)^0.7 / (1900 Y^0.5) h, with ℓ the flow-path length in feet, S = 1000 / CN − 10 (in) with CN = cn_ii, and Y = 100 × catch_slope_horn (%). Tc = lag / 0.6.
- **TR-55 (1986)**, three segments:
  - **sheet:** T = 0.007 (n L)^0.8 / (P2^0.5 s^0.4) h, with L = min(lfp_overland_m, 30 m) in feet, P2 in inches and s = lfp_overland_slope. The sheet n defaults to a PROXY from TR-55 Table 3-1: tree 0.40, shrub 0.24, grass 0.15, crop 0.06, built-up and bare 0.011.
  - **shallow concentrated:** the rest of the overland length at V = 16.1345 s^0.5 ft/s (unpaved).
  - **channel:** lfp_channel_m at Manning V = R^(2/3) s^(1/2) / n, with s = lfp_channel_slope and n = 0.035 by default. A and P come from the F5 transect below the bank-full level, integrated trapezoidally with the partly wet end segments cut at the water line. For the F5 test trapezoid this gives A = 20 m² and P = 6 + 2√20 m.
  - P2 is a user value, or a raster averaged along the flow path; there is no default.
- **Bransby-Williams:** Tc = 14.6 L / (A^0.1 S^0.2) min, with L in km, A in km² and S = 1000 × lfp_slope_1085 (m/km).

**Flags.** Each method's `tc_*_flag` is `within`, `outside: <which limit>` or, for Bransby-Williams, `rural catchments`. The limits:

- Kirpich (1940; Tennessee data): A 0.004–0.45 km², slope 3–10 %;
- SCS lag (NEH 630 ch. 15): A ≤ 8 km², CN 50–95;
- Kerby (1959): overland length ≤ 365 m;
- TR-55: sheet flow ≤ 30 m, enforced by the cap; the flag is `outside` when the channel section has low quality.

The ranges and sources are written to `tc_params_json`. QEHT reports every method and does not choose one.

### 4.28 KMZ and XLSX exports (v0.23, F11)

**KMZ.** KML 2.2 (`doc.kml`) and its images in a zip. The processing layer builds an OSR transformation from the package CRS to EPSG:4326 (traditional GIS axis order) and passes it to `core/report/kmz.py`, which never reprojects. Every text value is XML-escaped; balloon HTML sits in CDATA with `]]>` split.

- **Icons:** circle, square, diamond and triangle, drawn with NumPy (4× supersampling, dark outline, white halo) and written as PNG. Each icon has a normal and a highlight style in a StyleMap.
- **Catchments:** a MultiGeometry of a label point and the polygons, with holes as inner rings. The label point is the centroid of the largest ring, or the midpoint of a chord through it when the centroid falls outside.
- **Kilometre posts:** interpolated along the stored road geometry from `chainage_from_m`.
- **Relief overlay:** a `gx:LatLonQuad` from the quicklook's four corners, so the projected grid's rotation against north is kept.
- **Legend and title block:** ScreenOverlays drawn with matplotlib (Agg) when it is installed.

**XLSX.** A minimal SpreadsheetML writer (`core/report/xlsx.py`) without openpyxl:

- **Parts:** `[Content_Types].xml`, the relationships, `workbook.xml`, `styles.xml` (bold white header on navy, italic grey units row, one cell style per number format) and one worksheet per sheet.
- **Cells:** inline strings with XML-illegal control characters removed, numbers, booleans, and no cell for NULL.
- **Sheets:** frozen panes and column widths; sheet names are cleaned of `[]*?/\:` and cut to 31 characters.

The column order is `core/report/xlsx_layout.py`: (field, source layer, header, unit, number format) per column, joined on `outlet_uid` and sorted by chainage.

### 4.29 Check against mapped drainage (v0.24, F12)

The mapped lines are transformed to the DEM CRS. The comparison streams S are the cells with accumulation ≥ A_c / cell area, where A_c is the comparison threshold. Agreement is tested on cell centres:

- **M:** the cells touched by the mapped lines, sampled every quarter cell.
- **M_t and S_t:** M and S dilated by a disk of radius t (all cells whose centre lies within t of a marked cell centre).

The scores:

- **Precision:** P = Σ ℓ(S ∩ M_t) / Σ ℓ(S), where ℓ is each cell's D8 link length to its receiver.
- **Recall:** R = Σ w(samples in S_t) / Σ w(samples), with the mapped lines sampled every half cell and each sample weighted by half the length of its two neighbouring segments. Only samples on valid DEM cells count.
- **F1** = 2PR / (P + R).

Per catchment the same sums run over the cells of the catchment polygon, rasterised by the cell-centre rule in a window around it.

For each crossing, the distance from the outlet to every mapped polyline is computed exactly (point to segment), with these rules:

- **Agrees** (`map_agrees` = 1) when the distance is at most t.
- **Disagrees** (`map_agrees` = 0) up to 1 km.
- **Empty** (NULL) beyond 1 km, or when acc_at_outlet_km2 < A_c.

Mapped lines are intersected with the alignment (the coverage-check intersection, §4.20). An intersection whose chainage is more than 50 m from every crossing is a `mapped_river_uncovered` finding.

**Divergence reaches.** A divergence head is a stream cell outside M_t whose D8 donor is a stream cell inside M_t. From each head, largest accumulation first, the receivers are followed while the cells stay outside M_t and are not yet used. A run of at least `min_cells` cells is a reach. Its length is the sum of its D8 links, its area is the head's (accumulation + 1) × cell area, and `rejoins` = 1 when it ends on an agreeing cell.

### 4.30 Corridor auto-clip (v0.25, F13)

The coarse factor is the smallest k with ⌈R/k⌉⌈C/k⌉ ≤ the cell limit (4 × 10⁶). The coarse grid z_c(i, j) = min over the k × k block of the valid full-resolution cells (NaN for a block with none). Taking the minimum keeps every valley floor, so no channel is lost to averaging.

The coarse grid is filled (priority flood) and routed with D8 (Barnes). The road cells are the coarse cells touched by the centreline offset by ±200 m, sampled at a third of a coarse cell. A cell drains to the road when its receiver chain reaches a road cell. This is found for the whole grid by pointer jumping, as for HAND (§4.23). The kept set (road cells and everything draining to them) is dilated by ⌈margin / coarse cell⌉ + 2 cells (square, separable), and its bounding box is converted to full-resolution rows and columns, clamped to the grid. In mask mode, full-resolution cells outside the dilated set become NoData.

The window is read with `gdal.Translate` (`srcWin`), written as float32 with NoData −9999 and tagged `QEHT_AUTOCLIP` (window, k, buffer, margin, mode, memory estimate). In the design hydrology package, a catchment gets `clip_edge` = 1 when one of its cells lies on the grid edge or is 8-adjacent to a NoData cell. The flag is NULL when the raw DEM carries no clip tag.

On the test grid (600 × 500 cells, k = 5) the clipped run gives exactly the unclipped areas at every road crossing. A window that removes the top of the catchments flags all of them.

### 4.31 Land-cover scenarios and the Modeler example (v0.26, F14 / F16)

The scenario raster is warped to the DEM grid by nearest neighbour and becomes a second `RunoffInputs` with the baseline's hydrologic soil groups, condition, AMC and CN / C lookups. Per catchment the block is computed as for the baseline (§4.18):

- d_cn = cn_ii_scn − cn_ii;
- d_rational_c = rational_c_scn − rational_c.

With an erosion folder, C_scn comes from the WorldCover → C lookup of the erosion tool. Since A = R K LS C P, the scenario soil loss is A_scn = A · C_scn / C per cell, for cells with C > 0. Its mean, and the difference from the baseline mean over the same cells, are reported. When the baseline C came from another source (a C raster or a value), `scenario_json` records it, because the change then also reflects the change of source.

`examples/qeht_corridor.model3` is a `QgsProcessingModelAlgorithm` written by `tools/dev/build_model.py`:

- six children (filldepressions, flowdirection with Barnes, flowaccumulation, streamnetwork, crossingcandidates, buildheasexchange);
- model inputs `dem`, `road` and `threshold`;
- one output, `design_hydrology_package`.

The smoke test loads it from the file and runs it.

### 4.32 DEM-error sensitivity (v0.27, F15)

**Error field.** White noise w ~ N(0, 1) is generated on the grid padded by ⌈3L/cell⌉ + 1 cells. It is convolved by FFT with k(r) = exp(−2r²/L²), with r in cells over the periodic distances, and divided by √Σk², so the field has unit variance. It is then cropped and multiplied by σ. The autocorrelation of a field made with a Gaussian kernel is the kernel convolved with itself, here exp(−r²/L²): 1/e at the correlation length L. On a 200 × 200 test grid with σ = 2.5 m and L = 5 cells, the sample standard deviation is within 5 % of σ, and the correlations at L, 2L and 3L are 0.37, 0.02 and −0.01 (theory e⁻¹, e⁻⁴, ≈ 0).

**Per realisation.** z + e is filled, routed with D8 (Barnes) and accumulated. The streams are the cells with accumulation ≥ the stream threshold. Each crossing's fixed pour point is snapped to the nearest stream cell within the snap radius; with none in reach the outlet is "lost". The catchment, longest flow path, 10–85 slope (outlet-referenced) and Kirpich Tc are computed as in the deterministic run (§4.9–4.10, §4.27), on the perturbed DEM.

**Statistics.** Over the realisations where the outlet kept its stream:

- P10, P50 and P90 (linear percentiles) and the coefficient of variation (standard deviation / mean);
- unc_lost_pct = lost realisations / N;
- unc_switch_pct = realisations with |A − A_det| > 0.25 A_det, divided by N, where A_det is the deterministic area.

A crossing whose pour point has no stream within the snap radius on the deterministic DEM (for example a proposed sag crossing below the stream threshold) is not assessed: its percentiles, CVs and unc_switch_pct are NULL and unc_note says so. A realisation that does find a stream there has snapped to another channel, and its values would describe that channel. unc_lost_pct is still reported.

**Threads (1.2).** Realisations are independent. The fields are drawn in order from one `numpy.random.Generator`, and the routing runs in a thread pool with at most *w* realisations in memory at once, so the results do not depend on *w*. The default is *w* = min(8, cores − 1), reduced so that *w* × 250 bytes × cells stays within half the free memory.

With σ = 0 every percentile equals the deterministic value, and a fixed seed repeats exactly. A steep V valley gives an area CV of about 3 %, almost all of it the snapped outlet moving one cell along the channel. A plateau that can drain to either of two valleys gives about 26 %.

**Presets.**

- **AW3D30, σ = 4.4 m:** Tadono et al. (2016) report 4.40 m RMSE at 5,121 check points.
- **FABDEM, σ = 2.5 m:** Hawker et al. (2022, *Environ. Res. Lett.* 17, 024016) give the mean absolute error by land cover, 1.12 m in built-up areas and 2.88 m in forests, against LiDAR and ICESat. That is about 1.4–3.6 m RMSE for Gaussian errors (RMSE ≈ 1.25 MAE). The 2.5 m mid-range value is labelled an ESTIMATE.

Neither preset is applied silently.

---

### 4.33 Review register, crossing sheets, sensitivity and fill depressions (1.2)

**Depressions.** The depth is d = z_filled − z, floored at 0, on the DEM the fill ran on (the burned DEM when burning is on). Cells with d > 0.01 m are joined into 8-connected components with union-find. The 1 cm floor stops the gradient a minimum-slope fill leaves on flats from merging separate depressions. For each component the tool reports:

- the cell count and area;
- max d and mean d;
- the volume, Σd × cell area;
- the deepest cell.

Components shallower than the listing depth (0.5 m by default) are dropped, and at most 5,000 are kept, deepest first.

With a road, the distance to the centreline is taken from the component's edge cells (at most 4,000 sampled), less half a cell diagonal. The chainage and the nearest crossing (by chainage) come from the deepest cell. The flags are:

- **deep_at_road:** max d ≥ the flag depth (1 m) and the distance ≤ the road half-width (15 m);
- **deep_near_road:** max d ≥ the flag depth and the distance ≤ 100 m.

Polygons come from the catchment tracer (§4.10, `core/geometry/polygonize.py`), so each area equals cells × cell area.

**Register.** The register is built from the package and the pipeline's warnings, DEM audit, flat-method check and depressions; nothing is recalculated. Its rules:

| Severity | Finding | Condition |
|---|---|---|
| high | truncated catchment | `truncated` = 1 |
| high | catchment on the clip edge | `clip_edge` = 1 |
| high | channel moves with the flat method | `flat_moved`, input crossings; the evidence says where the channel went when the sensitivity table was run |
| high | deep fill against the road, no crossing near | deep_at_road and the nearest crossing is more than 100 m away by chainage, or there is none; and the fill is deeper than one storage step of the DEM. On a whole-metre DEM a 1 m fill can be rounding alone, so it is listed as medium |
| medium | flat-method area change | `flat_sensitive` (more than 10 %) |
| medium | unstable under DEM error | `unc_switch_pct` > 0 or `unc_lost_pct` > 0 |
| medium | outlet off mapped drainage | `map_agrees` = 0 |
| medium | other deep fills at or near the road | flagged, not listed as high |
| medium | area depends on snap radius or threshold | a snap or threshold variant changes the area by more than 25 % or loses the stream |
| medium | structure size would probably change (screening) | `size_change` = 1 for any variant of the sensitivity table |
| medium | DEM checks | each DEM audit warning |
| low | far snap | `snap_dist_m` > 2.5 cells |
| low | Tc outside calibration | more than half of the Tc methods with a value are flagged outside |
| low | rising flow path | `lfp_nonmonotonic` |
| low | no USLE K | a soil dataset was given and `usle_k` is NULL |
| info | proposed crossing; other run warnings | |
| info | proposed crossing with a channel under one flat method only | `flat_moved` at a crossing QEHT proposed at a sag or flat stretch, where no channel is expected |

Pipeline warnings already covered per crossing are not repeated. Rows are sorted by severity, chainage and crossing, then numbered R-001 onwards.

**Sensitivity.** The run's flat method is routed (or its flow direction is read), and so is the other method. Accumulation and the longest upstream flow length come from one topological pass each (§4.32, `upstream_lengths`).

- **Crossings:** proposed crossings are left out, because the coverage check delineates them against the embankment.
- **Base:** the run's outlet cell, with area = (accumulation + 1) × cell area and the longest flow length arriving there. This equals the package.
- **Variants:** the snap-radius variants (⌊r/2⌋ with a minimum of 1, and 2r with a minimum of 2) and the threshold variants (T/2 and 2T) snap the input point to the nearest stream cell within the radius, as in §4.8. When snapping the input point with the run's own radius and threshold does not land on the run's outlet, the crossing was kept at a stored cell (a reviewed road-crossing candidate, a relinked package) and these variants start from the outlet instead; up to 1.2 they started from the input point and reported a change that no setting caused (1.3). The flat-method variant snaps the run's outlet onto the other method's streams, within the run's radius (at least 1 cell).
- **Per variant:** d = 100 (v − v_base) / v_base for area and flow path. The outlet has moved when the snapped cell is more than one cell (Chebyshev) from the base outlet. The outlet is lost when no stream is in reach.
- **DEM error:** P10 and P90 are copied from `unc_area_*` and `unc_lfp_*`.
- **Size change (Unreleased):** `size_change` = 1 when v / v_base ≥ 1.6 or ≤ 1/1.6 for the area (+60 % or −37.5 %). It is a screening label for "a structure sized on this area would probably be another size", on area alone: no design flow or structure is calculated, and a value just under the limit is not a clearance.
- **Where the channel went (Unreleased):** when the outlet moved or was lost, the table gives the variant's stream cell within 150 m of the base outlet (at least its 8 neighbours) whose area is closest to the base, |ln(A / A_base)| smallest, with its distance and area (`channel_dist_m`, `channel_area_km2`). A match close to the base area says the same channel runs beside the crossing; a poor match, or none, says the water goes elsewhere.
- **Summary:** max |d| over the variants with the factor behind it, and the variants that would change the size (`sens_size_change`, `sens_size_factors`).

**Reuse of routings (1.3).** The pipeline passes the run's own flow direction to the flat-method check, and the other method's routing from the check to the sensitivity table, so each flat method is routed once per run instead of up to three times. The results are unchanged.

**Sheets.** There is one HTML section per crossing, with a page break after each. The plan is framed on the crossing's catchment, flow path and outlet (at least 200 m wide, plus a margin) and clipped to the frame. A sensitivity table is shown when one is passed in. The Barnes and toward-lower areas on the sheet are the largest within one cell of the outlet (a 3×3 window, §4.1), so they can differ slightly from the catchment area; the sheet says so.

### 4.34 Change report: two packages compared (Unreleased)

`core/review/changes.py` reads two packages and recalculates nothing. Both must be in the same CRS; otherwise the tool stops.

**Position.** A crossing's position is the point on its own package's road at `chainage_m`. Without a road or a chainage it is the input point.

**Distance.** When both positions lie within the matching distance of the road (the new package's, or the old one's when the new one has none), the distance between them is the larger of the straight distance and the difference in chainage on that road. Two crossings on the two legs of a hairpin are therefore not matched. In every other case it is the straight distance.

**Matching.** All pairs within the matching distance (100 m by default) are sorted by distance and accepted one to one, closest first. Equal distances are settled by position and ID, so the order of the crossings in the files has no effect. A pair is `ambiguous` when either crossing had another one within the matching distance, and `other_uids` names them. IDs are never used for matching, because sequential IDs shift as soon as a crossing is added.

**Classes.** For a matched pair, in this order:

- **moved:** the outlets are more than one cell apart in x or y (the larger cell size of the two runs);
- **changed:** not moved, and the area, longest flow path, 10–85 slope, Kirpich Tc or AMC II curve number differs by more than the given percentage of the old value (25 % by default, the cut the review register uses for the sensitivity variants);
- **unchanged:** everything else.

`size_change` = 1 when A_new / A_old ≥ 1.6 or ≤ 1/1.6. It is a screening label on area alone. The matching distance, the percentage and the ratio are review settings, not design criteria.

**Context.** The report lists every metadata key that differs, with the JSON settings compared entry by entry, whether the DEM checksums agree (unknown when one run did not record it), and the largest distance of a vertex of one road from the other road. A catchment cut off by the DEM edge in either run is noted, because its area is a lower bound.

## 5. Data handling and interoperability

- **Rasters** are read and written through the GDAL Python bindings directly. Rotated or skewed grids are rejected, because D8 assumes a north-up grid and silently accepting a rotated one produces plausible-looking but wrong directions.
- **Vectorisation** uses `gdal.Polygonize()` in-process — the call the standard workflow reaches by shelling out to `gdal_polygonize.exe`. No external executable is launched.
- **Flow-direction interchange** works in both directions via the standard D8 encoding, so a reference hydrology toolset's grid can be ingested and a QEHT grid exported.
- **CRS** is carried with each raster and pour points are reprojected into the DEM CRS as needed.

### 5.1 Design hydrology package (schema `qeht-heas-1`)

"Build design hydrology package" (named "Build HEAS exchange package" up to 0.14; algorithm id `buildheasexchange` unchanged) writes one GeoPackage per run with `crossings` (snapped outlets), `catchments` and `flowpaths`, plus two attribute tables: `qeht_run_metadata` (key/value provenance: QEHT version, run time, CRS, cell size, DEM path and SHA-256, user-declared DEM source, conditioning and flat method, stream threshold, snap radius and strategy, catchment mode, ID scheme, full parameter set) and `qeht_field_dictionary` (field, type, unit, meaning, method, HEAS target, plain-language downstream use and HEAS field name for every field, including the optional layers — the file documents itself). HEAS, a separate design tool, imports the package directly; it is not required.

- **Linking.** Every feature carries `outlet_uid`, identical across the three layers for one crossing, plus `crossing_id`/`catchment_id`/`flowpath_id` (default = `outlet_uid`), `link_method` (`pour_point`), `link_confidence` (1.0) and `link_note`. IDs come from a chosen pour-point attribute or are sequential with a prefix, numbered downstream-first (largest contributing area = 001) or in layer order. Empty or duplicate IDs, and two pour points snapping to the same cell, stop the run with a list. `outlet_id` (feature id) is kept for backward compatibility and is not stable.
- **CRS.** A projected, metric CRS is required; a geographic DEM is refused before any computation.
- **Values.** Missing values are NULL, never 0. `acc_at_outlet_km2` is read from the accumulation raster ((accumulation + 1) × cell area) and equals `area_km2` for full catchments — a built-in QA check.
- **Renumber and relink (5.2).** After crossings are deleted, moved or added in a package, "Renumber and relink exchange package" writes a new package: unmoved crossings keep their outlet cell, moved/added ones are snapped; crossings are ordered by chainage (recomputed from the road for moved/added points) or downstream-first; IDs are re-issued gaplessly with the package's prefix; catchments and flow paths are recomputed; `renumber_log` lists old → new (`unchanged`, `renumbered`, `new`, `deleted`, and `moved_m`). IDs are only re-issued when this tool is run.
- **v0.17 additions (additive).** Catchments: `rain_zone`, `rain_zone_pct`, `rain_zones_json`, `rain_zone_coverage_pct`, `map_mm`, `map_coverage_pct`, `map_dataset`, `rusle_r`, `rusle_r_method`. Metadata: `rainfall_json`. The golden fixture was regenerated after `golden_diff` showed no existing value changed.
- **v0.18 additions (additive).** Crossings: the eleven `fp_*` fields (4.23). Table `rasters` (4.24). Metadata: `fp_params_json`, `quicklook_params_json`.
- **Evolution.** New fields may be added under `qeht-heas-1`; renaming or removing a field requires `qeht-heas-2`. The validator (also used by the tool after writing) rejects unknown major versions and checks that every catchment and flow path refers to an existing crossing.
- **Erosion block (v0.14).** With an erosion folder, catchments carry `ero_*` soil loss, LS, ln(SPI), K/C/P, class shares, SDR and sediment fields and crossings carry `ero_*` ln(SPI), local terrain, class and impact fields; `erosion_json` in the metadata records the mode, factor sources and proxy flags, schemes, weights and SDR model. Additive under `qeht-heas-1`.
- **Burn log (v0.14).** Give the breach log from "Burn crossings through embankments" and the package stores it as layer `burn_log`; `conditioning` appends a summary (breaches cut, volume) to the user-declared text and `conditioning_burn` holds it on its own.
- **v0.15 additions (all additive).** Crossings: ch_slope_us/ds and lengths; with an erosion folder ero_sti_local and the deposition indicator. Catchments: shape and network indices, HSG shares and sources, curve number / Rational C / land-cover block. Flow paths: overland / channel segments. Layer `alignment_profile` with a road alignment. Metadata: alignment_source, alignment_step_m, sheet_cap_m, channel_slope_m, soil_hsg_source, soil_k_source, runoff_json. The golden fixture was regenerated; no existing value changed.
- **Structure on site (1.3, additive).** Crossings: `structure_on_site` (yes / no / unknown) and `structure_ref`, read from the input layer's `on_site` / `site_ref` (or `structure_on_site` / `structure_ref`, or fields chosen in the tool) and normalised by `site_status()` in `core/interop/heas_exchange.py`; anything not recognisably yes or no is `unknown`. `status` keeps its values (`existing` = an input crossing of the run, `proposed` = found by the coverage check) and never implied a structure on the ground; reports now label it *input* / *proposed by QEHT*. Crossing candidates carry empty `on_site` (`unknown`) and `site_ref` columns for the review. Relink carries both fields.
- **Road layers.** When built from a candidate layer, the package also holds `crossing_candidates` (every candidate, the audit trail) and, when a road is given, `road_alignment`. The crossings keep each candidate's outlet cell (no snapping), carry `chainage_m`, and are numbered along the chainage. Metadata records `crossing_source` and `chainage_start_m`.
- **Implementation.** The file is written with the Python standard library (`sqlite3`, `struct`), so it is identical on every platform and testable without GDAL; the test suite validates it with GDAL's GeoPackage validator. `tests/fixtures/golden_exchange.gpkg` (synthetic DEM, three crossings: two nested on one valley, one on a tributary) is the shared contract fixture: QEHT asserts it reproduces the same attributes, HEAS asserts it imports with no field mapping.

---

## 6. Validation record

QEHT is validated at three levels.

**Level 1 — synthetic analytic DEMs.** 28 pure-Python suites with 768 checks at 1.3.0, runnable on bare Python with NumPy (`tests/test_*.py`). They cover D8 encoding, distance weighting, fill spill levels, accumulation and catchments on analytic surfaces, the 10–85 conventions on an analytic profile, the slope domains, the polygon tracer, the v0.8.3 reference implementations (bit for bit), Barnes against a per-cell port of RichDEM, road crossings and burning, soils and USLE K, curve numbers, rainfall, erosion against the A14 study's tables, channel sections, Tc, the exports, mapped drainage, auto-clip, scenarios and the DEM-error field, and the package against its golden fixture.

**QGIS 4.4 native tools (1.3).** On the 80 benchmark tiles, the native Wang & Liu fill and Flow direction agree with QEHT on sloping ground (stream F1 0.97–0.996) and part on flats (F1 0.79–0.96 by DEM); details in BENCHMARK.md.

**QGIS level.** `tests/qgis_smoke.py` runs every Processing tool through `processing.run()` on the example DEM and checks outputs, `outlet_uid` consistency and the package (92 checks). `tests/qgis_e2e.py` runs the pipeline on a synthetic road site with known structure (25 checks). GitHub Actions runs both on QGIS 3.44.16, 4.2.3 and 4.4.0 for every pull request.

**Level 3 — reference hydrology toolset production output (Site A, steep).** 718×775 cells, EPSG:21037, 16 road-crossing pour points with reference catchments and longest flow paths. Catchment area median ratio 1.009 (15/16 within ±30%), longest-flow-path length median ratio 0.999 (15/16 within ±20%), best individual match 0.05%, zero flow-direction cycles. Cell-by-cell on an aligned grid, flow direction agrees with the reference toolset on 98.5%.

**Flat-terrain benchmark (Site B, coastal).** 34%-flat coastal DEM. Same-grid flow-direction agreement 88%; the residual is concentrated in flats and is a genuine algorithmic difference (Section 4.4). Accumulation validated in isolation to 99.31% exact against the reference platform (Section 4.5).

The two datasets bound the expected accuracy: near-exact on moderate-to-steep terrain, and a documented, quantified flat-terrain difference concentrated entirely in flow-direction assignment over flats.

---

## 7. Known limitations

- **No tiling.** The whole grid is processed in memory. Measured peaks for the v0.12 core (bytes per cell, plus ~24 resident): fill 44, flow direction 119 (toward) / 165 (Barnes), accumulation, Strahler, catchment and longest flow path ~82. Every tool reports its estimate before running and warns when it approaches the free RAM; clip to the catchment plus a buffer when it does — results inside the clip are unchanged.
- **Flat terrain.** On very flat terrain QEHT's toward-lower option reproduced the commercial reference platform's output to a stream IoU of ~0.6 (Site B; to be repeated with the fixed Barnes default). This is inherent to the algorithmic difference in Section 4.4, not a defect. For flat coastal catchments where the last increment matters, a reference-platform flow-direction grid can be ingested and QEHT's accumulation, catchment, and characteristics tools run on top of it.
- **Flat method depends on the DEM.** On whole-metre DEMs (ALOS) half the cells of flat terrain can be flat and the method changes the network; on floating-point DEMs (FABDEM) flats are ~1 % of cells and it matters little.
- **Single-threaded.** No parallelism. Since v0.12 the core is vectorised NumPy (fill, direction, flats, accumulation, Strahler, delineation, longest flow path, snapping), 3.6–5.4× faster end to end on 1-megapixel clips.

---

## 8. Release

QEHT 1.0 is the first stable release (`experimental=False`). The plugin zip holds the plugin folder `qeht/` without the tests, the development tools and the user guide (`tests/`, `tools/`, `docs/`), which stay in the repository. The example DEM (`examples/example_dem.tif`) is synthetic, made by `tools/dev/make_example_dem.py`, and the user guide's demonstration data by `tools/guide/make_demo_site.py`; neither describes a real place.

## 9. Citation

See `CITATION.cff`. In brief: Akello, E. QEHT: QGIS Engineering Hydrology Toolkit, version 1.2.0, GPL-2.0-or-later, https://github.com/EdmondAkello/qeht.

## 10. Licence

GNU General Public License v2 or later. See `LICENSE`.
