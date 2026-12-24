# -*- coding: utf-8 -*-
"""1.2 review tools: fill-depression table, review register, crossing sheets.
Bare Python + NumPy, no QGIS, no GDAL.

    python -m qeht.tests.test_review
"""

import csv
import os
import sys
import tempfile

import numpy as np

from .test_interop import synthetic_run, UTM37S_WKT
from ..core.interop.heas_exchange import write_exchange
from ..core.network.alignment import Alignment
from ..core.conditioning.fill import fill_depressions
from ..core.review.depressions import (depression_table, label_depressions, fill_depth,
                                       FLAG_AT_ROAD, FLAG_NEAR_ROAD)
from ..core.review.register import build_register, register_counts, write_register_csv
from ..core.review.sheets import build_sheets, alignment_from_package

FAILURES = []


def check(name, condition, detail=""):
    print(f"  [{'PASS' if condition else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))
    if not condition:
        FAILURES.append(name)


def _pits():
    """Tilted 80 x 100 plane (10 m cells) with three pits and a road along row 40."""
    rows, cols, cs = 80, 100, 10.0
    r, c = np.mgrid[0:rows, 0:cols]
    dem = 100.0 + 0.02 * cs * r + 0.005 * cs * c
    dem[38:41, 20:24] -= 3.0          # A: 3 m pit on the road (rows 38-40)
    dem[50:52, 60:62] -= 1.5          # B: 1.5 m pit 100-120 m off the road
    dem[10:12, 80:82] -= 0.3          # C: shallow pit, far away
    dem[70, 5] -= 2.0                 # D: deep single-cell pit, far from the road
    valid = np.ones(dem.shape, bool)
    gt = (500000.0, cs, 0.0, 9900000.0, 0.0, -cs)
    filled, _, _ = fill_depressions(dem, valid, cell_width=cs, cell_height=cs)
    y = gt[3] - 39.5 * cs
    road = Alignment([[(gt[0], y), (gt[0] + cols * cs, y)]], start_chainage=1000.0)
    return dem, filled, valid, gt, road


def test_depressions():
    print("\n1. Fill-depression table")
    dem, filled, valid, gt, road = _pits()
    depth = fill_depth(dem, filled, valid)
    labels, n = label_depressions(depth)
    check("four separate depressions labelled (8-connected)", n == 4, f"n={n}")
    rows, _, summ = depression_table(dem, filled, valid, gt, alignment=road,
                                     crossings=[("X001", 1220.0), ("X002", 1900.0)],
                                     min_depth=0.5, deep_m=1.0, near_m=150.0)
    check("min depth drops the 0.3 m pit", len(rows) == 3 and summ["reported"] == 3,
          str([round(r["max_depth_m"], 2) for r in rows]))
    a = rows[0]
    check("deepest first; A (12 cells) filled 2.5-3 m (spill on the tilted plane)",
          a["cells"] == 12 and 2.5 <= a["max_depth_m"] <= 3.0, f"{a['max_depth_m']:.2f}")
    check("area = cells x cell area", a["area_m2"] == a["cells"] * 100.0 and a["cells"] == 12)
    check("volume = sum of depth x cell area",
          abs(a["volume_m3"] - float(depth[38:41, 20:24].sum()) * 100.0) < 1e-6)
    check("A touches the road and is flagged deep_at_road",
          a["touches_road"] == 1 and a["flag"] == FLAG_AT_ROAD)
    check("A chainage from the deepest cell (start 1000)", 1195 <= a["chainage_m"] <= 1245,
          f"{a['chainage_m']:.0f}")
    check("A nearest crossing X001 within ~25 m of chainage",
          a["nearest_uid"] == "X001" and a["nearest_ch_dist_m"] < 30, str(a["nearest_ch_dist_m"]))
    b = next(r for r in rows if r["cells"] == 4)
    check("B 100+ m off the road is deep_near_road with near 150 m",
          b["flag"] == FLAG_NEAR_ROAD and 90 <= b["dist_road_m"] <= 125, f"{b['dist_road_m']:.1f}")
    d = next(r for r in rows if r["cells"] == 1)
    check("D far from the road is not flagged", d["flag"] == "" and d["dist_road_m"] > 150)
    check("polygons traced, area matches", abs(sum(
        abs(sum(x0 * y1 - x1 * y0 for (x0, y0), (x1, y1) in zip(ring, ring[1:]))) / 2
        for poly in a["_geom"] for ring in poly[:1]) - a["area_m2"]) < 1e-6)
    rows2, _, _ = depression_table(dem, filled, valid, gt, min_depth=0.5)
    check("no road: no distances or flags", all(r["dist_road_m"] is None and r["flag"] == ""
                                                for r in rows2))
    flat = np.where(valid, 100.0, np.nan)
    rows3, _, s3 = depression_table(flat, flat, valid, gt)
    check("no depressions: empty table", rows3 == [] and s3["depressions"] == 0)
    rows4, _, s4 = depression_table(dem, filled, valid, gt, alignment=road, min_depth=0.5,
                                    max_rows=1, with_polygons=False)
    check("max_rows keeps the deepest; polygons optional",
          len(rows4) == 1 and "_geom" not in rows4[0] and s4["reported"] == 1)
    return rows


def _package(path, with_road=True, truncate=False):
    (cr, ca, fp, issues, id_info), g = synthetic_run()
    for k, (_, a) in enumerate(cr):
        a["chainage_m"] = [300.0, 100.0, 200.0][k]
    for k, (_, a) in enumerate(ca):        # the synthetic surface reaches its edges
        a["truncated"] = int(truncate and k == 0)
        a["truncated_cells"] = 7 if truncate and k == 0 else 0
    cr[1][1]["unc_switch_pct"] = 20.0
    cr[1][1]["unc_lost_pct"] = 0.0
    cr[2][1]["map_agrees"] = 0
    cr[2][1]["map_river_dist_m"] = 140.0
    gt = g["gt"]
    extra = []
    if with_road:
        y = gt[3] - 40 * 10.0
        extra.append(("road_alignment", "LINESTRING",
                      [("part", "int"), ("chainage_from_m", "real"), ("chainage_to_m", "real")],
                      [([(gt[0], y), (gt[0] + 500.0, y)],
                        {"part": 1, "chainage_from_m": 50.0, "chainage_to_m": 550.0})],
                      "Road alignment used for chainage"))
    md = dict(id_info, dem_path="synthetic", raw_dem_path="synthetic", dem_sha256="",
              dem_source="synthetic", flat_method="barnes", stream_threshold_km2="0.01",
              stream_threshold_cells="100", snap_radius_cells="3",
              cell_size_m="10 x 10", qeht_version="test")
    write_exchange(path, cr, ca, fp, md, UTM37S_WKT, crs_name="WGS 84 / UTM zone 37S",
                   extra_layers=extra)
    return path, {a["outlet_uid"]: a["chainage_m"] for _, a in cr}


def test_register(dep_rows):
    print("\n2. Review register")
    tmp = tempfile.mkdtemp()
    pkg, ch = _package(os.path.join(tmp, "p.gpkg"), truncate=True)
    uids = sorted(ch)
    flat = {uids[0]: {"flat_sensitive": True, "flat_sensitivity_pct": 14.0,
                      "area_barnes_km2": 0.2, "area_toward_km2": 0.23},
            uids[1]: {"flat_moved": True, "area_barnes_km2": 0.1, "area_toward_km2": 0.02}}
    extra = {"flat_check": flat, "dem_audit": ["Vertical step 1 m: whole-metre elevations."],
             "warnings": ["DEM check: Vertical step 1 m: whole-metre elevations.",
                          "2 crossing(s) change area by more than 10 % between the two flat "
                          "methods: X001", "Exports failed: test"]}
    reg = build_register(pkg, extra, depressions=dep_rows, near_m=100.0)
    ids = [r["finding_id"] for r in reg]
    check("IDs R-001.. in order, unique", ids == [f"R-{i:03d}" for i in range(1, len(reg) + 1)])
    st = [r for r in reg if r["category"] == "structure"]
    check("1.3: input crossings without a structure-on-site record: one info line",
          len(st) == 1 and st[0]["severity"] == "info" and "input crossing" in st[0]["evidence"],
          str(st))
    sev = [r["severity"] for r in reg]
    check("sorted by severity", sev == sorted(sev, key=["high", "medium", "low", "info"].index), str(sev))
    cats = {(r["category"], r["outlet_uid"]) for r in reg}
    trunc_uid = next(u for u in uids if any(r["category"] == "catchment" and r["outlet_uid"] == u
                                            for r in reg))
    check("truncated catchment is high", any(r["category"] == "catchment" and r["severity"] == "high"
                                             for r in reg), trunc_uid)
    check("flat_moved high, flat_sensitive medium",
          ("flat routing", uids[1]) in cats and ("flat routing", uids[0]) in cats
          and next(r for r in reg if r["category"] == "flat routing"
                   and r["outlet_uid"] == uids[1])["severity"] == "high")
    check("uncertainty switching listed", any(r["category"] == "DEM uncertainty" for r in reg))
    check("mapped drainage disagreement listed",
          any(r["category"] == "mapped drainage" and "140 m" in r["evidence"] for r in reg))
    check("DEM audit listed once (log copy dropped)",
          sum(1 for r in reg if "whole-metre" in r["evidence"]) == 1)
    check("flat warning not duplicated as a run note",
          not any(r["category"] == "run" and "flat methods" in r["evidence"] for r in reg))
    check("other warnings kept as info", any(r["category"] == "run" and r["severity"] == "info"
                                             and "Exports failed" in r["evidence"] for r in reg))
    fills = [r for r in reg if r["category"] == "fill"]
    check("flagged depressions listed (2 of 3)", len(fills) == 2, str(len(fills)))
    check("status open, response empty", all(r["status"] == "open" and r["response"] == "" for r in reg))
    far = os.path.join(tmp, "far.gpkg")
    _package(far)
    import sqlite3
    con = sqlite3.connect(far)
    con.execute("UPDATE crossings SET snap_dist_m = 24.0 WHERE outlet_uid = ?", (uids[0],))
    con.execute("UPDATE crossings SET snap_dist_m = 26.0 WHERE outlet_uid = ?", (uids[1],))
    con.commit()
    con.close()
    snaps = [r for r in build_register(far, {}) if r["category"] == "outlet"]
    check("far snap: listed above 2.5 cells (cell size recorded as '10 x 10')",
          [r["outlet_uid"] for r in snaps] == [uids[1]] and "2.6 cells" in snaps[0]["evidence"], str(snaps))
    n = register_counts(reg)
    check("counts add up", sum(n.values()) == len(reg), str(n))
    out = write_register_csv(reg, os.path.join(tmp, "reg.csv"))
    with open(out, encoding="utf-8-sig") as f:
        back = list(csv.DictReader(f))
    check("CSV round trip", len(back) == len(reg) and back[0]["finding_id"] == "R-001")
    pkg2, _ = _package(os.path.join(tmp, "p2.gpkg"))
    reg2 = build_register(pkg2, {})
    check("clean package: only the planted unc / map findings (+ the structure-record note)",
          {r["category"] for r in reg2} == {"DEM uncertainty", "mapped drainage", "structure"}, str(reg2))
    return pkg, reg, flat


def test_sheets(pkg, reg, flat, dep_rows):
    print("\n3. Crossing sheets")
    al = alignment_from_package(pkg)
    check("alignment rebuilt from the package with its start chainage",
          al is not None and abs(al.start_chainage - 50.0) < 1e-9 and abs(al.length - 500.0) < 1e-9)
    uids = sorted({r["outlet_uid"] for r in reg if r["outlet_uid"]})
    sens = {uids[0]: [{"factor": "snap radius", "setting": "10 cells", "area_km2": 0.21,
                       "d_area_pct": 5.0, "lfp_length_m": 900.0, "d_lfp_pct": 1.0,
                       "outlet_moved": False}]}
    html = build_sheets(pkg, reg, {"flat_check": flat, "sensitivity": sens}, dep_rows, title="T & <x>")
    check("one sheet per crossing", html.count("<section class='sheet'>") == 3)
    check("one plan per crossing", html.count("<svg") == 3)
    check("register findings shown with their IDs", all(r["finding_id"] in html for r in reg
                                                        if r["outlet_uid"]))
    check("sensitivity table rendered", "snap radius" in html and "Sensitivity" in html)
    check("title escaped", "T &amp; &lt;x&gt;" in html and "<x>" not in html)
    check("chainage order (100, 200, 300)",
          html.index("chainage 100") < html.index("chainage 200") < html.index("chainage 300"))
    check("sign-off box on every sheet", html.count("Reviewer, date") == 3)
    tmp = tempfile.mkdtemp()
    pkg2, _ = _package(os.path.join(tmp, "nr.gpkg"), with_road=False)
    check("no road: alignment None, sheets still build",
          alignment_from_package(pkg2) is None and "<section class='sheet'>" in build_sheets(pkg2))


def test_sensitivity():
    print("\n4. Per-crossing sensitivity")
    from ..core.review.sensitivity import (crossing_sensitivity, package_inputs, by_uid,
                                           write_csv, SENSITIVITY_FIELDS)
    (cr, _, _, _, _), g = synthetic_run()
    cs = g["cs"]
    filled, _, _ = fill_depressions(g["dem"], g["valid"], cell_width=cs, cell_height=cs)
    gt = g["gt"]
    rc = [(int((a["input_y"] - gt[3]) // gt[5]), int((a["input_x"] - gt[0]) // gt[1])) for _, a in cr]
    uids = [a["outlet_uid"] for _, a in cr]
    rows, summ = crossing_sensitivity(filled, g["valid"], cs, cs, rc, uids, threshold_cells=100,
                                      snap_cells=3, flat_method="toward")
    check("base + 5 variants per crossing", len(rows) == 6 * len(uids)
          and [r["factor"] for r in rows[:6]] == ["base", "flat method", "snap radius", "snap radius",
                                                    "stream threshold", "stream threshold"])
    base = {r["outlet_uid"]: r for r in rows if r["factor"] == "base"}
    pkg_area = {a["outlet_uid"]: a["acc_at_outlet_km2"] for _, a in cr}
    check("base reproduces the package's outlet area (same snap and threshold)",
          all(abs(base[u]["area_km2"] - pkg_area[u]) < 1e-9 for u in uids),
          str([(round(base[u]["area_km2"], 4), round(pkg_area[u], 4)) for u in uids]))
    check("base lengths positive, changes 0", all(base[u]["lfp_length_m"] > 0
                                                  and base[u]["d_area_pct"] == 0 for u in uids))
    rows2, _ = crossing_sensitivity(filled, g["valid"], cs, cs, rc, uids, 100, 3, "toward",
                                    base_direction=g["direction"])
    check("passing the run's directions gives the same table",
          [(r["area_km2"], r["lfp_length_m"]) for r in rows2]
          == [(r["area_km2"], r["lfp_length_m"]) for r in rows])
    check("every change is relative to its base", all(
        r["d_area_pct"] is None or abs(r["d_area_pct"] - 100 * (r["area_km2"] - base[r["outlet_uid"]]["area_km2"])
                                       / base[r["outlet_uid"]]["area_km2"]) < 1e-9 for r in rows))
    check("summary: one row per crossing, worst factor named", len(summ) == 3 and all(
        s["sens_max_area_pct"] is not None and s["sens_area_factor"] for s in summ))
    err = {uids[0]: {"p10": (base[uids[0]]["area_km2"] * 0.8, 500.0), "p90": (base[uids[0]]["area_km2"] * 1.3, 700.0)}}
    rows3, summ3 = crossing_sensitivity(filled, g["valid"], cs, cs, rc, uids, 100, 3, "toward",
                                        dem_error=err)
    de = [r for r in rows3 if r["factor"] == "DEM error"]
    check("DEM error P10/P90 copied as rows (-20 %, +30 %)", len(de) == 2 and
          abs(de[0]["d_area_pct"] + 20) < 1e-6 and abs(de[1]["d_area_pct"] - 30) < 1e-6)
    check("DEM error can be the worst factor", summ3[0]["sens_max_area_pct"] >= 30 - 1e-6
          or summ3[0]["sens_max_area_pct"] > 30)
    far = [(5, 5)]
    rows4, s4 = crossing_sensitivity(filled, g["valid"], cs, cs, far, ["Z"], 100, 1, "toward")
    check("an input point far from any stream is lost, not measured",
          rows4[0]["outlet_lost"] == 1 and rows4[0]["area_km2"] is None)
    tmp = tempfile.mkdtemp()
    pkg, _ = _package(os.path.join(tmp, "s.gpkg"))
    u2, rc2, st, er, orc2 = package_inputs(pkg, gt, g["dem"].shape)
    check("package inputs: input cells, run settings", len(u2) == 3 and st["snap_cells"] == 3
          and st["threshold_cells"] == 100 and st["flat_method"] == "barnes" and len(orc2) == 3, str(st))
    fake = {uids[1]: [{"factor": "snap radius", "setting": "6 cells", "d_area_pct": 140.0,
                       "outlet_moved": 1, "outlet_lost": 0},
                      {"factor": "flat method", "setting": "barnes", "d_area_pct": 90.0,
                       "outlet_moved": 0, "outlet_lost": 0}]}
    reg = build_register(pkg, {"sensitivity": fake})
    sr = [r for r in reg if r["category"] == "sensitivity"]
    check("register: snap / threshold change over 25 % is a medium finding; flat row left "
          "to the flat check", len(sr) == 1 and sr[0]["severity"] == "medium"
          and "+140 %" in sr[0]["evidence"] and "flat" not in sr[0]["evidence"], str(sr))
    out = write_csv(rows, os.path.join(tmp, "sens.csv"))
    with open(out, encoding="utf-8-sig") as f:
        back = list(csv.DictReader(f))
    ob = [(int((a["outlet_y"] - gt[3]) // gt[5]), int((a["outlet_x"] - gt[0]) // gt[1])) for _, a in cr]
    rows5, _ = crossing_sensitivity(filled, g["valid"], cs, cs, rc, uids, 100, 3, "toward",
                                    outlets_rc=ob)
    b5 = {r["outlet_uid"]: r for r in rows5 if r["factor"] == "base"}
    check("with the run's outlets the base is measured there (= package area)",
          all(abs(b5[u]["area_km2"] - pkg_area[u]) < 1e-9 for u in uids)
          and all(r["setting"].startswith("run outlet") for r in b5.values()))
    # a crossing kept at a stored cell (a reviewed candidate): its input point is a few cells
    # off the outlet, so re-snapping it lands elsewhere. Variants must start from the outlet.
    off = [(r + 2, c + 2) for r, c in ob]
    rows6, _ = crossing_sensitivity(filled, g["valid"], cs, cs, off, uids, 100, 3, "toward",
                                    outlets_rc=ob)
    same = [r for r in rows6 if r["factor"] == "snap radius" and r["setting"] == "6 cells"
            or r["factor"] == "stream threshold" and r["setting"] == "50 cells"]
    check("stored-cell crossings: variants start from the run's outlet (no change a setting did "
          "not cause)", same and all(r["d_area_pct"] == 0 and r["outlet_moved"] == 0 for r in same),
          str([(r["outlet_uid"], r["setting"], r["d_area_pct"]) for r in same]))
    check("CSV long table round trip", len(back) == len(rows)
          and list(back[0]) == [k for k, _ in SENSITIVITY_FIELDS])
    html = build_sheets(pkg, reg, {"sensitivity": by_uid(rows)})
    check("sheets show the sensitivity rows", html.count("<h3>Sensitivity</h3>") == 3)


def _two_channels(n=41, cs=30.0):
    """A plane falling south with two parallel channels: 20 columns drain to column 10, more
    ground to column 13; a crossing on column 10 at row 30."""
    r, c = np.mgrid[0:n, 0:n]
    z = 200.0 - 0.5 * r + 0.3 * np.minimum(np.abs(c - 10), np.abs(c - 13))
    return z, np.ones(z.shape, bool), cs


def test_size_and_channel():
    print("\n5. Size-change screening and where the channel went")
    from ..core.review.sensitivity import (crossing_sensitivity, size_would_change, _Routing,
                                           channel_note, SIZE_RATIO, SUMMARY_FIELDS)
    check("size screening: 1.6 and 1/1.6 change it, 1.59 and 0.63 do not",
          [size_would_change(a, 10.0) for a in (16.0, 6.25, 15.9, 6.3, 10.0)] == [1, 1, 0, 0, 0]
          and SIZE_RATIO == 1.6)
    check("size screening: no area or no base gives no answer",
          size_would_change(None, 1.0) is None and size_would_change(1.0, None) is None
          and size_would_change(1.0, 0.0) is None)
    z, valid, cs = _two_channels()
    rt = _Routing(z, valid, cs, cs, "toward")
    k = cs * cs / 1e6
    a10, a13 = (float(rt.acc[30, col]) + 1 for col in (10, 13))
    check("test surface: two channels of different size at row 30", a13 > 1.6 * a10 > 30, f"{a10} {a13}")
    # with the crossing between them, the target area decides which channel is reported
    d1 = rt.nearest_channel((30, 11), 100, cs, cs, k, a10 * k)
    d2 = rt.nearest_channel((30, 11), 100, cs, cs, k, a13 * k)
    check("the channel with the closest area is reported, not the nearest one",
          abs(d1[1] - a10 * k) < 1e-9 and abs(d2[1] - a13 * k) < 1e-9
          and abs(d1[0] - cs) < 1e-9 and abs(d2[0] - 2 * cs) < 1e-9, f"{d1} {d2}")
    check("nothing within the radius: no channel",
          rt.nearest_channel((30, 30), 100, cs, cs, k, a10 * k) is None)
    check("radius is a distance, not a square: 150 m at 30 m cells stops at 5 cells",
          rt.nearest_channel((30, 18), 100, cs, cs, k, a13 * k) == (150.0, float(rt.acc[30, 13] + 1) * k)
          and rt.nearest_channel((30, 19), 100, cs, cs, k, a13 * k) is None)
    # input point between the channels, run outlet on column 10: a larger radius must not
    # change the snapped channel here, a high threshold loses the small one
    err = {"A": {"p10": (a10 * k * 0.6, 100.0), "p90": (a10 * k * 1.2, 120.0)}}
    rows, summ = crossing_sensitivity(z, valid, cs, cs, [(30, 10)], ["A"], a10 * 0.75, 2, "toward",
                                      dem_error=err, outlets_rc=[(30, 10)])
    by = {(r["factor"], r["setting"]): r for r in rows}
    hi = by[("stream threshold", f"{a10 * 1.5:g} cells")]
    check("raising the threshold moves the crossing to the larger channel, and its size changes",
          (hi["outlet_lost"] or hi["outlet_moved"]) and (hi["outlet_lost"] or hi["size_change"] == 1),
          str(hi))
    # one cell upstream on the larger channel its area is closer to the base: 3 columns, 1 row away
    check("the moved or lost row says where the channel is",
          abs(hi["channel_dist_m"] - cs * 10 ** 0.5) < 1e-9
          and abs(hi["channel_area_km2"] - (float(rt.acc[29, 13]) + 1) * k) < 1e-9
          and "95 m" in channel_note(hi), str(hi))
    check("rows that did not move carry no channel",
          all(r["channel_dist_m"] is None for r in rows if not (r["outlet_moved"] or r["outlet_lost"])))
    check("DEM-error rows are screened too: P10 at -40 % changes the size, P90 at +20 % does not",
          by[("DEM error", "P10")]["size_change"] == 1 and by[("DEM error", "P90")]["size_change"] == 0)
    s = summ[0]
    check("summary names the variants that change the size", s["sens_size_change"] == 1
          and "DEM error (P10)" in s["sens_size_factors"] and "P90" not in s["sens_size_factors"]
          and set(s) == {k for k, _ in SUMMARY_FIELDS}, str(s))
    tmp = tempfile.mkdtemp()
    pkg, ch = _package(os.path.join(tmp, "z.gpkg"))
    uid = sorted(ch)[0]
    sens = {uid: [r for r in rows if r["factor"] != "base"]}
    flat = {uid: {"flat_moved": 1, "area_barnes_km2": 0.1, "area_toward_km2": 0.02}}
    sens[uid][0].update(outlet_moved=1, channel_dist_m=60.0, channel_area_km2=0.123)
    reg = build_register(pkg, {"sensitivity": sens, "flat_check": flat})
    ds = [r for r in reg if r["category"] == "design size"]
    check("register: one medium design-size finding, labelled screening",
          len(ds) == 1 and ds[0]["severity"] == "medium" and "screening" in ds[0]["finding"]
          and "-40 %" in ds[0]["evidence"], str(ds))
    fm = next(r for r in reg if r["category"] == "flat routing")
    check("register: the moved-channel finding says where the channel went",
          fm["severity"] == "high" and "60 m from the outlet" in fm["evidence"], fm["evidence"])
    html = build_sheets(pkg, reg, {"flat_check": flat, "sensitivity": sens})
    check("sheets: size change and channel columns, screening note, one-cell note",
          "size_change" in html and "channel_dist_m" in html and "screening on area alone" in html
          and "largest within one cell of the outlet" in html)


def test_severity_rules(rows):
    print("\n6. Fills no deeper than one DEM step; proposed crossings in the flat check")
    tmp = tempfile.mkdtemp()
    pkg, ch = _package(os.path.join(tmp, "v.gpkg"))
    one = dict(rows[0], max_depth_m=1.0, nearest_uid=None, nearest_ch_dist_m=None)
    two = dict(one, max_depth_m=2.0)

    def sev(d, step):
        r = [x for x in build_register(pkg, {}, depressions=[d], vertical_step_m=step)
             if x["category"] == "fill"]
        return r[0]["severity"], r[0]["evidence"]
    check("whole-metre DEM: a 1 m fill beside the road is medium, and says why",
          sev(one, 1.0)[0] == "medium" and "one 1 m step" in sev(one, 1.0)[1], str(sev(one, 1.0)))
    check("whole-metre DEM: a 2 m fill stays high", sev(two, 1.0)[0] == "high")
    check("centimetre or continuous DEM: a 1 m fill stays high",
          sev(one, 0.01)[0] == "high" and sev(one, None)[0] == "high")
    uid = sorted(ch)[0]
    flat = {uid: {"flat_moved": 1, "area_barnes_km2": 0.1, "area_toward_km2": 0.001}}
    import sqlite3
    db = sqlite3.connect(pkg)
    before = [r["severity"] for r in build_register(pkg, {"flat_check": flat})
              if r["category"] == "flat routing"]
    db.executescript("".join(f"DROP TRIGGER IF EXISTS \"{n}\";" for (n,) in db.execute(
        "SELECT name FROM sqlite_master WHERE type='trigger'").fetchall()))
    db.execute("UPDATE crossings SET status='proposed' WHERE outlet_uid=?", (uid,))
    db.commit(); db.close()
    after = [r for r in build_register(pkg, {"flat_check": flat}) if r["category"] == "flat routing"]
    check("a proposed crossing's moved channel is a note, an input crossing's is high",
          before == ["high"] and [r["severity"] for r in after] == ["info"], f"{before} {after}")
    html = build_sheets(pkg, (), {"flat_check": flat})
    check("its sheet says so without a flag", "one method only (proposed crossing)" in html
          and "<span class='flag'>moves</span>" not in html)


def main():
    rows = test_depressions()
    pkg, reg, flat = test_register(rows)
    test_sheets(pkg, reg, flat, rows)
    test_sensitivity()
    test_size_and_channel()
    test_severity_rules(rows)
    print(f"\n{'ALL PASSED' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
    return 1 if FAILURES else 0


if __name__ == "__main__":
    sys.exit(main())
