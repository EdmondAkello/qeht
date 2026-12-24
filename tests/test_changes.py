# -*- coding: utf-8 -*-
"""Change report: two packages compared. Bare Python + NumPy, no QGIS, no GDAL.

    python -m qeht.tests.test_changes
"""

import csv
import os
import random
import sys
import tempfile

from .test_interop import UTM37S_WKT
from ..core.interop.heas_exchange import write_exchange
from ..core.review.changes import (ADDED, CHANGED, MOVED, REMOVED, UNCHANGED, ChangeError, build_report,
                                   compare_packages, write_csv, write_report)

FAILURES = []
X0, Y0 = 500000.0, 9900000.0


def check(name, condition, detail=""):
    print(f"  [{'PASS' if condition else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))
    if not condition:
        FAILURES.append(name)


def package(folder, name, items, road=((0.0, 0.0), (5000.0, 0.0)), wkt=UTM37S_WKT, epsg=None, **metadata):
    """items: dicts with uid, ch, dy (outlet beside the road), area and optional values."""
    crossings, catchments, flowpaths = [], [], []
    for it in items:
        x, y = X0 + it["ch"], Y0 + it.get("dy", 0.0) + it.get("y", 0.0)
        uid, status = it["uid"], it.get("status", "existing")
        crossings.append(((x, y), {"outlet_uid": uid, "input_x": x, "input_y": Y0 + it.get("y", 0.0), "outlet_x": x, "outlet_y": y,
                                   "chainage_m": it.get("chainage", it["ch"] if road else None), "status": status,
                                   "tc_kirpich_min": it.get("tc", 30.0)}))
        ring = [(x, y), (x + 100, y), (x + 100, y + 100), (x, y)]
        catchments.append(([[ring]], {"outlet_uid": uid, "area_km2": it.get("area", 1.0), "truncated": it.get("truncated", 0)}))
        flowpaths.append(([(x, y + 100), (x, y)], {"outlet_uid": uid, "lfp_length_m": it.get("lfp", 1500.0), "lfp_slope_1085": 0.02}))
    extra = []
    if road:
        extra.append(("road_alignment", "LINESTRING", [("part", "int"), ("chainage_from_m", "real"), ("chainage_to_m", "real")],
                      [([(X0 + a, Y0 + b) for a, b in road], {"part": 1, "chainage_from_m": 0.0, "chainage_to_m": 5000.0})], "Road"))
    md = dict(cell_size_m="30 x 30", dem_sha256="aa", flat_method="barnes", stream_threshold_km2="0.5",
              parameters_json={"SNAP": 3, "BURN": True}, qeht_version="test")
    md.update(metadata)
    path = os.path.join(folder, name + ".gpkg")
    write_exchange(path, crossings, catchments, flowpaths, md, wkt, crs_epsg=epsg, timestamp="2026-12-24T00:00:00Z", extra_layers=extra)
    return path


def by(result, old=None, new=None):
    return next(r for r in result["rows"] if (old is None or r["uid_old"] == old) and (new is None or r["uid_new"] == new))


BASE = [dict(uid="X001", ch=500.0, area=2.0), dict(uid="X002", ch=1500.0, area=1.0), dict(uid="X003", ch=3000.0, area=4.0)]


def test_same(folder):
    print("\n1. Identical runs, renumbered and reordered runs")
    a = package(folder, "a", BASE)
    r = compare_packages(a, a)
    check("a package against itself: all unchanged", r["counts"] == {ADDED: 0, REMOVED: 0, MOVED: 0, CHANGED: 0, UNCHANGED: 3})
    check("no setting differs, same DEM, same road", not r["settings"] and r["dem_same"] is True and r["road"]["largest_m"] < 1e-6)
    renumbered = [dict(BASE[2], uid="X001"), dict(BASE[0], uid="X002"), dict(BASE[1], uid="X003")]
    r = compare_packages(a, package(folder, "b", renumbered))
    check("renumbered crossings still match by place", r["counts"][UNCHANGED] == 3 and by(r, old="X001")["uid_new"] == "X002")
    check("a warning against joining by outlet_uid", any("do not join" in n for n in r["notes"]), str(r["notes"]))
    check("rows run along the road", [x["uid_old"] for x in r["rows"]] == ["X001", "X002", "X003"])


def test_classes(folder):
    print("\n2. Added, removed, moved, changed")
    a = package(folder, "a", BASE)
    b = package(folder, "b", [dict(uid="X001", ch=500.0, area=2.0 * 1.2),                 # 20 %: unchanged
                              dict(uid="X002", ch=1560.0, area=1.0),                      # outlet two cells away
                              dict(uid="X003", ch=4000.0, area=0.7)])                     # X003 gone, a new one
    r = compare_packages(a, b)
    check("20 % is under the 25 % cut", by(r, old="X001")["change"] == UNCHANGED and abs(by(r, old="X001")["area_km2_ratio"] - 1.2) < 1e-9)
    m = by(r, old="X002")
    check("moved: 60 m on a 30 m grid", m["change"] == MOVED and abs(m["outlet_shift_m"] - 60) < 1e-6 and abs(m["match_dist_m"] - 60) < 1e-6)
    check("one removed, one added; both called X003",
          by(r, old="X003")["change"] == REMOVED and by(r, new="X003")["change"] == ADDED and r["counts"][ADDED] == r["counts"][REMOVED] == 1)
    r = compare_packages(a, b, tolerance=50.0)
    check("a 50 m tolerance makes the moved one removed + added", r["counts"][MOVED] == 0 and r["counts"][ADDED] == 2)
    r = compare_packages(a, package(folder, "c", [dict(BASE[0], area=2.0, dy=30.0), dict(BASE[1], area=1.6), dict(BASE[2], area=4.0 / 1.59)]))
    check("exactly one cell is not a move", by(r, old="X001")["change"] == UNCHANGED)
    check("1.6 times the area: changed and flagged; 1/1.59: changed, not flagged",
          [by(r, old=u)["change"] for u in ("X002", "X003")] == [CHANGED, CHANGED]
          and [by(r, old=u)["size_change"] for u in ("X002", "X003")] == [1, 0])
    back = compare_packages(package(folder, "c2", [dict(BASE[1], area=1.6)]), package(folder, "c3", [dict(BASE[1], area=1.0)]))
    check("the flag is the same in the other direction", back["rows"][0]["size_change"] == 1)
    r = compare_packages(a, package(folder, "d", [dict(BASE[0], tc=60.0), dict(BASE[1], truncated=1, status="proposed"), BASE[2]]))
    check("Tc alone can change a crossing", by(r, old="X001")["change"] == CHANGED and "Tc Kirpich" in by(r, old="X001")["note"])
    n = by(r, old="X002")["note"]
    check("cut-off catchment and status change are noted", "lower bound" in n and "now proposed by QEHT" in n, n)


def test_matching(folder):
    print("\n3. One to one, ambiguity, order, hairpin, no road")
    old = [dict(uid="A", ch=1000.0), dict(uid="B", ch=1080.0)]
    new = [dict(uid="P", ch=1075.0), dict(uid="Q", ch=1150.0)]
    a, b = package(folder, "a", old), package(folder, "b", new)
    r = compare_packages(a, b)
    check("closest pair first, the rest one to one", by(r, old="B")["uid_new"] == "P" and by(r, old="A")["change"] == REMOVED
          and by(r, new="Q")["change"] == ADDED)
    check("the pair is ambiguous and names the others", by(r, old="B")["ambiguous"] == 1
          and by(r, old="B")["other_uids"] == "A (old), Q (new)", by(r, old="B")["other_uids"])
    check("the ones left over say which crossing took the match",
          "P (new)" in by(r, old="A")["note"] and "B (old)" in by(r, new="Q")["note"], by(r, old="A")["note"])
    many = [dict(uid=f"C{i}", ch=100.0 + 37.0 * i, area=1 + i) for i in range(40)]
    other = [dict(uid=f"D{i}", ch=112.0 + 41.0 * i, area=2 + i) for i in range(36)]
    first, rng = None, random.Random(4)
    same = True
    for k in range(6):
        r = compare_packages(package(folder, "m1", many), package(folder, "m2", other))
        got = [(x["uid_old"], x["uid_new"], x["change"], x["other_uids"]) for x in r["rows"]]
        got = [g[:3] + (frozenset(g[3].split(", ")),) for g in got]
        first = first or got
        same = same and got == first
        rng.shuffle(many)
        rng.shuffle(other)
    check("the order of the crossings in the files does not matter", same)
    used = [g[0] for g in first if g[0]], [g[1] for g in first if g[1]]
    check("every crossing appears exactly once", all(len(u) == len(set(u)) for u in used) and (len(used[0]), len(used[1])) == (40, 36))
    ends = [dict(uid="W", ch=1000.0), dict(uid="E", ch=1040.0)]
    tie = [dict(uid="M", ch=1020.0)]
    r1 = compare_packages(package(folder, "t1", ends), package(folder, "t2", tie))
    r2 = compare_packages(package(folder, "t3", ends[::-1]), package(folder, "t2", tie))
    check("an exact tie is settled the same way in either order", by(r1, new="M")["uid_old"] == by(r2, new="M")["uid_old"]
          and by(r1, new="M")["ambiguous"] == 1)

    hairpin = ((0.0, 0.0), (1000.0, 0.0), (1000.0, 60.0), (0.0, 60.0))
    a = package(folder, "h1", [dict(uid="LOW", ch=200.0)], road=hairpin)
    b = package(folder, "h2", [dict(uid="HIGH", ch=200.0, y=60.0, chainage=1860.0)], road=hairpin)
    r = compare_packages(a, b)
    check("60 m apart but 1,660 m along the road: not the same crossing", (r["counts"][ADDED], r["counts"][REMOVED]) == (1, 1))
    r = compare_packages(package(folder, "n1", [dict(uid="LOW", ch=200.0)], road=None),
                         package(folder, "n2", [dict(uid="HIGH", ch=200.0, y=60.0)], road=None))
    check("without a road the straight distance decides", r["counts"][MOVED] == 1 and r["road"] is None)
    r = compare_packages(package(folder, "n1", BASE, road=None), package(folder, "n3", BASE))
    check("a road in one package only: matched and noted", r["counts"][UNCHANGED] == 3 and "Only the new package" in " ".join(r["notes"]))
    r = compare_packages(package(folder, "e1", []), package(folder, "e2", BASE))
    check("an empty package: all added", r["counts"][ADDED] == 3)


def test_context(folder):
    print("\n4. CRS, settings, DEM and road")
    a = package(folder, "a", BASE)
    try:
        compare_packages(a, package(folder, "z", BASE, wkt=UTM37S_WKT.replace('"32737"', '"32736"')))
        check("another CRS is refused", False)
    except ChangeError as e:
        check("another CRS is refused, naming both", "EPSG:32737" in str(e) and "EPSG:32736" in str(e), str(e))
    bad = os.path.join(folder, "bad.gpkg")
    import sqlite3
    sqlite3.connect(bad).close()
    try:
        compare_packages(a, bad)
        check("a file that is no package is refused", False)
    except Exception as e:                                                      # noqa: BLE001
        check("a file that is no package is refused", isinstance(e, ChangeError), f"{type(e).__name__}: {e}")
    b = package(folder, "b", BASE, dem_sha256="bb", flat_method="toward_lower", parameters_json={"SNAP": 5, "BURN": True},
                road=((0.0, 0.0), (2500.0, 40.0), (5000.0, 0.0)))
    r = compare_packages(a, b)
    s = {k: (x, y) for k, x, y in r["settings"]}
    check("only what differs is listed, JSON settings one by one",
          set(s) == {"dem_sha256", "flat_method", "parameters.SNAP"} and s["parameters.SNAP"] == ("3", "5"), str(s))
    check("DEM differs; the roads are up to 40 m apart", r["dem_same"] is False and abs(r["road"]["largest_m"] - 40) < 0.1)
    r = compare_packages(package(folder, "u", BASE, dem_sha256=""), a)
    check("an unrecorded DEM is 'unknown', not 'same'", r["dem_same"] is None)


def test_outputs(folder):
    print("\n5. Table and report")
    a = package(folder, "a", BASE)
    b = package(folder, "b", [dict(uid="N<1>", ch=520.0, area=9.0), dict(uid="X9", ch=1500.0, area=1.0), dict(uid="X8", ch=4500.0)])
    r = compare_packages(a, b)
    with open(write_csv(r, os.path.join(folder, "c.csv")), encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    check("CSV: one row per crossing", len(rows) == 4 and rows[0]["area_km2_ratio"] == "4.5" and rows[0]["size_change"] == "1")
    path = write_report(r, os.path.join(folder, "r.html"))
    with open(path, encoding="utf-8") as f:
        text = f.read()
    check("report: names escaped, plan and settings present", "N&lt;1&gt;" in text and "N<1>" not in text and "<svg" in text
          and "Every recorded setting is the same" in text)
    check("report: 4.50 ratio and the size flag", "× 4.50" in text and "size could change" in text)
    check("an empty comparison still gives a report", "None." in build_report(compare_packages(
        package(folder, "e1", [], road=None), package(folder, "e2", [], road=None))))


def main():
    print("Change report")
    for test in (test_same, test_classes, test_matching, test_context, test_outputs):
        with tempfile.TemporaryDirectory() as folder:
            test(folder)
    print("\n" + ("ALL CHECKS PASSED" if not FAILURES else f"{len(FAILURES)} FAILED: {FAILURES}"))
    return 1 if FAILURES else 0


if __name__ == "__main__":
    sys.exit(main())
