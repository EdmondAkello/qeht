"""QEHT 1.3 vs the QGIS 4.4 native hydrology tools on the 80 Kenya benchmark tiles
(repository tool; not in the plugin zip). Results: BENCHMARK.md, "QGIS 4.4 native tools".

The tiles (data/benchmark/aoi/*_alos.tif, *_fabdem.tif, aoi_index.geojson) are warped first
to 30 m in the tile's WGS 84 / UTM zone, bilinear, NoData -9999. Then, in the official image
with the folder holding `qeht` mounted at /q and the tiles' parent at /w:

    docker run --rm -v <parent of qeht>:/q -v <work>:/w qgis/qgis:4.4.0-trixie \
        python3 -u /q/qeht/tools/dev/compare_qgis_native.py /w/utm /w/results.jsonl
Native chain (as the QGIS 4.4 docs present it): Fill sinks (Wang & Liu, MIN_SLOPE 0.01 deg)
-> Flow direction. Native QGIS has no flow accumulation tool, so the native directions are
counted with QEHT's D8 accumulation (checked against native Upslope area, D8, on a subset).
"""
import json, os, sys, time, glob
os.environ["QT_QPA_PLATFORM"] = "offscreen"
sys.path.insert(0, "/q")
import numpy as np
from qgis.core import QgsApplication, QgsPointXY, QgsCoordinateReferenceSystem, QgsProcessingFeedback
app = QgsApplication([], False); app.initQgis()
sys.path.append("/usr/share/qgis/python/plugins")
from processing.core.Processing import Processing; Processing.initialize()
import processing
from osgeo import gdal
gdal.UseExceptions()
from qeht.core.conditioning.fill import fill_depressions
from qeht.core.flow.direction import d8_direction
from qeht.core.flow.accumulation import flow_accumulation
from qeht.core.raster import read_dem

TMP = "/tmp/cmp"; os.makedirs(TMP, exist_ok=True)
FB = QgsProcessingFeedback()


def write(arr, like, path, nd=-9999.0):
    src = gdal.Open(like)
    d = gdal.GetDriverByName("GTiff").Create(path, src.RasterXSize, src.RasterYSize, 1, gdal.GDT_Float32)
    d.SetGeoTransform(src.GetGeoTransform()); d.SetProjection(src.GetProjection())
    b = d.GetRasterBand(1); b.SetNoDataValue(nd); b.WriteArray(arr.astype(np.float32)); d = None


def native_dir(path):
    t = time.perf_counter()
    r = processing.run("native:flowdirection", {"INPUT": path, "OUTPUT": f"{TMP}/fd.tif"}, feedback=FB)
    dt = time.perf_counter() - t
    a = gdal.Open(r["OUTPUT"]).ReadAsArray().astype(np.int64)
    return a, dt


def to_qeht(a, valid):
    """native 0=N..7=NW clockwise, -1 sink, -2 flat -> QEHT index (0=E clockwise), -1 none."""
    q = np.where((a >= 0) & (a <= 7), (a + 6) % 8, -1)
    return np.where(valid, q, -1)


def f1(a, b, valid, tol=1):
    """Stream F1 with a tolerance of `tol` cells (a match counts within the window)."""
    from scipy.ndimage import binary_dilation
    st = np.ones((2 * tol + 1, 2 * tol + 1), bool)
    p = (a & binary_dilation(b, st)).sum() / max(a.sum(), 1)
    r = (b & binary_dilation(a, st)).sum() / max(b.sum(), 1)
    return 2 * p * r / (p + r) if p + r else 0.0


def win_max(acc, r, c, k=1):
    w = acc[max(r - k, 0):r + k + 1, max(c - k, 0):c + k + 1]
    return float(w.max())


def run_tile(path, variant, rng, check_upslope):
    z, v, info = read_dem(path)
    if variant == "alos_q1":
        z = np.where(v, np.round(z), z)
        path = f"{TMP}/q1.tif"; write(np.where(v, z, -9999.0), path_src[0], path)
    cw, ch = info.cell_width, info.cell_height
    km2 = cw * ch / 1e6
    thr = 1.0 / km2                                   # 1 km2 streams
    out = {"variant": variant, "cells": int(v.sum())}
    # QEHT
    t = time.perf_counter()
    f, _, _ = fill_depressions(z, v, cell_width=cw, cell_height=ch)
    d, _ = d8_direction(f, v, cw, ch, resolve_flats=True, flat_method="barnes")
    acc, _ = flow_accumulation(d, v)
    out["t_qeht_s"] = time.perf_counter() - t
    out["qeht_unrouted_pct"] = 0.0
    # native: Wang & Liu fill (default min slope) then native flow direction
    t = time.perf_counter()
    r = processing.run("native:fillsinkswangliu", {"INPUT": path, "MIN_SLOPE": 0.01,
                       "OUTPUT_FILLED_DEM": f"{TMP}/wl.tif", "OUTPUT_FLOW_DIRECTIONS": f"{TMP}/wl_fd.tif"}, feedback=FB)
    t_fill = time.perf_counter() - t
    na, t_dir = native_dir(f"{TMP}/wl.tif")
    wl = gdal.Open(f"{TMP}/wl.tif").ReadAsArray().astype(float)
    raise_ = np.where(v, wl - f, 0.0)                 # Wang & Liu surface above QEHT's plain fill
    out["wl_raise_mean_m"] = float(raise_[v].mean())
    out["wl_raise_p99_m"] = float(np.percentile(raise_[v], 99))
    out["wl_raise_max_m"] = float(raise_[v].max())
    out["t_native_s"] = t_fill + t_dir
    nv = v & (na > -9000)
    out["native_sink_pct"] = 100.0 * float(((na == -1) & v).sum()) / v.sum()
    out["native_flat_pct"] = 100.0 * float(((na == -2) & v).sum()) / v.sum()
    out["native_nodir_pct"] = 100.0 * float((v & ~((na >= 0) & (na <= 7))).sum()) / v.sum()
    nq = to_qeht(na, v)
    nacc, _ = flow_accumulation(nq, v)
    # same filled surface? native direction on QEHT's own fill (min slope 0): flats are left as -2
    write(np.where(v, f, -9999.0), path, f"{TMP}/qf.tif")
    na0, _ = native_dir(f"{TMP}/qf.tif")
    out["native_on_qeht_fill_nodir_pct"] = 100.0 * float((v & ~((na0 >= 0) & (na0 <= 7))).sum()) / v.sum()
    # agreement
    both = v & (nq >= 0)
    out["dir_agree_pct"] = 100.0 * float((d[both] == nq[both]).sum()) / max(both.sum(), 1)
    sq, sn = v & (acc >= thr), v & (nacc >= thr)
    out["stream_f1"] = f1(sq, sn, v)
    out["stream_len_ratio"] = float(sn.sum()) / max(sq.sum(), 1)
    # outlets: up to 15 random QEHT stream cells of at least 1 km2, away from the edge
    cand = np.argwhere(sq[3:-3, 3:-3]) + 3
    ratios = []
    if len(cand):
        pick = cand[rng.choice(len(cand), min(15, len(cand)), replace=False)]
        for rr, cc in pick:
            aq = (acc[rr, cc] + 1) * km2
            an = (win_max(nacc, rr, cc) + 1) * km2
            ratios.append(an / aq)
        if check_upslope:
            rr, cc = pick[0]
            gt = info.geotransform
            x, y = gt[0] + (cc + 0.5) * gt[1], gt[3] + (rr + 0.5) * gt[5]
            u = processing.run("native:upslopeareafrompoint", {"ELEVATION": f"{TMP}/wl.tif", "METHOD": 0,
                               "TARGET_PT": f"{x},{y} [EPSG:{info_epsg(path)}]",
                               "OUTPUT": f"{TMP}/up.tif"}, feedback=FB)
            up = gdal.Open(u["OUTPUT"]).ReadAsArray()
            out["upslope_check"] = [float((nacc[rr, cc] + 1) * km2), float((up >= 50).sum() * km2)]
    ratios = np.array(ratios)
    out["n_outlets"] = int(ratios.size)
    if ratios.size:
        out["area_ratio_med"] = float(np.median(ratios))
        out["area_within10_pct"] = 100.0 * float((np.abs(ratios - 1) <= 0.10).mean())
        out["area_within30_pct"] = 100.0 * float((np.abs(ratios - 1) <= 0.30).mean())
    return out


def info_epsg(path):
    from osgeo import osr
    s = osr.SpatialReference(wkt=gdal.Open(path).GetProjection()); s.AutoIdentifyEPSG()
    return s.GetAuthorityCode(None)


if __name__ == "__main__":
    src, dst = sys.argv[1], sys.argv[2]
    start, step = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (0, 1)
    meta = {f["properties"]["aoi_id"]: f["properties"]["terrain"]
            for f in json.load(open("/w/data/aoi_index.geojson"))["features"]}
    tiles = sorted({os.path.basename(p).rsplit("_", 1)[0] for p in glob.glob(f"{src}/*.tif")})
    rng = np.random.default_rng(2026)
    with open(dst, "a") as fo:
        for i, t in enumerate(tiles[start::step]):
            for variant, fn in (("fabdem", "fabdem"), ("alos", "alos"), ("alos_q1", "alos")):
                path_src = [f"{src}/{t}_{fn}.tif"]
                try:
                    rec = run_tile(path_src[0], variant, rng, check_upslope=(i % 8 == 0))
                except Exception as e:  # keep going; record the failure
                    rec = {"variant": variant, "error": repr(e)[:300]}
                rec.update({"aoi": t, "terrain": meta.get(t)})
                fo.write(json.dumps(rec) + "\n"); fo.flush()
            print(t, flush=True)
    os._exit(0)
