# -*- coding: utf-8 -*-
# QEHT - Licensed under the GNU General Public License v2 or later.
"""Change report: two design hydrology packages compared.

What differs between two runs of the same road - another DEM, another
setting, a revised alignment? Crossings are matched by where they are,
never by their IDs or their order: sequential IDs change as soon as one
crossing is added.

Position      the point on the package's own road at the crossing's
              chainage; without a road, the input point.
Distance      along the road when both positions lie within the tolerance
              of the same road (the new package's, else the old one's), and
              never less than the straight distance; else the straight
              distance. Two legs of a hairpin are therefore not mixed up.
Matching      one to one, closest pairs first, within the tolerance. A pair
              is AMBIGUOUS when either crossing had another one within the
              tolerance; the other IDs are listed for the reader to judge.

The packages must use the same CRS. Nothing is reprojected and nothing is
recalculated: every value is read from the packages.

No QGIS imports, no GDAL.
"""

import csv
import json
import math
import re
import sqlite3

from ..interop import gpkg
from ..interop.heas_exchange import crs_check, validate_exchange
from ..report.run_report import CSS, _e, _fmt, _has, _table
from .register import cell_size
from .sheets import alignment_from_package

TOLERANCE_M = 100.0        # review setting, not a design criterion
CHANGE_PCT = 25.0          # same cut as the review register's sensitivity findings
SIZE_RATIO = 1.6           # screening: area ratio at which a structure size would probably change

ADDED, REMOVED, MOVED, CHANGED, UNCHANGED = "added", "removed", "moved", "changed", "unchanged"

# (name, label, layer, field)
VALUES = [
    ("area_km2", "Area (km²)", "catchments", "area_km2"),
    ("lfp_length_m", "Longest flow path (m)", "flowpaths", "lfp_length_m"),
    ("lfp_slope_1085", "10–85 slope (m/m)", "flowpaths", "lfp_slope_1085"),
    ("tc_kirpich_min", "Tc Kirpich (min)", "crossings", "tc_kirpich_min"),
    ("cn_ii", "Curve number (AMC II)", "catchments", "cn_ii"),
]

CHANGE_FIELDS = (
    [("change", "text"), ("uid_old", "text"), ("uid_new", "text"),
     ("chainage_old_m", "real"), ("chainage_new_m", "real"), ("match_dist_m", "real"),
     ("ambiguous", "int"), ("other_uids", "text"), ("outlet_shift_m", "real"),
     ("status_old", "text"), ("status_new", "text")]
    + [(f"{n}_{side}", "real") for n, _, _, _ in VALUES for side in ("old", "new", "ratio")]
    + [("size_change", "int"), ("note", "text"), ("x", "real"), ("y", "real")])

# metadata that describes the file or counts results, not how the run was made
_NOT_SETTINGS = {"schema_version", "run_utc", "n_crossings", "n_proposed", "crs_epsg", "crs_name",
                 "relinked_from"}


class ChangeError(ValueError):
    """The two packages cannot be compared."""


def _num(v):
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def _srs(path):
    """(EPSG code or None, definition) of the crossings layer."""
    epsg, wkt = gpkg.srs_of(path, "crossings")
    return epsg or crs_check(wkt)[1], wkt


def _same_crs(a, b):
    if a[0] and b[0]:
        return a[0] == b[0]
    return re.sub(r"\s+", "", a[1]) == re.sub(r"\s+", "", b[1])


class _Package(object):
    def __init__(self, path):
        try:
            errors, _ = validate_exchange(path)
        except sqlite3.Error as exc:
            errors = [str(exc)]
        if errors:
            raise ChangeError(f"{path}: not a valid design hydrology package: " + "; ".join(errors))
        self.path = path
        self.srs = _srs(path)
        self.md = {r["key"]: r["value"] for r in gpkg.read_table(path, "qeht_run_metadata")}
        layers = {name: {r["outlet_uid"]: r for r in
                         gpkg.read_table(path, name, with_geometry=name == "crossings")}
                  for name in ("crossings", "catchments", "flowpaths")}
        self.road = alignment_from_package(path)
        self.items = []
        for uid, c in layers["crossings"].items():
            outlet = tuple(c["_geom"]) if c.get("_geom") else (_num(c.get("outlet_x")), _num(c.get("outlet_y")))
            ch = _num(c.get("chainage_m"))
            if self.road is not None and ch is not None:
                pos = self.road.point_at(ch)
            elif _num(c.get("input_x")) is not None and _num(c.get("input_y")) is not None:
                pos = (float(c["input_x"]), float(c["input_y"]))
            else:
                pos = outlet
            item = {"uid": uid, "pos": pos, "outlet": outlet, "chainage": ch,
                    "status": c.get("status") or "",
                    "truncated": (layers["catchments"].get(uid) or {}).get("truncated")}
            for name, _, layer, field in VALUES:
                item[name] = _num((layers[layer].get(uid) or {}).get(field))
            self.items.append(item)
        self.cell = cell_size(self.md)


def _distances(old, new, road, tolerance):
    """{(i, j): distance} of every pair within the tolerance."""
    if not old or not new:
        return {}
    where = {}
    if road is not None:
        for side, items in (("old", old), ("new", new)):
            ch, off, _ = road.locate([i["pos"][0] for i in items], [i["pos"][1] for i in items])
            where[side] = [(float(c), abs(float(o))) for c, o in zip(ch, off)]
    out = {}
    for i, a in enumerate(old):
        for j, b in enumerate(new):
            d = math.hypot(a["pos"][0] - b["pos"][0], a["pos"][1] - b["pos"][1])
            if d > tolerance:
                continue
            if road is not None and where["old"][i][1] <= tolerance and where["new"][j][1] <= tolerance:
                d = max(d, abs(where["old"][i][0] - where["new"][j][0]))
            if d <= tolerance:
                out[(i, j)] = d
    return out


def match_crossings(old, new, road=None, tolerance=TOLERANCE_M):
    """One-to-one pairs, closest first: [(i, j, distance, other old, other new)].

    Ties are settled by position and ID, so the order of the crossings in
    the files does not matter."""
    near = _distances(old, new, road, tolerance)

    def key(item):
        (i, j), d = item
        return round(d, 6), old[i]["pos"], new[j]["pos"], str(old[i]["uid"]), str(new[j]["uid"])

    used_old, used_new, pairs = set(), set(), []
    for (i, j), d in sorted(near.items(), key=key):
        if i in used_old or j in used_new:
            continue
        used_old.add(i)
        used_new.add(j)
        pairs.append((i, j, d, sorted(a for a, b in near if b == j and a != i),
                      sorted(b for a, b in near if a == i and b != j)))
    return pairs


def _ratio(a, b):
    return b / a if a is not None and b is not None and a > 0 else None


def _differs(ratio, pct):
    return ratio is not None and abs(ratio - 1.0) * 100.0 > pct


def _flat(key, text):
    """A JSON setting as {'key.sub': value}; other text under its own key."""
    try:
        data = json.loads(text) if text and text[0] in "{[" else None
    except ValueError:
        data = None
    if not isinstance(data, dict):
        return {key: text or ""}
    out = {}

    def walk(prefix, value):
        if isinstance(value, dict) and value:
            for k in sorted(value, key=str):
                walk(f"{prefix}.{k}", value[k])
        else:
            out[prefix] = value if isinstance(value, str) else json.dumps(value, sort_keys=True)
    walk(re.sub("_json$", "", key), data)
    return out


def compare_settings(md_old, md_new):
    """[(setting, old, new)] of every recorded setting that differs."""
    a, b = {}, {}
    for md, out in ((md_old, a), (md_new, b)):
        for key, value in md.items():
            if key not in _NOT_SETTINGS:
                out.update(_flat(key, value))
    return [(k, a.get(k, ""), b.get(k, "")) for k in sorted(set(a) | set(b)) if a.get(k, "") != b.get(k, "")]


def compare_roads(old, new):
    """{'old_m', 'new_m', 'largest_m'} (largest distance of a vertex of one road
    from the other), or None when a package has no road."""
    if old is None or new is None:
        return None

    def far(a, b):
        xs = [p[0] for part in a.parts for p in part]
        ys = [p[1] for part in a.parts for p in part]
        return float(abs(b.locate(xs, ys)[1]).max())
    return {"old_m": old.length, "new_m": new.length, "largest_m": max(far(old, new), far(new, old))}


def compare_packages(old_path, new_path, tolerance=TOLERANCE_M, change_pct=CHANGE_PCT):
    """-> dict(rows, counts, settings, road, dem_same, ambiguous, notes, ...).

    change = added / removed / moved (outlet more than one cell away, of the
    coarser DEM) / changed (not moved; a value differs by more than
    change_pct per cent) / unchanged. Rows run along the road."""
    if tolerance <= 0:
        raise ChangeError("The matching distance must be above zero.")
    old, new = _Package(old_path), _Package(new_path)
    if not _same_crs(old.srs, new.srs):
        names = [f"EPSG:{p.srs[0]}" if p.srs[0] else p.md.get("crs_name") or "a CRS without an EPSG code"
                 for p in (old, new)]
        raise ChangeError(f"The packages use different coordinate systems ({names[0]} and {names[1]}). Crossings are "
                          "matched by location and nothing is reprojected: run QEHT again in one CRS.")
    road = new.road if new.road is not None else old.road
    cell = max(old.cell, new.cell)
    rows = []

    def row(a, b, **more):
        out = dict.fromkeys(n for n, _ in CHANGE_FIELDS)
        out.update(ambiguous=0, other_uids="", size_change=0)
        notes = []
        for side, item in (("old", a), ("new", b)):
            if item is None:
                continue
            out.update({f"uid_{side}": item["uid"], f"chainage_{side}_m": item["chainage"],
                        f"status_{side}": item["status"]})
            for name, _, _, _ in VALUES:
                out[f"{name}_{side}"] = item[name]
            if item["truncated"]:
                notes.append(f"catchment cut off by the DEM edge in the {side} run: its area is a lower bound")
        at = (b or a)["outlet"]
        out.update(x=at[0], y=at[1])
        out.update(more)
        if out["other_uids"] and not (a and b):
            notes.append(f"also within {tolerance:g} m but matched to a closer crossing: {out['other_uids']}")
        if a and b:
            for name, _, _, _ in VALUES:
                out[f"{name}_ratio"] = _ratio(a[name], b[name])
            r = out["area_km2_ratio"]
            out["size_change"] = int(r is not None and (r >= SIZE_RATIO or r <= 1.0 / SIZE_RATIO))
            dx, dy = abs(a["outlet"][0] - b["outlet"][0]), abs(a["outlet"][1] - b["outlet"][1])
            out["outlet_shift_m"] = math.hypot(dx, dy)
            large = [label for name, label, _, _ in VALUES if _differs(out[f"{name}_ratio"], change_pct)]
            out["change"] = MOVED if max(dx, dy) > cell + 0.01 else CHANGED if large else UNCHANGED
            if large:
                notes.insert(0, f"more than {change_pct:g} % different: " + ", ".join(re.sub(r" \(.*", "", x) for x in large))
            if a["status"] != b["status"]:
                notes.append(f"was {_status(a['status'])}, now {_status(b['status'])}")
            if out["ambiguous"]:
                notes.append(f"matched to the closest; also within {tolerance:g} m: {out['other_uids']}")
        out["note"] = "; ".join(notes)
        rows.append(out)

    pairs = match_crossings(old.items, new.items, road, tolerance)
    taken_old, taken_new = {}, {}                         # unmatched crossing -> matched ones near it
    for i, j, _, other_old, other_new in pairs:
        for k in other_old:
            taken_old.setdefault(k, []).append(f"{new.items[j]['uid']} (new)")
        for k in other_new:
            taken_new.setdefault(k, []).append(f"{old.items[i]['uid']} (old)")
    for i, j, d, other_old, other_new in pairs:
        others = [f"{old.items[k]['uid']} (old)" for k in other_old] + [f"{new.items[k]['uid']} (new)" for k in other_new]
        row(old.items[i], new.items[j], match_dist_m=d, ambiguous=int(bool(others)), other_uids=", ".join(others))
    done_old, done_new = {p[0] for p in pairs}, {p[1] for p in pairs}
    for i, item in enumerate(old.items):
        if i not in done_old:
            row(item, None, change=REMOVED, other_uids=", ".join(sorted(taken_old.get(i, []))))
    for j, item in enumerate(new.items):
        if j not in done_new:
            row(None, item, change=ADDED, other_uids=", ".join(sorted(taken_new.get(j, []))))

    def place(r):
        if road is not None:
            return (float(road.locate([r["x"]], [r["y"]])[0][0]), r["x"], r["y"])
        return (r["x"], r["y"])
    rows.sort(key=lambda r: (place(r), str(r["uid_old"] or ""), str(r["uid_new"] or "")))

    counts = {k: sum(1 for r in rows if r["change"] == k) for k in (ADDED, REMOVED, MOVED, CHANGED, UNCHANGED)}
    sha = [p.md.get("dem_sha256") or "" for p in (old, new)]
    result = {"rows": rows, "counts": counts, "settings": compare_settings(old.md, new.md),
              "road": compare_roads(old.road, new.road), "dem_same": sha[0] == sha[1] if all(sha) else None,
              "ambiguous": sum(r["ambiguous"] for r in rows), "size_change": sum(r["size_change"] for r in rows),
              "tolerance": tolerance, "change_pct": change_pct, "cell": cell, "old": old_path, "new": new_path,
              "md_old": old.md, "md_new": new.md, "roads": (old.road, new.road), "notes": []}
    notes = result["notes"]
    if (old.road is None) != (new.road is None):
        notes.append(f"Only the {'new' if old.road is None else 'old'} package holds a road.")
    ids_old = {i["uid"] for i in old.items}
    renamed = [r for r in rows if r["uid_old"] and r["uid_new"] and r["uid_old"] != r["uid_new"]]
    if renamed:
        notes.append(f"{len(renamed)} matched crossing(s) have another ID in the new package. IDs were not used for matching.")
    pairs_by_new = {r["uid_new"]: r["uid_old"] for r in rows if r["uid_new"]}
    if any(uid in ids_old and pairs_by_new[uid] != uid for uid in pairs_by_new):
        notes.append("Some IDs stand for different crossings in the two packages: do not join the two by outlet_uid.")
    if not result["settings"] and any(counts[k] for k in (ADDED, REMOVED, MOVED, CHANGED)):
        notes.append("The recorded settings are the same, so the differences come from the crossing or road inputs.")
    return result


def _status(value):
    return {"existing": "an input crossing", "proposed": "proposed by QEHT"}.get(value, value or "without a status")


def write_csv(result, path):
    names = [n for n, _ in CHANGE_FIELDS]
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(names)
        for r in result["rows"]:
            w.writerow(["" if r[n] is None else round(r[n], 6) if isinstance(r[n], float) else r[n] for n in names])
    return path


# -- report ----------------------------------------------------------------

COLOURS = {ADDED: "#3a9e5f", REMOVED: "#c0392b", MOVED: "#d9822b", CHANGED: "#7b4fa3", UNCHANGED: "#7a8494"}


def changes_svg(result, width=1040):
    """Both roads and every crossing, coloured by what happened to it."""
    roads = [[list(map(tuple, part)) for part in r.parts] if r is not None else [] for r in result["roads"]]
    pts = [(r["x"], r["y"]) for r in result["rows"]] + [p for parts in roads for part in parts for p in part]
    if not pts:
        return ""
    x0, x1 = min(p[0] for p in pts), max(p[0] for p in pts)
    y0, y1 = min(p[1] for p in pts), max(p[1] for p in pts)
    span, pad = max(x1 - x0, y1 - y0, 1.0), 40
    height = int(min(max((y1 - y0) / span * (width - 2 * pad) + 2 * pad, 200), 520))
    s = min((width - 2 * pad) / max(x1 - x0, span * 1e-3), (height - 2 * pad) / max(y1 - y0, span * 1e-3))
    ox, oy = pad + (width - 2 * pad - (x1 - x0) * s) / 2, pad + (height - 2 * pad - (y1 - y0) * s) / 2

    def xy(p):
        return ox + (p[0] - x0) * s, oy + (y1 - p[1]) * s

    out = [f'<svg viewBox="0 0 {width} {height}" width="100%" role="img" aria-label="Plan of the changes">',
           f'<rect width="{width}" height="{height}" fill="#fff"/>']
    for parts, style in ((roads[0], 'stroke="#9aa3b2" stroke-width="4"'), (roads[1], 'stroke="#1f2a44" stroke-width="2"')):
        for part in parts:
            line = " L".join("{:.1f},{:.1f}".format(*xy(p)) for p in part)
            out.append(f'<path d="M{line}" fill="none" {style}/>')
    labelled = []
    for r in sorted(result["rows"], key=lambda r: r["change"] != UNCHANGED):
        x, y = xy((r["x"], r["y"]))
        out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{4 if r["change"] == UNCHANGED else 6}" '
                   f'fill="{COLOURS[r["change"]]}" stroke="#fff" stroke-width="1.5"/>')
        if r["change"] != UNCHANGED and all(abs(x - a) > 60 or abs(y - b) > 13 for a, b in labelled):
            labelled.append((x, y))
            out.append(f'<text x="{x + 8:.1f}" y="{y - 6:.1f}" font-size="11" fill="#1d2330" paint-order="stroke" '
                       f'stroke="#fff" stroke-width="3">{_e(r["uid_new"] or r["uid_old"])}</text>')
    x = pad
    for name, colour in COLOURS.items():
        out.append(f'<circle cx="{x}" cy="16" r="5" fill="{colour}"/><text x="{x + 9}" y="20" font-size="11" '
                   f'fill="#1d2330">{name}</text>')
        x += 90
    bar = 10 ** math.floor(math.log10(span / 4))
    bar = max(m * bar for m in (1, 2, 5) if m * bar <= span / 4)
    label = f"{bar / 1000:g} km" if bar >= 1000 else f"{bar:g} m"
    out.append(f'<rect x="{pad}" y="{height - 16}" width="{bar * s:.1f}" height="4" fill="#1f2a44"/>'
               f'<text x="{pad + bar * s + 6:.1f}" y="{height - 11}" font-size="11" fill="#1f2a44">{label}</text>'
               f'<text x="{width - pad}" y="20" font-size="11" text-anchor="end" fill="#1f2a44">North is up</text></svg>')
    return "\n".join(out)


def build_report(result, title="Change report"):
    c = result["counts"]
    dem = {True: "the same file", False: "different files", None: "not recorded in both"}[result["dem_same"]]
    cards = [("Added", c[ADDED]), ("Removed", c[REMOVED]), ("Moved", c[MOVED]), ("Changed", c[CHANGED]),
             ("Unchanged", c[UNCHANGED]), (f"Area {SIZE_RATIO:g}× or more apart", result["size_change"]),
             ("Ambiguous matches", result["ambiguous"])]
    body = [f"<h1>{_e(title)}</h1>", f'<p class="sub">Old: <code>{_e(result["old"])}</code><br>New: <code>{_e(result["new"])}</code></p>',
            '<div class="cards">' + "".join(f'<div class="card"><div class="k">{_e(k)}</div><div class="v">{v}</div></div>'
                                            for k, v in cards) + "</div>",
            f'<p class="note">Crossings are matched by location within {result["tolerance"]:g} m, one to one, not by ID. '
            f'<b>Moved</b>: the outlet is more than one cell ({result["cell"]:g} m) away. <b>Changed</b>: not moved, but a value '
            f'differs by more than {result["change_pct"]:g} %. An area ratio of {SIZE_RATIO:g} or more either way is a screening '
            "sign that a structure size could change; it is not a design check.</p>"]
    if result["notes"]:
        body.append('<ul class="warn">' + "".join(f"<li>{_e(n)}</li>" for n in result["notes"]) + "</ul>")
    svg = changes_svg(result)
    if svg:
        body.append(f"<h2>Plan</h2><figure>{svg}<figcaption>Crossings at their new outlets (removed ones at the old). "
                    "Grey line: old road; dark line: new road.</figcaption></figure>")
    body.append("<h2>What was different about the runs</h2>")
    lines = [f"<b>DEM:</b> {dem}."]
    if result["road"]:
        rd = result["road"]
        lines.append(f"<b>Road:</b> {rd['old_m']:,.0f} m and {rd['new_m']:,.0f} m long; "
                     + ("the same line." if rd["largest_m"] < 0.01 else f"up to {rd['largest_m']:,.1f} m apart."))
    body.append("<p>" + "<br>".join(lines) + "</p>")
    if result["settings"]:
        cut = [(k, *(v if len(v) <= 160 else v[:157] + "…" for v in (a, b))) for k, a, b in result["settings"]]
        body.append(_table(["Setting", "Old", "New"], [{"Setting": f"<code>{_e(k)}</code>", "Old": _e(a) or "–", "New": _e(b) or "–"}
                                                       for k, a, b in cut]))
    else:
        body.append("<p>Every recorded setting is the same.</p>")

    def pair(r, name):
        a, b, q = r[f"{name}_old"], r[f"{name}_new"], r[f"{name}_ratio"]
        text = f"{_fmt(a)} → {_fmt(b)}"
        return text + (f"<br><b>× {q:.2f}</b>" if q is not None and abs(q - 1) >= 0.005 else "")

    used = [v for v in VALUES if any(_has(r[f"{v[0]}_{s}"]) for r in result["rows"] for s in ("old", "new"))]
    cols = ["Change", "Old ID", "New ID", "Chainage (m)", "Shift (m)"] + [v[1] for v in used] + ["Notes"]
    num = {"Chainage (m)", "Shift (m)"} | {v[1] for v in used}
    for heading, keep in (("Crossings that differ", lambda r: r["change"] != UNCHANGED),
                          ("Unchanged crossings", lambda r: r["change"] == UNCHANGED)):
        rows = []
        for r in filter(keep, result["rows"]):
            ch = r["chainage_new_m"] if r["chainage_new_m"] is not None else r["chainage_old_m"]
            note = _e(r["note"])
            rows.append(dict({"Change": f'<span class="tag" style="background:{COLOURS[r["change"]]}">{r["change"]}</span>',
                              "Old ID": _e(r["uid_old"]) or "–", "New ID": _e(r["uid_new"]) or "–",
                              "Chainage (m)": "–" if ch is None else f"{ch:,.0f}",
                              "Shift (m)": "–" if r["outlet_shift_m"] is None else f"{r['outlet_shift_m']:,.0f}",
                              "Notes": ('<span class="flag">size could change</span>' + ("; " if note else "") if r["size_change"] else "")
                              + note}, **{v[1]: pair(r, v[0]) for v in used}))
        body.append(f"<h2>{heading}</h2>" + (_table(cols, rows, num) if rows else "<p>None.</p>"))
    return (f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>{_e(title)}</title><style>{CSS}</style></head>'
            f'<body><main>{"".join(body)}</main></body></html>')


def write_report(result, path, title="Change report"):
    with open(path, "w", encoding="utf-8") as f:
        f.write(build_report(result, title))
    return path
