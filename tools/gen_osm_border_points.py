"""Generate src/cn/osm_border_data_test.mbt: test points on both sides of
China's land border, taken from OpenStreetMap.

The region (tools/gen_china_boundary.py) takes the land border from LSIB and
Natural Earth. These points come from a third, independent source:
OpenStreetMap country boundaries (© OpenStreetMap contributors, ODbL 1.0),
as published in Overture Maps divisions release OVERTURE_RELEASE (subtype
country, class land).

Along every stretch of China's land border with a country in
gen_china_boundary.LSIB_BORDERS, and the Sikkim section of the border with
India, a station every STEP degrees; from each station, points DISTANCES
km into China and into the neighbour, perpendicular to the border. A point
is kept only if OpenStreetMap puts it in the expected country and at least
0.8 of its distance from the border (the border bends). Disputed areas are
left out: gen_china_boundary.KEEP_NE, Doklam (DOKLAM), and Overture's
disputed areas.

Each point is then checked against the generated region (parsed from
src/cn/boundary_data.mbt). Points where the region and OpenStreetMap
disagree are listed as exceptions with their distance from OpenStreetMap's
border and from the nearest LSIB China border line. Each must be within
LSIB_REACH km of an LSIB line, that is, a place where LSIB and
OpenStreetMap draw the line differently; otherwise the script stops. The
header gives the counts per distance, and the MoonBit test pins the number
of exceptions, so new ones show up as a failing test.

Needs: pip install shapely duckdb numpy
Usage:
    python3 tools/gen_osm_border_points.py lsib.gpkg [countries.parquet]
Without a path, the Overture file is read from Overture's public S3 bucket
(only the country rows near China are downloaded).
"""
import math
import os
import re
import sys

import duckdb
import numpy as np
from shapely import contains_xy, from_wkb, make_valid, points, prepare
from shapely.geometry import LineString, Polygon, box
from shapely.ops import unary_union
from shapely.strtree import STRtree

sys.path.insert(0, os.path.dirname(__file__))
import gen_china_boundary as gb  # noqa: E402

OVERTURE_RELEASE = "2026-11-18.0"
SRC = (f"s3://overturemaps-us-west-2/release/{OVERTURE_RELEASE}/theme=divisions/"
       "type=division_area/*.parquet")
HERE = os.path.dirname(__file__)
DATA = os.path.join(HERE, "..", "src", "cn", "boundary_data.mbt")
OUT = os.path.join(HERE, "..", "src", "cn", "osm_border_data_test.mbt")
STEP = 0.1  # degrees between stations along the border (~10 km)
DISTANCES = (1.0, 2.0, 5.0)  # km from the border
KM = 111.32
CHINA_CC = {"CN", "HK", "MO", "TW"}
DOKLAM = box(88.85, 27.2, 89.1, 27.45)  # China-Bhutan, disputed
LSIB_REACH = 5.0  # km; an exception must be this close to an LSIB China line


def load_countries(path):
    con = duckdb.connect()
    con.execute("INSTALL spatial; LOAD spatial;")
    if path is None:
        con.execute("INSTALL httpfs; LOAD httpfs; SET s3_region='us-west-2';")
        src = f"read_parquet('{SRC}', hive_partitioning=1)"
        where = ("subtype = 'country' AND bbox.xmax > 60 AND bbox.xmin < 150 "
                 "AND bbox.ymax > -5 AND bbox.ymin < 60 AND")
    else:
        src = f"'{path}'"
        where = ""
    rows = con.execute(
        f"SELECT country, ST_AsWKB(geometry) FROM {src} WHERE {where} class = 'land'").fetchall()
    frame = box(65, 10, 140, 58)
    land = {}
    for cc, wkb in rows:
        g = make_valid(from_wkb(bytes(wkb))).intersection(frame)
        if not g.is_empty:
            land.setdefault(cc, []).append(g)
    return {cc: unary_union(v) for cc, v in land.items()}


def load_region():
    """The generated region, rebuilt from boundary_data.mbt (cell grid and
    even-odd rings), as one geometry."""
    t = open(DATA).read()

    def arr(name):
        m = re.search(r"let " + name + r" : [^=]*= \[(.*?)\]", t, re.S)
        return [float(v) for v in m.group(1).replace("\n", " ").split(",") if v.strip()]

    kind = [int(v) for v in arr("cell_kind")]
    crs = [int(v) for v in arr("cell_ring_start")]
    rs = [int(v) for v in arr("ring_start")]
    xy = arr("region_xy")
    out = []
    for k, kd in enumerate(kind):
        x0, y0 = gb.CELL_LON0 + k % gb.NCOLS, gb.CELL_LAT0 + k // gb.NCOLS
        cell = box(x0, y0, x0 + 1, y0 + 1)
        if kd == 1:
            out.append(cell)
        elif kd == 2:
            g = None
            for r in range(crs[k], crs[k + 1]):
                ring = make_valid(Polygon([(xy[2 * p], xy[2 * p + 1]) for p in range(rs[r], rs[r + 1])]))
                g = ring if g is None else g.symmetric_difference(ring)
            if g is not None:
                out.append(g.intersection(cell))
    return unary_union(out).intersection(box(gb.W, gb.S, gb.E, gb.N))


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    _, china_lines = gb.read_lsib(sys.argv[1])
    lsib_line = unary_union(china_lines)
    land = load_countries(sys.argv[2] if len(sys.argv) > 2 else None)
    china = unary_union([land[c] for c in CHINA_CC if c in land])
    disputed = unary_union([box(*b) for b in gb.KEEP_NE.values()] + [DOKLAM] +
                           [g for c, g in land.items() if c.startswith("X")])
    for g in [china, disputed] + list(land.values()):
        prepare(g)
    segs = []
    for ln in gb.parts(china.boundary):
        cs = list(ln.coords)
        for k in range(0, len(cs) - 1, 200):
            segs.append(LineString(cs[k:k + 201]))
    tree = STRtree(segs)

    def border_km(x, y):
        idx = tree.query(box(x - 0.2, y - 0.2, x + 0.2, y + 0.2))
        near = unary_union([segs[i] for i in idx])
        return near.distance(points(x, y)) * KM

    neighbours = {c: land[c] for c in gb.LSIB_BORDERS if c in land}
    neighbours["IN"] = land["IN"].intersection(box(*gb.SIKKIM))
    for g in neighbours.values():
        prepare(g)
    rows = []  # (lat, lon, in_china, cc, km)
    for cc, g in sorted(neighbours.items()):
        shared = china.boundary.intersection(g.buffer(0.002))
        for ln in gb.parts(shared):
            if ln.geom_type != "LineString" or ln.length < STEP:
                continue
            n = int(ln.length / STEP)
            for i in range(n):
                s = (i + 0.5) * ln.length / n
                a, b = ln.interpolate(max(0.0, s - 0.01)), ln.interpolate(min(ln.length, s + 0.01))
                p = ln.interpolate(s)
                tx, ty = (b.x - a.x) * math.cos(math.radians(p.y)), b.y - a.y
                t = math.hypot(tx, ty)
                if t == 0:
                    continue
                # unit normal in km space, back to degrees
                nx, ny = -ty / t, tx / t
                for d in DISTANCES:
                    for sign in (1, -1):
                        x = p.x + sign * nx * d / (KM * math.cos(math.radians(p.y)))
                        y = p.y + sign * ny * d / KM
                        if disputed.contains(points(x, y)):
                            continue
                        if contains_xy(china, x, y):
                            inside = True
                        elif contains_xy(g, x, y):
                            inside = False
                        else:
                            continue
                        if border_km(x, y) < 0.8 * d:
                            continue
                        rows.append((round(y, 5), round(x, 5), inside, cc, d))
    region = load_region()
    prepare(region)
    ok, bad = [], []
    for r in rows:
        (ok if bool(contains_xy(region, r[1], r[0])) == r[2] else bad).append(r)
    far = []
    for i, r in enumerate(bad):
        km = lsib_line.distance(points(r[1], r[0])) * KM
        bad[i] = r + (round(km, 2),)
        if km > LSIB_REACH:
            far.append(bad[i])
    if far:
        sys.exit(f"region and OpenStreetMap disagree away from LSIB's line: {far}")
    china_pts = [(r[0], r[1]) for r in ok if r[2]]
    foreign_pts = [(r[0], r[1]) for r in ok if not r[2]]

    def flat(pairs):
        out, line = [], "  "
        for lat, lon in pairs:
            item = f"{lat!r}, {lon!r}, "
            if len(line) + len(item) > 80:
                out.append(line.rstrip())
                line = "  "
            line += item
        out.append(line.rstrip())
        return "\n".join(out)

    stats = []
    for d in DISTANCES:
        n = sum(1 for r in rows if r[4] == d)
        m = sum(1 for r in bad if r[4] == d)
        stats.append(f"{d:g} km: {n} points, {m} disagree")
    out = [
        "// Generated by tools/gen_osm_border_points.py. Do not edit.",
        "// Border points from OpenStreetMap country boundaries",
        "// (© OpenStreetMap contributors, ODbL 1.0, https://www.openstreetmap.org/copyright),",
        f"// via Overture Maps divisions release {OVERTURE_RELEASE}.",
        f"// Stations every {STEP} deg along China's land border with "
        f"{', '.join(sorted(neighbours))} (India: Sikkim only);",
        "// points 1, 2, and 5 km into each side. " + "; ".join(stats) + ".",
        "",
        "///|",
        "/// Points inside China near its land border (lat, lon pairs): offset.",
        "let osm_china_points : FixedArray[Double] = [",
        flat(china_pts),
        "]",
        "",
        "///|",
        "/// Points in a neighbouring country near China's border (lat, lon pairs): never offset.",
        "let osm_foreign_points : FixedArray[Double] = [",
        flat(foreign_pts),
        "]",
        "",
        "///|",
        "/// Points where OpenStreetMap and the region disagree: lat, lon, inside China",
        "/// in OpenStreetMap, country, distance from OpenStreetMap's border (km),",
        "/// distance from the nearest LSIB China border line (km).",
        "let osm_border_exceptions : Array[(Double, Double, Bool, String, Double, Double)] = [",
    ]
    for lat, lon, inside, cc, d, km in sorted(bad, key=lambda r: (-r[4], r[3])):
        out.append(f"  ({lat!r}, {lon!r}, {'true' if inside else 'false'}, \"{cc}\", {d!r}, {km!r}),")
    out += ["]", ""]
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out))
    print(f"wrote {OUT}: {len(china_pts)} Chinese, {len(foreign_pts)} foreign; " + "; ".join(stats))
    for r in sorted(bad, key=lambda r: -r[4])[:40]:
        print("  disagree:", r)


if __name__ == "__main__":
    main()
