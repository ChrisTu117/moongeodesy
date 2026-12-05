"""Generate src/cn/towns_data_test.mbt: test points for "offset only in China".

The rule under test: every conversion in `cn` returns a point outside China
unchanged, and offsets points inside China. Test points:

1. GeoNames towns (https://www.geonames.org/, CC BY 4.0), a data set
   independent of the Natural Earth and LSIB borders used to build the region. Every
   town of 5000 or more people:
   - foreign towns (country not CN, HK, MO, TW) in the GCJ-02 box or within
     2 degrees of it: all of them, must be outside China;
   - foreign towns further away: every 5th, must be outside China;
   - towns in CN, HK, MO, TW: all of them, must be inside China.
   Left out: towns within 0.01 degree (about 1 km) of China's land border,
   where the data sets differ, and towns that GeoNames assigns to another
   country but Natural Earth's China point of view assigns to China
   (disputed areas); both counts are written to the file header.
   A town that breaks the rule is listed by name as an exception.
2. A grid every 0.5 degree (offset by 0.25) over the box and 1 degree beyond,
   classified from the rule, not from the generated region: outside China
   are points beyond the box, sea more than 0.75 degree from Chinese land
   (outside the Bohai), and foreign land or sea closer to foreign land than
   to Chinese land; inside are Chinese land and sea within 0.75 degree of it
   and closer to it, and the Bohai. Points within 0.05 degree of a deciding
   distance or within 0.06 degree of the land border are left out; the
   white-box test covers the edges.

GeoNames publishes a new dump every day, so the file records the dump's
SHA-256 instead of checking one.

Needs: pip install shapely
Usage:
    python3 tools/gen_cn_towns.py cities5000.txt lsib.gpkg countries.geojson minor_islands.geojson
(the LSIB GeoPackage and Natural Earth files are what tools/gen_china_boundary.py
used; they are needed to rebuild the same region.)
(cities5000.txt is inside https://download.geonames.org/export/dump/cities5000.zip)
"""
import hashlib
import json
import os
import sys

from shapely import prepared
from shapely.geometry import Point, Polygon, box

sys.path.insert(0, os.path.dirname(__file__))
import gen_china_boundary as gb  # noqa: E402

OUT = os.path.join(os.path.dirname(__file__), "..", "src", "cn", "towns_data_test.mbt")
CHINESE = {"CN", "HK", "MO", "TW"}
NEAR_BORDER = 0.01
NEAR_BOX = 2.0
WORLD_SAMPLE = 5
MARGIN = 0.05


def flat(rows):
    out, line = [], "  "
    for lat, lon in rows:
        item = f"{lat!r}, {lon!r}, "
        if len(line) + len(item) > 80:
            out.append(line.rstrip())
            line = "  "
        line += item
    out.append(line.rstrip())
    return "\n".join(out)


def array(doc, name, rows):
    return ["///|", f"/// {doc}", f"let {name} : FixedArray[Double] = [", flat(rows), "]", ""]


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    raw = open(sys.argv[1], "rb").read()
    digest = hashlib.sha256(raw).hexdigest()
    lsib = gb.read_lsib(sys.argv[2])
    countries = gb.load("countries", sys.argv[3])
    minor = gb.load("minor", sys.argv[4])
    region, _ = gb.build(countries, minor, lsib)
    region = prepared.prep(region.simplify(gb.TOL, preserve_topology=True))
    china_land, foreign_land, _, _ = gb.lands(countries, minor)
    china_land, foreign_land, _, _ = gb.lsib_border(china_land, foreign_land, lsib)
    pchina = prepared.prep(china_land)
    border = china_land.boundary.intersection(foreign_land.buffer(0.002)).buffer(NEAR_BORDER)
    border = prepared.prep(border)
    near_box = box(gb.W - NEAR_BOX, gb.S - NEAR_BOX, gb.E + NEAR_BOX, gb.N + NEAR_BOX)

    foreign_towns, world_towns, china_towns = [], [], []
    foreign_bad, china_bad = [], []
    disputed = near = far = 0
    for line in raw.decode("utf-8").splitlines():
        f = line.split("\t")
        name, lat, lon, cc = f[1], float(f[4]), float(f[5]), f[8]
        p = Point(lon, lat)
        in_box = gb.W <= lon <= gb.E and gb.S <= lat <= gb.N
        if cc not in CHINESE and not near_box.contains(p):
            far += 1
            if far % WORLD_SAMPLE == 0:
                world_towns.append((lat, lon))
            continue
        if border.contains(p):
            near += 1
            continue
        if cc in CHINESE:
            if in_box and region.contains(p):
                china_towns.append((lat, lon))
            else:
                china_bad.append((name, cc, lat, lon))
            continue
        if pchina.contains(p):
            disputed += 1
            continue
        if in_box and region.contains(p):
            foreign_bad.append((name, cc, lat, lon))
        else:
            foreign_towns.append((lat, lon))

    # Grid: classify from the rule with margins, using distances to the land.
    cs = china_land.simplify(0.005)
    fs = foreign_land.simplify(0.005)
    bohai = prepared.prep(Polygon(gb.BOHAI).buffer(-MARGIN))
    bohai_near = prepared.prep(Polygon(gb.BOHAI).buffer(MARGIN))
    land_border = china_land.boundary.intersection(foreign_land.buffer(0.002))
    border_zone = prepared.prep(land_border.buffer(NEAR_BORDER + MARGIN))
    grid_out, grid_in = [], []
    lat = gb.S - 1.0 + 0.25
    while lat < gb.N + 1.0:
        lon = gb.W - 1.0 + 0.25
        while lon < gb.E + 1.0:
            p = Point(lon, lat)
            q = (round(lat, 4), round(lon, 4))
            lon += 0.5
            if not (gb.W <= p.x <= gb.E and gb.S <= p.y <= gb.N):
                grid_out.append(q)
                continue
            if not (gb.W + MARGIN < p.x < gb.E - MARGIN and gb.S + MARGIN < p.y < gb.N - MARGIN):
                continue
            if border_zone.contains(p):
                continue
            if bohai.contains(p):
                grid_in.append(q)
                continue
            if bohai_near.contains(p):
                continue
            dc, df = cs.distance(p), fs.distance(p)
            if dc > gb.COAST + MARGIN or df + MARGIN < dc:
                grid_out.append(q)
            elif dc < gb.COAST - MARGIN and dc + gb.STEP + MARGIN < df:
                grid_in.append(q)
        lat += 0.5
    grid_bad = [q for q in grid_out if region.contains(Point(q[1], q[0]))]
    grid_bad += [q for q in grid_in if not region.contains(Point(q[1], q[0]))]
    if grid_bad:
        sys.exit(f"grid points on the wrong side: {grid_bad[:20]}")

    out = [
        "// Generated by tools/gen_cn_towns.py. Do not edit.",
        "// GeoNames cities5000 (https://www.geonames.org/, CC BY 4.0),",
        f"// dump SHA-256 {digest}.",
        f"// Foreign towns in or within {NEAR_BOX} deg of the GCJ-02 box: "
        f"{len(foreign_towns) + len(foreign_bad)};",
        f"// further away: every {WORLD_SAMPLE}th of {far}, {len(world_towns)} towns;",
        f"// towns in CN/HK/MO/TW: {len(china_towns) + len(china_bad)}.",
        f"// Left out: {near} within {NEAR_BORDER} deg of China's land border,",
        f"// {disputed} disputed (China in Natural Earth's China view).",
        f"// Grid every 0.5 deg: {len(grid_out)} points outside China, {len(grid_in)} inside.",
        "",
    ]
    out += array("Foreign towns in or near the box (lat, lon pairs): never offset.",
                 "foreign_towns", foreign_towns)
    out += array("A sample of foreign towns elsewhere in the world: never offset.",
                 "world_towns", world_towns)
    out += array("Towns in China, Hong Kong, Macau, and Taiwan: offset.",
                 "china_towns", china_towns)
    out += array("Grid points outside China (open sea, foreign land and coasts, beyond "
                 "the box).", "grid_outside", grid_out)
    out += array("Grid points inside China (Chinese land and coastal water).",
                 "grid_inside", grid_in)
    out += ["///|",
            "/// Towns that break the rule, if any: name, country, lat, lon.",
            "let town_exceptions : Array[(String, String, Double, Double)] = ["]
    for name, cc, lat, lon in foreign_bad + china_bad:
        out.append(f"  ({json.dumps(name, ensure_ascii=False)}, {json.dumps(cc)}, {lat!r}, {lon!r}),")
    out += ["]", ""]
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out))
    print(f"wrote {OUT}: {len(foreign_towns)} foreign near box, {len(world_towns)} world, "
          f"{len(china_towns)} Chinese, grid {len(grid_out)} out / {len(grid_in)} in, "
          f"{near} near border, {disputed} disputed")
    print("foreign towns inside China:", foreign_bad)
    print("Chinese towns outside China:", china_bad)


if __name__ == "__main__":
    main()
