"""Generate src/cn/boundary_data.mbt: the region where GCJ-02 and BD-09 apply.

The offsets apply only inside China. Everything else, including foreign
land, foreign coastal waters, and the open sea, is left unchanged. This
script builds the China region:

1. Chinese land: Natural Earth 1:10m admin-0 countries, China point of view,
   v5.1.2 (China, Hong Kong, Macau, Scarborough Shoal; public domain), plus
   Natural Earth 1:10m minor islands closer to China than to any other
   country and within 3 degrees of it, plus a few islands and reefs Natural
   Earth does not contain (EXTRA_CHINA: Pratas Island, Fiery Cross Reef, ...).
2. Foreign land: every other country, plus minor islands closer to a
   foreign country than to China and within 0.5 degree of it.
3. Chinese waters: sea within COAST degrees (about 83 km) of Chinese land
   that is closer to Chinese land than to foreign land (a median line,
   computed in STEP-degree rings and rounded towards the foreign side), plus
   the whole Bohai inside its closing line (BOHAI).
4. Land border corrections: Natural Earth's land border is off by 1-3 km
   in places (Mong Cai, Hyesan, and Khorgos fall on the Chinese side). Next
   to the land border the nearest town decides: every GeoNames town of
   1000+ people (CC BY 4.0) within BORDER_STRIP degrees of the border hands
   the part of its Voronoi cell (among those towns) within TOWN_REACH
   degrees (about 2 km, 4 km from 20 000 people, 5.5 km from 100 000) to
   the country GeoNames gives it. Towns in India are skipped:
   that whole border is disputed, and Natural Earth's China view is kept.
5. The region is clipped to the usual GCJ-02 box, simplified (TOL degrees,
   about 200 m), clipped to 1-degree cells, and written with a per-cell
   index: each cell is outside China, all China, or a list of rings tested
   with the even-odd rule.

A self-check runs before writing: Chinese cities, islands, and seas must be
inside; foreign capitals, border towns, coasts, islands, and seas must be
outside.

Needs: pip install shapely
Usage:
    python3 tools/gen_china_boundary.py cities1000.txt [countries.geojson [minor_islands.geojson]]
(cities1000.txt is inside https://download.geonames.org/export/dump/cities1000.zip;
GeoNames changes daily, so its SHA-256 is written to the output instead of
checked.) Without paths the Natural Earth files are downloaded from Natural
Earth's GitHub mirror. Their SHA-256 is checked.
"""

import hashlib
import json
import math
import os
import sys
import urllib.request

from shapely import voronoi_polygons
from shapely.geometry import MultiPoint, Point, Polygon, box, shape
from shapely.ops import unary_union
from shapely.strtree import STRtree

BASE = "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/v5.1.2/geojson/"
SOURCES = {
    "countries": (
        BASE + "ne_10m_admin_0_countries_chn.geojson",
        "a13bf5f310fde87bc0a5f994f8ce9bd706cc198d8ee37d221e61c2546b945372",
    ),
    "minor": (
        BASE + "ne_10m_minor_islands.geojson",
        "8c933ca7a4760256bdc46408355706e39764b0fa01c160c28888b90b4faec29f",
    ),
}
INSIDE = {"CHN", "HKG", "MAC", "SCR"}  # China, including Hong Kong and Macau
W, S, E, N = 72.004, 0.8293, 137.8347, 55.8271
COAST = 0.75  # Chinese coastal water kept, degrees from Chinese land (~83 km)
STEP = 0.02  # ring width of the median-line computation, degrees (~2 km)
TOL = 0.002  # simplification tolerance, degrees (about 200 m)
BORDER_STRIP = 0.05  # towns this close (degrees) to the land border are checked
# A town claims its Voronoi cell up to this radius (degrees), by population.
TOWN_REACH = ((100000, 0.05), (20000, 0.035), (0, 0.02))
CHINESE_CC = {"CN", "HK", "MO", "TW"}  # GeoNames country codes of China
# The Bohai inside its closing line (Laotieshan to Penglai): internal waters.
BOHAI = [(117.0, 37.0), (120.75, 37.0), (120.75, 37.83), (121.15, 38.73),
         (121.15, 41.3), (117.0, 41.3)]
MINOR_REACH = 0.5  # a foreign islet must be this close (degrees) to its country
CHINA_REACH = 3.0  # a Chinese islet must be this close (degrees) to China
# Islands and reefs of China that Natural Earth 1:10m does not contain
# (approximate positions; only their surrounding waters matter).
EXTRA_CHINA = {
    "Pratas Island": (20.7167, 116.7167), "Fiery Cross Reef": (9.549, 112.889),
    "Subi Reef": (10.923, 114.084), "Cuarteron Reef": (8.86, 112.84),
    "Johnson South Reef": (9.72, 114.28), "Gaven Reef": (10.21, 114.22),
    "Hughes Reef": (9.91, 114.50),
}
CELL_LON0, CELL_LAT0, NCOLS, NROWS = 72, 0, 66, 56  # 1-degree cells
OUT = os.path.join(os.path.dirname(__file__), "..", "src", "cn", "boundary_data.mbt")

# Self-check. Foreign: capitals, and coastal and island places that the
# previous (simplified-coast) data got wrong. China: inland, coastal and
# island cities, Hong Kong, Macau, Taiwan, and the South China Sea.
FOREIGN = {
    "Seoul": (37.5665, 126.9780), "Busan": (35.1796, 129.0756),
    "Pyongyang": (39.0392, 125.7625), "Nampo": (38.7375, 125.4078),
    "Osaka": (34.6937, 135.5023), "Naha airport": (26.1958, 127.6459),
    "Ishigaki": (24.3448, 124.1572), "Yonaguni": (24.4672, 123.0045),
    "Ulleungdo": (37.4845, 130.9057), "Hanoi": (21.0285, 105.8542),
    "Ha Long": (20.9599, 107.0425), "Vung Tau": (10.3460, 107.0843),
    "Con Dao": (8.6826, 106.6090), "Ly Son": (15.3800, 109.1190),
    "Ho Chi Minh City": (10.8231, 106.6297), "Vientiane": (17.9757, 102.6331),
    "Bangkok": (13.7563, 100.5018), "Pattaya": (12.9236, 100.8825),
    "Phnom Penh": (11.5564, 104.9282), "Yangon": (16.8409, 96.1735),
    "Sittwe": (20.1460, 92.8983), "Kawthaung": (9.9822, 98.5503),
    "Kuala Lumpur": (3.1390, 101.6869), "Penang": (5.4141, 100.3288),
    "Malacca": (2.1896, 102.2501), "Kota Kinabalu": (5.9804, 116.0735),
    "Singapore": (1.3521, 103.8198), "Manila": (14.5995, 120.9842),
    "Iloilo": (10.7202, 122.5621), "Puerto Princesa": (9.7392, 118.7353),
    "Boracay": (11.9674, 121.9248), "Basco": (20.4487, 121.9702),
    "Koror": (7.3419, 134.4792), "Kochi": (9.9312, 76.2673),
    "Male": (4.1755, 73.5093), "Colombo": (6.9271, 79.8612),
    "Ulaanbaatar": (47.8864, 106.9057), "Vladivostok": (43.1198, 131.8869),
    "Almaty": (43.2220, 76.8512), "Bishkek": (42.8746, 74.5698),
    "Kathmandu": (27.7172, 85.3240), "Thimphu": (27.4728, 89.6390),
    "Dhaka": (23.8103, 90.4125), "New Delhi": (28.6139, 77.2090),
    "Islamabad": (33.6844, 73.0479),
    "Kiên Hải": (9.97274, 104.8475), "Lipayran": (11.0593, 123.6342),
    "Litayan": (7.33583, 124.03472),
    "Philippine Sea": (20.0, 130.0), "Pacific south of Japan": (30.0, 135.0),
    "Bay of Bengal": (15.0, 88.0), "Arabian Sea": (15.0, 72.5),
    "Andaman Sea": (10.0, 96.0), "Sea of Japan": (40.0, 134.0),
    "Yellow Sea middle": (35.0, 123.0), "East China Sea far": (28.0, 125.5),
    "Celebes Sea": (4.0, 123.0), "Sea of Okhotsk": (52.0, 137.5),
    "South China Sea west of Luzon": (13.0, 118.5), "Gulf of Thailand": (9.0, 102.0),
    "Mong Cai": (21.526, 107.962), "Boten": (21.1833, 101.6667),
    "Khorgos (Kazakhstan)": (44.217, 80.40), "Hyesan": (41.4017, 128.1775),
    "Sinuiju": (40.1, 124.4), "Lao Cai": (22.4856, 103.9707),
    "Peter the Great Gulf": (42.6, 131.6), "Peter the Great Gulf 2": (42.8, 131.5),
    "off Rason": (42.2, 130.9), "Korea Bay, DPRK side": (39.4, 124.1),
}
CHINA = {
    "Beijing": (39.9087, 116.3975), "Shanghai": (31.2304, 121.4737),
    "Shenzhen": (22.5431, 114.0579), "Kashgar": (39.4704, 75.9898),
    "Urumqi": (43.8256, 87.6168), "Lhasa": (29.6500, 91.1000),
    "Kunming": (25.0389, 102.7183), "Nanning": (22.8170, 108.3665),
    "Harbin": (45.8038, 126.5349), "Hohhot": (40.8424, 111.7490),
    "Haikou": (20.0440, 110.1983), "Sanya": (18.2528, 109.5119),
    "Hong Kong": (22.3193, 114.1694), "Macau": (22.1987, 113.5439),
    "Taipei": (25.0330, 121.5654), "Kaohsiung": (22.6273, 120.3014),
    "Yongxing Island": (16.8340, 112.3380), "Dalian": (38.9140, 121.6147),
    "Qingdao": (36.0671, 120.3826), "Xiamen": (24.4798, 118.0894),
    "Zhoushan": (29.9853, 122.2072), "Beihai": (21.4733, 109.1201),
    "Weihai": (37.5131, 122.1204), "Hunchun": (42.8679, 130.3655),
    "Bohai centre": (38.7, 119.5), "Liaodong Bay": (40.3, 121.2),
    "Taiwan Strait": (24.5, 119.5), "Qiongzhou Strait": (20.2, 110.3),
    "Yangshan port": (30.62, 122.07), "Pratas": (20.7167, 116.7167),
    "Fiery Cross Reef": (9.549, 112.889),
    "Bohai 38.8,120.0": (38.8, 120.0), "Bohai 39.0,120.0": (39.0, 120.0),
    "Bohai 39.2,120.3": (39.2, 120.3), "Bohai 38.5,120.0": (38.5, 120.0),
    "Hekou (GeoNames)": (22.53851, 104.01109), "Dandong": (40.0, 124.35),
    "Dongxing": (21.5478, 107.9719), "Ruili": (24.0128, 97.8517),
    "Erenhot": (43.6531, 111.9775), "Manzhouli": (49.5978, 117.4339),
    "Heihe (gcoord)": (50.2434852, 127.5209846),
}


def load(name, path):
    url, digest = SOURCES[name]
    if path is None:
        with urllib.request.urlopen(url) as r:
            data = r.read()
    else:
        with open(path, "rb") as fh:
            data = fh.read()
    got = hashlib.sha256(data).hexdigest()
    if got != digest:
        sys.exit(f"{name}: SHA-256 mismatch: {got}")
    return json.loads(data)


def parts(geom):
    return list(getattr(geom, "geoms", [geom]))


def lands(countries, minor):
    """Chinese land and foreign land near the box, with their minor islands."""
    frame = box(W - 4.0, S - 4.0, E + 4.0, N + 4.0)
    china = unary_union(
        [shape(f["geometry"]) for f in countries["features"]
         if f["properties"]["ADM0_A3"] in INSIDE]
    ).intersection(frame)
    foreign = unary_union(
        [shape(f["geometry"]).intersection(frame) for f in countries["features"]
         if f["properties"]["ADM0_A3"] not in INSIDE]
    )
    fparts = parts(foreign)
    tree = STRtree(fparts)
    foreign_islets, china_islets = [], []
    for f in minor["features"]:
        m = shape(f["geometry"])
        if not frame.intersects(m):
            continue
        df = fparts[tree.nearest(m)].distance(m)
        dc = china.distance(m)
        if df < dc and df < MINOR_REACH:
            foreign_islets.append(m)
        elif dc <= df and dc < CHINA_REACH:
            china_islets.append(m)
    china_islets += [Point(lon, lat).buffer(0.01) for lat, lon in EXTRA_CHINA.values()]
    china_land = unary_union([china] + china_islets)
    foreign_land = unary_union([foreign] + foreign_islets)
    return china_land, foreign_land, len(china_islets), len(foreign_islets)


def chinese_waters(china_land, foreign_land):
    """Sea within COAST of Chinese land and closer to it than to foreign land.

    A point is kept when, for some ring radius r = k * STEP, it is within r of
    Chinese land and further than r from foreign land, so ties and points
    within STEP of the median line go to the foreign side.
    """
    c = china_land.simplify(0.005)
    near = c.buffer(2 * COAST + 0.1, 4)
    f = foreign_land.intersection(near).simplify(0.005)
    rings = []
    for k in range(1, int(round(COAST / STEP)) + 1):
        r = k * STEP
        rings.append(c.buffer(r, 4).difference(f.buffer(r, 4)))
    return unary_union(rings)


def read_towns(path):
    """GeoNames towns as (name, country code, lat, lon, population), and the
    file's SHA-256."""
    raw = open(path, "rb").read()
    towns = []
    for line in raw.decode("utf-8").splitlines():
        f = line.split("\t")
        towns.append((f[1], f[8], float(f[4]), float(f[5]), int(f[14] or 0)))
    return towns, hashlib.sha256(raw).hexdigest()


def border_fixes(china_land, foreign_land, towns):
    """Areas to hand to China and to foreign countries next to the land border:
    around every GeoNames town near the border, the part of its Voronoi cell
    within TOWN_REACH goes to the town's country. Also returns the towns that
    Natural Earth put on the wrong side."""
    border = china_land.boundary.intersection(foreign_land.buffer(0.002))
    strip = border.buffer(BORDER_STRIP)
    # India's border with China is disputed along its whole length; there
    # Natural Earth's China view is kept.
    near = [t for t in towns if t[1] != "IN" and strip.contains(Point(t[3], t[2]))]
    pts = MultiPoint([(t[3], t[2]) for t in near])
    cells = voronoi_polygons(pts, extend_to=strip.envelope.buffer(1.0))
    by_point = {}
    for cell in cells.geoms:
        for k, t in enumerate(near):
            if k not in by_point and cell.contains(Point(t[3], t[2])):
                by_point[k] = cell
                break
    to_china, to_foreign, fixed = [], [], []
    for k, (name, cc, lat, lon, pop) in enumerate(near):
        p = Point(lon, lat)
        chinese = cc in CHINESE_CC
        if k not in by_point:
            continue
        reach = next(r for least, r in TOWN_REACH if pop >= least)
        piece = by_point[k].intersection(p.buffer(reach, 16))
        (to_china if chinese else to_foreign).append(piece)
        if chinese != china_land.contains(p):
            fixed.append(f"{name} ({cc})")
    return unary_union(to_china), unary_union(to_foreign), fixed


def build(countries, minor, towns):
    """The China region inside the box, before simplification, and a summary
    of what went into it."""
    china_land, foreign_land, n_china, n_foreign = lands(countries, minor)
    waters = chinese_waters(china_land, foreign_land)
    bohai = Polygon(BOHAI).difference(foreign_land)
    region = unary_union([china_land, waters, bohai]).difference(foreign_land)
    to_china, to_foreign, fixed = border_fixes(china_land, foreign_land, towns)
    region = unary_union([region.difference(to_foreign), to_china])
    info = {"china_islets": n_china, "foreign_islets": n_foreign, "fixed": fixed}
    return region.intersection(box(W, S, E, N)), info


def rings_of(geom):
    out = []
    for p in parts(geom):
        if p.is_empty or p.geom_type != "Polygon":
            continue
        out.append([(round(x, 4), round(y, 4)) for x, y in p.exterior.coords[:-1]])
        for hole in p.interiors:
            out.append([(round(x, 4), round(y, 4)) for x, y in hole.coords[:-1]])
    return [r for r in out if len(r) >= 3]


def even_odd(rings, lon, lat):
    inside = False
    for pts in rings:
        for i in range(len(pts)):
            (x1, y1), (x2, y2) = pts[i - 1], pts[i]
            if (y1 > lat) != (y2 > lat) and lon < x1 + (lat - y1) * (x2 - x1) / (y2 - y1):
                inside = not inside
    return inside


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    towns, towns_sha = read_towns(sys.argv[1])
    countries = load("countries", sys.argv[2] if len(sys.argv) > 2 else None)
    minor = load("minor", sys.argv[3] if len(sys.argv) > 3 else None)
    region, info = build(countries, minor, towns)
    n_china_islets, n_foreign_islets = info["china_islets"], info["foreign_islets"]
    region = region.simplify(TOL, preserve_topology=True)

    kinds, cell_start, ring_start, xy = [], [0], [0], []
    cells = {}
    for j in range(NROWS):
        for i in range(NCOLS):
            cell = box(CELL_LON0 + i, CELL_LAT0 + j, CELL_LON0 + i + 1, CELL_LAT0 + j + 1)
            piece = region.intersection(cell)
            if piece.is_empty or piece.area == 0.0:
                kinds.append(0)
            elif abs(piece.area - cell.area) < 1e-12 and len(rings_of(piece)) == 1:
                kinds.append(1)
            else:
                kinds.append(2)
                rings = rings_of(piece)
                cells[(i, j)] = rings
                for pts in rings:
                    for x, y in pts:
                        xy += [x, y]
                    ring_start.append(len(xy) // 2)
            cell_start.append(len(ring_start) - 1)

    def in_china(lat, lon):
        i, j = math.floor(lon - CELL_LON0), math.floor(lat - CELL_LAT0)
        k = kinds[j * NCOLS + i]
        return k == 1 or (k == 2 and even_odd(cells[(i, j)], lon, lat))

    bad = [n for n, (la, lo) in FOREIGN.items() if in_china(la, lo)]
    bad += [n for n, (la, lo) in CHINA.items() if not in_china(la, lo)]
    if bad:
        sys.exit(f"self-check failed for: {bad}")

    def arr(vals, fmt):
        lines, line = [], "  "
        for v in vals:
            item = fmt(v) + ", "
            if len(line) + len(item) > 80:
                lines.append(line.rstrip())
                line = "  "
            line += item
        lines.append(line.rstrip())
        return "\n".join(lines)

    nfull, npart = kinds.count(1), kinds.count(2)
    out = [
        "// Generated by tools/gen_china_boundary.py. Do not edit.",
        "// Source: Natural Earth 1:10m admin-0 countries, China point of view, and",
        "// 1:10m minor islands (v5.1.2, public domain), https://www.naturalearthdata.com/",
        "// and GeoNames cities1000 (https://www.geonames.org/, CC BY 4.0),",
        f"// dump SHA-256 {towns_sha}.",
        f"// China region: Chinese land and {n_china_islets} Chinese islets, plus the sea within",
        f"// {COAST} deg of them that is closer to China than to foreign land",
        f"// ({n_foreign_islets} foreign islets added), plus the Bohai; land border corrected",
        f"// at {len(info['fixed'])} GeoNames towns; simplified to {TOL} deg.",
        f"// 1-degree cells from ({CELL_LON0}E, {CELL_LAT0}N): {nfull} full, {npart} partial;",
        f"// {len(ring_start) - 1} rings, {len(xy) // 2} vertices.",
        "",
        "///|",
        "/// Cell grid: first longitude, first latitude, columns, rows (1-degree cells).",
        f"let cell_lon0 : Double = {CELL_LON0}.0",
        "",
        "///|",
        f"let cell_lat0 : Double = {CELL_LAT0}.0",
        "",
        "///|",
        f"let cell_cols : Int = {NCOLS}",
        "",
        "///|",
        f"let cell_rows : Int = {NROWS}",
        "",
        "///|",
        "/// Per cell, row by row: 0 = outside China, 1 = all China, 2 = test rings.",
        "let cell_kind : FixedArray[Int] = [",
        arr(kinds, str),
        "]",
        "",
        "///|",
        "/// First ring of each cell in `ring_start`; one extra entry at the end.",
        "let cell_ring_start : FixedArray[Int] = [",
        arr(cell_start, str),
        "]",
        "",
        "///|",
        "/// First vertex of each ring in `region_xy`; one extra entry at the end.",
        "let ring_start : FixedArray[Int] = [",
        arr(ring_start, str),
        "]",
        "",
        "///|",
        "/// Ring vertices as lon, lat pairs (degrees).",
        "let region_xy : FixedArray[Double] = [",
        arr(xy, lambda v: f"{v:.4f}"),
        "]",
        "",
    ]
    with open(OUT, "w") as fh:
        fh.write("\n".join(out))
    print(f"wrote {OUT}: {nfull} full cells, {npart} partial, {len(ring_start) - 1} rings, "
          f"{len(xy) // 2} vertices, {n_china_islets} Chinese and {n_foreign_islets} foreign islets")
    print("border corrections:", ", ".join(info["fixed"]))


if __name__ == "__main__":
    main()
