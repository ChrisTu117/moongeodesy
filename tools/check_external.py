#!/usr/bin/env python3
"""Recompute every number the README shows with tools that are not this library.

Runs each command-line example from the README (and the GCJ-02 conversion
on a list of named places), then recomputes the same quantity with an
outside tool and prints one row per value: ours, theirs, difference, bound.

    uv run --no-project --with pyproj --with geographiclib --with mgrs \
        --with 'pygeomag>=1.1' --with coord-convert python tools/check_external.py

(or pip install those five packages and run it with python3). Last run
with pyproj 3.7.2 (PROJ 9.5.1), geographiclib 2.1, mgrs 1.7.1, pygeomag
1.1.0, coord-convert 0.2.1: 93 of 93 agree. Set MOON_TARGET_DIR to build
somewhere other than ./_build.

Outside tools:
  - PROJ 9 (pyproj): geodesics (pyproj.Geod), ECEF, Albers and Lambert
    projections, and their scale factors and convergence (Proj.get_factors);
  - geographiclib (Python): geodesic lines, for the rhumb-line meridian arc
    and the intersection check;
  - mgrs (NGA GeoTrans): the MGRS string;
  - pygeomag: an independent WMM2025 implementation with NOAA's coefficients;
  - coord-convert: the published GCJ-02 / BD-09 formulas;
  - for "is this place in China?": the country code GeoNames gives each
    place, not something computed from this library's border data.

Exits with status 1 if any row is outside its bound.
"""

import math
import os
import subprocess
import sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")

rows = []


def run(*args):
    """Run the README's CLI and return its `key: value` output as a dict."""
    td = os.environ.get("MOON_TARGET_DIR")
    out = subprocess.run(
        ["moon", "run", *(["--target-dir", td] if td else []), "src/examples/cli", "--", *args],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    vals = {}
    for line in out.splitlines():
        if ": " in line:
            k, v = line.split(": ", 1)
            try:
                vals[k.strip()] = float(v)
            except ValueError:
                vals[k.strip()] = v.strip()
    return vals


def check(what, ours, theirs, bound, unit=""):
    diff = abs(ours - theirs)
    ok = diff <= bound
    rows.append((what, ours, theirs, diff, bound, unit, ok))


def angle_diff(a, b):
    return abs((a - b + 180.0) % 360.0 - 180.0)


def check_angle(what, ours, theirs, bound):
    """Like check, for angles in degrees (differences taken modulo 360)."""
    theirs = (theirs + 180.0) % 360.0 - 180.0
    diff = angle_diff(ours, theirs)
    rows.append((what, ours, theirs, diff, bound, "deg", diff <= bound))


def main():
    import geographiclib.geodesic as glg
    import mgrs
    import pyproj
    from coord_convert import transform as cc
    from pygeomag import GeoMag

    geod = pyproj.Geod(ellps="WGS84")
    gl = glg.Geodesic.WGS84

    # geod inverse: Beijing -> Shanghai
    r = run("geod", "inverse", "39.9087", "116.3975", "31.2304", "121.4737")
    az1, az2, s = geod.inv(116.3975, 39.9087, 121.4737, 31.2304)
    check("geod inverse distance", r["distance_m"], s, 1e-8, "m")
    check("geod inverse azimuth1", r["azimuth1_deg"], az1, 1e-9, "deg")
    # PROJ returns the back azimuth at point 2; the forward one is 180 deg off.
    check_angle("geod inverse azimuth2", r["azimuth2_deg"], az2 + 180.0, 1e-9)
    check("README: Beijing-Shanghai 1066676.4 m", round(r["distance_m"], 1), 1066676.4, 0.0, "m")

    # geod direct: 1000 km due east from Shenzhen (PROJ: back azimuth again)
    r = run("geod", "direct", "22.5431", "114.0579", "90", "1000000")
    lon2, lat2, az2 = geod.fwd(114.0579, 22.5431, 90.0, 1000000.0)
    check("geod direct lat2", r["lat2"], lat2, 1e-11, "deg")
    check("geod direct lon2", r["lon2"], lon2, 1e-11, "deg")
    check_angle("geod direct azimuth2", r["azimuth2_deg"], az2 + 180.0, 1e-9)

    # rhumb inverse: London -> Tokyo. Textbook formulas: isometric latitude
    # for the azimuth, meridian arc (from geographiclib) / cos(azimuth).
    r = run("rhumb", "inverse", "51.4778", "-0.0015", "35.6762", "139.6503")
    e = math.sqrt(gl.f * (2 - gl.f))

    def psi(phi):
        p = math.radians(phi)
        return math.asinh(math.tan(p)) - e * math.atanh(e * math.sin(p))

    dlon = math.radians(139.6503 - (-0.0015))
    azi = math.atan2(dlon, psi(35.6762) - psi(51.4778))
    mu = gl.Inverse(51.4778, 0.0, 35.6762, 0.0)["s12"]  # meridian arc
    check("rhumb azimuth", r["azimuth_deg"], math.degrees(azi) % 360, 1e-9, "deg")
    check("rhumb distance", r["distance_m"], abs(mu / math.cos(azi)), 1e-6, "m")

    # intersect closest: walk x along the first geodesic and y along the
    # second with geographiclib; the two points must coincide.
    r = run("intersect", "closest", "0", "0", "45", "45", "10", "135")
    p1 = gl.Direct(0.0, 0.0, 45.0, r["x_m"])
    p2 = gl.Direct(45.0, 10.0, 135.0, r["y_m"])
    gap = gl.Inverse(p1["lat2"], p1["lon2"], p2["lat2"], p2["lon2"])["s12"]
    check("intersect: the two points coincide", gap, 0.0, 1e-6, "m")

    # enu forward: PROJ ECEF, rotated into the local frame by hand.
    r = run("enu", "forward", "39.9087", "116.3975", "39.9097", "116.3985", "50")
    to_ecef = pyproj.Transformer.from_crs("EPSG:4979", "EPSG:4978", always_xy=True)
    x0, y0, z0 = to_ecef.transform(116.3975, 39.9087, 0.0)
    x1, y1, z1 = to_ecef.transform(116.3985, 39.9097, 50.0)
    dx, dy, dz = x1 - x0, y1 - y0, z1 - z0
    la, lo = math.radians(39.9087), math.radians(116.3975)
    east = -math.sin(lo) * dx + math.cos(lo) * dy
    north = (-math.sin(la) * math.cos(lo) * dx - math.sin(la) * math.sin(lo) * dy
             + math.cos(la) * dz)
    up = (math.cos(la) * math.cos(lo) * dx + math.cos(la) * math.sin(lo) * dy
          + math.sin(la) * dz)
    check("enu east", r["east_m"], east, 1e-6, "m")
    check("enu north", r["north_m"], north, 1e-6, "m")
    check("enu up", r["up_m"], up, 1e-6, "m")

    # coord: the published GCJ-02 / BD-09 formulas (coord-convert).
    r = run("coord", "wgs2gcj", "39.9087", "116.3975")
    glon, glat = cc.wgs2gcj(116.3975, 39.9087)
    check("coord wgs2gcj lat", r["lat"], glat, 1e-11, "deg")
    check("coord wgs2gcj lon", r["lon"], glon, 1e-11, "deg")
    r = run("coord", "wgs2bd", "39.9087", "116.3975")
    blon, blat = cc.wgs2bd(116.3975, 39.9087)
    check("coord wgs2bd lat", r["lat"], blat, 1e-11, "deg")
    check("coord wgs2bd lon", r["lon"], blon, 1e-11, "deg")
    # The exact inverses: going forward again with coord-convert must give
    # back the input.
    r = run("coord", "gcj2wgs", "39.91010", "116.40374")
    flon, flat = cc.wgs2gcj(r["lon"], r["lat"])
    check("coord gcj2wgs round trip lat", flat, 39.91010, 1e-9, "deg")
    check("coord gcj2wgs round trip lon", flon, 116.40374, 1e-9, "deg")
    r = run("coord", "bd2wgs", "39.91645", "116.41012")
    flon, flat = cc.wgs2bd(r["lon"], r["lat"])
    check("coord bd2wgs round trip lat", flat, 39.91645, 1e-9, "deg")
    check("coord bd2wgs round trip lon", flon, 116.41012, 1e-9, "deg")

    # mag: pygeomag, WMM2025 (time as a decimal year, the WMM convention).
    r = run("mag", "39.9087", "116.3975", "2026-11-10")
    t = 2026 + (313 + 1 - 1) / 365.0  # 2026-11-10 is day 314
    gm = GeoMag(coefficients_file="wmm/WMM_2025.COF")
    m = gm.calculate(glat=39.9087, glon=116.3975, alt=0.0, time=t)
    check("mag declination", r["declination_deg"], m.d, 2e-9, "deg")
    check("mag inclination", r["inclination_deg"], m.i, 2e-9, "deg")
    for key, val in (("x_nt", m.x), ("y_nt", m.y), ("z_nt", m.z), ("h_nt", m.h), ("f_nt", m.f)):
        check("mag " + key, r[key], val, 0.01, "nT")
    check("README: Beijing declination -7.56", round(r["declination_deg"], 2), -7.56, 0.0, "deg")

    # albers / lcc: PROJ, with its scale factors and convergence.
    r = run("albers", "forward", "25", "47", "0", "105", "39.9087", "116.3975")
    aea = pyproj.Proj("+proj=aea +lat_1=25 +lat_2=47 +lat_0=0 +lon_0=105 +ellps=WGS84")
    x, y = aea(116.3975, 39.9087)
    fa = aea.get_factors(116.3975, 39.9087)
    check("albers easting", r["easting_m"], x, 1e-6, "m")
    check("albers northing", r["northing_m"], y, 1e-6, "m")
    check("albers parallel scale", r["scale"], fa.parallel_scale, 1e-9, "")
    check_angle("albers convergence", r["convergence_deg"], fa.meridian_convergence, 1e-9)
    check("README: Albers easting 956117.8", round(r["easting_m"], 1), 956117.8, 0.0, "m")
    r = run("lcc", "reverse", "25", "47", "0", "105", "1000000", "4000000")
    lcc = pyproj.Proj("+proj=lcc +lat_1=25 +lat_2=47 +lat_0=0 +lon_0=105 +ellps=WGS84")
    lon, lat = lcc(1000000.0, 4000000.0, inverse=True)
    fl = lcc.get_factors(lon, lat)
    check("lcc reverse lat", r["lat"], lat, 1e-9, "deg")
    check("lcc reverse lon", r["lon"], lon, 1e-9, "deg")
    check("lcc scale", r["scale"], fl.meridional_scale, 1e-9, "")
    check_angle("lcc convergence", r["convergence_deg"], fl.meridian_convergence, 1e-9)

    # MGRS string from the README (NGA GeoTrans via the mgrs package).
    theirs = mgrs.MGRS().toMGRS(39.9087, 116.3975, MGRSPrecision=5)
    rows.append(("README: MGRS 50SMK4850217797", "50SMK4850217797", theirs,
                 0.0, 0.0, "", theirs == "50SMK4850217797"))

    # GCJ-02 and BD-09 only inside China: every foreign place unchanged,
    # every Chinese one moved. Pairs across the border are a few km apart.
    # (name, lat, lon, in China): coordinates and country from GeoNames
    # (cities5000/cities1000, country code CN, HK, MO, or TW = China).
    places = [
        ("Seoul, KR", 37.566, 126.9784, False),
        ("Pyongyang, KP", 39.03385, 125.75432, False),
        ("Sinuiju, KP (across the Yalu from Dandong)", 40.10056, 124.39806, False),
        ("Dandong, CN", 40.12917, 124.39472, True),
        ("Blagoveshchensk, RU (across the Amur from Heihe)", 50.27593, 127.52637, False),
        ("Heihe, CN", 50.24413, 127.49016, True),
        ("Lao Cai, VN (across the Red River from Hekou)", 22.48556, 103.97066, False),
        ("Mong Cai, VN (across the Beilun from Dongxing)", 21.52471, 107.96619, False),
        ("Dongxing, CN", 21.55, 107.96667, True),
        ("Hanoi, VN", 21.0245, 105.84117, False),
        ("Vientiane, LA", 17.96667, 102.6, False),
        ("Ulan Bator, MN", 47.90771, 106.88324, False),
        ("Erenhot, CN", 43.6475, 111.97667, True),
        ("Manzhouli, CN", 49.6, 117.43333, True),
        ("Almaty, KZ", 43.25249, 76.9115, False),
        ("Kathmandu, NP", 27.70169, 85.3206, False),
        ("Yangon, MM", 16.80528, 96.15611, False),
        ("Vladivostok, RU", 43.10562, 131.87353, False),
        ("Naha, JP", 26.213, 127.67851, False),
        ("George Town (Penang), MY", 5.41123, 100.33543, False),
        ("Yellow Sea, open sea", 35.0, 124.0, False),
        ("Beijing, CN", 39.9075, 116.39723, True),
        ("Hong Kong, HK", 22.27832, 114.17469, True),
        ("Macau, MO", 22.20056, 113.54611, True),
        ("Taipei, TW", 25.05306, 121.52639, True),
        ("Kashgar, CN", 39.46718, 75.98675, True),
        ("Sanya, CN", 18.25435, 109.50947, True),
    ]
    for name, lat, lon, in_china in places:
        for conv in ("wgs2gcj", "wgs2bd"):
            r = run("coord", conv, str(lat), str(lon))
            moved = max(abs(r["lat"] - lat), abs(r["lon"] - lon)) > 1e-9
            rows.append((f"{conv} {name}: {'offset' if in_china else 'unchanged'}",
                         "offset" if moved else "unchanged",
                         "offset" if in_china else "unchanged",
                         0.0, 0.0, "", moved == in_china))

    bad = 0
    for what, ours, theirs, diff, bound, unit, ok in rows:
        if not ok:
            bad += 1
        if isinstance(ours, str):
            print(f"{'PASS' if ok else 'FAIL'}  {what}: ours {ours}, expected {theirs}")
        else:
            print(f"{'PASS' if ok else 'FAIL'}  {what}: ours {ours!r}, outside {theirs!r}, "
                  f"|diff| {diff:.3g} {unit} (bound {bound:g})")
    print(f"\n{len(rows) - bad} of {len(rows)} values agree with the outside tools.")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
