# Changelog

Versions are on [mooncakes.io](https://mooncakes.io/docs/ChrisTu117/moongeodesy)
and tagged in this repository. Each fix says how the bug was found: by an
outside report, or by one of this library's own checks against outside
data.

## 0.2.5 (2026-12-08)

No change to library code; README, checks, and CI only.

- `tools/check_external.py` recomputes every number the README shows with
  outside tools: PROJ (pyproj), geographiclib, pygeomag, NGA GeoTrans
  (`mgrs`), and coord-convert. It also checks the GCJ-02/BD-09 offset on 27
  named places, including six pairs of towns facing each other across
  China's border. CI runs it on Linux, and so does `tools/check.sh`
  (formerly `tools/acceptance.sh`). 93 of 93 values agree.
- Builds and tests cleanly on moon 0.1.20261207 / moonc 1.0.0-rc2, with no
  warnings.
- README rewritten as user documentation: what the library is compared
  with, how it is verified, and its limitations. This changelog replaces
  the README's history section.

## 0.2.4 (2026-12-05)

**Fixed: points just across China's land border were offset.** Found by
cross-checking the border against OpenStreetMap ([#45](https://github.com/ChrisTu117/moongeodesy/pull/45)).
Natural Earth's 1:10m land border, which 0.2.3 used, is up to 20 km off.
On 10 630 points 1, 2, and 5 km either side of the OpenStreetMap border,
0.2.3 put 1 702 on the wrong side, and 902 of those were foreign points
that it offset.

- The land border now comes from the U.S. State Department's LSIB v11.4.
  Natural Earth (China's point of view) still decides which side of each
  line is Chinese.
- A new test checks those 10 630 OpenStreetMap points. All points 5 km
  from the border are on the right side. 27 points at 1–2 km are not, each
  within 3.3 km of LSIB's line, where LSIB and OpenStreetMap draw the
  border differently. They are listed in the test.
- The same check caught test data that was itself wrong. Two of PRCoords'
  "inside China" border vectors lie 1.5 km into Mongolia and 0.3 km into
  Vietnam. GeoNames' coordinate for Hekou falls 0.4 km inside Vietnam in both OpenStreetMap and LSIB. One
  twin-town coordinate was 80 m from the border.

## 0.2.3 (not published; superseded by 0.2.4)

**Fixed: BD-09 offset every point in the world, and the open sea near
China got GCJ-02.** Reported by an outside review ([#43](https://github.com/ChrisTu117/moongeodesy/issues/43), [#44](https://github.com/ChrisTu117/moongeodesy/pull/44)).

- All eight conversions now go through one rule: a point outside China is
  returned unchanged.
- The boundary data now describes China (land, the Bohai, and coastal sea
  up to 0.75° or the median line with a neighbour) instead of the foreign
  region.
- New tests run every conversion on foreign towns worldwide, a grid of sea
  and foreign land, border twin towns, and every vertex of the region.
- A second check with a finer sweep (417 233 points) found the error
  bounds of the one-step approximate inverses stated too low. They are now
  4.0 m and 1.8e-6°.
- Added a check against two other libraries' published test data: gcoord's
  664 cities and PRCoords' 80 border vectors.

## 0.2.2 (2026-11-27)

- Builds cleanly with moonc 1.0.0-rc1. The compiler change broke the CLI
  example.
- CI requires moonc 1.x, builds every backend, and fails if library line
  coverage drops below 90%.

## 0.2.1 (2026-11-10)

**Fixed: foreign coastal towns and islands near China were offset.** Found
by our own audit, which ran every GeoNames town through the conversions
([#38](https://github.com/ChrisTu117/moongeodesy/issues/38), [#39](https://github.com/ChrisTu117/moongeodesy/pull/39)).
25 of 126 foreign places were affected, including Naha, Penang, Kota
Kinabalu, Ha Long, and Ulleungdo. The boundary data had simplified foreign
coasts by about 5.5 km and dropped small islands.

**Fixed: inverse conformal latitude on prolate ellipsoids** (`tauf`). Found
by a round-trip test on a prolate ellipsoid. A Lambert round trip with
f = −0.01 was 4.6e-8° off, because Newton's method stopped early.

**Fixed: Albers reverse at the poles.** Found by a pole round-trip test.
The reverse of the pole came back 1–2e-6° short of it.

Also in this release:

- Third-party notices.
- Tests pinning WMM2025 against NOAA's test file. Our independent 40-digit
  evaluation shows that the file's last-digit differences in X and Z are
  in the file itself.
- README statements that the audit found loose or untested were
  corrected.

## 0.2.0 (2026-11-10)

- New package `magnetic`: the World Magnetic Model 2025 (declination,
  inclination, field components and their yearly change, grid variation,
  compass zones). It is checked against NOAA's 100 test points and an
  independent 40-digit evaluation.
- New package `conic`: Lambert conformal conic and Albers equal-area, with
  EPSG-style grids. It is checked against 50-digit EPSG/Snyder formulas,
  PROJ, and IOGP GIGS. This testing found that PROJ loses 6 mm on
  parallels 1e-4° apart.
- Independent reference data for the GeographicLib ports (rhumb lines,
  intersections, `GeodesicExact`, polygon area). The sources are `mpmath`
  quadrature, closed forms, and cases whose answers follow from the
  geometry.
- Each scenario example aborts on a wrong result, and CI runs them on
  every backend.

**Fixed (from an outside review of 0.1.2, [#32](https://github.com/ChrisTu117/moongeodesy/pull/32)):**

- Seoul and Hanoi were offset: foreign land inside the GCJ-02 rectangle
  had been treated as China.
- The exact GCJ-02 inverse was about 0.0055° off next to the edges of that
  rectangle.
- UPS returned NaN at latitude ±90°.

## 0.1.2 (2026-10-30)

- Rhumb lines (#15), geodesic intersections (#19), LocalCartesian ENU (#23).
- `GeodesicExact`: elliptic-integral geodesics for large flattening.

## 0.1.1 (2026-10-14)

- First release on mooncakes, with:
  - geodesics (Karney), lines, and polygon area;
  - transverse Mercator, UTM/UPS, and MGRS;
  - GCJ-02/BD-09 conversions;
  - a CLI, scenario examples, and benchmarks.
