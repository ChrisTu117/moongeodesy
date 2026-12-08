# moongeodesy progress

Updated: 2026-12-08 (Asia/Shanghai). Version 0.2.5 in `moon.mod`
(0.2.4 is on mooncakes.io; 0.2.5 changes only the README, checks, and CI). Toolchain: moon 0.1.20261126 / moonc v1.0.0-rc1,
and moon 0.1.20261207 / moonc v1.0.0-rc2 (all tests pass on both); CI installs the current MoonBit CLI and fails if moonc is
older than 1.0.

## Status

- `moon test --target all`: every test passes on wasm, wasm-gc, js, and
  native (159 per backend), and cover at least 90% of the library lines
  (91.8%, `tools/coverage.py`).
- `bash tools/check.sh` runs every automated item of
  [`docs/说法与测试对照表.md`](docs/说法与测试对照表.md), including X1
  (README numbers recomputed by outside tools, 93/93); all pass.
- Accuracy and reference data: see the table in [README.md](README.md#how-it-is-verified).
  This file does not repeat the numbers, so they cannot go stale here.

## Packages

- `geodesic`: Karney geodesics (series and `GeodesicExact`), lines,
  polygons, rhumb lines, intersections, Geocentric and LocalCartesian
  (GeographicLib port).
- `utm`: transverse Mercator, polar stereographic, UTM/UPS, MGRS.
- `conic` (November): Lambert conformal conic and Albers equal-area, EPSG
  grids 9801/9802/9822.
- `magnetic` (November): World Magnetic Model 2025.
- `cn`: WGS-84 / GCJ-02 / BD-09 with exact inverses; all eight conversions
  return a point outside China (foreign land and coasts, open sea, the rest
  of the world) unchanged.

## History

- October 2026: library created for the October contest (see README,
  History).
- 2026-11-08: fixes for the October acceptance review (#32).
- 2026-11-10: `magnetic` (#34) and `conic` (#36); README audit and
  acceptance checklist (#37); 0.2.0 published.
- 2026-11-10, second audit: foreign coasts and islands no longer offset
  (GeoNames-tested boundary), Albers poles round-trip exactly, prolate
  inverse conformal latitude converges, third-party notices, remaining
  README and docs corrections; 0.2.1.
- 2026-11-27: the official acceptance criteria require moonc 1.0.0-rc1 or
  later. The code passes the 1.0.0-rc1 compiler after one attribute change
  in the CLI example; CI now requires moonc 1.x, builds all backends
  explicitly, and fails below 90% library line coverage; README gained
  Goals and Reproduce sections; 0.2.2.
- 2026-12-04: the November review failed again: coordinates outside China
  were still offset (BD-09 everywhere, GCJ-02 on the open sea). `cn`
  rewritten around one rule, with a China-region boundary and tests that
  call all eight conversions on 23 792 foreign towns, an 11 181-point grid, border twin towns,
  and every region vertex; 0.2.3.
- 2026-12-05: cross-check against OpenStreetMap found Natural Earth's land
  border up to 20 km off (1 702 of 10 630 points 1-5 km from the border on
  the wrong side). The land border now comes from LSIB v11.4; a new test
  checks the 10 630 OpenStreetMap points (27 exceptions where LSIB and
  OpenStreetMap differ, none at 5 km); 0.2.4.
- 2026-11-11: references that do not come from GeographicLib for the
  GeographicLib ports: rhumb lines (textbook formulas), `GeodesicExact`
  (quadrature, f from -0.5 to 0.5), polygon area (closed forms,
  L'Huilier, Green's theorem), intersections (known answers); all in
  `mpmath` at 45 digits.

## Ideas not done

- Independent references for the reduced length `m12` and the scales
  `M12`, `M21` of `GeodesicExact` (still checked against `GeodSolve -E`
  only), and for intersections in general position (the independent cases
  have answers that follow from symmetry).
- Rhumb lines within 0.1 deg of a pole keep about 3e-13 relative accuracy
  in longitude (1.8 um after 20 000 km circling the pole), because the
  conformal latitude is carried as an angle; a co-latitude form would
  keep full relative accuracy there.
- `Intersect::All` (every intersection within a radius).
