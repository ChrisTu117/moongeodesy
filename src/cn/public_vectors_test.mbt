// Other libraries' published test data (tools/gen_public_vectors.py):
// gcoord's 664 Chinese cities and PRCoords' border and cusp vectors. Those
// libraries test only the bounding box; here their vectors must hold inside
// China, and every input outside China must come back unchanged.

///|
fn max_diff(a : @cn.LatLon, lat : Double, lon : Double) -> Double {
  let d = (a.lat - lat).abs()
  let e = (a.lon - lon).abs()
  if d > e {
    d
  } else {
    e
  }
}

///|
fn dmax(a : Double, b : Double) -> Double {
  if a > b {
    a
  } else {
    b
  }
}

///|
/// gcoord's fixture (MIT): WGS-84, GCJ-02, and BD-09 of 664 Chinese cities.
/// gcoord asserts WGS-84 → GCJ-02 to 5e-5 degrees and GCJ-02 → BD-09 to
/// 5e-7. Every city must be inside China and offset. One city's GCJ-02 and
/// BD-09 values (Heihe, on the Amur, 0.8 and 1.6 km towards Russia) lie
/// across the land border; there the inverses treat them as foreign points,
/// as documented, so the inverse checks skip them.
test "gcoord's 664 Chinese cities" {
  let mut w2g = 0.0
  let mut g2b = 0.0
  let mut w2b = 0.0
  let mut g2w = 0.0
  let mut b2g = 0.0
  let across : Array[(Double, Double)] = []
  for c in gcoord_cities {
    let (lat, lon, glat, glon, blat, blon) = c
    assert_false(@cn.out_of_china(lat, lon), msg="city \{lat},\{lon}")
    let w = @cn.LatLon::new(lat, lon)
    w2g = dmax(w2g, max_diff(@cn.wgs84_to_gcj02(w), glat, glon))
    w2b = dmax(w2b, max_diff(@cn.wgs84_to_bd09(w), blat, blon))
    if @cn.out_of_china(glat, glon) || @cn.out_of_china(blat, blon) {
      across.push((lat, lon))
      continue
    }
    let g = @cn.LatLon::new(glat, glon)
    let b = @cn.LatLon::new(blat, blon)
    g2b = dmax(g2b, max_diff(@cn.gcj02_to_bd09(g), blat, blon))
    g2w = dmax(g2w, max_diff(@cn.gcj02_to_wgs84(g), lat, lon))
    b2g = dmax(b2g, max_diff(@cn.bd09_to_gcj02(b), glat, glon))
  }
  println(
    "gcoord \{gcoord_cities.length()} cities: max |d| deg wgs->gcj \{w2g}, wgs->bd \{w2b}, gcj->bd \{g2b}, gcj->wgs \{g2w}, bd->gcj \{b2g}; across the border: \{across.length()}",
  )
  assert_true(w2g < 1.0e-5) // README: 7.3e-6
  assert_true(w2b < 1.0e-5)
  assert_true(g2b < 1.0e-6)
  assert_true(g2w < 1.0e-5)
  assert_true(b2g < 1.0e-6)
  // Heihe appears twice in the fixture.
  assert_eq(across, [(50.2434852, 127.5209846), (50.2434852, 127.5209846)])
}

///|
/// PRCoords' vectors (CC0): points tracing China's border, about half of
/// them just outside it, and a sweep around the cusp at 35N 105E. Inside
/// China the results must match to 1e-12 degrees; outside, all eight
/// conversions must return the input.
test "PRCoords border and cusp vectors" {
  let mut inside = 0
  let mut outside = 0
  let mut worst = 0.0
  for v in prcoords_vectors {
    let (lat, lon, glat, glon, gblat, gblon, blat, blon) = v
    let p = @cn.LatLon::new(lat, lon)
    if @cn.out_of_china(lat, lon) {
      outside += 1
      check_unchanged(lat, lon, "PRCoords")
      continue
    }
    inside += 1
    worst = dmax(worst, max_diff(@cn.wgs84_to_gcj02(p), glat, glon))
    worst = dmax(worst, max_diff(@cn.gcj02_to_bd09(p), gblat, gblon))
    worst = dmax(worst, max_diff(@cn.wgs84_to_bd09(p), blat, blon))
  }
  println(
    "PRCoords: \{inside} inside, \{outside} outside; max |d| \{worst} deg",
  )
  assert_eq(inside + outside, 80)
  // 43 inside. Two of PRCoords' border points, 47.927785, 118.599613 and
  // 23.244292, 105.476997, are 1.5 km into Mongolia and 0.3 km into Vietnam
  // in both OpenStreetMap and LSIB; 0.2.3 (Natural Earth's border) had them
  // in China.
  assert_eq(inside, 43)
  assert_true(worst < 1.0e-12)
}

///|
/// gcoord's own "not in China" cases (test/unit/crs/GCJ02.spec.ts and
/// WGS84.spec.ts): lon 183, and points just outside each box edge. gcoord
/// also expects the GCJ-02 inverse to offset sea points on the box edges
/// (for example 30N 72.0045E); those are open sea, far from China, so here
/// every conversion leaves them unchanged instead.
test "gcoord's points outside China" {
  for
    p in [
      (45.0, 183.0),
      (30.0, 72.003999),
      (30.0, 137.834701),
      (0.829299, 100.0),
      (55.827101, 100.0),
      (30.0, 72.0045),
      (0.83, 100.0),
      (55.0, 72.004),
      (30.0, 137.8347),
    ] {
    check_unchanged(p.0, p.1, "gcoord")
  }
}
