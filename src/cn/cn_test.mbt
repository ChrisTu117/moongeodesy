///|
fn close(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() <= tol
}

///|
/// True when the WGS-84 point and its reference GCJ-02 and BD-09 values are
/// all inside China, so every conversion between them must apply.
fn all_in_china(v : (Double, Double, Double, Double, Double, Double)) -> Bool {
  let (lat, lon, glat, glon, blat, blon) = v
  !@cn.out_of_china(lat, lon) &&
  !@cn.out_of_china(glat, glon) &&
  !@cn.out_of_china(blat, blon)
}

///|
/// coord-convert only uses the bounding box, so it also offsets foreign
/// points and the open sea inside the box. Those must be left unchanged;
/// every Chinese point must match the reference.
test "wgs84_to_gcj02 matches coord-convert reference" {
  let mut compared = 0
  for v in cn_vectors {
    let (lat, lon, glat, glon, _, _) = v
    let w = @cn.LatLon::new(lat, lon)
    let g = @cn.wgs84_to_gcj02(w)
    if @cn.out_of_china(lat, lon) {
      assert_eq(g, w)
      continue
    }
    compared += 1
    assert_true(close(g.lat, glat, 1.0e-11), msg="lat \{lat},\{lon}")
    assert_true(close(g.lon, glon, 1.0e-11), msg="lon \{lat},\{lon}")
  }
  // README: 110 of the 200 points are in China; the other 90 (foreign
  // land and open sea) are unchanged.
  assert_eq(compared, 110)
}

///|
test "gcj02_to_bd09 matches coord-convert reference" {
  for v in cn_vectors {
    let (_, _, glat, glon, blat, blon) = v
    let g = @cn.LatLon::new(glat, glon)
    let b = @cn.gcj02_to_bd09(g)
    if @cn.out_of_china(glat, glon) {
      assert_eq(b, g)
      continue
    }
    assert_true(close(b.lat, blat, 1.0e-11))
    assert_true(close(b.lon, blon, 1.0e-11))
  }
}

///|
test "exact inverses round-trip below 1e-9 degrees" {
  let mut n = 0
  for v in cn_vectors {
    let (lat, lon, glat, glon, blat, blon) = v
    if !all_in_china(v) {
      continue
    }
    n += 1
    let g = @cn.bd09_to_gcj02(@cn.LatLon::new(blat, blon))
    assert_true(close(g.lat, glat, 1.0e-9) && close(g.lon, glon, 1.0e-9))
    let w = @cn.gcj02_to_wgs84(@cn.LatLon::new(glat, glon))
    assert_true(close(w.lat, lat, 1.0e-9) && close(w.lon, lon, 1.0e-9))
    let w2 = @cn.bd09_to_wgs84(@cn.LatLon::new(blat, blon))
    assert_true(close(w2.lat, lat, 1.0e-9) && close(w2.lon, lon, 1.0e-9))
  }
  assert_eq(n, 110)
}

///|
test "approximate inverses are within a few metres" {
  for v in cn_vectors {
    let (lat, lon, glat, glon, blat, blon) = v
    if !all_in_china(v) {
      continue
    }
    let w = @cn.gcj02_to_wgs84_approx(@cn.LatLon::new(glat, glon))
    assert_true(close(w.lat, lat, 5.0e-5) && close(w.lon, lon, 5.0e-5))
    let g = @cn.bd09_to_gcj02_approx(@cn.LatLon::new(blat, blon))
    assert_true(close(g.lat, glat, 2.0e-5) && close(g.lon, glon, 2.0e-5))
  }
}

///|
test "identity outside China" {
  let p = @cn.LatLon::new(48.8584, 2.2945)
  assert_true(@cn.out_of_china(p.lat, p.lon))
  for f in conversions {
    assert_eq(f(p), p)
  }
  assert_false(@cn.out_of_china(39.9087, 116.3975))
}

///|
test "Tiananmen snapshot" {
  let g = @cn.wgs84_to_gcj02(@cn.LatLon::new(39.9087, 116.3975))
  let b = @cn.gcj02_to_bd09(g)
  assert_true(close(g.lat, 39.91010, 1.0e-4) && close(g.lon, 116.40374, 1.0e-4))
  assert_true(close(b.lat, 39.91645, 1.0e-4) && close(b.lon, 116.41012, 1.0e-4))
}

///|
/// `out_of_china_bbox` is the box alone (lon 72.004°..137.8347°, lat
/// 0.8293°..55.8271°). The sea points just inside the box are far from
/// China, so they are outside China too, and every conversion leaves them
/// unchanged on both sides of the box edge.
test "box edges: open sea on both sides is not offset" {
  let edges : Array[(Double, Double, Double, Double)] = [
    // point just inside the box, then the matching point just outside
    (19.0, 72.004, 19.0, 72.003999), // west edge, Arabian Sea
    (30.0, 137.8347, 30.0, 137.8347001), // east edge, Pacific
    (0.8293, 107.0, 0.8292999, 107.0), // south edge, South China Sea
    (55.8271, 137.8, 55.8271001, 137.8), // north edge, Sea of Okhotsk
  ]
  for e in edges {
    let (ilat, ilon, olat, olon) = e
    assert_false(@cn.out_of_china_bbox(ilat, ilon), msg="\{ilat},\{ilon}")
    assert_true(@cn.out_of_china_bbox(olat, olon), msg="\{olat},\{olon}")
    assert_true(@cn.out_of_china(ilat, ilon), msg="\{ilat},\{ilon}")
    assert_true(@cn.out_of_china(olat, olon), msg="\{olat},\{olon}")
    for p in [@cn.LatLon::new(ilat, ilon), @cn.LatLon::new(olat, olon)] {
      for f in conversions {
        assert_eq(f(p), p)
      }
    }
  }
}

///|
/// NaN and infinite coordinates are outside China and come back unchanged.
test "NaN and infinity are not offset" {
  let nan = 0.0 / 0.0
  let inf = 1.0 / 0.0
  for c in [(nan, 116.0), (39.9, nan), (inf, 116.0), (39.9, -inf)] {
    assert_true(@cn.out_of_china(c.0, c.1))
    let p = @cn.LatLon::new(c.0, c.1)
    for f in conversions {
      let q = f(p)
      assert_true(
        (q.lat == p.lat || (q.lat != q.lat && p.lat != p.lat)) &&
        (q.lon == p.lon || (q.lon != q.lon && p.lon != p.lon)),
      )
    }
  }
}

///|
/// Hong Kong, Macau, and Taipei are inside China in the boundary data, so
/// GCJ-02 is applied even though they are often treated specially in map
/// products.
/// Exact inverses must still round-trip.
test "HK Macau Taipei inside box and round-trip" {
  let cities : Array[(String, Double, Double)] = [
    ("Hong Kong", 22.3193, 114.1694),
    ("Macau", 22.1987, 113.5439),
    ("Taipei", 25.0330, 121.5654),
  ]
  for city in cities {
    let (name, lat, lon) = city
    assert_false(@cn.out_of_china(lat, lon), msg=name)
    let w = @cn.LatLon::new(lat, lon)
    let g = @cn.wgs84_to_gcj02(w)
    assert_true(
      (g.lat - w.lat).abs() > 1.0e-4 || (g.lon - w.lon).abs() > 1.0e-4,
      msg="\{name} GCJ offset",
    )
    let back = @cn.gcj02_to_wgs84(g)
    assert_true(close(back.lat, w.lat, 1.0e-9), msg="\{name} lat")
    assert_true(close(back.lon, w.lon, 1.0e-9), msg="\{name} lon")
    let bd = @cn.wgs84_to_bd09(w)
    let w2 = @cn.bd09_to_wgs84(bd)
    assert_true(close(w2.lat, w.lat, 1.0e-9), msg="\{name} bd lat")
    assert_true(close(w2.lon, w.lon, 1.0e-9), msg="\{name} bd lon")
  }
}

///|
/// A point south of the box (regression #43, outside report: BD-09 was applied to every
/// point in the world). Every conversion, BD-09 included, is the identity.
test "south of box: no conversion offsets" {
  let p = @cn.LatLon::new(0.5, 105.0)
  assert_true(@cn.out_of_china(p.lat, p.lon))
  for f in conversions {
    assert_eq(f(p), p)
  }
}
