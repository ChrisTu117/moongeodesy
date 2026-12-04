// White-box test: every conversion right next to every edge of the China
// region (land borders, coastal-water edges, and the open-sea edge).

///|
fn same(a : LatLon, b : LatLon, tol : Double) -> Bool {
  (a.lat - b.lat).abs() <= tol && (a.lon - b.lon).abs() <= tol
}

///|
/// Points 0.002° and 0.008° (about 200 m and 900 m) from every region vertex,
/// in eight directions. Outside China all eight conversions must return the
/// input exactly. Inside China the round trips must be exact whenever the
/// intermediate point is inside China; otherwise the inverse returns its
/// input, as documented.
test "every conversion next to every region edge" {
  let dirs : Array[(Double, Double)] = [
    (1.0, 0.0),
    (-1.0, 0.0),
    (0.0, 1.0),
    (0.0, -1.0),
    (0.7071, 0.7071),
    (0.7071, -0.7071),
    (-0.7071, 0.7071),
    (-0.7071, -0.7071),
  ]
  let n = region_xy.length() / 2
  let mut outside = 0
  let mut exact = 0
  let mut edge = 0
  for v in 0..<n {
    let lon0 = region_xy[2 * v]
    let lat0 = region_xy[2 * v + 1]
    for d in dirs {
      for r in [0.002, 0.008] {
        let w = LatLon::new(lat0 + r * d.1, lon0 + r * d.0)
        if out_of_china(w.lat, w.lon) {
          outside += 1
          for
            f in [
              wgs84_to_gcj02, gcj02_to_wgs84, gcj02_to_wgs84_approx, gcj02_to_bd09,
              bd09_to_gcj02, bd09_to_gcj02_approx, wgs84_to_bd09, bd09_to_wgs84,
            ] {
            assert_true(f(w) == w, msg="outside point moved: \{w}")
          }
          continue
        }
        let g = wgs84_to_gcj02(w)
        assert_true(g != w, msg="inside point not offset: \{w}")
        assert_true(wgs84_to_bd09(w) == bd_shift(g), msg="BD-09 of \{w}")
        if out_of_china(g.lat, g.lon) {
          edge += 1
          assert_true(
            gcj02_to_wgs84(g) == g,
            msg="GCJ point outside China moved",
          )
          continue
        }
        exact += 1
        assert_true(same(gcj02_to_wgs84(g), w, 1.0e-9), msg="round trip \{w}")
        let b = gcj02_to_bd09(g)
        if !out_of_china(b.lat, b.lon) {
          assert_true(
            same(bd09_to_gcj02(b), g, 1.0e-9),
            msg="BD round trip \{w}",
          )
          assert_true(same(bd09_to_wgs84(b), w, 1.0e-9), msg="BD-WGS trip \{w}")
        }
      }
    }
  }
  assert_true(
    outside > 10000 && exact > 10000,
    msg="\{outside} \{exact} \{edge}",
  )
}
