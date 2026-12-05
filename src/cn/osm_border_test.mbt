// China's land border against OpenStreetMap, a source independent of the
// LSIB and Natural Earth data the region is built from. Data:
// osm_border_data_test.mbt, from tools/gen_osm_border_points.py.

///|
test "OpenStreetMap border: points 1, 2, and 5 km into a neighbour never move" {
  let n = osm_foreign_points.length() / 2
  assert_true(n > 5000)
  for i in 0..<n {
    check_unchanged(
      osm_foreign_points[2 * i],
      osm_foreign_points[2 * i + 1],
      "OSM foreign border point",
    )
  }
}

///|
test "OpenStreetMap border: points 1, 2, and 5 km into China are offset" {
  let n = osm_china_points.length() / 2
  assert_true(n > 5000)
  for i in 0..<n {
    check_offset(
      osm_china_points[2 * i],
      osm_china_points[2 * i + 1],
      "OSM Chinese border point",
    )
  }
}

///|
test "OpenStreetMap border: the listed disagreements are LSIB's line, and pinned" {
  // Points where the region (LSIB's line) and OpenStreetMap put the border
  // on different sides. Each is within 5 km of an LSIB China border line
  // (the generator stops otherwise) and none is 5 km from OpenStreetMap's
  // border. The count is pinned: a new disagreement fails this test.
  for e in osm_border_exceptions {
    let (lat, lon, in_china, _, km, lsib_km) = e
    assert_true(km < 5.0)
    assert_true(lsib_km < 5.0)
    assert_eq(@cn.out_of_china(lat, lon), in_china)
  }
  assert_eq(osm_border_exceptions.length(), 27)
}
