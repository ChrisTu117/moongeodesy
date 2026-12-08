// Tests for the rule "offset only inside China": every conversion returns a
// point outside China unchanged, and offsets points inside China.
// City coordinates are city centres, each well away (>= 10 km) from any land
// border, so differences between border data sets cannot flip them. Points
// next to the land border are tested in osm_border_test.mbt.

///|
/// All eight conversions of the package.
let conversions : Array[(@cn.LatLon) -> @cn.LatLon] = [
  @cn.wgs84_to_gcj02, @cn.gcj02_to_wgs84, @cn.gcj02_to_wgs84_approx, @cn.gcj02_to_bd09,
  @cn.bd09_to_gcj02, @cn.bd09_to_gcj02_approx, @cn.wgs84_to_bd09, @cn.bd09_to_wgs84,
]

///|
/// A point outside China: `out_of_china` is true and all eight conversions
/// return it bit for bit.
fn check_unchanged(lat : Double, lon : Double, name : String) -> Unit raise {
  assert_true(@cn.out_of_china(lat, lon), msg="\{name} should be outside China")
  let p = @cn.LatLon::new(lat, lon)
  for k, f in conversions {
    assert_true(f(p) == p, msg="\{name} \{lat},\{lon} moved by conversion \{k}")
  }
}

///|
/// A point inside China: it is offset by GCJ-02 and BD-09, the BD-09 value
/// is the GCJ-02 one with the BD-09 offset, and the exact inverses come back
/// within 1e-9 degrees whenever the intermediate points are inside China.
fn check_offset(lat : Double, lon : Double, name : String) -> Unit raise {
  assert_false(@cn.out_of_china(lat, lon), msg="\{name} should be in China")
  let w = @cn.LatLon::new(lat, lon)
  let g = @cn.wgs84_to_gcj02(w)
  assert_true(
    (g.lat - lat).abs() > 1.0e-5 || (g.lon - lon).abs() > 1.0e-5,
    msg="\{name} not offset",
  )
  let b = @cn.wgs84_to_bd09(w)
  // BD-09 is always both offsets: about 0.006 degrees beyond GCJ-02.
  assert_true(
    (b.lat - g.lat).abs() > 1.0e-3 || (b.lon - g.lon).abs() > 1.0e-3,
    msg="\{name} BD-09 not offset",
  )
  let back_bd = @cn.bd09_to_wgs84(b)
  if !@cn.out_of_china(b.lat, b.lon) {
    assert_true(
      close(back_bd.lat, lat, 1.0e-9) && close(back_bd.lon, lon, 1.0e-9),
      msg="\{name} WGS-84 to BD-09 round trip",
    )
  }
  if @cn.out_of_china(g.lat, g.lon) {
    return
  }
  assert_true(b == @cn.gcj02_to_bd09(g), msg="\{name} BD-09 composition")
  let back = @cn.gcj02_to_wgs84(g)
  assert_true(
    close(back.lat, lat, 1.0e-9) && close(back.lon, lon, 1.0e-9),
    msg="\{name} GCJ-02 round trip",
  )
  if @cn.out_of_china(b.lat, b.lon) {
    return
  }
  let g2 = @cn.bd09_to_gcj02(b)
  assert_true(
    close(g2.lat, g.lat, 1.0e-9) && close(g2.lon, g.lon, 1.0e-9),
    msg="\{name} BD-09 to GCJ-02 round trip",
  )
  let w2 = @cn.bd09_to_wgs84(b)
  assert_true(
    close(w2.lat, lat, 1.0e-9) && close(w2.lon, lon, 1.0e-9),
    msg="\{name} BD-09 to WGS-84 round trip",
  )
}

///|
fn check_point(lat : Double, lon : Double) -> Unit raise {
  if @cn.out_of_china(lat, lon) {
    check_unchanged(lat, lon, "")
  } else {
    check_offset(lat, lon, "")
  }
}

///|
/// Regression (#32, outside report): coordinates abroad (Seoul, Hanoi, ...) were offset
/// because only the bounding box was checked.
test "foreign cities are not offset" {
  let cities : Array[(String, Double, Double)] = [
    ("Seoul", 37.5665, 126.978),
    ("Busan", 35.1796, 129.0756),
    ("Pyongyang", 39.0392, 125.7625),
    ("Osaka", 34.6937, 135.5023),
    ("Hanoi", 21.0285, 105.8542),
    ("Ho Chi Minh City", 10.8231, 106.6297),
    ("Vientiane", 17.9757, 102.6331),
    ("Bangkok", 13.7563, 100.5018),
    ("Phnom Penh", 11.5564, 104.9282),
    ("Yangon", 16.8409, 96.1735),
    ("Kuala Lumpur", 3.139, 101.6869),
    ("Singapore", 1.3521, 103.8198),
    ("Manila", 14.5995, 120.9842),
    ("Ulaanbaatar", 47.8864, 106.9057),
    ("Vladivostok", 43.1198, 131.8869),
    ("Almaty", 43.222, 76.8512),
    ("Bishkek", 42.8746, 74.5698),
    ("Kathmandu", 27.7172, 85.324),
    ("Thimphu", 27.4728, 89.639),
    ("Dhaka", 23.8103, 90.4125),
    ("New Delhi", 28.6139, 77.209),
    ("Islamabad", 33.6844, 73.0479),
  ]
  for city in cities {
    let (name, lat, lon) = city
    assert_false(@cn.out_of_china_bbox(lat, lon), msg="\{name} is in the box")
    check_unchanged(lat, lon, name)
  }
}

///|
test "Chinese cities are offset and round-trip" {
  let cities : Array[(String, Double, Double)] = [
    ("Beijing", 39.9087, 116.3975),
    ("Shanghai", 31.2304, 121.4737),
    ("Shenzhen", 22.5431, 114.0579),
    ("Kashgar", 39.4704, 75.9898),
    ("Urumqi", 43.8256, 87.6168),
    ("Lhasa", 29.65, 91.1),
    ("Kunming", 25.0389, 102.7183),
    ("Nanning", 22.817, 108.3665),
    ("Harbin", 45.8038, 126.5349),
    ("Hohhot", 40.8424, 111.749),
    ("Haikou", 20.044, 110.1983),
    ("Sanya", 18.2528, 109.5119),
    ("Hong Kong", 22.3193, 114.1694),
    ("Macau", 22.1987, 113.5439),
    ("Taipei", 25.033, 121.5654),
    ("Kaohsiung", 22.6273, 120.3014),
    ("Yongxing Island", 16.834, 112.338),
  ]
  for city in cities {
    let (name, lat, lon) = city
    check_offset(lat, lon, name)
    let approx = @cn.gcj02_to_wgs84_approx(
      @cn.wgs84_to_gcj02(@cn.LatLon::new(lat, lon)),
    )
    assert_true(
      close(approx.lat, lat, 5.0e-5) && close(approx.lon, lon, 5.0e-5),
      msg="\{name} approximate inverse",
    )
  }
}

///|
/// Next to the box edges (October feedback: the exact inverse was off by
/// about 0.0055° there; December feedback: the open sea was offset). These
/// strips are open sea or foreign land, so nothing may move.
test "nothing moves next to the box edges" {
  for i in 0..<400 {
    let t = i.to_double() / 400.0
    check_unchanged(0.8293 + 0.02 * t, 105.0 + 4.0 * t, "south") // south
    check_unchanged(55.8271 - 0.02 * t, 120.0 + 17.0 * t, "north") // north
    check_unchanged(15.0 + 10.0 * t, 72.004 + 0.02 * t, "west") // west
    check_unchanged(25.0 + 10.0 * t, 137.8347 - 0.02 * t, "east") // east
  }
}

///|
/// A coarse grid over the whole box: outside China nothing moves, inside
/// China every point is offset and round-trips.
test "round trip over the whole box" {
  for i in 0..<=55 {
    for j in 0..<=66 {
      check_point(0.83 + i.to_double(), 72.01 + j.to_double())
    }
  }
}

///|
/// Coastal towns, airports, and islands abroad: the previous data simplified
/// foreign coasts to about 5 km and dropped small islands, so these were
/// offset (found by our own GeoNames audit, #38).
test "foreign coasts and islands are not offset" {
  let places : Array[(String, Double, Double)] = [
    ("Kota Kinabalu", 5.9804, 116.0735),
    ("Penang George Town", 5.4141, 100.3288),
    ("Malacca", 2.1896, 102.2501),
    ("Sandakan", 5.8394, 118.1172),
    ("Tawau", 4.2448, 117.8911),
    ("Kochi", 9.9312, 76.2673),
    ("Pattaya", 12.9236, 100.8825),
    ("Iloilo", 10.7202, 122.5621),
    ("Puerto Princesa", 9.7392, 118.7353),
    ("Boracay", 11.9674, 121.9248),
    ("Coron", 11.9986, 120.2043),
    ("Tagbilaran", 9.6500, 123.8500),
    ("Basco", 20.4487, 121.9702),
    ("Ha Long", 20.9599, 107.0425),
    ("Vung Tau", 10.3460, 107.0843),
    ("Con Dao", 8.6826, 106.6090),
    ("Ly Son", 15.3800, 109.1190),
    ("Naha airport", 26.1958, 127.6459),
    ("Ishigaki", 24.3448, 124.1572),
    ("Yonaguni", 24.4672, 123.0045),
    ("Ulleungdo", 37.4845, 130.9057),
    ("Nampo", 38.7375, 125.4078),
    ("Sittwe", 20.1460, 92.8983),
    ("Kawthaung", 9.9822, 98.5503),
    ("Myeik", 12.4396, 98.6003),
    ("Koror", 7.3419, 134.4792),
    ("Male", 4.1755, 73.5093),
  ]
  for p in places {
    let (name, lat, lon) = p
    check_unchanged(lat, lon, name)
  }
}

///|
/// December feedback: "coordinates abroad are still offset". The open sea
/// inside the box was offset by every conversion, and BD-09 offset every
/// point in the world. Named seas and straits, far from Chinese land.
test "open sea is not offset" {
  let seas : Array[(String, Double, Double)] = [
    ("Philippine Sea", 20.0, 130.0),
    ("Pacific south of Japan", 30.0, 135.0),
    ("Bay of Bengal", 15.0, 88.0),
    ("Arabian Sea", 15.0, 72.5),
    ("Andaman Sea", 10.0, 96.0),
    ("Sea of Japan", 40.0, 134.0),
    ("Yellow Sea middle", 35.0, 123.0),
    ("East China Sea, near Okinawa Trough", 28.0, 125.5),
    ("Celebes Sea", 4.0, 123.0),
    ("Sea of Okhotsk", 52.0, 137.5),
    ("Gulf of Thailand", 9.0, 102.0),
    ("Sulu Sea", 8.5, 120.5),
    ("South China Sea, west of Luzon", 13.0, 118.5),
    ("Korea Strait", 34.5, 129.0),
    ("Strait of Malacca", 3.0, 100.5),
  ]
  for s in seas {
    let (name, lat, lon) = s
    check_unchanged(lat, lon, name)
  }
}

///|
/// Chinese seas and straits within about 80 km of Chinese land are inside
/// China and are offset.
test "Chinese coastal waters are offset" {
  let seas : Array[(String, Double, Double)] = [
    ("Bohai centre", 38.7, 119.5),
    ("Liaodong Bay", 40.3, 121.2),
    ("Taiwan Strait", 24.5, 119.5),
    ("Qiongzhou Strait", 20.2, 110.3),
    ("Yangshan port", 30.62, 122.07),
    ("Victoria Harbour", 22.29, 114.17),
    ("Pratas Island", 20.7167, 116.7167),
    ("Fiery Cross Reef", 9.549, 112.889),
  ]
  for s in seas {
    let (name, lat, lon) = s
    check_offset(lat, lon, name)
  }
}

///|
/// Towns and places worldwide, far outside the box (BD-09 used to offset all
/// of them).
test "places worldwide are not offset" {
  let places : Array[(String, Double, Double)] = [
    ("Paris", 48.8566, 2.3522),
    ("New York", 40.7128, -74.006),
    ("Sydney", -33.8688, 151.2093),
    ("Sao Paulo", -23.5505, -46.6333),
    ("Cape Town", -33.9249, 18.4241),
    ("Moscow", 55.7558, 37.6173),
    ("Tokyo", 35.6762, 139.6503),
    ("Honolulu", 21.3069, -157.8583),
    ("Jakarta", -6.2088, 106.8456),
    ("Null Island", 0.0, 0.0),
    ("North Pole", 90.0, 0.0),
    ("South Pole", -90.0, 0.0),
    ("Antimeridian", 10.0, 180.0),
  ]
  for p in places {
    let (name, lat, lon) = p
    check_unchanged(lat, lon, name)
  }
}

///|
/// Every GeoNames town of 5000+ people (tools/gen_cn_towns.py), a data set
/// independent of the Natural Earth borders: every foreign town in or within
/// 2 degrees of the box and a sample of those further away comes back
/// unchanged from all eight conversions; every town in China, Hong Kong,
/// Macau, and Taiwan is offset and round-trips. No exceptions.
test "GeoNames towns: foreign ones never move, Chinese ones are offset" {
  let nf = foreign_towns.length() / 2
  let nw = world_towns.length() / 2
  let nc = china_towns.length() / 2
  for i in 0..<nf {
    check_unchanged(
      foreign_towns[2 * i],
      foreign_towns[2 * i + 1],
      "foreign town",
    )
  }
  for i in 0..<nw {
    check_unchanged(world_towns[2 * i], world_towns[2 * i + 1], "world town")
  }
  for i in 0..<nc {
    check_offset(china_towns[2 * i], china_towns[2 * i + 1], "Chinese town")
  }
  println(
    "GeoNames towns: \{nf} near the box and \{nw} elsewhere not offset, \{nc} Chinese offset",
  )
  assert_true(nf > 13000 && nw > 10000 && nc > 3000)
  assert_eq(town_exceptions.length(), 0)
}

///|
/// A grid every 0.5 degree over the box and 1 degree beyond, classified with
/// a 0.05-degree margin (tools/gen_cn_towns.py): the open sea, foreign land
/// and coasts, and everything beyond the box never move; Chinese land and
/// coastal water are offset and round-trip.
test "grid: outside points never move, inside points are offset" {
  let no = grid_outside.length() / 2
  let ni = grid_inside.length() / 2
  for i in 0..<no {
    check_unchanged(grid_outside[2 * i], grid_outside[2 * i + 1], "grid")
  }
  for i in 0..<ni {
    check_offset(grid_inside[2 * i], grid_inside[2 * i + 1], "grid")
  }
  println("grid: \{no} outside China not offset, \{ni} inside offset")
  assert_true(no > 11000 && ni > 4000)
}

///|
/// Found by an adversarial review of 0.2.3 before release: Natural Earth's
/// land border is 1-3 km off at several twin towns (up to 20 km elsewhere,
/// hence the LSIB border since 0.2.4), and foreign seas next to
/// Chinese land (Peter the Great Gulf, off Rason, Korea Bay) were counted as
/// Chinese coastal water. Coordinates are town centres as commonly
/// published, not GeoNames points; every one is on the same side in
/// OpenStreetMap.
test "border twin towns and neighbouring seas are on the right side" {
  let foreign : Array[(String, Double, Double)] = [
    ("Mong Cai", 21.526, 107.962),
    ("Mong Cai east", 21.53, 107.97),
    ("Boten", 21.1833, 101.6667),
    ("Boten 2", 21.18, 101.67),
    ("Khorgos (Kazakhstan)", 44.217, 80.4),
    ("Hyesan", 41.4017, 128.1775),
    ("Hyesan 2", 41.4, 128.1833),
    ("Sinuiju", 40.1, 124.4),
    // 2.5 km inside North Korea in OpenStreetMap; the commonly published
    // 42.95, 129.85 is 80 m from the border, on the Tumen.
    ("Namyang", 42.95, 129.88),
    ("Lao Cai", 22.4856, 103.9707),
    ("Muse", 23.9833, 97.9),
    ("Zabaykalsk", 49.6333, 117.3167),
    ("Blagoveshchensk", 50.2667, 127.5333),
    ("Peter the Great Gulf", 42.6, 131.6),
    ("Peter the Great Gulf 2", 42.8, 131.5),
    ("Sea of Japan off Rason", 42.2, 130.9),
    ("Sea of Japan off Rason 2", 42.0, 131.0),
    ("Korea Bay, North Korean side", 39.4, 124.1),
  ]
  for p in foreign {
    let (name, lat, lon) = p
    check_unchanged(lat, lon, name)
  }
  let chinese : Array[(String, Double, Double)] = [
    ("Dandong", 40.0, 124.35),
    ("Dongxing", 21.5478, 107.9719),
    ("Ruili", 24.0128, 97.8517),
    ("Erenhot", 43.6531, 111.9775),
    ("Manzhouli", 49.5978, 117.4339),
    ("Heihe", 50.2453, 127.4881),
    ("Bohai 38.8,120.0", 38.8, 120.0),
    ("Bohai 39.0,120.0", 39.0, 120.0),
    ("Bohai 38.6,119.6", 38.6, 119.6),
    ("Bohai 39.2,120.3", 39.2, 120.3),
    ("Bohai 38.5,120.0", 38.5, 120.0),
  ]
  for p in chinese {
    let (name, lat, lon) = p
    check_offset(lat, lon, name)
  }
}
