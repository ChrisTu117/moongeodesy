// Behaviours promised in README.mbt.md that had no test or a looser one.

///|
test "LatLon shows as LatLon(lat, lon)" {
  inspect(@cn.LatLon::new(1.5, 2.0), content="LatLon(1.5, 2)")
}

///|
test "approximate inverses: measured maxima match the README" {
  let g = @geodesic.Geodesic::wgs84()
  let mut gcj_m = 0.0
  let mut bd_deg = 0.0
  for v in cn_vectors {
    let (lat, lon, glat, glon, blat, blon) = v
    if !all_in_china(v) {
      continue
    }
    {
      let w = @cn.gcj02_to_wgs84_approx(@cn.LatLon::new(glat, glon))
      let s = g.inverse(lat, lon, w.lat, w.lon).s12
      if s > gcj_m {
        gcj_m = s
      }
    }
    let b = @cn.bd09_to_gcj02_approx(@cn.LatLon::new(blat, blon))
    let d = (b.lat - glat).abs()
    let e = (b.lon - glon).abs()
    if d > bd_deg {
      bd_deg = d
    }
    if e > bd_deg {
      bd_deg = e
    }
  }
  println(
    "gcj02_to_wgs84_approx max error \{gcj_m} m; bd09_to_gcj02_approx max error \{bd_deg} deg",
  )
  assert_true(gcj_m < 3.5) // README: up to about 3 m
  assert_true(bd_deg < 1.5e-6) // README: up to about 1.5e-6 degrees
}

///|
/// The approximate inverses over all of China: a 0.05-degree sweep of the
/// box. Each WGS-84 point inside China whose GCJ-02 and BD-09 values are
/// also inside China is compared with the exact inverses' answer.
test "approximate inverses: maxima over a sweep of China" {
  let mut gcj_m = 0.0
  let mut bd_deg = 0.0
  let mut n = 0
  for i in 0..<1100 {
    let lat = 0.85 + i.to_double() * 0.05
    for j in 0..<1316 {
      let lon = 72.03 + j.to_double() * 0.05
      if @cn.out_of_china(lat, lon) {
        continue
      }
      let w = @cn.LatLon::new(lat, lon)
      let g = @cn.wgs84_to_gcj02(w)
      let b = @cn.gcj02_to_bd09(g)
      if @cn.out_of_china(g.lat, g.lon) || @cn.out_of_china(b.lat, b.lon) {
        continue
      }
      n += 1
      let a = @cn.gcj02_to_wgs84_approx(g)
      if a != g {
        let dy = (a.lat - lat) * 111320.0
        let dx = (a.lon - lon) *
          111320.0 *
          @math.cos(lat * 3.14159265358979 / 180.0)
        let m = (dx * dx + dy * dy).sqrt()
        if m > gcj_m {
          gcj_m = m
        }
      }
      let c = @cn.bd09_to_gcj02_approx(b)
      if c != b {
        for d in [(c.lat - g.lat).abs(), (c.lon - g.lon).abs()] {
          if d > bd_deg {
            bd_deg = d
          }
        }
      }
    }
  }
  println(
    "sweep of \{n} points: gcj02_to_wgs84_approx max \{gcj_m} m; bd09_to_gcj02_approx max \{bd_deg} deg",
  )
  assert_true(n > 300000)
  assert_true(gcj_m < 4.5) // README: up to about 4.2 m
  assert_true(bd_deg < 2.0e-6) // README: up to about 1.9e-6 degrees
}
