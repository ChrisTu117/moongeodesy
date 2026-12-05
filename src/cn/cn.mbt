///|
/// Conversions between the coordinate systems used by maps in mainland China.
///
/// - WGS-84: GPS / international standard.
/// - GCJ-02: "Mars coordinates", mandated for maps published in China
///   (AMap/Gaode, Tencent, Google China, Apple Maps China).
/// - BD-09: Baidu Maps, an additional offset applied on top of GCJ-02.
///
/// The forward GCJ-02 transform is the widely published reverse-engineered
/// algorithm (compatible with `coordtransform`, `gcoord`, `coord-convert`
/// inside China).
///
/// One rule holds for all eight conversions: if the input point is outside
/// China (`out_of_china` is true), the result is the input, unchanged. That
/// covers foreign land and coastal waters inside the usual bounding box
/// (Seoul, Hanoi, Naha, Penang, ...), the open sea, and everything outside the
/// box. Offsets are applied only to points inside China.
/// Angles are decimal degrees. These functions do not raise.

///|
/// A geographic position in decimal degrees.
#derive(Eq, Debug)
pub(all) struct LatLon {
  /// Latitude (decimal degrees). Not range-checked.
  lat : Double
  /// Longitude (decimal degrees). Not range-checked.
  lon : Double
}

///|
pub impl Show for LatLon with fn output(self, logger) {
  logger.write_string("LatLon(\{self.lat}, \{self.lon})")
}

///|
pub extend LatLon with Show::{to_string, output}

///|
pub extend LatLon with @debug.Debug::{to_repr}

///|
pub extend LatLon with Eq::{equal, not_equal}

///|
/// Latitude and longitude in decimal degrees. Values are not range-checked.
pub fn LatLon::new(lat : Double, lon : Double) -> LatLon {
  { lat, lon, }
}

///|
let pi : Double = 3.14159265358979324

///|
/// Krasovsky 1940 semi-major axis used by GCJ-02.
let gcj_a : Double = 6378245.0

///|
/// Krasovsky 1940 first eccentricity squared used by GCJ-02.
let gcj_ee : Double = 0.00669342162296594323

///|
let x_pi : Double = 3.14159265358979324 * 3000.0 / 180.0

///|
/// Returns true outside the usual GCJ-02 bounding box: longitude
/// 72.004°..137.8347°, latitude 0.8293°..55.8271°. This is the box-only
/// test used by `coordtransform`, `gcoord` and `coord-convert`. The box also
/// covers neighbouring countries; `out_of_china` excludes them.
pub fn out_of_china_bbox(lat : Double, lon : Double) -> Bool {
  lon < 72.004 || lon > 137.8347 || lat < 0.8293 || lat > 55.8271
}

///|
/// Returns false only inside China, where the offsets apply; every
/// conversion returns its input unchanged where this is true.
///
/// China here is Chinese land (including Hong Kong, Macau and Taiwan), the
/// Bohai, and the sea within about 83 km (0.75°) of Chinese land that is
/// closer to it than to any foreign land. So foreign countries, their coasts,
/// islands, and nearer seas, and the open sea (for example the Philippine Sea, the Sea of
/// Japan, the middle of the Yellow Sea) are outside China, as is everything
/// outside the usual box (see `out_of_china_bbox`). NaN and infinite
/// coordinates are outside China.
/// The region comes from Natural Earth 1:10m countries (China point of view)
/// and minor islands (public domain), with the land border's position taken
/// from the U.S. State Department's LSIB v11.4 (public domain) except on the
/// disputed borders with India and Bhutan and three disputed areas,
/// simplified to about 100 m. Checked against OpenStreetMap: of 10 630
/// points 1, 2, and 5 km from China's land border, 27 (all at 1-2 km and
/// within 3.3 km of LSIB's line, where LSIB and OpenStreetMap draw the line
/// differently, mostly on the Amur, Ussuri, and Argun rivers) fall on the
/// other side.
pub fn out_of_china(lat : Double, lon : Double) -> Bool {
  !in_china(lat, lon)
}

///|
/// True when (lat, lon) is inside the China region of `boundary_data.mbt`:
/// inside the box, and the 1-degree cell is either all China or the point is
/// inside its rings by the even-odd rule (rings include holes). Written so
/// that NaN gives false.
fn in_china(lat : Double, lon : Double) -> Bool {
  if !(lon >= 72.004 && lon <= 137.8347 && lat >= 0.8293 && lat <= 55.8271) {
    return false
  }
  let i = (lon - cell_lon0).floor().to_int()
  let j = (lat - cell_lat0).floor().to_int()
  if i < 0 || i >= cell_cols || j < 0 || j >= cell_rows {
    return false
  }
  let k = j * cell_cols + i
  match cell_kind[k] {
    0 => false
    1 => true
    _ => {
      let mut inside = false
      for r in cell_ring_start[k]..<cell_ring_start[k + 1] {
        let start = ring_start[r]
        let end = ring_start[r + 1]
        let mut q = end - 1
        for p in start..<end {
          let xp = region_xy[2 * p]
          let yp = region_xy[2 * p + 1]
          let xq = region_xy[2 * q]
          let yq = region_xy[2 * q + 1]
          if (yp > lat) != (yq > lat) &&
            lon < xq + (lat - yq) * (xp - xq) / (yp - yq) {
            inside = !inside
          }
          q = p
        }
      }
      inside
    }
  }
}

///|
fn transform_lat(x : Double, y : Double) -> Double {
  let mut ret = -100.0 +
    2.0 * x +
    3.0 * y +
    0.2 * y * y +
    0.1 * x * y +
    0.2 * x.abs().sqrt()
  ret += (20.0 * @math.sin(6.0 * x * pi) + 20.0 * @math.sin(2.0 * x * pi)) *
    2.0 /
    3.0
  ret += (20.0 * @math.sin(y * pi) + 40.0 * @math.sin(y / 3.0 * pi)) * 2.0 / 3.0
  ret += (160.0 * @math.sin(y / 12.0 * pi) + 320.0 * @math.sin(y * pi / 30.0)) *
    2.0 /
    3.0
  ret
}

///|
fn transform_lon(x : Double, y : Double) -> Double {
  let mut ret = 300.0 +
    x +
    2.0 * y +
    0.1 * x * x +
    0.1 * x * y +
    0.1 * x.abs().sqrt()
  ret += (20.0 * @math.sin(6.0 * x * pi) + 20.0 * @math.sin(2.0 * x * pi)) *
    2.0 /
    3.0
  ret += (20.0 * @math.sin(x * pi) + 40.0 * @math.sin(x / 3.0 * pi)) * 2.0 / 3.0
  ret += (150.0 * @math.sin(x / 12.0 * pi) + 300.0 * @math.sin(x / 30.0 * pi)) *
    2.0 /
    3.0
  ret
}

///|
/// GCJ-02 offset (dlat, dlon) in degrees for a WGS-84 point.
fn gcj_delta(lat : Double, lon : Double) -> (Double, Double) {
  let mut dlat = transform_lat(lon - 105.0, lat - 35.0)
  let mut dlon = transform_lon(lon - 105.0, lat - 35.0)
  let rad_lat = lat / 180.0 * pi
  let s = @math.sin(rad_lat)
  let magic = 1.0 - gcj_ee * s * s
  let sqrt_magic = magic.sqrt()
  dlat = dlat * 180.0 / (gcj_a * (1.0 - gcj_ee) / (magic * sqrt_magic) * pi)
  dlon = dlon * 180.0 / (gcj_a / sqrt_magic * @math.cos(rad_lat) * pi)
  (dlat, dlon)
}

///|
/// The GCJ-02 offset applied without the `out_of_china` test.
fn gcj_shift(p : LatLon) -> LatLon {
  let (dlat, dlon) = gcj_delta(p.lat, p.lon)
  { lat: p.lat + dlat, lon: p.lon + dlon, }
}

///|
/// The BD-09 offset applied to a GCJ-02 point, without the region test.
fn bd_shift(p : LatLon) -> LatLon {
  let x = p.lon
  let y = p.lat
  let z = (x * x + y * y).sqrt() + 0.00002 * @math.sin(y * x_pi)
  let theta = @math.atan2(y, x) + 0.000003 * @math.cos(x * x_pi)
  { lat: z * @math.sin(theta) + 0.006, lon: z * @math.cos(theta) + 0.0065, }
}

///|
/// `w` if it is inside China. A source lying exactly on a boundary can be
/// computed a rounding error outside it; such a point is moved by 1e-10°
/// back to the China side. Otherwise `None`.
fn china_source(w : LatLon) -> LatLon? {
  if in_china(w.lat, w.lon) {
    return Some(w)
  }
  let e = 1.0e-10
  for d in [(e, 0.0), (-e, 0.0), (0.0, e), (0.0, -e)] {
    let q = { lat: w.lat + d.0, lon: w.lon + d.1, }
    if in_china(q.lat, q.lon) {
      return Some(q)
    }
  }
  None
}

///|
/// Solve f(w) = target for w by fixed-point iteration, where f is a small
/// smooth offset map. Converges to ~1e-12 degrees (sub-millimetre).
fn invert(f : (LatLon) -> LatLon, target : LatLon) -> LatLon {
  let mut lat = target.lat
  let mut lon = target.lon
  for _ in 0..<50 {
    let g = f({ lat, lon, })
    let elat = target.lat - g.lat
    let elon = target.lon - g.lon
    lat = lat + elat
    lon = lon + elon
    if elat.abs() < 1.0e-13 && elon.abs() < 1.0e-13 {
      break
    }
  }
  { lat, lon, }
}

///|
/// The shared rule of every conversion: a point outside China is returned
/// unchanged; inside China, `convert` is applied, and an inverse conversion
/// whose source is not inside China also returns the input.
fn china_only(p : LatLon, convert : (LatLon) -> LatLon?) -> LatLon {
  if !in_china(p.lat, p.lon) {
    return p
  }
  match convert(p) {
    Some(q) => q
    None => p
  }
}

///|
/// WGS-84 → GCJ-02 (degrees).
/// Outside China (see `out_of_china`) the result is the input.
/// Inside China this is the published Krasovsky algorithm.
/// Agreement with the official cipher is about 1 m.
pub fn wgs84_to_gcj02(p : LatLon) -> LatLon {
  china_only(p, w => Some(gcj_shift(w)))
}

///|
/// GCJ-02 → WGS-84, one-step approximation (error up to about 4 m).
/// Outside China (see `out_of_china`) the result is the input; it is also the
/// input when the corrected point would fall outside China. Prefer
/// `gcj02_to_wgs84` when the round trip must stay under 1e-9°.
pub fn gcj02_to_wgs84_approx(p : LatLon) -> LatLon {
  china_only(p, g => {
    let (dlat, dlon) = gcj_delta(g.lat, g.lon)
    china_source({ lat: g.lat - dlat, lon: g.lon - dlon, })
  })
}

///|
/// GCJ-02 → WGS-84 by fixed-point iteration.
/// Outside China (see `out_of_china`) the result is the input.
///
/// Inside China the offset is solved exactly; when the solution is not inside
/// China, the input is returned. So for a WGS-84 point `w` inside China whose
/// GCJ-02 point is also inside China, `gcj02_to_wgs84(wgs84_to_gcj02(w))`
/// is within 1e-9 degrees of `w`. The exception is a Chinese point whose
/// GCJ-02 point (at most about 730 m away) lands outside China, which can
/// only happen within about 730 m of the region's edge: then the GCJ-02 point
/// is treated as foreign and returned as is.
pub fn gcj02_to_wgs84(p : LatLon) -> LatLon {
  china_only(p, g => china_source(invert(gcj_shift, g)))
}

///|
/// GCJ-02 → BD-09 (Baidu), in degrees.
/// Outside China (see `out_of_china`) the result is the input.
pub fn gcj02_to_bd09(p : LatLon) -> LatLon {
  china_only(p, g => Some(bd_shift(g)))
}

///|
/// BD-09 → GCJ-02 using Baidu's published approximate inverse formula
/// (error up to ~1e-6 degrees), which matches most existing libraries.
/// Outside China (see `out_of_china`) the result is the input; it is also the
/// input when the corrected point would fall outside China.
pub fn bd09_to_gcj02_approx(p : LatLon) -> LatLon {
  china_only(p, b => {
    let x = b.lon - 0.0065
    let y = b.lat - 0.006
    let z = (x * x + y * y).sqrt() - 0.00002 * @math.sin(y * x_pi)
    let theta = @math.atan2(y, x) - 0.000003 * @math.cos(x * x_pi)
    china_source({ lat: z * @math.sin(theta), lon: z * @math.cos(theta), })
  })
}

///|
/// BD-09 → GCJ-02, exact inverse of `gcj02_to_bd09`.
/// Outside China (see `out_of_china`) the result is the input; it is also the
/// input when the solution would fall outside China. For a GCJ-02 point
/// inside China whose BD-09 value is also inside China, a round trip through
/// `gcj02_to_bd09` stays under 1e-9 degrees. (Within about 1.5 km, the
/// largest BD-09 offset, of the region's edge, the BD-09 value can lie
/// outside China; it is then treated as a foreign point.)
pub fn bd09_to_gcj02(p : LatLon) -> LatLon {
  china_only(p, b => china_source(invert(bd_shift, b)))
}

///|
/// WGS-84 → BD-09: the GCJ-02 offset, then the BD-09 offset.
/// Outside China (see `out_of_china`) the result is the input. Inside China
/// both offsets are always applied, even when the intermediate GCJ-02 point
/// lies just outside China (possible within about 730 m of the region's
/// edge), so the result is never half converted. Elsewhere it equals
/// `gcj02_to_bd09(wgs84_to_gcj02(p))`.
pub fn wgs84_to_bd09(p : LatLon) -> LatLon {
  china_only(p, w => Some(bd_shift(gcj_shift(w))))
}

///|
/// BD-09 → WGS-84, exact inverse of `wgs84_to_bd09`.
/// Outside China (see `out_of_china`) the result is the input; it is also the
/// input when the solution would fall outside China. For a WGS-84 point
/// inside China whose BD-09 value is also inside China (all but within about
/// 2 km of the region's edge), a round trip through `wgs84_to_bd09` stays
/// under 1e-9 degrees.
pub fn bd09_to_wgs84(p : LatLon) -> LatLon {
  china_only(p, b => china_source(invert(w => bd_shift(gcj_shift(w)), b)))
}
