# cn

WGS-84、GCJ-02（火星坐标）与 BD-09（百度）互转。

Package `ChrisTu117/moongeodesy/cn`. Every angle is decimal degrees. These functions do not raise. The command-line front end is `src/examples/cli` (`coord`).

**One rule for all eight conversions: a point outside China is returned unchanged.** `out_of_china(lat, lon)` says which points those are. It is false only inside China: Chinese land (including Hong Kong, Macau, and Taiwan), the whole Bohai, and the sea within 0.75° (about 83 km) of Chinese land that is closer to Chinese land than to any foreign land (a median line). So foreign countries (Seoul, Hanoi, Ulaanbaatar, Naha, Penang, ...), their coasts and islands, seas nearer to them (Peter the Great Gulf, Korea Bay on the North Korean side), the open sea (Philippine Sea, Sea of Japan, the middle of the Yellow Sea, ...), and everything outside the usual box get no GCJ-02 and no BD-09 offset; NaN and infinite coordinates are returned unchanged too. The Taiwan Strait and ports such as Yangshan are inside China.

The region is built by `tools/gen_china_boundary.py` from Natural Earth 1:10m admin-0 countries (China point of view) and minor islands (public domain), plus seven islands and reefs Natural Earth lacks (Pratas Island, Fiery Cross Reef, ...), simplified to about 200 m. Natural Earth's land border is 1–3 km off in places (it put Mong Cai, Hyesan, and Khorgos in China), so within about 7 km of the land border the nearest GeoNames town of 1000+ people (CC BY 4.0) decides, up to about 2 km from that town (4 km from 20 000 people, 5.5 km from 100 000); the India border is disputed along its whole length and keeps Natural Earth's China view. Even so, within about 2 km of the land border, away from towns, either answer is possible. Other data sets may draw disputed areas differently; this one follows Natural Earth's China point of view. `out_of_china_bbox` is the box-only test used by `coordtransform`, `gcoord`, and `coord-convert`, which offset every point in the box.

Tests (`boundary_test.mbt`, `boundary_wbtest.mbt`, data from `tools/gen_cn_towns.py`) call all eight conversions on: every GeoNames town of 5000+ people outside China in or within 2° of the box (13 023) and every 5th one elsewhere in the world (10 769), none of which may move; every GeoNames town in China, Hong Kong, Macau, and Taiwan (3 234), each of which must be offset and round-trip; a 0.5° grid over the box and 1° beyond, classified from the rule rather than from the generated data (11 181 points outside China that may not move, 4 041 inside that must be offset); named seas, straits, foreign coasts and islands, border twin towns (Mong Cai, Boten, Hyesan, Sinuiju, Lao Cai against Dongxing, Dandong, Ruili, ...), and places worldwide; and points 200 m and 900 m from every vertex of the region in eight directions. GeoNames is independent of Natural Earth.

Other libraries' published test data (`public_vectors_test.mbt`, from `tools/gen_public_vectors.py`):

- gcoord's 664 Chinese cities (MIT): all are inside China. WGS-84 → GCJ-02 matches to 7.3e-6° (gcoord asserts 5e-5) and GCJ-02 → BD-09 to 9.8e-8° (gcoord asserts 5e-7); the inverses match too. The fixture's GCJ-02 and BD-09 values for Heihe, on the Amur, lie 0.8 and 1.6 km towards Russia, across the land border, so the inverses return them unchanged, as described below.
- PRCoords' 80 vectors (CC0), which trace China's border and the cusp at 35N 105E: the 45 inside China match to 1e-12°, and all eight conversions return the 35 points just outside unchanged.
- gcoord's own out-of-China cases (lon 183, just outside each box edge) are unchanged. gcoord, which only tests the box, also offsets open sea on the box edges; here that sea is outside China and is not offset. Towns within 3 km of China's land border (39) and 11 towns that GeoNames gives to another country but Natural Earth's China view gives to China are left out.

## Types and the China box

经纬度与中国范围判断。只有中国境内（陆地、渤海，以及离中国陆地约 83 公里内、且离中国比离外国近的海域）才偏移；境外（外国陆地、外国沿海、公海、范围盒外）的点，八个转换函数都原样返回，GCJ-02 和 BD-09 都不加偏移。

```moonbit nocheck
pub struct LatLon { lat : Double; lon : Double }
pub fn LatLon::new(lat : Double, lon : Double) -> LatLon
pub fn out_of_china(lat : Double, lon : Double) -> Bool
pub fn out_of_china_bbox(lat : Double, lon : Double) -> Bool
```

`LatLon::new` does not range-check. `Show` prints `LatLon(lat, lon)`.

```mbt check
///|
test "out of china" {
  let paris = @cn.LatLon::new(48.8566, 2.3522)
  assert_true(@cn.out_of_china(paris.lat, paris.lon))
  assert_eq(@cn.wgs84_to_gcj02(paris), paris)
  assert_eq(@cn.gcj02_to_wgs84(paris), paris)
  assert_false(@cn.out_of_china(39.9087, 116.3975))
  let seoul = @cn.LatLon::new(37.5665, 126.978)
  assert_true(@cn.out_of_china(seoul.lat, seoul.lon))
  assert_false(@cn.out_of_china_bbox(seoul.lat, seoul.lon))
  assert_eq(@cn.wgs84_to_gcj02(seoul), seoul)
  // No conversion offsets a point outside China, BD-09 included.
  assert_eq(@cn.wgs84_to_bd09(paris), paris)
  assert_eq(@cn.bd09_to_wgs84(seoul), seoul)
  assert_eq(@cn.gcj02_to_bd09(seoul), seoul)
  // The open sea inside the box is outside China too (Philippine Sea).
  assert_true(@cn.out_of_china(20.0, 130.0))
  assert_false(@cn.out_of_china_bbox(20.0, 130.0))
}
```

## WGS-84, GCJ-02, and BD-09

正向偏移与迭代精确逆。往返误差小于 1e-9°。

```moonbit nocheck
pub fn wgs84_to_gcj02(LatLon) -> LatLon
pub fn gcj02_to_wgs84(LatLon) -> LatLon
pub fn gcj02_to_wgs84_approx(LatLon) -> LatLon
pub fn gcj02_to_bd09(LatLon) -> LatLon
pub fn bd09_to_gcj02(LatLon) -> LatLon
pub fn bd09_to_gcj02_approx(LatLon) -> LatLon
pub fn wgs84_to_bd09(LatLon) -> LatLon
pub fn bd09_to_wgs84(LatLon) -> LatLon
```

`wgs84_to_gcj02` is the published Krasovsky algorithm (`a = 6378245` m). Inside China it matches the open-source implementations (`coord-convert`) to 1e-11 degrees (110 of 200 reference points are in China; the other 90 are foreign land or open sea, where the reference offsets and this library does not). Those implementations are reported to agree with the official, unpublished cipher to about 1 m; this library cannot verify that. `gcj02_to_bd09` matches the reference to 1e-11 degrees inside China. Outside China every function returns its input.

`gcj02_to_wgs84` and `bd09_to_gcj02` are fixed-point inverses. A round trip stays under 1e-9 degrees at every tested point inside China whose GCJ-02 (and BD-09) value is also inside China: 3 234 towns, 4 041 grid points, the points next to the region's edges, 17 cities, and 110 reference points. `wgs84_to_bd09` applies both offsets to every point inside China and `bd09_to_wgs84` is its exact inverse; where the GCJ-02 point is inside China, `wgs84_to_bd09(p) == gcj02_to_bd09(wgs84_to_gcj02(p))`.

Within about 730 m (the largest GCJ-02 offset) of the region's edge, a Chinese point's GCJ-02 value can fall outside China, and within about 2 km (GCJ-02 plus BD-09, which adds up to about 1.5 km) its BD-09 value can. The inverse then treats that value as a foreign point and returns it unchanged, because a foreign point with the same coordinates must not move. Inside China, an inverse whose solution would fall outside China also returns its input.

`gcj02_to_wgs84_approx` is one subtraction of the GCJ-02 offset. The error can reach about 4 m: 3.04 m on the 110 reference points (asserted below 3.5 m) and 4.01 m on a 0.05° sweep of 417 233 points in China (asserted below 4.5 m). `bd09_to_gcj02_approx` is Baidu's published one-step inverse. Its error can reach about 2e-6 degrees: 1.41e-6 on the reference points (asserted below 1.5e-6), 1.79e-6 on the sweep (asserted below 2e-6). Prefer the exact inverses when a later geodesic or grid step needs the GPS point.

```mbt check
///|
test "china coordinate round trip" {
  let w = @cn.LatLon::new(39.9087, 116.3975)
  let g = @cn.wgs84_to_gcj02(w)
  let b = @cn.gcj02_to_bd09(g)
  assert_true((g.lat - w.lat).abs() > 1.0e-4)
  let back = @cn.bd09_to_wgs84(b)
  assert_true((back.lat - w.lat).abs() < 1.0e-9)
  assert_true((back.lon - w.lon).abs() < 1.0e-9)
  let approx = @cn.gcj02_to_wgs84_approx(g)
  assert_true((approx.lat - w.lat).abs() < 5.0e-5)
  assert_true((approx.lon - w.lon).abs() < 5.0e-5)
}
```
