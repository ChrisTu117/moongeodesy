# cn

WGS-84、GCJ-02（火星坐标）与 BD-09（百度）互转。

Package `ChrisTu117/moongeodesy/cn`. Every angle is decimal degrees. These functions do not raise. The command-line front end is `src/examples/cli` (`coord`).

**One rule for all eight conversions: a point outside China is returned unchanged.** `out_of_china(lat, lon)` says which points those are. It is false only inside China: Chinese land (including Hong Kong, Macau, and Taiwan), the whole Bohai, and the sea within 0.75° (about 83 km) of Chinese land that is closer to Chinese land than to any foreign land (a median line). So foreign countries (Seoul, Hanoi, Ulaanbaatar, Naha, Penang, ...), their coasts and islands, seas nearer to them (Peter the Great Gulf, Korea Bay on the North Korean side), the open sea (Philippine Sea, Sea of Japan, the middle of the Yellow Sea, ...), and everything outside the usual box get no GCJ-02 and no BD-09 offset; NaN and infinite coordinates are returned unchanged too. The Taiwan Strait and ports such as Yangshan are inside China.

The region is built by `tools/gen_china_boundary.py` from Natural Earth 1:10m admin-0 countries (China point of view) and minor islands (public domain), plus seven islands and reefs Natural Earth lacks (Pratas Island, Fiery Cross Reef, ...), simplified to about 100 m. Natural Earth's land border is up to 20 km off (0.2.3 used it: OpenStreetMap puts 16% of the test points below on the other side), so within about 33 km of China's borders with Afghanistan, Kazakhstan, Kyrgyzstan, Laos, Mongolia, Myanmar, Nepal, North Korea, Pakistan, Russia, Tajikistan, and Vietnam, and of the Sikkim section of the border with India, the line's position comes from the U.S. Department of State's Large Scale International Boundaries v11.4 (LSIB, public domain). The corridor is cut along LSIB's lines, and each of the 22 pieces goes as a whole to the side where most of its land lies in Natural Earth's China view (at least 92.9% of each piece is on one side; the generator stops below 85%). The rest of the border with India and the border with Bhutan are disputed along their length and keep Natural Earth's China view, as do three disputed areas inside the corridor: Kalapani, the Karakoram from K2 to Gasherbrum, and the China–Myanmar–India tri-junction. Other data sets may draw disputed areas differently. `out_of_china_bbox` is the box-only test used by `coordtransform`, `gcoord`, and `coord-convert`, which offset every point in the box.

The land border is checked against OpenStreetMap (© OpenStreetMap contributors, ODbL; `osm_border_test.mbt`, data from `tools/gen_osm_border_points.py`), a third source: stations every 0.1° along every border above, with points 1, 2, and 5 km into each side, 10 630 in all (disputed areas, Doklam included, left out). At 5 km all 3 145 points are on OpenStreetMap's side; at 2 km 7 of 3 626 and at 1 km 20 of 3 859 are not. Each of those 27 is within 3.3 km of an LSIB line (the generator stops if one is more than 5 km away), where LSIB and OpenStreetMap draw the line differently: 16 on the Amur, Ussuri, and Argun rivers, 6 on the Mongolian border, 4 on the Kyrgyz, and 1 on the Kazakh. The test lists them and pins their number, so a new disagreement fails it. So within a few kilometres of China's land border, at a few places, the two data sets give different answers; this library follows LSIB. On the same points 0.2.3 was wrong at 1 702, 902 of them foreign points that it offset.

Tests (`boundary_test.mbt`, `boundary_wbtest.mbt`, data from `tools/gen_cn_towns.py`) call all eight conversions on: every GeoNames town of 5000+ people outside China in or within 2° of the box (13 039) and every 5th one elsewhere in the world (10 769), none of which may move; every GeoNames town in China, Hong Kong, Macau, and Taiwan (3 242), each of which must be offset and round-trip (15 towns within 1 km of the land border and 11 disputed ones are left out); a 0.5° grid over the box and 1° beyond, classified from the rule rather than from the generated data (11 252 points outside China that may not move, 4 090 inside that must be offset); named seas, straits, foreign coasts and islands, border twin towns (Mong Cai, Boten, Hyesan, Sinuiju, Lao Cai against Dongxing, Dandong, Ruili, ...), and places worldwide; and points 200 m and 900 m from every vertex of the region in eight directions. GeoNames and OpenStreetMap are independent of Natural Earth and LSIB.

Other libraries' published test data (`public_vectors_test.mbt`, from `tools/gen_public_vectors.py`):

- gcoord's 664 Chinese cities (MIT): all are inside China. WGS-84 → GCJ-02 matches to 7.3e-6° (gcoord asserts 5e-5) and GCJ-02 → BD-09 to 9.8e-8° (gcoord asserts 5e-7); the inverses match too. The fixture's GCJ-02 and BD-09 values for Heihe, on the Amur, lie 0.8 and 1.6 km towards Russia, across the land border, so the inverses return them unchanged, as described below.
- PRCoords' 80 vectors (CC0), which trace China's border and the cusp at 35N 105E: the 43 inside China match to 1e-12°, and all eight conversions return the 37 points just outside unchanged. Two of PRCoords' border points are 1.5 km into Mongolia and 0.3 km into Vietnam in both OpenStreetMap and LSIB; 0.2.3 had them in China.
- gcoord's own out-of-China cases (lon 183, just outside each box edge) are unchanged. gcoord, which only tests the box, also offsets open sea on the box edges; here that sea is outside China and is not offset.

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

`gcj02_to_wgs84` and `bd09_to_gcj02` are fixed-point inverses. A round trip stays under 1e-9 degrees at every tested point inside China whose GCJ-02 (and BD-09) value is also inside China: 3 242 towns, 4 090 grid points, the points next to the region's edges, 17 cities, and 110 reference points. `wgs84_to_bd09` applies both offsets to every point inside China and `bd09_to_wgs84` is its exact inverse; where the GCJ-02 point is inside China, `wgs84_to_bd09(p) == gcj02_to_bd09(wgs84_to_gcj02(p))`.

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
