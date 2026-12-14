# Python benchmark progress

[CSV for filtering and sorting](python.csv) · [Raw batches](results.csv) · [Run metadata](run.json) · [Benchmark method](../../README.md)

Across the eight ordinary point queries (distance, bearing, inverse and
walk at 16 m and 265 km), current Skarn was **122× faster**
than pre-optimised Skarn and **4.09× slower** than historical
Skarn by median time ratio. Across all comparable cases, current Skarn
beat the pre-optimised version in 171 of 182 cases and the historical
version in 28 of 152. Each benchmark has equal weight.

Each time is the median **microseconds per Python call** across nine
batches. The three release wheels ran in rotation on the same CPU with
the same inputs. Historical Skarn used GeographicLib (`0f68fe8`).
Pre-optimised Skarn was the original native solver (`545b9d6`).
Current Skarn includes both optimisation passes (`673697d`). The run
started before that commit, so [run.json](run.json) records the parent
revision. The measured source hash matches `673697d`.

Both change columns describe **current Skarn**. For example, 2× faster
means half the time, and 2× slower means twice the time. The CSV stores
each baseline time divided by current time, so values above 1 mean
faster. Ratios use unrounded medians. Small differences can reflect
timing variation.

A dash means the two calls did not give comparable successful results.
Historical calls marked *error* failed, and those marked *different*
returned a result that failed the comparison. The native builds
raise expected exceptions for insufficient precision (*precision*)
or multiple shortest paths (*ambiguous*).

The main WGS84 pairs span 16.25 m (`metres`), 264.64 km (`regional`),
121 nm (`floor`), 12.7 cm (`cm`) and 19,944 km (`antipodal`).

| Benchmark | Historical (µs) | Pre-optimised (µs) | Current (µs) | Historical → current | Pre-optimised → current |
| --- | ---: | ---: | ---: | ---: | ---: |
| `distance/metres` | 0.4735 | 343.5 | 2.346 | 4.95× slower | 146× faster |
| `distance/regional` | 0.8746 | 402.2 | 2.89 | 3.30× slower | 139× faster |
| `distance/floor` | 0.33 (different) | 288.2 | 2.408 | — | 120× faster |
| `distance/cm` | 0.3273 | 317 | 2.322 | 7.09× slower | 137× faster |
| `distance/antipodal` | 0.9613 | 47.04 | 23.55 | 24.5× slower | 2.00× faster |
| `distance/near_tie` | 0.7704 | 3,879 | 1,407 | 1,826× slower | 2.76× faster |
| `bearing/metres` | 0.5497 | 348.6 | 3.285 | 5.98× slower | 106× faster |
| `bearing/regional` | 0.9762 | 452.9 | 3.48 | 3.56× slower | 130× faster |
| `bearing/floor` | 0.3456 (different) | 336.9 | 2.411 | — | 140× faster |
| `bearing/cm` | 0.3683 | 312.4 | 2.444 | 6.64× slower | 128× faster |
| `bearing/antipodal` | 0.9396 | 37.31 | 19.49 | 20.7× slower | 1.91× faster |
| `bearing/tie` | 0.7773 (different) | 30.21 (ambiguous) | 20.71 (ambiguous) | — | — |
| `inverse/metres` | 1.027 | 412.6 | 3.805 | 3.70× slower | 108× faster |
| `inverse/regional` | 1.11 | 487.8 | 3.664 | 3.30× slower | 133× faster |
| `inverse/floor` | 0.3844 (different) | 321.2 | 2.408 | — | 133× faster |
| `inverse/cm` | 0.3997 | 343.4 | 2.845 | 7.12× slower | 121× faster |
| `inverse/antipodal` | 1.003 | 36.32 | 19.6 | 19.5× slower | 1.85× faster |
| `inverse/prolate` | 1.288 | 35.31 | 22.42 | 17.4× slower | 1.58× faster |
| `inverse/oblate` | 1.186 | 43.73 | 21.67 | 18.3× slower | 2.02× faster |
| `inverse/sphere` | 0.5493 | 4.45 | 2.722 | 4.95× slower | 1.64× faster |
| `inverse/coincident` | 0.2623 (different) | 0.1618 | 0.1305 | — | 1.24× faster |
| `inverse/sub_nm` | 0.2704 (different) | 247.4 | 2.248 | — | 110× faster |
| `inverse/exhausted` | 0.2662 (different) | 287.1 (precision) | 219.3 (precision) | — | — |
| `inverse/near_tie` | 0.7926 (different) | 317 (precision) | 209.4 (precision) | — | — |
| `inverse/dateline` | 1.087 | 485.9 | 3.578 | 3.29× slower | 136× faster |
| `walk/metres` | 0.4796 | 249.2 | 2.191 | 4.57× slower | 114× faster |
| `walk/regional` | 0.4655 | 284.5 | 2.783 | 5.98× slower | 102× faster |
| `walk/floor` | 0.4642 | 248 | 2.297 | 4.95× slower | 108× faster |
| `walk/cm` | 0.5768 | 294.3 | 2.703 | 4.69× slower | 109× faster |
| `walk/antipodal` | 0.4288 | 244.5 | 34.2 | 79.8× slower | 7.15× faster |
| `walk/prolate` | 0.5941 (different) | 413.3 | 48.63 | — | 8.50× faster |
| `walk/oblate` | 0.7098 | 389.8 | 50.64 | 71.3× slower | 7.70× faster |
| `walk/sphere` | 0.5015 | 361.6 | 11.61 | 23.1× slower | 31.2× faster |
| `walk/multi_turn` | 0.9879 (different) | 299.9 | 50.51 | — | 5.94× faster |
| `walk/exhausted` | 0.8484 (different) | 0.66 (precision) | 0.7757 (precision) | — | — |
| `length/metres` | 0.9202 | 1,001 | 4.225 | 4.59× slower | 237× faster |
| `length/regional` | 1.645 | 978 | 6.692 | 4.07× slower | 146× faster |
| `length/floor` | 0.5754 (different) | 599.6 | 4.012 | — | 149× faster |
| `length/cm` | 0.6815 | 742.7 | 4.507 | 6.61× slower | 165× faster |
| `length/antipodal` | 1.85 | 91.05 | 46.86 | 25.3× slower | 1.94× faster |
| `length/n4` | 1.952 | 1,421 | 8.776 | 4.50× slower | 162× faster |
| `length/n16` | 10.01 | 7,539 | 48.69 | 4.86× slower | 155× faster |
| `length/n64` | 36.16 | 25,400 | 167.7 | 4.64× slower | 151× faster |
| `point_on_segment/metres` | 1.252 | 137.5 | 0.1047 | 12.0× faster | 1,314× faster |
| `point_on_segment/regional` | 1.385 | 126.7 | 0.1282 | 10.8× faster | 988× faster |
| `point_on_segment/floor` | 1.192 | 89.37 | 0.1324 | 9.01× faster | 675× faster |
| `point_on_segment/cm` | 1.028 | 109.3 | 0.1043 | 9.86× faster | 1,048× faster |
| `point_on_segment/antipodal` | 2.281 | 162.2 | 70.08 | 30.7× slower | 2.31× faster |
| `point_on_segment/pole` | 1.08 (different) | 16.64 | 11.84 | — | 1.40× faster |
| `point_on_segment/inside_tau` | 1.788 | 600.7 | 94.69 | 52.9× slower | 6.34× faster |
| `point_on_segment/outside_tau` | 1.783 | 595.8 | 94.19 | 52.8× slower | 6.33× faster |
| `segments_intersect/metres` | 2.046 | 681.5 | 0.1437 | 14.2× faster | 4,744× faster |
| `segments_intersect/regional` | 2.769 | 969.3 | 0.1429 | 19.4× faster | 6,783× faster |
| `segments_intersect/floor` | 1.187 | 832.3 | 0.1288 | 9.22× faster | 6,462× faster |
| `segments_intersect/cm` | 1.848 | 733.9 | 0.1254 | 14.7× faster | 5,854× faster |
| `segments_intersect/antipodal` | 26.36 | 169.8 | 71.33 | 2.71× slower | 2.38× faster |
| `segments_intersect/inside_tau` | 2.566 (different) | 712.3 | 100.8 | — | 7.07× faster |
| `segments_intersect/outside_tau` | 3.804 | 846.3 | 171.2 | 45.0× slower | 4.94× faster |
| `segments_intersect/disjoint` | 2.538 | 1,179 | 55.44 | 21.8× slower | 21.3× faster |
| `overlaps/metres` | 2.671 | 204.9 | 6.777 | 2.54× slower | 30.2× faster |
| `overlaps/regional` | 2.298 | 178.1 | 5.44 | 2.37× slower | 32.7× faster |
| `overlaps/floor` | 3.021 | 182.2 | 5.471 | 1.81× slower | 33.3× faster |
| `overlaps/cm` | 4.038 | 282.8 | 8.875 | 2.20× slower | 31.9× faster |
| `overlaps/antipodal` | 5.375 | 114.3 | 59.46 | 11.1× slower | 1.92× faster |
| `overlaps/opposite_paths` | 6.259 (different) | 64.52 | 31.92 | — | 2.02× faster |
| `overlap/metres` | 3.351 | 208.2 | 7.906 | 2.36× slower | 26.3× faster |
| `overlap/regional` | 3.165 | 235.8 | 6.899 | 2.18× slower | 34.2× faster |
| `overlap/floor` | 4.772 (different) | 206.6 | 6.998 | — | 29.5× faster |
| `overlap/cm` | 3.592 | 295.6 | 12.13 | 3.38× slower | 24.4× faster |
| `overlap/antipodal` | 5.857 | 121.3 | 64.85 | 11.1× slower | 1.87× faster |
| `overlap/11nm` | 1.24 (different) | 4.155 | 1.909 | — | 2.18× faster |
| `validate/metres` | 5.787 | 850.8 | 5.505 | 1.05× faster | 155× faster |
| `validate/regional` | 9.008 | 1,064 | 6.003 | 1.50× faster | 177× faster |
| `validate/floor` | 6.29 (error) | 1,000 | 12.43 | — | 80.4× faster |
| `validate/cm` | 7.632 | 1,353 | 5.842 | 1.31× faster | 232× faster |
| `validate/antipodal` | 7.449 | 150.5 | 25.88 | 3.47× slower | 5.81× faster |
| `validate/n4` | 8.143 | 1,074 | 6.686 | 1.22× faster | 161× faster |
| `validate/n16` | 49.47 | 5,908 | 24.03 | 2.06× faster | 246× faster |
| `validate/n64` | 196.6 | 25,425 | 110 | 1.79× faster | 231× faster |
| `orientation/metres` | 18.08 | 940.9 | 22.46 | 1.24× slower | 41.9× faster |
| `orientation/regional` | 10.75 | 1,218 | 34.94 | 3.25× slower | 34.9× faster |
| `orientation/floor` | 5.678 (error) | 2,372 | 76.96 | — | 30.8× faster |
| `orientation/cm` | 17.42 | 1,997 | 42.46 | 2.44× slower | 47.0× faster |
| `orientation/antipodal` | 10.73 | 341.1 | 128.2 | 12.0× slower | 2.66× faster |
| `signed_area/metres` | 19.41 | 1,813 | 77.66 | 4.00× slower | 23.3× faster |
| `signed_area/regional` | 11.31 | 2,374 | 103.5 | 9.15× slower | 22.9× faster |
| `signed_area/floor` | 4.124 (error) | 11,483 | 4,361 | — | 2.63× faster |
| `signed_area/cm` | 19.46 | 2,463 | 123.5 | 6.35× slower | 19.9× faster |
| `signed_area/antipodal` | 10.37 | 325.1 | 116.9 | 11.3× slower | 2.78× faster |
| `signed_area/polar_sliver` | 5.141 (different) | 10,576 | 4,318 | — | 2.45× faster |
| `area/metres` | 18.06 | 1,951 | 86.18 | 4.77× slower | 22.6× faster |
| `area/regional` | 11.71 | 2,495 | 123.7 | 10.6× slower | 20.2× faster |
| `area/floor` | 3.871 (error) | 11,298 | 4,273 | — | 2.64× faster |
| `area/cm` | 18.26 | 2,260 | 100.6 | 5.51× slower | 22.5× faster |
| `area/antipodal` | 17.93 | 365.6 | 149.3 | 8.33× slower | 2.45× faster |
| `area/sphere` | 2.276 | 4.401 | 2.407 | 1.06× slower | 1.83× faster |
| `area/resolved` | 1.812 (error) | 5,717 | 1,575 | — | 3.63× faster |
| `area/exhausted` | 1.632 (error) | 5,022 (precision) | 1,368 (precision) | — | — |
| `area/polar_band` | 990.9 (different) | 257,933 | 28,695 | — | 8.99× faster |
| `area/n4` | 10.19 | 2,118 | 85.21 | 8.37× slower | 24.9× faster |
| `area/n16` | 70.65 | 8,188 | 181.8 | 2.57× slower | 45.0× faster |
| `area/n64` | 261.6 | 30,043 | 379.1 | 1.45× slower | 79.2× faster |
| `perimeter/metres` | 6.378 | 1,668 | 12.78 | 2.00× slower | 131× faster |
| `perimeter/regional` | 8.832 | 1,969 | 15.67 | 1.77× slower | 126× faster |
| `perimeter/floor` | 5.02 (error) | 1,825 | 12.77 | — | 143× faster |
| `perimeter/cm` | 5.014 | 1,651 | 15.23 | 3.04× slower | 108× faster |
| `perimeter/antipodal` | 7.492 | 276.3 | 122.7 | 16.4× slower | 2.25× faster |
| `contains/metres` | 15.44 | 1,948 | 23.17 | 1.50× slower | 84.1× faster |
| `contains/regional` | 21.1 | 2,266 | 32.91 | 1.56× slower | 68.8× faster |
| `contains/floor` | 5.288 (error) | 898.2 | 29.89 | — | 30.0× faster |
| `contains/cm` | 11.13 | 2,024 | 23.7 | 2.13× slower | 85.4× faster |
| `contains/antipodal` | 45.65 | 651.1 | 279.3 | 6.12× slower | 2.33× faster |
| `contains/n4` | 25.27 | 2,481 | 25.02 | 1.01× faster | 99.2× faster |
| `contains/n16` | 61.26 | 7,276 | 42.92 | 1.43× faster | 170× faster |
| `contains/n64` | 206.1 | 28,074 | 145.5 | 1.42× faster | 193× faster |
| `covers/metres` | 7.166 | 941.5 | 7.464 | 1.04× slower | 126× faster |
| `covers/regional` | 8.97 | 1,107 | 7.478 | 1.20× faster | 148× faster |
| `covers/floor` | 3.918 (error) | 1,503 | 16.39 | — | 91.7× faster |
| `covers/cm` | 5.505 | 925.6 | 7.196 | 1.31× slower | 129× faster |
| `covers/antipodal` | 9.257 | 292.6 | 91.68 | 9.90× slower | 3.19× faster |
| `union/metres` | 91.03 | 12,318 | 977.5 | 10.7× slower | 12.6× faster |
| `union/regional` | 121.1 | 14,014 | 1,323 | 10.9× slower | 10.6× faster |
| `union/floor` | 5.983 (error) | 10,968 | 1,236 | — | 8.87× faster |
| `union/cm` | 60.57 | 10,807 | 1,067 | 17.6× slower | 10.1× faster |
| `union/antipodal` | 471.6 | 20,781 | 2,581 | 5.47× slower | 8.05× faster |
| `intersection/metres` | 94.27 | 12,574 | 1,040 | 11.0× slower | 12.1× faster |
| `intersection/regional` | 184.7 | 13,075 | 2,302 | 12.5× slower | 5.68× faster |
| `intersection/floor` | 3.887 (error) | 12,669 | 1,074 | — | 11.8× faster |
| `intersection/cm` | 60.82 | 11,361 | 946.7 | 15.6× slower | 12.0× faster |
| `intersection/antipodal` | 479.6 | 22,455 | 2,247 | 4.69× slower | 9.99× faster |
| `difference/metres` | 96.19 | 12,247 | 890.5 | 9.26× slower | 13.8× faster |
| `difference/regional` | 110.3 | 13,807 | 1,315 | 11.9× slower | 10.5× faster |
| `difference/floor` | 4.193 (error) | 10,259 | 1,003 | — | 10.2× faster |
| `difference/cm` | 57.42 | 10,240 | 895.9 | 15.6× slower | 11.4× faster |
| `difference/antipodal` | 411 | 17,453 | 2,372 | 5.77× slower | 7.36× faster |
| `difference/hole` | 96.76 | 9,529 | 117.2 | 1.21× slower | 81.3× faster |
| `symmetric_difference/metres` | 84.34 | 12,986 | 1,061 | 12.6× slower | 12.2× faster |
| `symmetric_difference/regional` | 115.5 | 15,946 | 2,784 | 24.1× slower | 5.73× faster |
| `symmetric_difference/floor` | 4.536 (error) | 14,012 | 1,364 | — | 10.3× faster |
| `symmetric_difference/cm` | 56.47 | 12,475 | 1,083 | 19.2× slower | 11.5× faster |
| `symmetric_difference/antipodal` | 451.9 | 25,252 | 2,720 | 6.02× slower | 9.28× faster |
| `symmetric_difference/opposite_paths` | 109.7 (different) | 1,003 | 282.5 | — | 3.55× faster |
| `buffer_point/metres` | 23.1 | 10,345 | 606.8 | 26.3× slower | 17.1× faster |
| `buffer_point/regional` | 35.66 | 14,152 | 970.9 | 27.2× slower | 14.6× faster |
| `buffer_point/floor` | 19.01 (error) | 10,844 | 621.5 | — | 17.4× faster |
| `buffer_point/cm` | 17.37 | 9,981 | 545.1 | 31.4× slower | 18.3× faster |
| `buffer_point/antipodal` | 30.79 | 7,547 | 990 | 32.2× slower | 7.62× faster |
| `buffer_point/res4` | 10.04 | 3,062 | 145.3 | 14.5× slower | 21.1× faster |
| `buffer_point/res16` | 26.16 | 11,690 | 585.8 | 22.4× slower | 20.0× faster |
| `buffer_point/res64` | 100.3 | 51,158 | 2,376 | 23.7× slower | 21.5× faster |
| `buffer_line/metres` | 29.96 | 12,557 | 710.4 | 23.7× slower | 17.7× faster |
| `buffer_line/regional` | 47.64 | 17,007 | 1,260 | 26.5× slower | 13.5× faster |
| `buffer_line/floor` | 28.11 (error) | 13,128 | 1,044 | — | 12.6× faster |
| `buffer_line/cm` | 23.04 | 12,431 | 710.3 | 30.8× slower | 17.5× faster |
| `buffer_line/antipodal` | 148.4 | 18,801 | 1,873 | 12.6× slower | 10.0× faster |
| `buffer_line/wide` | 212.9 | 365,595 | 32,642 | 153× slower | 11.2× faster |
| `buffer_line/res4` | 26.49 | 8,554 | 405.6 | 15.3× slower | 21.1× faster |
| `buffer_line/res16` | 75.45 | 16,853 | 837.5 | 11.1× slower | 20.1× faster |
| `buffer_line/res64` | 533.5 | 59,147 | 2,857 | 5.36× slower | 20.7× faster |
| `buffer_line/bend3` | 744.1 | 170,353 | 6,958 | 9.35× slower | 24.5× faster |
| `buffer_line/bend5` | 2,713 | 462,319 | 18,229 | 6.72× slower | 25.4× faster |
| `point/metres` | 0.1437 | 0.1415 | 0.1383 | 1.04× faster | 1.02× faster |
| `point/regional` | 0.176 | 0.1879 | 0.157 | 1.12× faster | 1.20× faster |
| `point/floor` | 0.1445 | 0.148 | 0.1614 | 1.12× slower | 1.09× slower |
| `point/cm` | 0.1641 | 0.1688 | 0.1589 | 1.03× faster | 1.06× faster |
| `point/antipodal` | 0.1471 | 0.1403 | 0.1576 | 1.07× slower | 1.12× slower |
| `line_string/metres` | 0.4075 | 0.4139 | 0.4299 | 1.05× slower | 1.04× slower |
| `line_string/regional` | 0.4503 | 0.4334 | 0.4032 | 1.12× faster | 1.08× faster |
| `line_string/floor` | 0.4004 | 0.4282 | 0.4491 | 1.12× slower | 1.05× slower |
| `line_string/cm` | 0.477 | 0.4582 | 0.4104 | 1.16× faster | 1.12× faster |
| `line_string/antipodal` | 0.4019 | 0.4061 | 0.4204 | 1.05× slower | 1.04× slower |
| `ring/metres` | 0.4872 | 0.5064 | 0.4989 | 1.02× slower | 1.02× faster |
| `ring/regional` | 0.5762 | 0.5965 | 0.5122 | 1.12× faster | 1.16× faster |
| `ring/floor` | 0.5025 | 0.5052 | 0.5195 | 1.03× slower | 1.03× slower |
| `ring/cm` | 0.5422 | 0.5061 | 0.5316 | 1.02× faster | 1.05× slower |
| `ring/antipodal` | 0.4757 | 0.6411 | 0.5425 | 1.14× slower | 1.18× faster |
| `reversed/metres` | 0.124 | 0.1219 | 0.1535 | 1.24× slower | 1.26× slower |
| `reversed/regional` | 0.1283 | 0.1279 | 0.1551 | 1.21× slower | 1.21× slower |
| `reversed/floor` | 0.1293 | 0.1305 | 0.1429 | 1.10× slower | 1.10× slower |
| `reversed/cm` | 0.1358 | 0.1238 | 0.1841 | 1.36× slower | 1.49× slower |
| `reversed/antipodal` | 0.1547 | 0.1598 | 0.1393 | 1.11× faster | 1.15× faster |
| `surface_area/tiny_body` | 0.07916 | 2.436 | 0.0778 | 1.02× faster | 31.3× faster |
| `surface_area/earth` | 0.0683 | 2.166 | 0.07014 | 1.03× slower | 30.9× faster |
| `surface_area/large_body` | 0.0745 | 2.177 | 0.07326 | 1.02× faster | 29.7× faster |
| `spheroid/tiny_body` | 0.2281 | 3.145 | 3.083 | 13.5× slower | 1.02× faster |
| `spheroid/earth` | 0.2228 | 2.634 | 2.632 | 11.8× slower | ≈1.00× |
| `spheroid/large_body` | 0.224 | 2.671 | 2.639 | 11.8× slower | 1.01× faster |
