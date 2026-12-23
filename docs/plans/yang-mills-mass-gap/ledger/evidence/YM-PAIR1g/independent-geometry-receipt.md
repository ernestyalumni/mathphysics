# PAIR1g independent BCC geometry receipt

**PASS, geometry only.** Source theorem d081ff1b8. The independent integer core was frozen at 8499d973a before receiving primary serialization details, with common-schema adapter and final core frozen at 3145ef3af17809e438303d16759ebfe2e906e4c7 before executing or seeing primary outputs. The primary source froze separately at f11791718c6de027aa20b58f866c6a9512784a84. The independent construction used cube corner sets, face midpoints and independently determined edge pairs. It did not inspect the primary source. The geometry predicates and their domain justification are in the independent registration.

The independent enumeration completed with zero exit in 0.46 s, peak RSS 20608 KiB, one nice-19 desktop CPU with registered 60 s/128 MiB virtual cap. Fresh observation, resource claim and release were recorded. The independently enumerated sets have 734 selected cubes, 2515 faces, 10060 candidate tetrahedra, 8266 retained tetrahedra, 1952 raw retained vertices (1536 directed), 1391 distinct directed cover keys and 400 distinct analytic cover keys. All tetrahedra satisfy the exact side-length, determinant and circumradius checks. Every retained unscreened vertex folds into the rectangular list, with zero missing rectangle points or keys. The rectangular list has 1708 raw vertices, 1576 directed, 1551 distinct directed keys. The 1391 directed cover keys are contained in the latter set.

I independently checked direct byte equality of all six sealed primary and independent CSVs, exact schema and order included. Both manifests verified all entries. The common table digests and record counts (excluding headers) are:

| CSV | Rows | SHA-256 |
|---|---:|---|
| analytic_keys.csv | 400 | 7ecff70c0ffa52133a35243865fc23c6a236a9e164352dd18e22a6831485713c |
| pruned_nodes.csv | 1391 | fad650c61a87e7ad7f5020d46ed7ca0826ebbc5958a33736321d0a1098a1b20a |
| raw_vertices.csv | 1952 | fad5d49a3a406d6e7e3f2d4dd8c0c9a8eb5d8deb1dfb682e41b4d5c3617fe717 |
| rect_nodes.csv | 1551 | 7b2769b3e881e4172daa24fafba5d6fe504f6b36eda65b0ab618f4bf3cac131e |
| rect_raw.csv | 1708 | f9f7e3fb61950269dec90c7d27cc547c3045ec99fabc07c9e5a9b3c968443531 |
| tetrahedra.csv | 8266 | 853ce02474e66d988524e369ce48b74ec69a8ae2333c0106788bf2a3aa77961c |

The summaries use different schemas. In addition to the core counts, I reconstructed the primary summary's 167 all-analytic retained tetrahedra, 110 degenerate rectangular directed Gram keys (zero Gram determinant), and rectangular screen counts 24 max, 108 both and 1576 directed directly from the matched sealed CSVs. All agree.

- Primary manifest SHA-256: 91b50032cb8e766c26934b963e425c38daaef92b807adc2c8aeb43fdd884c1fb
- Independent manifest SHA-256: 044e512385a9d6f51e6811afc9b291e8639cd691976274a4f1529b0967b5f7ac
- Primary summary SHA-256: 33aa876fec7eccdc48f2db4efb80d2c7f5123b890b0b10a18eef95e000edc9cc
- Independent summary SHA-256: 5be04bd28255753f382ca2883ded2ae4d8543aa9c17f3da5edd5511700ec86fc

This is a separately authored same-family exact geometry reproduction. It verifies the finite inventory and conservative bounding-box selection. No spectral or numeric vertex evaluations, physical measurements, GPU, external run or uniform correlation conclusion. The 1391 directed vertex keys still need certified true singular-value upper bounds before the pruned-cover criterion can be applied.
