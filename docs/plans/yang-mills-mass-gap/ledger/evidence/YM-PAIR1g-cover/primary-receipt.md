# YM-PAIR1g fixed-cover primary integer geometry receipt

The source and registration were frozen before the single
registered primary geometry execution at
f11791718c6de027aa20b58f866c6a9512784a84, following the
mathematical cover pin f827767cf6a3245db11d0145bb4d2c31edb11921.
Primary generator SHA-256
611e22e433d1d2f6a910d48c8583af0e293e47181971cd78f8576646f1619af1.
The independent enumerator froze at
3145ef3af17809e438303d16759ebfe2e906e4c7 before primary
execution.

The primary geometry program exited zero and matched every
registered count, with wall time 0.19 s and peak RSS
19156 KiB. It used one nice-19 desktop CPU with the
registered 60 s timeout and 256 MiB virtual address limit.
The valid ym-mon sample before the claim showed 4.5 GiB
available, zero memory and I/O stall, and zero swap traffic;
the mounted Expansion drive received the output. CPU claim
and release were recorded. No GPU, spectral calculation,
field-pair matrix or quadrature test was used. The source
was unchanged.

| Primary output | Rows | SHA-256 |
|---|---:|---|
| rect_raw.csv | 1708 | f9f7e3fb61950269dec90c7d27cc547c3045ec99fabc07c9e5a9b3c968443531 |
| rect_nodes.csv | 1551 | 7b2769b3e881e4172daa24fafba5d6fe504f6b36eda65b0ab618f4bf3cac131e |
| pruned_nodes.csv | 1391 | fad650c61a87e7ad7f5020d46ed7ca0826ebbc5958a33736321d0a1098a1b20a |
| raw_vertices.csv | 1952 | fad5d49a3a406d6e7e3f2d4dd8c0c9a8eb5d8deb1dfb682e41b4d5c3617fe717 |
| analytic_keys.csv | 400 | 7ecff70c0ffa52133a35243865fc23c6a236a9e164352dd18e22a6831485713c |
| tetrahedra.csv | 8266 | 853ce02474e66d988524e369ce48b74ec69a8ae2333c0106788bf2a3aa77961c |

The summary SHA-256 is
33aa876fec7eccdc48f2db4efb80d2c7f5123b890b0b10a18eef95e000edc9cc.
The run log SHA-256 is
dadf030e85b0fc83b63621278f212feb1c8244aa9b7e7417f6412fa2783dc799,
and the exit-record SHA-256 is
9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3be3ab86aa.
All nine files were sealed in a local retained manifest and
their hashes reverified. Its SHA-256 is
91b50032cb8e766c26934b963e425c38daaef92b807adc2c8aeb43fdd884c1fb.
No private path or raw data is tracked in this repository.

The rectangle counts were 24 max-screen, 108 both-screen and
1576 directed raw rows, giving 1551 distinct directed keys
(including 110 degenerate pairs). The optional pruned cover
used 734 candidate cubes, 2515 candidate square faces and
10060 candidate tetrahedra, retaining 8266 tetrahedra with
1391 directed and 400 analytic distinct Gram keys. 167 retained
tetrahedra have all four analytic vertices.

## Independent agreement

**PASS.** The separate formula-only enumeration at frozen pin
3145ef3af17809e438303d16759ebfe2e906e4c7 exited zero. Its
sealed manifest SHA-256 is
044e512385a9d6f51e6811afc9b291e8639cd691976274a4f1529b0967b5f7ac.
The independent comparison verified both manifests and all six
canonical CSVs exactly. The PI's separate direct bytewise comparison
also matched all six files. Thus the pruned cover geometry, including
all 8266 raw tetrahedra, 1952 oriented vertices, 1391 directed keys,
400 analytic keys, and lookup representatives, passed the prospective
agreement gate. Both geometry jobs have finished and released their
resource claims.

This closes the geometry-only registration. The uniform strict-half
result still requires rigorous directed bounds for the actual pair
prediction operators at the required vertices. No quadrature or
spectral value was acquired in this packet.
