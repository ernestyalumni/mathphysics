# Held-out GLUE6r raw snapshot — independent integrity receipt

The unchanged reference source frozen at `c84654642` (SHA256
`0e1a9360dc64e56b156c1fe54a4ba15ff31cee863e44ba8f8fad6692a6242a88`)
validated the single sealed snapshot registered at `998220fe3`.
Producer receipt `05ae5a91e`, separate feasible-gauge read-out
`08c8f72c7`. Geometry prerequisite had passed separately.

- Raw manifest SHA256
  `bcb18961c017dca279a81a0243c866248f6389c7604adb87610029c08cdc32d8`.
  Both payloads matched its exact digests before opening.
- Snapshot SHA256
  `271749442664d9b0a2f203c47030ae8368aa7c431efe1a9ee5f69ee73baf4126`.
- Start SHA256
  `ae4e7a6ffef0c965c16acaf8a8231f63ff1d5581ba7d068e2670bf6ef1637a5f`.
- Exact registered parameters: trial 0, T1, seed 7326060600,
  mixture coupling, Haar base, beta=2.3898, root ID 34289.
- All 7,159 rows matched ordered collar orientation and vertex IDs.
  All paired quaternion values finite with squared norms within 1e-12.
  Initial values exactly antipodal under numeric equality of
  serialized doubles, recomputed chord exactly 2.
- Every link outside structural terminal F agreed exactly.
  Hamming count 227 on both the full collar and F, exactly matching
  producer count. Recomputed Euclidean chord sum 233.85079037916861,
  as independently reported by the other reader, agreeing with the
  producer 233.85079037916856 to rounding. Raw ratio 116.92539518958431.
- Repeated exact geometry and 16 quaternion basis identities passed.

The frozen reader returned exit0 in 1.89 s, peak RSS 48,308 KiB.
Fresh desktop ym-mon and one CPU claim/release recorded. No GPU,
new snapshot or change to primary artifacts. This validates the raw
field and its integrity checks, not the feasibility or optimality
of a fitted gauge. The single sample gives no uniform contraction
or continuum result.
