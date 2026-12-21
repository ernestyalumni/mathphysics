# D0d exact rank selection receipt

## Result

The deterministic first-prime selection reaches rank 99 at zero-based grid index 7002. The 99 rational input triples are valid unit quaternions, their unscaled invariant matrix has rational rank 99, and the exact integer row-cleared determinant is nonzero. The independently frozen reader sealed exactly the same 99 selected grid indices before reading our result, with identical row-cleared determinant residue 635366 modulo 1000003. The independently reviewed paper design was accepted. This is an interpolation-uniqueness preflight only, with no physical moment or signed cover acquisition.

## Evidence

- Selector freeze `11592b8dce0649bf4a8b03a94ccac8696bca1b8c`, source SHA256 `c078d6833b088354cce59ced50a58f25028945c73fd7e9abe6bd5cb5c4b80df5`. Independent reader and chart review are separately recorded in the tracker.
- Registered command exit 0, wall 2.43 seconds, RSS 15360 KiB. First prime 1000003, rank 99, last grid index 7002. Every exact rational row equals the modular result, every quaternion has norm one. Exact row-cleared determinant is nonzero; independent modular determinant gives residue 635366. The three integer-vector exact reconstructions, all residuals and held-out check passed. CPU released.
- All 99 selected grid indices were compared exactly against the independently sealed rank output and agree. The chart paper review independently verifies basis count, uniqueness, rational coverage, directed test signs and perturbation bookkeeping. Direct table-field comparison is a separate independent-reader step.

Sealed input CSVs (99 rows each plus header), retained in the local PI archive:

- `basis.csv` SHA256 `3e42e553b514b01f7d8e82f5cb8f11c10f9f681afed75f872e31bef43a115c3c`.
- `points.csv` SHA256 `21df3f3090b429c8ad83efe59d043f1bdcd02734b3397be9ff1184d22484e96c`.
- `matrix.csv` SHA256 `f0870cc52b099f33dd0ed9c3da0be692969c5fd1eba1d9374bb8e8387abb2a70`.

The exact full determinant and resource/exit receipts are retained alongside the CSVs. The frozen physical moment evaluation code checks all three hashes. Independent model implementations here are of the Codex family. No new physical coefficient evaluation, domain sign test, full-spin result, GPU use or external integration occurs in the rank stage.
