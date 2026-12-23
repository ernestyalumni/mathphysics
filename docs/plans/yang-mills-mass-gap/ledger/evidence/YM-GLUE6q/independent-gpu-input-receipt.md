# GLUE6q independent synthetic GPU input-admission receipt

**PASS, input/oracle only.** Frozen candidate `6e458b274`; published primary CPU input/oracle receipt `bb63f5a2`. Independently derive exact finite binary64 hex/rational and nonnegative rounding-grid checks at `3c4f92734` (before opening producer schema), adapter and registration `46b794683` (before any sealed input/oracle or GPU result). No producer Python module is imported by the independent checker.

A separate deterministic CPU-only rerun of the pinned generator reproduced the published primary seals exactly. The independent reader checked all 17 dataset identities and normalized outward endpoints (including the 513-row strided case), all 198 query identities and exact dyadic intervals/witnesses, rational harmonic lower/upper oracle bounds, required/forbidden flags from independent rounding-grid arithmetic, normal precision limits, positive aggregate lower tests and fail-closed cases. Expected GPU output is 594 unique records at widths 64, 128 and 256.

The amended prospective CUDA source sets NonpositiveLower whenever a downward-rounded per-row term is zero even if the aggregate remains positive, closing the prior minor metadata issue. Under normalized input and directed double operations the mathematical lower/upper formulas are sound. This is neither a compilation nor a GPU arithmetic result. Actual sealed output is still absent; the independent checker is frozen for the later comparison. No Wilson data, physical integral, shell q, net error, or throughput conclusion.

Digests:
- Fixture source: 179861281478522086c0381537cac05a03094b64c5b09bb13d9387fd6df597ae
- Independent exact math: 9cf26fc5b7f029bb7e303fc4eea99ef82a4d2c1389c179493937e08dc4c06025
- Independent reader: 8fc36ba3d8a546dc64c2898cd9ba4b1fcffc99e8f5e9823000d15a6594f5ba5a
- Regenerated input: 268003807e122752b575582f6fc511cd6e8bda24b76be6275fc84274f4abfe7d
- Regenerated oracle: 9fe91936b311d95cbe15dcc96ad0fb7acfa84d53b65b51d8cc1d5f1e1fb60fc9
- Independent input-gate report: 74e4e0fe5f799659c475154f32e54a698711fea809b912465299d65ecd373cb4
- Sealed rerun inventory: e4d2e0c31e94f8a36f0d6542d33280b860748cec30103cbae49bf5e4ca292c4a

One desktop CPU nice19, 60 s / 128 MiB cap; fresh ym-mon claim at 18:37:53 UTC and release at 18:37:57. Elapsed 3.70 s, peak RSS 18692 KiB, exit 0. Outputs retained privately on Expansion. No access to primary protected artifact directory, no external run or device claim.

