# D0a independent Cartesian exact result

## Result

All 288 registered cap-one empty, one-rim and shared-edge two-rim raw moments agree exactly between the independently implemented Cartesian quaternion and primary symmetric-power spin-tensor readers. Both frozen implementations ran under their CPU and memory limits. All mandatory analytic controls and both deletion-of-J=2 and separate-output-rotation mutation checks pass. The first independent command exited 1 after all 288 raw values and mandatory controls had been computed because an extra mutation assertion incorrectly predicted zero relative contrast. Both its outputs and the failure are retained. A preregistered correction exclusively to this extra assertion passed; the rerun produced an identical raw CSV.

## Labels and evidence

Reproduced finite exact algebra by independently written readers of the same Codex family. This is a regulator fixture result, with neither a physical isotropic coefficient calculation nor a uniform three- or six-face row enclosure.

- Independent source freeze `556b32336ea65e9694e1c9e21805420e51d46c77`, source SHA256 `9051a10e864d3bf54a5995b2e8cf3dab93829c561beabfbace92fd12242bdc07`. First command exit 1, elapsed 1.83 s, maximum resident 26656 KiB; all 288 rows preserved before the failed additional assertion.
- Correction-only source freeze `0f77aecd7fe6e1053168cefddd326145f0eb3813`, SHA256 `37dea0831af20f28a0b3e9fa80bfb94dfa3e6d0143325005e34c94dcc8f6176f`. Corrected command exit 0, elapsed 1.67 s, maximum resident 14884 KiB. All registered and amended analytic controls pass. The independent CSVs compare byte-for-byte using `cmp`.
- The sealed primary CSV `D0a-primary.csv` was opened only after both runs and compared byte-for-byte using `cmp` on the full `git show` output. The primary and both independent CSVs have SHA256 `76eb5b39c811e3bb48e03cca63386a1ad22d6c79184cc0bb5cc4dc373e23c2d2` and 289 lines including the header, containing the same 288 unique keys and exact numerator/denominator pairs. The PI reported 111 primary checks passed. The tracker records the separate primary freeze and archive pins.
- Both independent CPU claims were released in the machine coordination log. The two commands used `timeout 180s nice -n 15 python3 -B d0_cartesian_cap1.py OUTPUT` within `ulimit -v 524288`, plus `/usr/bin/time -v`. Run logs, original failure and both CSVs are retained in the PI's local archive.

## Separate-output-rotation control

The corrected mutation yields exactly `alpha_1^12 (1-alpha_2)^2` for the U0 collinear-minus-crossed contrast. The registered shared-rotation contrast is `alpha_1^12 (4+4 alpha_2^2/3)`. Independent output rotations retain some scalar covariance through the actual common temporal frame, so the difference remains nonzero but fails the quantitative theta control. The derivation and correction provenance are in `d0-cartesian-cap1-mutation-clarification.md`.

## Scope

The cap-one full three-rim contraction, cap two, physical coefficient specialization, cross-family verification and uniform row sign have not been established in this receipt. Continue with a separately frozen cap-one full-three-rim reader and fixture table. No GPU or hosted call was used.
