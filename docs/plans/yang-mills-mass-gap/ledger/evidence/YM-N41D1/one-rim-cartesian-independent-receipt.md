# N41 D1 independent one-rim Cartesian receipt

Target primary one-rim character registration 9576499fc. Independent initial freeze 70a015eb9, registered auxiliary unit-sphere correction 917c7216c and corrected source freeze 0a18825c2. The Cartesian source was drafted before reading the primary registration. The schema read subsequently included its formula description, as disclosed at independent freeze. The primary implementation and primary output were not opened before the independent retry was sealed.

## Result

The sealed primary character CSV archived at c47e21bb8 and the independent retry CSV compared byte-identically on all 90 exact fraction rows, confirmed by the PI and independently by streaming the archived CSV into cmp (exit 0). The 54 cap-two rows were obtained using direct Cartesian polynomial contraction. The 36 cap-five rows are the separately registered analytical Haar-magnetic supplemental control, not a direct Cartesian cap-five contraction.

All successful-run scalar controls, direct nonshared-frame H identities on the product of unit spheres, K2 Haar character formula comparisons, and simultaneous conjugation checks passed. The deliberate upper-channel omission changed flat formal-Haar V0 by 1/2657205 at K2 (r=4) and 1/23944605696 at K5 (r=10), exactly the required positive contributions.

## Failure disclosure and correction

The original frozen reader passed all 18 K2 Haar rows and aborted on its first formal-haar fixture because the auxiliary H comparison incorrectly required literal identity of polynomials on unrestricted Cartesian g,Y, although the exact identity holds on their unit spheres. The registered addendum derives the discrepancy using the chi_2 moment and shows how the unit relation removes it.

The source correction implements exact substitution of q0^2=1-q1^2-q2^2-q3^2 for each of g,Y in that auxiliary comparison. The directly integrated H, all moment contractions, controls, coefficients, inputs and output schema remained unchanged. The first failed run and its 18-row partial output are retained separately.

## Sealed receipts

| Artifact | SHA-256 |
|---|---|
| Original partial CSV | 836181f5631191ee772854f292c92f8dfe6b1faa3c0f711f6ed227a9decdca06 |
| Original failed log | 724f888b90671523c2d6a4ea823f27d03dd436faa0de9e15d7f90b1a087f3a25 |
| Independent retry CSV, also matches sealed primary | b7401526d5b45f8ba1d6f83b316dcc78c82acfd359b4b0106dfcaa6a26625a8a |
| Independent retry log | af1abe5a700a30cced763ffa0247a0178b5e06d3c47e080a1d8b4f3eba1d965e |

The successful reader completed in 0.85 seconds, peak RSS 14,444 KiB, exit 0. Maximum original direct K2 polynomial had 929 sparse monomials, and reduced H at most 111 monomials. This is evidence of practical exact Cartesian feasibility for one active rim at cap two, not a workload or memory estimate for the full triangle. The original run exited 1 after 0.19 seconds, peak RSS 26,552 KiB. Both used the registered nice-19 CPU, 300-second/512 MiB bounds, with separately recorded resource claims and release. Raw outputs and hashes remain on the mounted data drive.

## Replay

From the repository root under the registered bounds, with the corrected source:

```sh
E=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N41D1
(ulimit -v 524288; timeout 300s nice -n 19 python3 -B "$E/one-rim-cartesian-independent.py" "$REFERENCE_CSV")
cmp "$REFERENCE_CSV" "$PRIMARY_CSV"
```

## Scope

Same-model-family independent computational check of the one active rim. The higher-cap analytic controls retain the required intermediate channels, and the K2 polynomial controls use direct nonshared-frame integration and angular projection. No full two- or three-rim K2 contraction, cap-five direct Cartesian integration, modular higher-spin physical moment, uniform physical row bound or Wilson comparison is established. No GPU, hosted calls, master edit or push.
