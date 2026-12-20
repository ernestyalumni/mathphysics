# YM-N30A-CSR — Signed matrix export and stored-image local elimination control

## Result

The existing signed magnetic matrices and all stored vacuum/first-band images were exported without coefficient changes to binary CSR arrays suitable for sparse matrix–vector work. Exact coordinate/value and electric-diagonal round trips passed for both physical J1 ranks 32 and 868 and their reachable-image matrices. The deterministic direct versus CSR magnetic and Hamiltonian products had zero arithmetic discrepancy.

The outside-J1 intermediate vectors independently produced the first-band local spin-elimination correction of YM-N30c:
$$
 -B_{13}/7-B_{16}/10=-I/40-3(D+A)/112.
$$
This agreed both with its exact rational expression and with the difference of the full and J1 gap matrices within $5.56\cdot10^{-17}$ on each graph. The vacuum outside image was zero. This check uses the full reachable intermediate vectors, not an approximation inferred from the J1-only operator.

## Labels

- **reproduced**: lossless export, deterministic SpMV control, and first-band correction comparison to the analytic formula, derived from the recorded N30A inputs.
- **conjectured**: the general operator/locality and spectral statements of YM-N30c remain separate paper-review targets.
- The primary signed calculation and these derived results still need a different-model-family review/reconstruction before reliance.

## Evidence

The conversion and reduction were registered at 4ae139809 and frozen at 5184699c0. They consumed the raw graph files whose hashes were recorded in YM-N30A-signed-rotor-control. The independent binary decoder under the same script reconstructed the signed values, indices and electric diagonals exactly. No entries were dropped or symmetrized. The run used a registered CPU only, exited zero in 0.12 s wall time with maximum RSS 22568 KiB, and used no GPU.

| Control | One cube | Two cubes |
|---|---:|---:|
| J1 matrix shape | $32\times32$ | $868\times868$ |
| Stored magnetic entries | 192 | 9992 |
| Reachable image shape | $40\times7$ | $111\times12$ |
| Outside-J1 rows | 18 | 39 |
| Bitwise CSR and diagonal round trips | pass | pass |
| Direct vs CSR SpMV residual | 0 | 0 |
| Deterministic $Kx-0.1Mx$ residual | 0 | 0 |
| Outside vacuum component | 0 | 0 |
| Correction vs exact residual | $5.56\cdot10^{-17}$ | $5.56\cdot10^{-17}$ |
| Correction vs full-minus-J1 residual | $2.78\cdot10^{-17}$ | $5.56\cdot10^{-17}$ |

For the N30c symmetric second-order elimination formula, both external first-band energies are 6 and the only outside-J1 channels in these vectors are 13 and 16. The N30A measured channel matrices reproduced $B_{13}=3(D+A)/16$ and $B_{16}=I/4$; thus the stored-image correction agrees with the rational identity above. In particular
$$
 [I/12+(D+A)/48]+[-I/40-3(D+A)/112]
     =7I/120-(D+A)/168.
$$
The numerical calculation was carried out by decoding the exported vectors and reducing their signed outside row products, separate from the earlier summary matrix comparison.

Reproduce from the worktree using the registered raw data directory and a chosen output data directory:

```sh
PYTHONDONTWRITEBYTECODE=1 timeout 300 nice -n 19 python3 \
  docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N30A/export_csr.py \
  --input-dir INPUT_DIRECTORY --output-dir OUTPUT_DIRECTORY
```

Each graph output directory has a manifest, basis metadata and two sets of arrays. The primary matrix files use prefix `magnetic`, the rectangular image files `band-images`. Row pointers are little-endian uint64, column indices little-endian uint32, values and electric diagonals little-endian float64. Columns are sorted within each row; all matrix indices are zero-based. The image columns are the vacuum followed by the ordered phase-aligned first band. The image basis metadata labels each row in the full intermediate space. The source matrix basis is preserved in the exported metadata.

The manifests and exact reduced summary are versioned evidence. The generated binary arrays and metadata are kept in the run data and authenticated by the manifest hashes:
- `cube1/manifest.json`: `a1fc1e8bb56fd2268b58d06de55963cb371adb5d110603c627996f2cf7ade8a6`.
- `cube2/manifest.json`: `464ed145f444ff1d4ca079c65f55d78414e3de43777842b0c299fc53f4a2631b`.
- CSR `summary.json`: `e7a9d28c4ae558d7461015fa9dcb35f0299fec1c275b40d66adf68acd6037ec3`.

## Not done / not checked

- This verifies the N30c correction on the first band only. The correction across the entire J1 basis, including negative single-face denominators at higher energies, still needs implementation and independent review.
- No GPU import or Lanczos execution, full J2 energy-cutoff matrix, finite-coupling eigenvalue enclosure, tensor state truncation bound or continuum result was attempted.
