# YM-N30A — Signed sparse open-cube rotor and complete first-band magnetic Gram

## Result

The registered signed spin-network prototype reproduced the exact Hermitian magnetic multiplication matrix and the complete second-order first-band controls on the one- and two-open-cube SU(2) rotor graphs. The rectangular twice-spin-one physical ranks were 32 and 868, respectively, and the signed sparse magnetic matrices had 192 and 9992 resolved entries. The images of the vacuum and complete first band reached 40 and 111 physical basis states, with 18 and 39 states outside the rectangular cutoff at energies 13 and 16.

All registered per-channel Gram matrix entries, including the off-diagonal signs, agreed with the YM-N30 analytic predictions to below $6\cdot10^{-16}$. The full first-band gap coefficient changed from positive $3/280$ on one open cube to approximately $-0.0078756287239145$ on the two-cube graph, whereas the rectangular-only coefficient remained bounded below by $1/12$. This is a finite-dimensional arithmetic control of the exact intermediate channels for the *full* second-order rotor expansion. It supplies a signed sparse prototype, with no finite-coupling spectral or physical continuum estimate.

## Labels

- **reproduced**: the ranks, exact predicted first-band Gram and gap matrices, vacuum normalization, and local phase and Hermiticity controls, with the evidence below.
- **conjectured**: the associated natural-language all-spin spectral result in YM-N30 until its separate proof review.
- A different-model-family review and independent reconstruction of the signed evidence remain pending.

## Evidence

Registration `ledger/evidence/YM-N30A/registration.md` at a89b8308c preceded the implementation `ledger/evidence/YM-N30A/signed_rotor.py` at ee938c525. The N29r normalized CG and invariant basis oracle is used unchanged. The separate analytic predictions are the YM-N30 note at its reviewed input pin.

Reproduce the exact run from this worktree with the repository-relative command below, choosing the output directory under the registered data area for the machine:

```sh
PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  timeout 600 nice -n 19 python3 \
  docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N30A/signed_rotor.py \
  --output-dir OUTPUT_DIRECTORY > OUTPUT_DIRECTORY/summary.json
```

The actual registered run used one niced desktop CPU, with a 500000 KiB virtual-memory cap, fresh hardware sample and a recorded claim/release. It exited zero in 1.25 seconds wall time with maximum resident memory 51508 KiB, no swaps, and no GPU use. The compact full reduced summary is in `ledger/evidence/YM-N30A/summary.json`. The two raw graph artifacts are retained in the run data with their hashes below; the code reproduces the complete signed sparse entries and all vacuum/first-band image vectors.

| Control | One cube | Two cubes |
|---|---:|---:|
| Vertices, edges, faces | 8, 12, 6 | 12, 20, 11 |
| Even supports | 32 | 512 |
| J1 physical dimension | 32 | 868 |
| Resolved signed entries | 192 | 9992 |
| Vacuum magnetic norm squared | 1.5 | 2.7500000000000004 |
| Full reachable basis states | 40 | 111 |
| Reachable outside J1 | 18 | 39 |
| Max Hermiticity residual | $4.45\cdot10^{-16}$ | $3.34\cdot10^{-16}$ |
| Max full-channel Gram error | $5.56\cdot10^{-16}$ | $4.45\cdot10^{-16}$ |
| Max full gap-matrix error | $5.56\cdot10^{-17}$ | $1.53\cdot10^{-16}$ |
| Max J1 gap-matrix error | $8.33\cdot10^{-17}$ | $8.33\cdot10^{-17}$ |

All elementary first-band basis phases relative to the positive character convention were predicted to be minus one from the local singlets and observed accordingly in the vacuum magnetic columns. The full first-band block $PMP$ was identically zero in the implementation. Full-to-rectangular image restriction reproduced the separately generated rectangular magnetic columns exactly in the stored arithmetic. The participating CG duality identities had zero residual, and all 192 checked local output images had invariant projection norm error at most $8.89\cdot10^{-16}$. Reversing every face traversal changed any tested full or rectangular matrix entry by at most $1.67\cdot10^{-16}$.

The computed first-band Gram blocks give the full gap matrix $7I/120-(D+A)/168$, and the rectangular matrix $I/12+(D+A)/48$. The two-cube signless-Laplacian floating Collatz ratios were $[11.12310562561759,11.12310562561769]$, within the registered analytic interval. The resulting numerical full gap coefficient was $-0.0078756287239145$. These ratios are floating arithmetic controls, not directed eigenvalue enclosures.

SHA-256 receipts:

- `graph1.json`: `8a6ead2817f3c6b440d06fbc76a0c8cc9a3f09f879359f1a3d97dc18a882e960`.
- `graph2.json`: `12250299fbd3e5269052c6d00d9b3f8b7cd54160cc2a61f4d94cb4305ed8e43e`.
- `summary.json`: `33ab5a10e0f02aa6ac260b4eac69c550a62d356557f9435ad36244d22a04530b`.
- `run.log`: `2424018c7c38453a3e6bac2768fbad54d46f08b39146bf770f2cd778f2ef5cda`.

## Not done / not checked

- No independent model-family reconstruction or signed-data review yet. The underlying local oracle and this implementation are in the same model family, so the recorded pass is a reproduction and not the program's cross-family verification.
- No J2 rectangular or energy-cutoff full matrix has been built. The outside-J1 vectors here are only those reachable by a single magnetic insertion from the unperturbed vacuum and first-band states.
- No finite-$u$ residual, spectral enclosure, tensor compression or continuum statement was tested.
