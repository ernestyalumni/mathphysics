# F9 reconstruction from the combined residue inventory

**Status.** Prospective source freeze. No residue, private payload, sample value, or physical Fourier coefficient was inspected during development. Neither the decoder nor its synthetic controls have been executed. This decoder uses modular mapping before Fourier CRT. Compare outputs only after independent seals. It computes exact coefficients of the specified rational cap-two surrogate. Physical signs, tail estimates and continuum claims are separate.

## Inputs and order

Use the production layout at `ca6219386`, including its checked first-prime pilot from `4db4b43cd`. The decoder accepts a completed producer tree directly. Bind the exact SHA-256 of inventory.json and the SHA-256 of the concatenated original bytes of the fourteen batch JSON files in order 000000 through 000013. The latter is `cat batches/??????.json | sha256sum` in the sealed production root with just those 14 files and C locale. Supply these hashes independently of the decoder. Each batch authenticates its per-prime manifests, each of which authenticates residues.bin. Require all 54 indices and the full final two-prime batch. The pilot binary must match index zero. The decoder verifies the input chain again after writing the CSVs and before sealing its receipt.

The pinned primary F7c budget (result `8c119f39e`), complete canonical F7b map (`3207df94e`), and independent exact mean and 155-pair sample files (`37ac45217`) have the four fixed digests in the source. The independent CPU decoder and its physical outputs are excluded as inputs. The only input paths are CLI arguments. All 96,068 ordered pairs follow the F4r order, with 99 means first and five consecutive moment blocks Z, U, V, U0, V0. Each binary slot is an unscaled real/imaginary pair of little-endian uint32 words. Recompute all 35 transpose tests per prime, zero imaginary parts, canonical ranges and all 344 exact sample slots including reversals.

## Reconstruction

For each prime, collect the F7b rational weights once per distinct fraction in the field. Target-grouped NumPy integer sums use each ordered pair as stored. The map already contains the total-color dimension. Products of two canonical residues are below 2⁶². Reduce each product before summing by target, so even the entire 678,690-entry support contributes less than 2⁵¹ in one signed int64 accumulator. The 99 identity images supply M at the corresponding six-label keys and zero elsewhere. Preserve all 1,359 × 6 residues per prime. No floating arithmetic or interpolation enters.

For each component independently multiply by the corresponding F7c common clearing during CRT (D_red for reduced, D_F for Fourier). Use 54 direct CRT idempotents, center the integer lift and require the registered signed bound and product margin. Divide exactly by its clearing. For each reduced component also check its own denominator and unscaled bound, plus equality at every sampled rational slot. Reduced input stripes are at most 1,024 slots × 54 files, never a complete multiprime reduced table. Equal modular transposes yield equal canonical rational lifts. The second reconstruction uses the modular images directly, independently of the reduced output CSVs.

## CLI and decisions

The amended decoder targets Python 3.10.12 with NumPy 2.2.6. First dispatch the controls separately. They cover mixed denominators and signs against a direct exact Fourier oracle, an empty target, exact cancellation, a near-2³¹ prime group-sum overflow mutation, insufficient or repeated primes, noninvertible clearing, out-of-range signed lift, a missing residue, binary symmetry, wrong sample, imaginary component, field range, and a truncated block.

    python3 -B reconstruct_modular_fourier.py controls
    python3 -B reconstruct_modular_fourier.py decode --index ROOT/inventory.json --index-sha256 INVENTORY_SHA --batches-sha256 BATCHES_SHA --budget F7C_JSON --map PAIR_TO_FOURIER_CSV --samples EXACT_SAMPLE_DIR --output NEW_DIR

Proposed one CPU, one thread, 1,800 seconds and 1 GiB RSS, at least 1 GiB free output space. Set BLAS, OpenMP and NumExpr threads to one before launch. Source-only assignment ends at freeze. The local execution coordinator runs the controls, takes a fresh monitor sample and records the machine claim for a dispatched decode. Preserve partial output on any failure. A new empty output directory and a prospective decision are required for a retry.

The two F4r-format CSVs reduced-mean.csv and reduced-pairs.csv contain all 99 means and all 480,340 quadratic rows. Fourier output fourier.csv is F11's full F1b-keyed schema (`c6ac2d92c`), header j1,j2,j3,R1,R2,R3,moment,re_num,re_den,im_num,im_den. It contains 8,154 ordered rows with rational zeros and positive reduced denominators, including zero imaginary components. Files use UTF-8-compatible ASCII fields and LF endings. Only receipt.json marks successful completion. Freeze all file hashes before comparison. Require full logical equality with the separately produced reduced-then-map reconstruction. Agreement with the 344 sampled slots alone does not certify all coefficients.

## Prospective Python 3.10 compatibility amendment

Base source `964ee1173`. Replace the Python 3.11 file-digest convenience call in `digest(path)` with a SHA-256 object updated from successive 1 MiB binary reads through EOF. Return its lowercase hexadecimal digest, including the SHA-256 of the empty byte string for an empty file. Before dispatch, compile the source with Python 3.10 without importing the module and compare the syntax tree outside this helper to the base source. The coordinator runs the registered synthetic controls after the amended source freezes.
