# D0d Cartesian physical cap-one invariant coefficient extraction freeze

This stage follows the paper `f0c113d6d1f6df4a03be64a2e78228ae15c2c0ea`, rank-selector freeze `11592b8dce0649bf4a8b03a94ccac8696bca1b8c`, and sealed 99-row rank preflight. It is an independent Cartesian reader of the selected physical coefficient moments; the primary spin-tensor engine is separate. No primary extraction code or data was opened. No moment evaluation may start until the rank comparison and both source freezes have been confirmed by the PI. The signed uniform range cover is a subsequent independent registration.

## Immutable inputs and hashes

- `points.csv` SHA256 `21df3f3090b429c8ad83efe59d043f1bdcd02734b3397be9ff1184d22484e96c`: 99 exact rational selected chart rows, zero-based row IDs and grid indices, increasing selection order.
- `basis.csv` SHA256 `3e42e553b514b01f7d8e82f5cb8f11c10f9f681afed75f872e31bef43a115c3c`: 99 lexicographic canonical invariant exponents.
- `matrix.csv` SHA256 `f0870cc52b099f33dd0ed9c3da0be692969c5fd1eba1d9374bb8e8387abb2a70`: rank-99 exact rational invariant matrix in selected-row order. The primary rank stage verified exact integer determinant, three known-vector reconstructions and chart controls, and the independent rank stage must agree before evaluations.
- D0c physical cap-one coefficient table SHA256 `004bf076ca7a9ee851ae30eae41a0337df189a04eaf5626270df25c9e987220a`: use its exact rounded c0..8 fields as an immutable law tuple. D0c signed density perturbation epsilon still applies to every raw polynomial after extraction. The prior full-rim D0c sealed raw SHA256 `4fb87f758c7643d817e7524409d33a5882e9d3e1913bed38870df4e6270dddc7` serves only as a held-out algebraic check.

The reader rechecks the above hashes, grid indices, exact quaternion identities, unit norms, basis order, and exact matrix entries. Its row contraction is the same frozen independently written Cartesian D0b/c reader, imported from `d0_cartesian_full_cap1.py` and `d0_cartesian_cap1.py`. It uses the actual same/shared-frame distinction and retains a single common Haar rotation through all three replica-output integrations. No new coefficient approximation or physical tail is introduced.

## Bounded stages and outputs

Three fixed row batches `[0,33)`, `[33,66)`, `[66,99)` each evaluate the six raw moment names in order M,Z,U,V,U0,V0, all at K=1 physical rounded coefficients. Each produces CSV header `row_id,moment,numerator,denominator` and exactly 198 rows ordered by row ID then moment. Batches use independent processes and write/flush each completed row, so timeout preserves partial raw values. All 594 distinct raw keys must agree exactly with the other independently frozen contraction reader before using the extracted coefficients.

From the sealed rank matrix and the three batches, separately solve six right-hand sides. Row-clear denominators to form the integer 99-by-99 matrix. Multiply each augmented RHS column by its exact LCM denominator after row clearing. Use the rank selector's checked fraction-free Bareiss routine and rational back substitution, then divide the solution coefficients by their RHS scales. Verify every one of the 594 matrix residuals exactly. Output CSV header `column,a1,a2,a3,p,q,r,omega,moment,numerator,denominator` with 594 fields ordered by column then moment; require full agreement between primary and independent exact invariant polynomials. No coefficient rounding of the interpolation result is used.

Mandatory extraction controls: all 84 forbidden degree-above-one coefficients of M vanish exactly; all 42 full-three-rim sealed D0c raw fixtures match the extracted polynomials; three rational chart held-outs match six directly contracted values each (t=(1/3,-1/3,1/5,2/5,-1/7,1/4) and its h-negation, plus original t with sigma=(-,+,+)). Store held-out CSV `fixture,moment,numerator,denominator` with 18 fields in the above order. Independently verify oriented M(i,j,k)-M(i,j,-k)=2*(4 c1²)^3*c1³*eta²*(1+2 c2)>0, eta=(1-c2)/4. This last test detects omission of the signed volume sector.

Each batch and the solve are separate one-niced-CPU commands, with fresh `ym-mon -1` sample and coordination claim/release, 300s wall cap, 512MiB address space, on an agreed machine. Do not run concurrently on the same claimed CPU. For example:

    (ulimit -v 524288; timeout 300s nice -n 15 python3 -B d0d_cartesian_extract.py evaluate --points POINTS --coefficients COEFF --first 0 --last 33 --output RAW0)

Use analogous calls with 33/66 and 66/99. Only after the three raw files are sealed:

    (ulimit -v 524288; timeout 300s nice -n 15 python3 -B d0d_cartesian_extract.py solve --points POINTS --basis BASIS --matrix MATRIX --coefficients COEFF --raw-batches RAW0 RAW1 RAW2 --d0c-raw D0CRAW --held-out HOLDOUT --output POLYNOMIALS)

Preserve every original CSV, stdout/stderr, exit status and SHA256 on the mounted Expansion drive. An incomplete batch or failed exact assertion leaves the extraction unresolved and preserves the partial/failing receipts. Any retry requires separate cap/technical registration as applicable. No signed uniform domain evaluation is permitted by this stage, and no full-spin or actual double-corner sign is inferred.
