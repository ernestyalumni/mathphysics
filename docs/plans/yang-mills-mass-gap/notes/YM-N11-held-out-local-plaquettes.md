# YM-N11. Held-out local four-time test in two Wilson ensembles

## Result

On a periodic 24³×16 SU(2) Wilson lattice the registered, trained four-plaquette test at one time step and q=1/2 gives positive held-out means at both β=2.47 and 2.52 when computed on the printed records. Three independent held-out streams per coupling also give positive lower endpoints for the descriptive two-coupling Student intervals. The record precision matters more than either lower endpoint. Allowing half a unit in the final printed decimal of every bin sum makes both primary signs inconclusive. For the registered secondary q=3/4 the sample means stay positive under this same serialization allowance. In all four statements the test vector is frozen from separate streams. These are finite periodic results for two bare couplings.

## Labels

- **reproduced** for the serialized calculations, **inconclusive** for the primary signs. Twelve archived streams, 1,941 complete bins of 100 measurements, equal weight to each stream within a split. The two primary comparisons are inconclusive for the unrounded sample under the deterministic error bound below.
- **conjectured** for the stated error control, with the elementary argument and an independent decimal recomputation below. For a fixed vector learned from printed training records, the sum of the four absolute stencil weights times the entrywise printing radii bounds the rounding error of its held-out signed contrast. This deterministic bound concerns the recorded means.
- **inconclusive**. The uniform inequality in the actual continuum chamber.

## Evidence

The earlier commit containing the registered analysis is the parent of this submission. See `ledger/evidence/YM-N11/design.md`. The raw format and symmetrization are in `Rust/lattice-gauge/examples/dispersion_scan.rs`, lines 14–23, 122–158 and the bin-end writes in `main`. Its writer uses `.10e` for the **sums** before division by 100. The twice-differenced correlation removes a common vacuum offset. It also subtracts quantities many orders of magnitude larger than the contrast.

For the printed data write D(s)=C(s)−2C(s+1)+C(s+2). On three odd-numbered training seeds for each coupling we maximize the regularized quotient of D(2) to D(1) as registered. On the other three seeds the statistic is vᵀ[qD(1)−D(2)]v. Directions and all seed-by-seed and half-chain contrasts are in `holdout.txt` in the evidence folder. At β=2.47 two streams have opposite first- and second-half signs. At β=2.52 all six half-chain primary contrasts are positive. Equal weighting refers to streams, whose individual means use all their complete bins.

| β | q | Printed held-out mean | Between-stream SE | Serialization-only enclosure of sample mean |
|---:|---:|---:|---:|---:|
| 2.47 | 1/2 | 4.2150 × 10⁻¹¹ | 3.0002 × 10⁻¹² | [−1.159, 9.589] × 10⁻¹¹ |
| 2.52 | 1/2 | 2.39995 × 10⁻¹¹ | 3.6754 × 10⁻¹² | [−4.250, 9.050] × 10⁻¹¹ |
| 2.47 | 3/4 | 2.32104 × 10⁻¹⁰ | 3.0595 × 10⁻¹² | [1.6940, 2.9480] × 10⁻¹⁰ |
| 2.52 | 3/4 | 9.45475 × 10⁻¹¹ | 4.5276 × 10⁻¹² | [1.6974, 17.213] × 10⁻¹¹ |

The primary Bonferroni Student intervals on printed stream means are [2.3533,6.0768]×10⁻¹¹ and [0.1192,4.6807]×10⁻¹¹. They describe sampling variability under independent approximately Gaussian stream means with common variance. Unequal chain lengths and only two degrees of freedom make that assumption material. They omit the printing uncertainty. The fixed 16-step operator at s=2 changes the picture at β=2.52, with a printed q=1/2 estimate of −4.20×10⁻¹³ and SE 7.83×10⁻¹².

For a printed upper-triangle entry with radius e(i,j,t) after normalization, use the same radius at the transposed entry. Let a=(q,−2q−1,q+2,−1). For each held-out bin sum |vᵢvⱼ aₖ| e(i,j,s+k) over i,j,k, including both off-diagonal entries, and average with the weights of the estimator. This follows by the triangle inequality conditional on the learned, now fixed v. Independent exact decimal parsing of the serialized bin sums reproduces all the extracted D entries within 4.6×10⁻¹⁶. The extra 10⁻¹⁵ allowance in the numerical envelope exceeds the displayed arithmetic discrepancy. This is a worst-case calculation. It does not generate alternative underlying field configurations attaining its endpoints. The precision diagnostic was added after the registered comparison.

To reproduce from the evidence directory, set INPUTS to the array of twelve historical YM-N07b *-disp.tsv streams named and hashed in the evidence, and OUT to a scratch directory.

~~~bash
rustc -O extract.rs -o "$OUT/extract"
"$OUT/extract" "$OUT/bins.tsv" "${INPUTS[@]}"
OPENBLAS_NUM_THREADS=1 python3 holdout.py "$OUT/bins.tsv"
OPENBLAS_NUM_THREADS=1 python3 decimal_check.py "$OUT/bins.tsv" "${INPUTS[@]}"
python3 offset_check.py
~~~

The extractor independently validates all momentum rows and completion footers. The decimal implementation reopens each original stream, hashes it, and rebuilds the zero-momentum matrices directly from its printed tokens. The second parser shares the frozen training rule. The SHA-256 values reported by the decimal pass identify the exact source streams used. Outputs are `extract.txt`, `holdout.txt`, `decimal.txt`, and `offset.txt`.

## Not done / not checked

Both temporal wraparound and finite operator span survive this test. There is no physical calibration of the trial numbers 1/2 and 3/4. Positivity for a finite collection of sample means gives neither a uniform estimate for the population nor spectral exclusion for the tuned infinite theory. The original unrounded bin sums are unavailable in these text streams. Design-level independence of random streams is assumed from distinct recorded seeds. The deterministic radius covers printing, with no bound on floating accumulation during the original simulation.
