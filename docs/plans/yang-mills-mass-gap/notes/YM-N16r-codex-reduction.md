# YM-N16r — Independent reduction of the one-layer SU(2) measurement

**Verdict — PASS (reproduced).** The blind Binder crossings are $0.87390 \pm 0.00421$ for $(8,12)$ and $0.86600 \pm 0.01067$ for $(12,16)$. Both lie in the registered window $[0.70588,1.01092]$. All three sanity checks pass. Every number printed by the PI agrees at the reported precision. The principal limitation is slow mixing of the signed Polyakov loop near the susceptibility peak. It affects the interpretation of error bars. The registered decision uses the central values. [YM-N16 design](../ledger/evidence/YM-N16/design.md) · [Blind numerical record](../ledger/evidence/YM-N16r/registered.txt)

## Validation

All 75 expected regular files passed, with 25 couplings from 0.600 to 1.200 in steps of 0.025 at each of $L=8,12,16$. Each contained exactly 20,000 rows of three finite measurements, followed by one acceptance fraction in $[0,1]$. Across 1,500,000 rows the observed ranges were $[-0.68976,0.71101]$ for $M$, $[0.09742,0.33126]$ for the spatial plaquette and $[0.09849,0.59094]$ for the temporal plaquette (bounds rounded outward).

The headers matched the file's volume and coupling, three hits, 2,000 thermalization sweeps and 20,000 measurement sweeps. All 75 seeds matched the generator's formula with a zero-based coupling index. Every proposal width was positive and at most $\pi$ within header rounding. The hot start and the thermalization trajectory cannot be reconstructed from the three measured columns. [Generator at the registered revision, lines 159–196](../../../../Rust/lattice-gauge/examples/one_layer.rs#L159-L196) · [Input fingerprint and reproduction commands](../ledger/evidence/YM-N16r/README.md)

## Blind reduction

The Rust reducer used the full-sample moments for $\langle |M|\rangle$, $U_4=1-\langle M^4\rangle /(3\langle M^2\rangle^2)$, $\chi=L^3(\langle M^2\rangle -\langle |M|\rangle^2)$, and both mean plaquettes. Each replicate omitted one contiguous block of 1,000 sweeps per chain. For a crossing, the same block index was omitted across the grid and the entire selection was repeated. The standard error was $[\tfrac{19}{20}\sum_j(\theta_j-\bar \theta)^2]^{1/2}$. All 375 observable estimates, their 375 errors, and the 40 selected deletion roots were committed at `d3d6ad01` before the PI receipt was opened. [Registered estimates](../ledger/evidence/YM-N16r/registered.txt)

| Size pair | All rising zeros of $U_4(L_2)-U_4(L_1)$ | Selected crossing | Larger-volume $\chi$ maximum |
|---|---|---:|---:|
| 8, 12 | 0.603431, 0.691426, 0.873902 | 0.873902 ± 0.004211 | 11.6077 ± 0.6245 at 0.875 |
| 12, 16 | 0.618725, 0.660437, 0.865998 | 0.865998 ± 0.010675 | 20.5722 ± 1.7986 at 0.875 |

The root closest to the larger-volume susceptibility maximum fell between 0.850 and 0.875 in each full sample. For $(8,12)$, two of the 20 deletions moved the crossing to the next interval above 0.875. At $L=8$, the susceptibility also peaked at 0.875, with $\chi=5.1654 \pm 0.1280$.

**S1.** Summing the positive power series for the modified Bessel functions gives $I_2(0.6)/I_1(0.6)=0.147799438908034$. The largest absolute difference from the reference is 0.004378, for the temporal plaquette at $L=16$. The registered tolerance is 0.01. The comparison is to the leading strong-coupling value.

| $L$ | Spatial plaquette at 0.600 | Temporal plaquette at 0.600 |
|---:|---:|---:|
| 8 | 0.1481051 ± 0.0001221 | 0.1520500 ± 0.0001169 |
| 12 | 0.1479498 ± 0.0000566 | 0.1521245 ± 0.0000998 |
| 16 | 0.1480206 ± 0.0000367 | 0.1521776 ± 0.0000363 |

**S2 and S3.** At $L=16$, $U_4(0.600)=-0.009780 \pm 0.011920$, below 0.2, and $U_4(1.200)=0.6665204 \pm 0.0000029$, above 0.6.

## Comparison with the PI

All 75 size–coupling keys and all 675 corresponding printed fields agree within half a unit of the last decimal place. Those fields comprise acceptance, the three magnetic observables and their errors, and both plaquette means. The six candidate roots, both selected roots and errors, all susceptibility peak locations and heights, the S1–S3 summaries, and the final decision also agree. The PI receipt omits the 150 plaquette errors. A separate calculation from the sample variance of the 20 block means reproduces all 150 blind errors to their 12 decimal places. [Comparison by field](../ledger/evidence/YM-N16r/comparison.txt) · [Exploratory output](../ledger/evidence/YM-N16r/exploratory.txt)

There is a procedural difference. The PI selects each deletion root by proximity to the full-sample root. The blind reducer selects by proximity to that deletion's susceptibility peak. Replaying both rules gave the same choices in all 40 deletions. [PI selection, lines 360–368](../../../../Rust/lattice-gauge/examples/one_layer.rs#L360-L368)

## Exploratory checks

**Mixing and block length.** For $L=16$ the table gives integrated times in sweeps, with the convention $\tau_{\rm int}=1/2+\sum_{k\ge1}\rho(k)$. We centered each series on its sample mean and summed consecutive autocovariance pairs starting with lags $(0,1)$, stopping before the first nonpositive pair. The Binder column uses the first-order fluctuation of $U_4$, proportional up to a constant shift to $2\langle M^4\rangle M^2/\langle M^2\rangle -M^4$.

| $\beta$ | $\tau(M)$ | $\tau(\lvert M\rvert)$ | $\tau$(Binder fluctuation) | Fraction $M>0$ | Sign changes |
|---:|---:|---:|---:|---:|---:|
| 0.825 | 27.8 | 13.0 | 6.0 | 0.532 | 1,501 |
| 0.850 | 80.2 | 36.0 | 19.3 | 0.473 | 875 |
| 0.875 | 741.4 | 160.2 | 144.0 | 0.382 | 140 |
| 0.900 | 21.4 | 21.4 | 13.6 | 0.000 | 0 |

At 0.875, one block spans only $1.35\tau(M)$, and the longest same-sign stretch lasts 3,176 sweeps. The 1,000-sweep blocks are too short to treat signed block means as independent there. The center-even observables decorrelate faster. One block spans about six times the estimated $\tau(|M|)$ and seven times the Binder fluctuation time. At 0.900 the chain stayed in the negative sector for all 20,000 sweeps, so its signed time estimate describes fluctuations within that sector. The registered observables are invariant under a global center flip.

| Sweeps per block | Blocks | Crossing error, $(8,12)$ | Crossing error, $(12,16)$ |
|---:|---:|---:|---:|
| 500 | 40 | 0.00404 | 0.01530 |
| 1,000 | 20 | 0.00421 | 0.01067 |
| 2,000 | 10 | 0.00544 | 0.01140 |
| 4,000 | 5 | 0.00856 | 0.01752 |

Reblocking leaves the central roots unchanged. The longer-block errors allow appreciable uncertainty in the registered standard errors. Only five blocks remain at width 4,000, so these data do not establish a plateau.

**Fitted crossings.** An unweighted straight-line fit to the Binder difference at $\beta=0.850,0.875,0.900$ gives roots $0.88116 \pm 0.00282$ and $0.87361 \pm 0.01691$ in size-pair order. Adding 0.825 gives $0.87976 \pm 0.00449$ and $0.87196 \pm 0.01631$. Each error repeats the fit on the 20 registered deletions and is conditional on its chosen fit interval. The fits shift the roots upward by about 0.006–0.008 relative to interpolation. All four fitted values lie inside the window.

**Drift and acceptance.** Each chain was split into halves of 10,000 sweeps. The standardized difference uses the second-half estimate minus the first, divided by the quadrature sum of the two ten-block jackknife errors. Across 75 chains per observable, no absolute difference exceeded three such errors for $\langle |M|\rangle$, $U_4$, $\chi$, or the spatial plaquette. The temporal plaquette crossed that threshold once ($L=16$, $\beta=0.625$, difference $-0.0001831$, $z=-3.13$). Signed $M$ crossed it three times, with the largest excursion at $(12,0.700)$, $z=-4.03$. These are descriptive multiple comparisons. Acceptance ranged from 0.498904 to 0.673670. All 33 chains outside $[0.45,0.55]$ had proposal width rounded to $\pi$, the adaptation cap. [All drift flags and acceptance extrema](../ledger/evidence/YM-N16r/exploratory.txt) · [Width adaptation, lines 170–179](../../../../Rust/lattice-gauge/examples/one_layer.rs#L170-L179)

## Findings by severity

- **Fatal.** None. The registered inputs, arithmetic, and decision were reproduced.
- **Substantive.** Slow signed-sector mixing limits inference near the peak. The crossing error bars depend on block length, and the fitted roots depend on the coupling interval. The size of the effect observed in these checks leaves both selected roots inside the registered window.
- **Minor.** The two deletion-selection rules coincide on these data. The PI omits the plaquette errors. High acceptance at low coupling coincides with the proposal cap. The half-chain screen identifies isolated excursions and does not establish a defect of the Metropolis update.

## Not done

This packet reanalyzed the stored measurements. It did not generate independent trajectories, test convergence from different starting sectors, or establish a thermodynamic-limit critical coupling. It did not audit detailed balance, the shared SU(2) primitives, or the theorem's proof. The measured system is the one-layer Metropolis model. The production heat bath and the four-dimensional continuum mass gap lie outside this test.
