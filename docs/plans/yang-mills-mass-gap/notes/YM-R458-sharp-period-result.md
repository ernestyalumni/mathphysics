# YM-R458. Independent exact two-period comparison

The desktop rational-power reader and the independent Opus 5.5
dyadic reader on ARM64 agreed byte for byte on 541 endpoint rows.
Both readers were frozen at `9e2cd81f` before arithmetic. Each
stream has SHA-256
`7ee69ef6cfd6b0e9318ab5110e6ced9c1be019ea6a3ed675fa0c1fdaeafc6339`.
The gate summary has SHA-256
`13ebc185ab109e21ff42cf44885a858aae663038519c50f8de77960676de57e6`.
All lower bounds stayed below the held-out exact purity and met the
registered comparisons with R449 and R454. The exact-data table
contained 26 strict improvements above the prespecified tolerance.

The selected bound for fixture A with 5% independent multiplicative
uncertainty was 0.999801866203 with s=1 and all sectors. The older
R454/R449 combination gave 0.812364916591 with the same uncertainty.
The ordinary scalar bound with s=2 also cleared the threshold at
0.981021916252. The five-percent calculation in C gave a larger
directed lower endpoint for one cut than for all sectors. Refinement
monotonicity in the theorem applies to exact moments. Combining
certificates over groupings remains valid with interval inputs.

On the registered abstract spectrum with two eigenvalues 1 and
8/25, the s=3, t=4 bound was 0.979461462584, which matches the
held-out purity to the registered rounding. The R454 bound using
those same periods was 0.906941972636. The two endpoints lie on
opposite sides of exp(-1/45) by exact alternating-series brackets.
This validates a two-input method. Fixture A is collapsed binary
gauge arithmetic, and the abstract two-eigenvalue test has no
lattice realizability assertion.

For a block in the band k of the extremal law, the Hölder
normalized endpoint is at least 1/(k+1) and the sharp endpoint at
most 1/k. Thus the exact-data improvement factor from replacing
Hölder within that block is at most (k+1)/k. A block with very large
effective rank still requires additional spectral information.
