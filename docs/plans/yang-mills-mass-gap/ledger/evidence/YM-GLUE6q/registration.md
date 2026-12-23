# GLUE6q registration — exact finite harmonic-overlap enclosure

Pinned inputs GLUE6j `49c0cffc9` equations (2)–(5) and GLUE6m `b6f4e77d3` equations (2), (8)–(9). Freeze the finite table evaluator, certificate reader, control fixtures, binary64 host export, and prospective CUDA kernel before running any control. No Wilson table, tensor-integral estimate, or physical shell pressure is supplied. No GPU compilation or execution is registered here.

## Immutable schema

Input JSON `weights` is a strictly positive normalized Haar-reference vector of exact rational masses or rational intervals `[lower,upper]` encompassing total mass one. `table` is a nonempty positive rectangular matrix of rational strings or integers, or strictly positive interval entries. Rows are source x_i and columns separator y_j. `table_kind` must be `F` for the complete e^H K table, or `K` with a required rowwise `source_factor` array of strictly positive exact/interval values for e^H. Complete F cannot receive a second source factor. Floats are rejected. `relative_factor` (default one) is a rational r>=1 bounding the actual F/table ratio up to a positive column factor by [1/r,r], including any pointwise net/within-cell/source error. `tolerance` is a nonnegative rational target width for q of the finite table, and `max_pairs,max_splits` are nonnegative integer caps. The finite enclosure remains valid if a cap stops early.

Output `glue6q-harmonic-overlap-v1` records finite h_min and q intervals, corrected q interval, relative factor, all-pairs floor, counts, explicit per-pair interval partitions and one upper-h witness. Status `CERTIFIED` means the finite-q width meets the requested tolerance. `UNRESOLVED` means it does not, while the displayed interval remains valid. Each examined unordered column pair has a complete [0,1] partition with exact rational endpoints and lower bound proof (`endpoint`, `increasing`, `decreasing`, or `stationary` with its point). Unexamined pairs are charged the universal lower floor sum_i min_j a^-_ij, never silently omitted. The verifier independently reconstructs mass normalization, partition coverage, every local lower, witness, global extrema and corrected error. The proof of each stationary or monotone leaf uses exact sign-enclosed derivative and convexity.

## Immutable analytic controls

Inputs in `harmonic_overlap_fixtures.json`. The binary-output optimum for event probabilities a,b is q=(a-b)^2/(sqrt(a(1-a))+sqrt(b(1-b)))^2. This follows from the binary variance identity described in the companion note, with u*=sqrt(a(1-a))/(sqrt(a(1-a))+sqrt(b(1-b))). Expected controls:

| Case | Directed prediction |
|---|---|
| proportional-columns | q=0 (weights 1/3,2/3) |
| symmetric | q=1/3 at u=1/2, exact |
| asymmetric-weighted | q=1/9, u*=4/9, width <=10^-8 |
| source-factor-retained | q=3/25, u*=7/10, width <=10^-8; without source factor q=1/3 |
| column-rescaling | q=1/3 exactly even with 10^-12 and 10^12 column multipliers |
| multi-column | q=1/3 attained by extreme columns, width <=10^-8 |
| rare-event | q<=1/999 for event masses 1/1000 and 1/10^6 |
| interval-input | encloses q=1/3, unresolved at zero-width tolerance |
| zero-split-cap | exact certificate interval [1/3,1], unresolved |
| pair-cap-floor | interval [0,1] from all-pairs floor alone, unresolved |
| relative-error-transfer | finite q=1/3 exactly, r=11/10 corrected [37/363,46/75] |
| one-column-interval | q=0 exactly despite uncertainty of its only column |

The three binary rational target values arise from exact arithmetic. Symmetric and rescaled have event masses 3/4,1/4. Asymmetric weighted has 1/5,1/2; their square root variances are 2/5,1/2. The source-factor case has 1/4,1/28, square root variances sqrt(3)/4 and 3sqrt(3)/28. In the multi-column case all binary event masses lie in [1/4,3/4], so the numerator is at most 1/4, the denominator at least 3/4, and the extrema attain 1/3. The rare-event bound follows from harmonic>=pointwise min of the two masses. Every case also checks that the exact host conversion to directed binary64 hex endpoints encloses the normalized mass intervals.

Nine altered-certificate or invalid-input checks must be rejected: missing interval, fabricated lower, false upper witness, false monotonicity, omitted relative error, missing pair, missing K source factor, zero entry, and float input. Save every original certificate before checking. No post-result parameter change. An unresolved fixture is expected only where explicitly registered; every resulting valid interval is an exact bound.

## Execution and scope

Use one niced CPU, wall 60s and 128 MiB address space, fresh `ym-mon -1` sample and recorded/released claim. Save certificates, summary, timing, exit status and checksums in a fresh directory on Expansion. From this directory:

    (ulimit -v 131072; timeout 60s nice -n 19 python3 -B harmonic_overlap_controls.py harmonic_overlap_fixtures.json OUTPUT)

A separate reader should independently check the fixture arithmetic and replay the emitted partitions using exact rational formulas before relying on the result. The CUDA source `harmonic_overlap_cuda.cu` is a prospective directed kernel. No build, launch, throughput claim or GPU numerical agreement is authorized by this registration. Freeze an independent fixture reader and a separate GPU launch registration with ABI, exact host data, flags and caps before any CUDA validation. No physical Wilson q, harmonic net size, shell integral or moment criterion (8)–(9) is certified here.
