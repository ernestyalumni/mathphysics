# Higher-precision finite-coupling compact center saddles

## Result

On the isotropic periodic one-cell SU(2) Wilson system at β=4, 64 Z₁ is in [2.310904387,2.310905498] and 32 exp(8) Z_D is in [3.829663760,3.831306289]. Both amplitudes approach 1 as β→∞ on this cell by the separate analytic calculation of YM-R83e. The disjoint rank-four amplitude has relative enclosure width 0.04289% against a preregistered 5% criterion. The corresponding twisted/untwisted ratio lies in [0.0000245800,0.0000245907].

## Labels

**Conjectured** for the paper error enclosure and its physical interpretation pending independent review. **Reproduced** for the independently evaluated integer-tile sums and the separate exact-tensor reference at β=1/4. This is an intermediate β=4 checkpoint of a registered finite-coupling study.

## Evidence

The compact action, normalization J³, positive Haar tensor rule, and Chebyshev tail E_poly are those of YM-R83e. The dimensionless amplitudes remove the asymptotic saddle scale. Z₁ flips one temporal plane; D flips two disjoint planes. A degree-36 positive rule at β=4 raises the polynomial accuracy and uses Q=2⁵² fixed-point representation. The scalar lookup mesh remains G=2¹⁵ samples per unit interval. The pilot with degree 8 at β=1/4 enclosed all five independently integrated exact-tensor intervals from YM-R83e before the higher-degree grid ran.

### Relative arithmetic accounting

For every registered degree N≤46 the four radial and three polar rules have no more than 24 nodes apiece. Each weight is rounded below its true value with error at most 2/Q; vector directions, radii and azimuth cosines have coordinate error at most 2/Q. The original rational node generator checks these inequalities for its actual outputs. Replacing all seven marginals by their truncated weights costs at most 336/Q in absolute norm on a kernel bounded by one. The uniform azimuths are averaged by exact integer counts.

For each angular dot the coordinate error and native multiply/truncations are within 20/Q; the squared cross factor changes by at most 42/Q. Multiplication by up to two radii brings this to at most 49/Q per pair term. The spatial exponent and the temporal argument (each involving at most three terms at 2β≤12) therefore differ from their exact values by <2,000/Q each. Any clipping at the physical exponent bounds is nonexpansive. Changing the final integrated radial coordinate can change the convex exponent by at most (6β)(2/Q)+1/Q≤73/Q. Exponentiation consequently multiplies the exact positive integrand by a factor between exp(−4,100/Q) and exp(4,100/Q) before scalar interpolation.

For exact exp(−x) linear interpolation on a step h=1/G, the error relative to the exact value is at most exp(h)h²/8, since |f′′|≤f and |(log f)′|≤1. The same bound holds for a positive mixture of exponentials with slopes in [−1,0], including the integrated last-radius table: |f′′|≤f, |(log f)′|≤1. There are at most three such interpolations for a product. The native exp table itself has absolute error ≤2/Q per grid node; each scalar evaluation or nested final division truncates by ≤1/Q. After the seven weight deficits, the remaining arithmetic operations of this additive type contribute <32/Q: the two exp table evaluations and their linear truncations, construction and interpolation of the last-radius table, one product, and the fewer than ten final positive-sum divisions. Summing averages of positive absolute errors never multiplies them by the number of tensor configurations. Conservative bounds are therefore an additive 512/Q and a multiplicative factor exp(±η), η=5,000/Q+2/G².

If v is the observed positive-rational tile average, the resulting full Haar interval is

    [(v−512/Q) exp(−η)−E_poly, (v+512/Q) exp(η)+E_poly],

clipped below at zero when necessary. Output `precision-endpoints.txt` gives all five integrals, electric-normalized endpoints and ratios, plus the relative width (upper−lower)/lower of the disjoint amplitude. At β=4 the single and double shared-sheet ratios still give a positive connected response r₂−r₁²; the disjoint response r_D−r₁² is negative with separated intervals.

### Reproduction

From `docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R83g`, using a disposable destination `cases`, run

    YM_HAAR_BITS=52 python3 -B ../YM-R83e/tiles.py unpack precision-tiles.txt cases pilot q4
    python3 -B extrema.py cases/pilot cases/q4

A complete recalculation of the β=4 native rule uses, from the same directory,

    c++ -std=c++17 -O3 -DYM_HAAR_BITS=52 ../YM-R83e/finite_center.cpp -o worker
    YM_HAAR_BITS=52 python3 -B ../YM-R83e/haar_nodes.py 36 4 fresh
    ./worker fresh 0 1
    python3 -B extrema.py fresh

The 44-bit default and the original native results remain directly reproducible on the YM-R83e submission. Each tile in the precision receipt is a complete conditional sum. The independent integer replay uses the actual output weights rather than a floating-point reconstruction.

## Registered β=6 and β=5 follow-up

All 24 tiles at β=6 and degree 46 completed. Their summed interval for 32 exp(12) Z_D is [2.047865438, 2.095982974], with relative width below 2.350%, inside the registered 25% target. The single-sheet diagnostic 64 Z₁ is in [1.615023820, 1.615024418]. Both amplitudes decreased from their β=4 values. These two observations concern a single fixed cell. The bounds use the same analytic error enclosure as the β=4 calculation and inherit its review status.

The independent packed-tile replay reproduced the displayed endpoints exactly. From the evidence directory, run

    YM_HAAR_BITS=52 python3 -B ../YM-R83e/tiles.py unpack beta6-tiles.txt cases6 q6
    python3 -B extrema.py cases6/q6

The time limit stopped the β=5 degree-40 calculation after tiles 0 through 13 of 21. The completed integer tiles and nodes are in `beta5-partial-tiles.txt`. A β=5 full-cell interval remains undetermined.
