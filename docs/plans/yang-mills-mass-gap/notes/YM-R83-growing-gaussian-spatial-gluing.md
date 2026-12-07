# Spatial doubling of growing open boxes at the compact Wilson weak-coupling endpoint

## Result

Take the isotropic SU(2) Wilson coupling to infinity separately at each fixed finite open spatial box with periodic time. Assemble the cube of side 2L from eight cubes of side L by doubling one spatial side at a time. At period L the three limiting relative gluing excesses as L tends to infinity lie, respectively, in (2.85769,2.85771), (3.32618,3.32620), and (2.29746,2.29748). Each exceeds the 0.39 criterion of YM-R82. The final cube's complete temporal cover cost lies in (1.48308,1.48310), above 1/45. The comparison uses the full color-singlet space at every stage. Removing the color projection brings the third relative excess below 0.25. These are ordered limits with open spatial boundary.

## Labels

**Conjectured** for the paper deduction from the compact fixed-box Laplace result of YM-R80a and the analytic infinite-volume limit below, pending independent review. **Reproduced** for the outward-rounded enclosures, the single- and two-oscillator checks, the preceding floating first-stage value at L=2, and the independent direct integration. The formulas for unrestricted colors are a comparison within the Gaussian calculation.

## Evidence

### Spatial boxes and the order of limits

Write H=2 log Z_m−log Z_{2m} at the same spatial box, magnetic action and electric coupling. The limit taken first is β→∞ at fixed box and both fixed time periods. The positive modes on an open rectangular box from YM-R80a give a three-component oscillator for every transverse direction. The same root rotation acts on all these components, including on the common spatial face when its cover cost is computed separately. The interval singular-value decomposition in that note works with unequal lengths, by tensoring the interval bases of the respective lengths. A two-dimensional face uses the two-factor version.

Label box sides by a_i L with a_i in {1,2}. For 0≤k_i≤a_i L let b be the number of positive k_i. Retain the label with multiplicity b−1 when b≥2. Its single-quantum thermal weight at m=hL is

    q = exp(−2hL asinh sqrt(Σ_i sin²[π k_i/(2(a_i L+1))])).

The vacuum energy is a positive scalar per slice and cancels in H. Denote by W_h the vacuum-normalized singlet trace. Thus H_h=2 log W_h−log W_{2h}. As L grows with fixed h, q converges at each label k to exp(−π h sqrt(Σ_i(k_i/a_i)²)). This converges also through the products and the group integral. Indeed sin x≥2x/π on [0,π/2] and asinh x≥x/2 on [0,√3] give q≤exp(−h max_i k_i/3) uniformly in L. There are at most 3(j+1)² multiindices with maximum j and at most two transverse modes per label. Each term of the logarithm of the rotation determinant is bounded in absolute value by −3 log(1−q). This gives a summable majorant uniform in the rotation angle and in L. The limit computed in the tables uses the resulting infinite product directly.

From left to right the three joined boxes are (2,1,1), (2,2,1), (2,2,2) in units of L. The preceding boxes are (1,1,1), (2,1,1), (2,2,1), and the standalone interfaces have sides (1,1), (2,1), (2,2). For each doubling let D=H_joined−2H_before+H_face and c=(H_joined−2H_before)/(2H_before). D includes the shared face exactly once. The sufficient propagation bound concerns c. A small absolute D alone gives little information when H_before is very small.

### The singlet trace and certified errors

Let q_i be the thermal weights with repetitions for their spatial multiplicities. Put A(u)=∏_i(1−q_i u)⁻¹=Σ_{j≥0}a_j u^j. The normalized Haar law of the adjoint rotation angle θ on [0,π] has density (1−cos θ)/π. The integrand is A(1)A(exp(iθ))A(exp(−iθ)). Fourier orthogonality and a telescoping square yield

    W = A(1)[Σ a_j² − Σ a_j a_{j+1}]
      = A(1)[1 + Σ_{j≥0}(a_j−a_{j+1})²]/2.

The certified program obtains a_0=1 and j a_j=Σ_{k=1}^j p_k a_{j−k}, where p_k=Σ_i q_i^k. With J=160 it uses differences through j=J−1. Since q_max<1/2 in the grid, coefficients satisfy a_j≤A(2)2⁻ʲ and log A(2)≤2p_1/(1−2q_max). The omitted sum of squares is at most 3 A(2)²4⁻ᴶ. The logarithm of A(1) is Σ_{k≥1}p_k/k, with remainder at most p_1 q_max^J/[(J+1)(1−q_max)].

Finite L rows include every spatial mode. For the infinite product let K=26, x=exp(−πh/2). Modes omitted by max_i k_i>K increase log W by at most 18 Σ_{j>K}(j+1)²xʲ/(1−x^{K+1}). The lower bound follows by tensoring retained singlets with the omitted vacuum. The upper bound holds pointwise on the determinant product and follows from the preceding absolute logarithm bound. The code sums this geometric series including its quadratic prefactor.

Interval endpoints are integers on the grid 10⁻⁵⁵. Multiplication, division, squaring, and integer square roots round outward. Machin's arctangent formula encloses π and the sine calculation bounds its alternating Taylor remainder. For exp and log the program uses the correctly rounded decimal functions with 100 significant digits and expands by a neighboring representable value on each side. The zero-, one-, and two-oscillator tests use independent invariant-polynomial formulas. The vector oscillators at weights 1/4 and 1/8 must contribute 1/[(1−1/16)(1−1/32)(1−1/64)]=32768/29295. One shared rotation is essential for its middle factor.

### Growing geometry

The entries below are rounded centers; the complete certificate uses outward decimal endpoints in `ledger/evidence/YM-R83/gluing.txt`. Each displayed relative excess differs from its enclosure endpoints by less than 0.00001.

| L | c at h=1, stage 1 | stage 2 | stage 3 | c at h=2, stage 1 | stage 2 | stage 3 |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0.87501 | 0.56713 | 0.23492 | 1.33721 | 1.47909 | 1.10023 |
| 4 | 1.32036 | 1.33980 | 0.82660 | 3.53804 | 4.80321 | 1.92552 |
| 8 | 1.92374 | 2.15089 | 1.60972 | 6.72537 | 10.90926 | 2.42245 |
| 16 | 2.35491 | 2.67977 | 1.96136 | 9.42035 | 17.25915 | 2.64482 |
| ∞ | 2.85770 | 3.32619 | 2.29747 | 13.12813 | 27.91830 | 2.83800 |

For h=1 the infinite-size face-corrected excesses D are 0.01958413, 0.17639368 and 1.09212065 to the displayed precision. All 30 tested D intervals are positive. At the shortest L=2, stage three meets the 0.39 relative threshold at period L, whereas stages one and two already exceed it. No monotonicity in L is assumed.

For comparison, omitting the color projection gives log W=−3Σ_i log(1−q_i). The limiting h=1 relative excesses are 0.40526, 0.43815, and 0.24194. The last gluing lies on opposite sides of 0.39 in the two color treatments. The complete singlet projection changes both the numerator and the reference before gluing.

### Replay

From `ledger/evidence/YM-R83/`, use a scratch copy for the generated case files and native executable.

    python3 pilot.py
    python3 run_cases.py
    python3 summarize.py cases
    c++ -std=c++17 -O2 angular_check.cpp -o angular
    ./angular > angular.out
    python3 compare_angular.py cases angular.out
    python3 unprojected.py

The second implementation integrates the positive rotation determinant at 512 independent angular midpoints, computes its weights from the dispersion relation, and uses its own infinite-volume spatial cutoff. Across all 105 log traces its largest distance outside an interval was 6.85×10⁻¹⁵ or less on the original run. These floating estimates check the projection and normalization separately from the enclosures. Hardware identities and run logs are kept in the private record.

## Not done / not checked

The Wilson-to-Gaussian limit has no error estimate uniform in L or h here. The increasing boxes are open in space. These computations do not decide the finite-coupling gluing correction on the running trajectory, the comparison to periodic spatial closure, the physical reference scale, or the continuum mass gap. The threshold tested is the sufficient gluing hypothesis of YM-R82.
