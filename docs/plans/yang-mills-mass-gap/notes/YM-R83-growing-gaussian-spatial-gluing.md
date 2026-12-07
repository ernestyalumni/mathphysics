# Spatial doubling of growing open boxes at the compact Wilson weak-coupling endpoint

## Result

Take the isotropic SU(2) Wilson coupling to infinity separately at each fixed finite open spatial box with periodic time. Assemble the cube of side 2L from eight cubes of side L by doubling one spatial side at a time. At period L the three limiting relative gluing excesses as L tends to infinity lie, respectively, in (2.85769,2.85771), (3.32618,3.32620), and (2.29746,2.29748). Each exceeds the 0.39 criterion of YM-R82. The final cube's complete temporal cover cost lies in (1.48308,1.48310), above 1/45. The comparison uses the full color-singlet space at every stage. At period L, removing the color projection brings the third relative excess below 0.25. At period 2L the unrestricted value is above 0.55. These are ordered limits with open spatial boundary.

## Labels

**Conjectured** for the paper deduction from the compact fixed-box Laplace result of YM-R80a and the analytic infinite-volume limit below, pending independent review. **Reproduced** for the outward-rounded enclosures, the single- and two-oscillator checks, the preceding floating first-stage value at L=2, and the independent direct integration. The formulas for unrestricted colors are a comparison within the Gaussian calculation.

## Evidence

### Spatial boxes and the order of limits

Write H=2 log Z_m−log Z_{2m} at the same spatial box, magnetic action and electric coupling. The limit taken first is β→∞ at fixed box and both fixed time periods. The positive modes on an open rectangular box from YM-R80a give a three-component oscillator for every transverse direction. The same root rotation acts on all these components, including on the common spatial face when its cover cost is computed separately. The interval singular-value decomposition in that note works with unequal lengths, by tensoring the interval bases of the respective lengths. A two-dimensional face uses the two-factor version.

Label box sides by a_i L with a_i in {1,2}. For 0≤k_i≤a_i L let b be the number of positive k_i. Retain the label with multiplicity b−1 when b≥2. Its single-quantum thermal weight at m=hL is

    q = exp(−2hL asinh sqrt(Σ_i sin²[π k_i/(2(a_i L+1))])).

The vacuum energy is a positive scalar per slice and cancels in H. Denote by W_h the vacuum-normalized singlet trace. Thus H_h=2 log W_h−log W_{2h}. As L grows with fixed h, q converges at each label k to exp(−π h sqrt(Σ_i(k_i/a_i)²)). This converges also through the products and the group integral. Indeed sin x≥2x/π on [0,π/2] and asinh x≥x/2 on [0,√3] give q≤exp(−h max_i k_i/3) uniformly in L. There are at most 3(j+1)² multiindices with maximum j and at most two transverse modes per label. Each term of the logarithm of the rotation determinant is bounded in absolute value by −3 log(1−q). This gives a summable majorant uniform in the rotation angle and in L. The limit computed in the tables uses the resulting infinite product directly.

From left to right the three joined boxes are (2,1,1), (2,2,1), (2,2,2) in units of L. The preceding boxes are (1,1,1), (2,1,1), (2,2,1), and the standalone interfaces have sides (1,1), (2,1), (2,2). For each doubling let D=H_joined−2H_before+H_face and c=(H_joined−2H_before)/(2H_before). D includes the shared face exactly once. Precisely, YM-R82 §4(c), equations (4.2)–(4.3), starts with the *upper* seed bound y(ℓ₀)=H_{ℓ₀/2}(cube of side ℓ₀)≤1/45. No particular starting length ℓ₀ is imposed. The spatial assembly takes place at period ℓ and the step in time compares ℓ/2 with ℓ on the same box. Each of the seven gluings must satisfy H_joined≤(1+c)(H_first+H_second). For identical halves this is the c defined here. A bound using D instead of H_joined−2H_before is stronger since H_face≥0. At all three stages a common c≤0.39 suffices, since (1+c)³≤45 exp(−2/45)/16. The published h=1 column corresponds to those gluing periods; h=2 is a second aspect test. Positivity of every H_before follows from at least one excited color singlet in addition to the vacuum. The numerical 0.39 comparisons stated for these two aspects do not quantify all h.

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

For comparison, omitting the color projection gives log W=−3Σ_i log(1−q_i). The limiting h=1 relative excesses are 0.40526, 0.43815, and 0.24194. At h=1 the last gluing lies on opposite sides of 0.39 in the two color treatments. At h=2 the unrestricted value is 0.55823 and the singlet value is 2.83800. The complete singlet projection changes both the numerator and the reference before gluing.

### Large period at the ordered endpoint

In the infinite-size row the weights depend only on k_i h/a_i. Doubling every a_i and h simultaneously preserves the projected thermal trace and the cover cost exactly. Thus the ordered cube of side 2L at h=1 has the same endpoint as the cube of side L at h=1/2. A complete time and space doubling at this endpoint preserves that cost. This is separate from the finite-coupling propagation hypothesis.

For h→∞ in the infinite-size product, the lowest one-particle lengths |k/a| on boxes 111, 211, 221, 222 are √2, √5/2, 1/√2, 1/√2 with multiplicities 3, 2, 1, 3. Here 211 means side multiples (2,1,1), and likewise for the other triples. A pair of vectors at multiplicity g has g(g+1)/2 color singlets. Each two-particle state contributes twice its weight to the leading H. Thus 1+c₁ is asymptotic to exp[2πh(√2−√5/2)]/4 and 1+c₂ to exp[2πh(√5/2−1/√2)]/6. Both grow without bound.

For the last stage set q=exp(−πh/√2) and r=exp[−πh(√3/2−1/√2)]. The joined box adds two vector modes at length √3/2. Pairing the three lowest and two next modes gives 6, 6 and 3 singlets at weights q²,q²r,q²r². The next correction relative to q² is O(exp[−πh(√5/2−1/√2)]); higher occupation terms are smaller, and the remaining Fock trace above a fixed energy cutoff is bounded using any shorter fixed positive period. The half-box and the common face each have one lowest mode at this length. Consequently c₃=2+3r+(3/2)r² plus the stated remainder, and D₃/(2q²)=5+6r+3r² with the same remainder order. With all colors free one-particle states give c₃=1/2+r with that remainder. At h=10 a fresh certified replay returns 2.02042632<c₃<2.02042633 with projection, 0.50678066<c₃<0.50678067 without projection, and 5.04089829<D₃/(2q²)<5.04089830. There was no small-h scan.

### Replay

From `ledger/evidence/YM-R83/`, use a scratch copy for the generated case files and native executable.

    python3 pilot.py
    python3 run_cases.py
    python3 summarize.py cases
    c++ -std=c++17 -O2 angular_check.cpp -o angular
    ./angular > angular.out
    python3 compare_angular.py cases angular.out
    python3 unprojected.py
    python3 aspect_review.py

The second implementation integrates the positive rotation determinant at 512 independent angular midpoints, computes its weights from the dispersion relation, and uses its own infinite-volume spatial cutoff. Across all 105 log traces its largest distance outside an interval was 6.85×10⁻¹⁵ or less on the original run. These floating estimates check the projection and normalization separately from the enclosures. Hardware identities and run logs are kept in the private record.

## Not done / not checked

The Wilson-to-Gaussian limit has no error estimate uniform in L or h here. The increasing boxes are open in space. These computations do not decide the finite-coupling gluing correction on the running trajectory, the comparison to periodic spatial closure, the physical reference scale, or the continuum mass gap. The threshold tested is the sufficient gluing hypothesis of YM-R82.
