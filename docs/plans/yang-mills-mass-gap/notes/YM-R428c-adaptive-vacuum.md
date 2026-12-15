# YM-R428c A. Adaptive vacuum control on an exact ring

## Result

On the four-site degree-one O(3) ring, filtering the same 13 trial states by transfer powers reversed the fixed-basis loss of YM-R428b over the tested time range.
For \(r=1/4,\ p=64\) the missing fraction went from 0.97942676534655 to about \(1.03\,10^{-8}\) at depth four.
Every nonnegative-kernel case met a \(10^{-6}\) vacuum-deficit target by depth four.
At equal counts of representative transfer applications, updating all momentum representatives retained more mass in 18 of 24 comparisons.
These results address finite-time alignment. They do not justify a fixed finite depth at arbitrarily large time.

## Labels

**Reproduced** for the finite rational comparisons and independent reconstruction. **Conjectured** in the program review convention for the general paper argument. **Inconclusive** for the full O(3) action and the Wilson seed.

## Evidence

Use the frozen design in ledger/evidence/YM-R428c/adaptive. The normalized degree-one link weight is \(1+3r\,s\cdot t\). Its four features are the scalar and three Cartesian components scaled by \(\sqrt{3r}\). Keep the empty word and the twelve one-insertion words. At depth j use their images under \(T^j\), without enlarging the dimension. The original labels separate under translations, color reflections, rotations and spatial reflection. For each color the momenta are zero, pi and the two real components at pi/2. The Gram matrix and the compressed transfer are diagonal in this representative basis. Check both real components and all within-color cross terms. Color permutation gives multiplicities 1,3,3,6 including the empty word.

For a nonzero trial vector v the Rayleigh quotient at depth j is
\[
 b_j(v)=\frac{\langle v,T^{2j+1}v\rangle}{\langle v,T^{2j}v\rangle}.
\]
For positive T it increases weakly with j. Indeed consecutive quotients are the expectation of \(\lambda\) before and after tilting the same spectral measure by \(\lambda^2\). The covariance is nonnegative by the two-copy identity. More generally, on any subspace E where the images retain rank, the ordered Ritz values on \(T^j E\) increase weakly. Pull the min-max formula back to E using the injective map \(T^j\). Every Rayleigh quotient in this common parametrization increases, so the extrema do too. One cannot conclude that the *purity interval width* decreases solely by comparing two lower endpoints.

In the letter basis the entries of T are nonnegative even at the signed-kernel stress input \(r=1/2\). For \(w=T^{32}\mathbf1>0\), the maximum row sum of the matrix similar to T by the diagonal matrix of w bounds the spectral radius by \(U=\max_i(Tw)_i/w_i\). Write \(b=b_j(e_{\rm empty})\). When \(0<b\le\lambda_0=\|T\|\), the fraction of the leading p-th power not supplied by this trial vector is at most
\[
 1-(b/U)^p .
\]
This is a bound on an energy approximation, not on the norm of a vacuum vector. Controlling the latter requires a separation estimate. To keep this deficit below \(\epsilon\), require \(b/U\ge(1-\epsilon)^{1/p}\). This becomes more demanding as p grows. The first passing depth is chosen by exact integer comparison. For the positive kernel, a nonzero vacuum overlap and a fixed spectral ratio strictly below one give geometric convergence of b on a fixed box. They give no uniform cost estimate along a continuum trajectory.

The full moments \(S_p=\operatorname{Tr}T^p\) include all 256 states. For even p use the YM-R428b singular-value interval with \(A_p=\sum_i d_i b_i^p,\ X=\max_i b_i^p,\ B=A_{2p},\ \eta=S_p-A_p\). Both endpoints
\[
 B/S_p^2,\qquad (B+2X\eta+\eta^2)/S_p^2
\]
were tested against \(S_{2p}/S_p^2\). This step does not discard the neutral multiplicities. Retained quotients are computed with the same basis at p and 2p.

### Numerical decisions

| r | p | depth 0 omitted fraction | depth 4 omitted fraction | least tested depth for vacuum target |
|---|---:|---:|---:|---:|
| 1/10 | 2 | 0.007351 | 0.004983 | 1 |
| 1/4 | 2 | 0.196354 | 0.119084 | 4 |
| 1/4 | 4 | 0.208083 | 0.001538 | 4 |
| 1/4 | 8 | 0.384255 | \(2.19\,10^{-7}\) | 4 |
| 1/4 | 16 | 0.621273 | \(2.58\,10^{-9}\) | 4 |
| 1/4 | 64 | 0.979427 | \(1.03\,10^{-8}\) | 4 |
| 1/3 | 2 | 0.414321 | 0.229948 | 4 |

All four registered predictions held, including monotonicity in depth for each nonnegative-kernel input. The signed case was outside A1 and A3. The least tested depth was one for r=1/10 at periods two and four, two for r=1/10 at periods 8 through 64, and four otherwise. Better alignment need not capture the excited heat weight at short times. At \(r=1/3,p=2\) depth four leaves about 23% missing even though the vacuum test passes. At fixed depth and \(r=1/4\), the reversal between periods 16 and 64 is resolved in rational arithmetic.

The equal-application comparison uses four applications on each of four representative profiles against sixteen on the vacuum only. The count concerns applications used to form the basis, excluding evaluation, symmetry checks and the full-trace oracle. Different block sizes mean different arithmetic work. The trial rank is identical in both cases.

### Reproduction

Design 3e3f94f3, producer 7dd96dfe. In the adaptive evidence directory, with OUT external and REF the R428b corrected raw CSV matching the pinned digest, run

```sh
python3 -B -I adaptive.py > "$OUT/raw.csv"
python3 -B -I adaptive.py "$OUT/raw.csv" "$REF" > "$OUT/result.txt"
python3 -B -I independent.py "$OUT/raw.csv" > "$OUT/independent.txt"
sort "$OUT/result.txt" > "$OUT/one"
sort "$OUT/independent.txt" > "$OUT/two"
cmp "$OUT/one" "$OUT/two"
```

Sonnet generated the comparator blind. Before execution the coordinator changed its three assumed dimensions of 32 to the lengths of the corresponding parity sectors. The producer uses all sectors and sparse horizontal transitions. The comparator instead multiplies four by four link matrices and uses color multiplicities. It independently checked each input fraction. All 288 final rows matched after sorting, including floors at 14 decimal places. Both programs rejected a deleted last row and a first-record k0 value replaced by 1/7.

## Not done / not checked

An exact trace on width four is affordable. An exact upper bound U at larger width can be as difficult as the spectrum itself. This calculation supplies neither untruncated angular errors nor a bound on the true four-dimensional omitted spectrum.
