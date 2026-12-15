# YM-R428b. Doubling time in a fixed O(3) subspace

## Result

Keeping a fixed compressed basis while doubling the Euclidean period from two to four reduced the missing fraction in 13 of 24 comparisons and increased it in 11. The purity interval narrowed in 11 and widened in 13.
The retained leading singular value is strictly too small in every case, so the retained fraction eventually tends to zero at fixed width and basis.
These are exact rational comparisons for the normalized degree-one model. No conclusion about a four-dimensional gap follows.

## Labels

**Reproduced** for finite arithmetic and cross-family reduction. **Conjectured** under the review convention for the general argument, pending review. **Inconclusive** for the exponential action or the continuum limit.

## Evidence

See YM-R428, spatial projection, for the earlier floating-point test. This follow-up uses a different, explicitly fixed subspace to allow integer arithmetic. The link weight is \(1+3r\,s\cdot t\), with \(r=i_1(\beta)/i_0(\beta)\). In this model r is the independent rational parameter, not beta. The four leg functions are \(1,\sqrt{3r}\,s_i\) for \(i=1,2,3\). The maximum one-link magnitude ratio is not used to extrapolate to the untruncated model. For \(r=1/2\) the weight takes negative values. Even powers of the real symmetric transfer still define the trace comparison.

### Purity interval

Let \(T=T_L\), \(C=V^*TV\) with the same isometry V at both faces. Set \(S=\operatorname{Tr}T^{2m}\), \(x_i=s_i(C)^{2m}\), \(X=\max x_i\), \(A=\sum x_i\), \(B=\sum x_i^2\), \(\eta=S-A\).
Compression contracts each ordered singular value. After padding by zeros, \(d_i=s_i(T)^{2m}-x_i\ge0\) and \(\sum d_i=\eta\). Expanding squares yields
\[
 \frac{B}{S^2}\le
 \frac{\operatorname{Tr}T^{4m}}{S^2}
 \le\frac{B+2X\eta+\eta^2}{S^2}.
\]
This uses powers of the eigenvalues of C. It never identifies \(C^m\) with \(V^*T^m V\). Rotation gives \(S=\operatorname{Tr}T_{2m}^L\), affordable here at m=1,2. All scale factors and decisions used integers and fractions. Directed floating-point rounding is unnecessary for these rational inputs. Decimals below are display values.

### Why longer time can fail

Retain the empty word and all single-component insertions, rank \(k=1+3L\). For the empty word the horizontal trace gives \(a=1+3r^L\). The three one-component blocks are equal nonnegative circulants. When insertions coincide, the two horizontal legs both vanish or carry a common color. The latter sum uses \(3(3+2)r^2/5=3r^2\), giving diagonal \(ra\). For insertions d steps apart a single path of that color follows either arc. The two contributions sum to \(r^{1+d}+r^{1+L-d}\), including both parallel bonds at width two. The maximum singular value u is the larger of a and the circulant row sum.

If a maximizes, the normalized empty word has a nonzero transition to a word with two adjacent vector insertions of equal color. Select the bond joining the insertions and leave all other horizontal bonds trivial. If the circulant maximizes strictly, the registered grid has \(L\ge4\). Its positive uniform one-color vector has a nonzero transition to a three-insertion word. Preserve one insertion and create two more by the same adjacent bond. Local entries are nonnegative, so neither transition can cancel. Thus for a maximizing unit vector z, \(\|TVz\|^2> \|Cz\|^2=u^2\), and \(\|T\|>u\). Therefore
\[
 A/S\le k(u/\|T\|)^{2m}\longrightarrow0 .
\]
The suppression of excited states can initially outweigh this vacuum error. For a nonnegative spatial kernel the largest mode is a vacuum candidate. For the signed case the statement only concerns singular values.

### Selected comparisons

| r | L | missing, period 2 | missing, period 4 | period 4 purity interval, rounded |
|---|---:|---:|---:|---|
| 1/10 | 4 | 0.007351 | 0.005026 | [0.987293, 0.997306] |
| 1/10 | 32 | 0.258884 | 0.038436 | [0.904966, 0.979572] |
| 1/4 | 4 | 0.196354 | 0.208083 | [0.517805, 0.860193] |
| 1/4 | 32 | 0.989217 | 0.829358 | [0.009898, 0.861606] |
| 1/3 | 4 | 0.414321 | 0.503437 | [0.112656, 0.690152] |
| 1/2 | 4 | 0.750265 | 0.852292 | [0.005845, 0.805294] |

All four registered predictions hold. At \(r=1/2,L=32\) the exact missing fraction at period four exceeds 9/10. Even with \(r\le1/3\), the width-four examples exhibit both directions. Increasing the time alone is not a reliable convergence criterion.

The producer assembled the two and four site matrices in blocks of the parity of each Cartesian color, which is conserved by the local moments. It compared every retained entry to the circulant formula. Actual eighth powers checked the period-four intervals on widths two and four. All 24 period-two intervals contain the exact ratio from period four. The other-family reducer received only design.md before writing its program. The two fault tests remove a cell and change one second-period A by 1%. Both reductions must reject both faults.

### Reproduction

Registration 953063c3, initial producer and decision code 86ac86ce, serialization correction eab82bf0. The first file had an extra common factor in its integer encoding, described in encoding.md. The independent reducer rejected it even though all 48 normalized lines matched. The corrected rerun preserves the normalized output exactly. Claude Sonnet 5.5 independently reconstructed the traces, retained block, and nonzero transitions. The coordinator appended a nonzero exit status on its printed failures. In ledger/evidence/YM-R428b with OUT an external directory, run

```sh
python3 -I -B exact.py > "$OUT/raw.csv" 2> "$OUT/producer.log"
python3 -I -B reduce.py "$OUT/raw.csv" > "$OUT/producer.txt"
python3 -I -B independent.py "$OUT/raw.csv" > "$OUT/independent.txt"
python3 -I -B faults.py "$OUT/raw.csv" "$OUT"
```

Test each reducer on both changed.csv and missing.csv in OUT. Each run must fail. The raw digest is in raw.sha256. All exact ratios can be regenerated from the producer without data files.

## Not done / not checked

No physical beta matching or truncation-tail propagation. No formal kernel audit, non-Abelian calculation or continuum inference. At longer time, improve the basis until the leading Ritz deficit per step is controlled relative to the inverse time, or directly compress an adjoint-paired transfer power and control its leakage. Keep the full denominator in both approaches.
