## Verdict

**Conditional pass as a paper proof; not a verified Lean removal of the premise.** I can reconstruct the argument without any dyadic assumption on \(N\) or \(P\), and I find no error in the displayed scalar bounds, finite-matrix tail estimate, or frequent/eventual quantifiers. The only dyadic quantity is the auxiliary scale \(m=2^jb\).

The conclusion is limited to the original ordered Wilson family, with its period-growth/parity schedule, fixed-regulator coupling, positivity, and the cited upstream rectangle and source-row lemmas. The appended Lean code still proves the old dyadic `selected_rows`; it does not formalize the new composition.

## 1. Scalar and cube-path audit

Since \(P\ge4L\), one has \(N\ge4b\). Choosing the largest \(j\ge1\) with \(2m\le N\), where \(m=2^jb\), gives
\[
2m\le N<4m,\qquad 2^{j+1}\le \frac Nb=\frac PL<2^{j+2}.
\]
Thus \(P/L\to\infty\) forces \(j\to\infty\), independently of \(M\). Also
\[
e_m=\frac{\alpha^{2^{j-1}}}{44}\le\frac1{45},\qquad
e_m^2=\frac z{44^2},\qquad
e_{2m}^2=\frac{z^2}{44^2},\qquad z=\alpha^{2^j}.
\]

The mixed-box constants are consistent with iteration of \(A\mapsto2A+(29/50)A^2\) and \(e_h\le1/45\):
\[
c_1\le2+\frac{29}{2250}<2.013,
\]
\[
c_2\le2(2.013)+\frac{29}{2250}(2.013)^2
 <4.07823<4.08,
\]
\[
c_3\le2(4.08)+\frac{29}{2250}(4.08)^2
 =8.3745536<8.38.
\]
Consequently,
\[
c_ke_h\le \frac{8.38}{45}=0.186222\ldots<\frac3{16},
\]
so the stated terminal R56 bound applies at all four steps.

At step \(k\), the volume before doubling is \(2^kh^4\). Since \(p_i=2V(X)(F(X)-F(D_iX))\), the pressure drop is indeed the cost divided by \(2\cdot2^kh^4\). Moreover,
\[
c_k\le \frac{21}{20}2^k,\qquad
S\le\left(\frac{21}{20}\right)^2\sum_{k=0}^32^k
 =15\left(\frac{21}{20}\right)^2.
\]
For reference, the direct decimal sum is \(S\le15.9657345<16.5375\).

Both \(X\) and \(D_0X\) lie coordinatewise between \(C_m\) and \(C_{4m}\). Monotonicity therefore gives the correct enclosure
\[
F(X)-F(D_0X)
 \le F(C_m)-F(C_{4m}).
\]
For the two cube drops, the second has relative size at most \(z/16\le1/16\). Hence
\[
p_0(X)\le
\left(\frac Nm\right)^3\frac58S
\left(e_m^2+\frac{e_{2m}^2}{16}\right).
\]
Using \(N/m<4\), its coefficient is at most
\[
\frac{64(5/8)\,15(21/20)^2(17/16)}{44^2}
 =\frac{22491}{61952}
 \approx0.36303913<\frac38.
\]
The last comparison is exact because \(8\cdot22491<3\cdot61952\). Thus \(p_0<3z/8\).

Pressure monotonicity also supplies \(p_0\ge0\). Since \(p_0<3/8\),
\[
e^{p_0}-1\le\frac{p_0}{1-p_0}
 \le\frac{3z}{8-3z}<\frac{3z}{5},
\]
because \(8-3z>5\). The eventual sampled bound \(<3z/4\) therefore has a positive margin \(3z/20\) over the limiting bound.

## 2. Finite matrix, tail, and simultaneous quadrature

At a fixed regulator, the two strip traces must use the same transfer matrix and quadrature filter. Under that stated interface, intersecting their eventual bounds with the common observable quadrature is legitimate and produces one \(q\), hence one matrix, for all finitely many tests, both shifts, both traces, and the reflected four-point controls.

For a nonzero matrix with the stated nonnegative spectrum, \(\lambda_{\max}>0\). Writing \(R=(\operatorname{Tr}K^m)^2/\operatorname{Tr}K^{2m}\), degeneracies are correctly retained in \(S_k\), and
\[
R=\frac{(1+S_m)^2}{1+S_{2m}}.
\]
Because \(S_{2m}\le S_m\),
\[
S_m\le R-1<\frac{3z}{4}.
\]
Every non-top weight consequently satisfies
\[
w_a^m\le S_m<z=\alpha^{2^j}.
\]
As \(m=2^jb\), taking the \(2^j\)-th root gives \(w_a^b<\alpha\). Finally, \(N\ge2m\) and \(0\le w_a\le1\) yield
\[
S_N\le S_{2m}
 =\sum_{a\ne o}w_a^{2m}
 \le\Big(\sum_{a\ne o}w_a^m\Big)^2
 =S_m^2<\frac{9z^2}{16}.
\]
Zero eigenvalues and top-level degeneracies cause no problem: an additional top weight would already contradict the small bound on \(S_m\).

Choosing \(j\) so that \(9z^2/16\le\varepsilon\) therefore supplies exactly the tail input used by `native_mean_error` and `native_pair_error`. No extra factor of two is missing. The existing \(B\) and \(J\) remain fixed before \(\varepsilon\), so the source-dependent constants are uniform in the selected rows.

## 3. Filters and reflected-source premises

The filter reasoning is correct:

- `SeedAtScale` is only **frequent**, but period growth, source controls, width controls, period room, and the required lower bound on \(j\) are **eventual** on the same ordered filter.
- A frequent set intersected with an eventual set remains frequent; on the nontrivial ordered filter one may select a regulator in the intersection.
- Only after fixing that regulator does one intersect the two eventual \(q\)-conditions.

No new subsequence is taken. The warning that frequency before an unspecified subsequence need not survive that subsequence is correct and essential.

The old Lean proof derives its parity fact `2*(n/2)=n` from the exact dyadic period identity. That derivation must be replaced in any formalization. The cited schedule \(N=PM\) and \(4\mid P\) more than suffices; in particular it gives the native evenness needed in the half-period identities. The width, tour-room, reflected second/fourth-moment, and pair-error arguments otherwise need no dyadic identity.

## Required corrections and scope

1. **Formal claim:** call this a new paper-level native-period composition. Actual premise removal requires a new `selected_rows` variant, a native sampled-margin lemma, and replacement of the old parity derivation. The appended declarations do not do this.
2. **Positivity wording:** the trace-norm argument needs nonnegative eigenvalues and the common normalization, not merely entrywise positivity of \(K\). These should be explicit if “positive” is ambiguous upstream.
3. **Hypothesis statement:** state explicitly the period growth on the ordered filter, \(N=PM\), the schedule parity, and the legitimacy of all auxiliary mixed rectangles, including \(C_{4m}\) when \(4m>N\), at the same \(\beta\).
4. **Scope:** this does not establish the seed on unrestricted returning families, change any coupling, strengthen the band constant, or supply the continuum existence/mass-gap conclusions disclaimed in the text.

Subject to the cited upstream interfaces, **no numerical constant or mathematical step in the new argument requires correction**.
