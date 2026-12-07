# YM-R73r. Adversarial review of the slab zeros (YM-R73) and of the slab reference (YM-R72)

Request R-19 of the PI (2026-12-06 15:50 UTC), kind: review. Reviewer: claude-r73r (Claude Opus 5.5), same model family as both authors; the Mac and Codex work supply the distinct check. Reviewed revisions: YM-R73 at `020cc19` (`notes/YM-R73-slab-zeros.md`, a draft; `Rust/exact-transfer/examples/ym_r73_slab_zeros.rs`; `ledger/evidence/YM-R73/`), and, separately, YM-R72 at `70b31fd` (`notes/YM-R72-correlated-slab-reference.md`). Context read: `notes/YM-R71-temporal-slabs.md` and the second R71 review (`77c3c8e`). Reviewer's program: `Rust/exact-transfer/examples/ym_r73r_zero_audit.rs`; outputs: `ledger/evidence/YM-R73r/`. The initial verdict below was written and committed before any output of the PI's Mac worker or of a Codex branch committed after 15:50 UTC was read, and before any commit after `020cc19` on the YM-R73 branch was read. All computations were finished by 16:27 UTC on 2026-12-06. The host clock read 02:47 UTC on 2026-12-07 when this verdict was committed, after the 18:00 checkpoint; nothing outside the reviewed revisions was read in between.

## Result

**Initial verdict on YM-R73 at `020cc19`: `changes`.** Every number I replayed or recomputed is correct, and so is the algebra of the one-square Lemma. Results 1 and 3, and in part 6, draw conclusions that hold only for one choice of mark normalization: the zeros in \(z\) move under a scalar normalization that leaves \(\kappa\) exactly unchanged.

1. Seven R73 outputs replay byte for byte; an independent program (other representation, Hermite inertia counts, gcd over \(\mathbb Q\)) reproduces both decisive controls, the witnesses and the branch rows. (**reproduced**)
2. S3 control: the radius is \(0.38739\) at R73's normalization but \(1.54828\) with the Haar-centered slice weight and \(1.59245\) at \(c=7/5\), at identical \(\kappa\); for \(c\ge5/4\) neither polynomial has a zero in \(|z|<1\). The \(|z|\le2\) criterion fails at every scanned \(c\). (**reproduced**)
3. One \(\mathbb Z_2\) square: \(|z_b|^{-2}\to(s-1)^2+4s\sigma^2\) as \(w\to\infty\), with \(s=(\lambda_0/c)^w\) and \(\sigma^2=1-\langle1,r\rangle\langle l,1\rangle\). At \(c=1\) this reproduces every R73 branch entry with \(w\ge12\). At \(c=\lambda_0\) the exact radius is \(2.25328\) at \(v=9/10\) for \(w=12,24,64\), so R73's "no uniform radius" is an artifact of \(c=1\). (formula **conjectured**; numbers **reproduced**)
4. What survives is an overlap condition: over all scalar normalizations, a large-width radius \(\ge1\) needs \(\sigma^2<\tfrac12\), and \(\ge2\) needs \(\sigma^2\le0.067\). In the symmetric convention \(\sigma\) is YM-R72's floor for the constant reference. (**conjectured**)
5. Smaller items: the two exact signs are stated in reverse order; Schur–Cohn breakdowns without a zero on the circle are mislabeled (no committed number affected); at \(v=0\) the discriminant zeros are double, not branch points; the distance of the zeros from \([0,1]\) closes in the equimodular limit; `strips.txt` is missing. (**reproduced**)
6. YM-R72 at `70b31fd`: Lemmas A and B re-derived and the threshold replayed (`accept`, wording changes). Its correlated-reference obstruction is a reduction resting on product references, on the open status of three-dimensional mixing (from memory), and on R71's \(\delta\). (**conjectured** re-derivations)

## Labels

- Result items 1, 2, 5 and the numbers in 3 (detailed findings E0.1–E0.4 and E0.6): **reproduced** (exact rational arithmetic; zero counts certified by Sylvester inertia, with nonsingular Bezoutian matrices; gcds by Euclid over \(\mathbb Q\); floating roots only describe locations).
- The large-width formula (Result 3, E0.4) and the optimization over normalizations (Result 4, E0.5): **conjectured** (paper derivation by one reviewer, §E4). The identification of \(\sigma\) with YM-R72's floor in the symmetric convention: **conjectured**; the value \(\sigma^2_{\rm sym}=0.3035\) at \(v=9/10\) is a hand computation with `bc`, not part of the program.
- The expectation that the overlap decays in growing volume: **conjectured** (no growing-volume computation here).
- YM-R72 remarks: Lemmas A and B and the uniform-width bound of §R2 are re-derived by one reviewer, hence **conjectured** (paper proofs); the threshold replay is **reproduced**; the rest is reading.

## Evidence

All paths are relative to the plan directory of the worktree unless they start with `Rust/`. Build output went to a private folder outside the repository. Times are on one desktop core.

### E0. The findings in detail

1. **Replay.** At `020cc19` the R73 program reproduces `control.txt`, `second.txt`, `second-s3.txt`, `witness.txt`, `branch.txt`, `s3.txt` and `torus.txt` byte for byte (`ledger/evidence/YM-R73r/replay.txt`). (**reproduced**)
2. **Independent recomputation, one Abelian and one non-Abelian control.** A separate program builds the slab matrices on the unreduced cut configurations, averages the vertex gauge at the far end of each slab, and obtains the magnetic bridge moment as a ratio of matrix powers. It certifies zero counts by the inertia of the Hermite–Schur–Cohn Bezoutian matrix rather than by the Schur–Cohn recursion, and it computes the gcd by Euclid's algorithm over \(\mathbb Q\) rather than modulo a prime. For the \(\mathbb Z_2\) control and the S3 control it reproduces \(Z_{\rm s}(1)\) and the first defect coefficient exactly, finds \(\gcd(Z_{\rm s},Z_{\rm d})=1\), brackets every nearest zero inside the R73 annulus, and gives the same counts in \(|z|<1\) and \(|z|<2\): 0, 0 and 0, 0 for \(\mathbb Z_2\); 5, 5 and 10, 10 for S3. The witness rows and seven branch-table rows also agree. (**reproduced**)
3. **The S3 obstruction depends on the normalization.** Divide the commutator slice weight \(1+v[ab\ne ba]\) by a constant \(c\) on every slice of both copies. Then \(Z_{\rm s}(1)^2/Z_{\rm d}(1)\) is unchanged exactly and the defect still vanishes below degree \(m\), but the zeros move. At the R71 control the radius of \(\log(Z_{\rm s}^2/Z_{\rm d})\) is \(0.38739\) at \(c=1\), the normalization of YM-R71 and YM-R73, in which the weight has Haar mean \(3/2\). It is \(1.10112\) at \(c=5/4\), \(1.54828\) at the Haar-centered \(c=3/2\), and \(1.59245\) at \(c=7/5\), the best value scanned. For \(c\ge5/4\) neither polynomial has a zero in \(|z|<1\). Result 1 of YM-R73 is therefore a property of the uncentered mark split, not of \(\kappa\). The \(|z|\le2\) criterion fails at every scanned \(c\). (**reproduced**, exact counts)
4. **Result 3 of YM-R73 (no uniform radius as magnetic weight accumulates) is an artifact of \(c=1\).** On one \(\mathbb Z_2\) square, the slab matrix tends, as \(w\to\infty\), to \((1-z)\Pi_1+zs\,|r\rangle\langle l|\). Here \(s=(\lambda_0/c)^w\), \(\lambda_0\) is the Perron eigenvalue of the one-step transfer, and \(r,l\) are its Perron vectors with \(\langle l,r\rangle=1\). The limit gives \(|z_b|^{-2}=(s-1)^2+4s\sigma^2\) with \(\sigma^2=1-\langle1,r\rangle\langle l,1\rangle\) (derivation in §E4). With \(c=1\), \(s=\lambda_0^w\to\infty\), and the formula reproduces every R73 branch-table entry with \(w\ge12\) to the printed digits. With \(c\approx\lambda_0\), the exact computation gives \(|z_b|=2.25328\) at \(v=9/10\) for \(w=12,24,64\) (closed form \(1/(2\sigma)=2.25329\)), \(2.94155\) at \((2/3,24)\), \(3.84810\) at \((1/2,48)\) and \(5.69114\) at \((1/3,64)\). These radii are uniform in \(w\), exceed \(2\), and the branch points lie on \(\operatorname{Re}z=\tfrac12\), as predicted. (Formula: **conjectured**, a paper derivation; the numbers: **reproduced**)
5. **What remains is an overlap condition, not a width effect.** Over all scalar normalizations \(s>0\), the large-width branch radius is at most \(1/(2\sigma\sqrt{1-\sigma^2})\) when \(\sigma^2<\tfrac12\). It is below \(1\) for every \(s\) when \(\sigma^2\ge\tfrac12\), and it can exceed \(2\) only if \(\sigma^2\le0.0670\). The quantity \(1-\sigma^2\) is the weight of the Haar (mark-free) boundary state in the Perron spectral projection. When the slice weight is split symmetrically between the two ends of the slab, it is \(\langle1,\psi_0\rangle^2\), so \(\sigma\) is YM-R72's operator floor for the constant reference. A volume-uniform zero-free disk for the R71 split therefore needs a volume-uniform lower bound on this overlap, which one does not expect in growing volume. (**conjectured**)
6. **Smaller items.** (a) The note states the two exact signs of \(Z_{\rm s}\) in reverse order. They are \(-\) at \(-789127/2000000\) and \(+\) at \(-3945627/10000000\), because the program prints the signs in the opposite order to the interval endpoints. The sign change stands. (b) The modular-gcd argument is correct, and the code checks the hypothesis \(p\nmid\operatorname{lc}(Z_{\rm s})\). (c) The Schur–Cohn recursion can fail without a zero on the circle. In the R73 `check` run, at \(v=1/3,w=1,m=8\) and \(r=2\), the counts at \(2\pm2^{-20}\) agree, yet the output says "zeros near \(|z|=2\)". The fallback in `count_below` would report a count in \(|z|<r-2^{-20}\) as a count in \(|z|<r\). No committed evidence line uses the fallback. (d) At \(v=0\), \(\tau^2-4\delta\) is a perfect square, and its zeros are crossings of analytic eigenvalues, not branch points. (e) The Result 5 distance from \([0,1]\) is not uniform in the couplings. In the equimodular limit \(u\to1\) at \(v=0\), the zeros of \(Z_{\rm s}\) approach \(z=1\). (f) The draft cites `strips.txt`, which is missing, and keeps a placeholder `STRIPS-TABLE`. (**reproduced** where numerical)

YM-R72 at `70b31fd` (separate section at the end): its Lemmas A and B are correct, and I re-derived them, with two precision remarks. Its "correlated-reference obstruction" is a reduction, not a no-go result. It rests on (i) product references in the two-square numerics, (ii) the open status of strong mixing for the three-dimensional weak-coupling Wilson measure, cited from memory, and (iii) the R71 constant \(\delta_{\rm R71}\). The side-\(2t\) consequence is heuristic, as YM-R72 itself labels it.

### E1. Replay of YM-R73 at `020cc19`

```
cargo build --release --offline --example ym_r73_slab_zeros --target-dir <build>
B=<build>/release/examples/ym_r73_slab_zeros
for mode in control second witness branch s3 second-s3; do $B $mode > $mode.txt; done
cmp each with ledger/evidence/YM-R73/$mode.txt                            # identical (6 of 6)
$B check                                                                   # 602 s
grep -c "zeros near" ledger/evidence/YM-R73/*.txt                         # 0 in every file
```

Decisive line of `check` for finding 6(c):

```
v=1/3 w=1 m=8 r=2: floating roots inside 18 of 32, exact count 18..18 (zeros near |z|=2); nearest ~-0.000000+1.586155i |z|~1.586155
```

The counts at \(2-2^{-20}\) and \(2+2^{-20}\) are both 18, so no zero lies in that annulus; the breakdown is structural (here \(\tau=96+6z^4\), and \(\delta\) contains only even powers).

### E2. Independent recomputation (`ym_r73r_zero_audit`)

Construction (different from both R73 representations): cut configurations \(x\) with uniform Haar weight, one-link step law \(k\), slice weight \(D\) divided by \(c\). For a slab of width \(w\), with \(p_e=|G|\,k^w(x_e,y_e)\) and \(G(x,y)=[(DK)^w](x,y)/(c^wK^w(x,y))\),
\[
A_w(z)(x,y')=\frac1{|X|\,|\Gamma|}\sum_{g\in\Gamma}\prod_e\bigl(1+z(p_e-1)\bigr)\bigl(1+z(G-1)\bigr)\Big|_{y=g\cdot y'},\qquad
Z_{\rm s}=\operatorname{Tr}\prod_bA_{w_b},\ Z_{\rm d}=\operatorname{Tr}\Big(\prod_bA_{w_b}\Big)^2 .
\]
Zero counts: for \(q(z)=p(rz)\) and \(q^*(z)=z^nq(1/z)\), expand \((q^*(z)q^*(\zeta)-q(z)q(\zeta))/(1-z\zeta)=\sum_{i,j<n}H_{ij}z^i\zeta^j\). The recursion is \(H_{ij}=H_{i-1,j-1}+q_{n-i}q_{n-j}-q_iq_j\). If \(H\) is nonsingular, the number of zeros in \(|z|<r\) equals the number of positive eigenvalues of \(H\) (Hermite; from memory, unverified as a citation). The program checks this against eight polynomials with known zeros, including a triple zero, a zero on the circle and a reciprocal pair (`selftest.txt`, all as expected). The inertia comes from fraction-free symmetric elimination with diagonal pivoting, and from rational congruence elimination if no diagonal pivot is available. Nearest moduli are bracketed by two such counts at the rationals of smallest denominator near a floating proposal, with exact bisection as a fallback.

```
cargo build --release --offline --example ym_r73r_zero_audit --target-dir <build>
A=<build>/release/examples/ym_r73r_zero_audit
$A selftest; $A control; $A normalize; $A s3norm; $A witness; $A equimodular; $A branch
```

`control.txt` (135 s), decisive lines:

```
Z2 square u=1/2 v=1/3 widths (2,3,2,2,3): Z_short(1) = 163327169054793252017/149587343098087735296
... | gcd over Q: degree 0 | defect zero below degree 5: true | [z^5] = 11175723008/6731656365763916015625 | kappa(1) = 1.450216e-15
    Z_short  deg  25  ... no zero in |z| <= 3.057568574, 2 zero(s) in |z| < 3.057568807; zeros in |z|<1: 0, |z|<2: 0
    Z_double deg  50  ... no zero in |z| <= 3.040998882, 2 zero(s) in |z| < 3.040999185; zeros in |z|<1: 0, |z|<2: 0
S3 v=1 widths (2,3,2,3,2): Z_short(1) = 3212756570871804481/12173449145352192
... | gcd over Q: degree 0 | defect zero below degree 5: true | [z^5] = 4734578257439990931827/535475251337913969159168 | kappa(1) = 3.934237e-3
    Z_short  deg  15  nearest ~-0.394563-0.000000i  exact: no zero in |z| <= 0.394563084, 1 zero(s) in |z| < 0.394563127; zeros in |z|<1: 5, |z|<2: 5
    Z_double deg  30  nearest ~-0.386756+0.022146i, ...  exact: no zero in |z| <= 0.387389356, 2 zero(s) in |z| < 0.387389397; zeros in |z|<1: 10, |z|<2: 10
    sign of Z_short at -789127/2000000 and -3945627/10000000: - and +; ...
```

Each bracket lies inside the corresponding R73 annulus (\([3.057566,3.057572)\), \([3.040996,3.041002)\), \([0.3945627,0.3945635)\), \([0.3873890,0.3873898)\)). The exact values agree with `ledger/evidence/YM-R73/control.txt` and with the YM-R71 controls quoted there.

### E3. Normalization of the marks (`normalize.txt`, `s3norm.txt`)

Dividing the slice weight by \(c>0\) on every slice of both copies multiplies \(Z_{\rm s}(1)\) by \(c^{-t}\) and \(Z_{\rm d}(1)\) by \(c^{-2t}\), so \(\kappa\) is unchanged. At \(z=0\) every slab kernel is still the constant, so the degree-\(m\) cancellation of R71 also persists. Both facts are checked exactly in every row (`Z_s(1)^2/Z_d(1) identical to c=1: true`; `defect zero below degree 5: true`). The S3 control (widths 2,3,2,3,2):

| \(c\) | radius of \(\log(Z_{\rm s}^2/Z_{\rm d})\) | nearest zero | zeros in \(\lvert z\rvert<1\), \(\lvert z\rvert<2\) (\(Z_{\rm s}\); \(Z_{\rm d}\)) |
|---|---|---|---|
| 1 (R71, R73) | 0.3873894 | \(Z_{\rm d}\): \(-0.3868\pm0.0221i\) | 5, 5; 10, 10 |
| 5/4 | 1.1011187 | \(Z_{\rm d}\): \(-1.0787\pm0.2209i\) | 0, 6; 0, 10 |
| 7/5 | 1.5924494 | \(Z_{\rm d}\): \(0.4977\pm1.5127i\) | 0, 3; 0, 8 |
| 29/20 | 1.5675178 | \(Z_{\rm d}\) | |
| 3/2 (Haar mean) | 1.5482799 | \(Z_{\rm d}\): \(0.7372\pm1.3615i\) | 0, 2; 0, 4 |
| 8/5 | 1.5192410 | \(Z_{\rm d}\) | |
| 2 | 1.4438949 | \(Z_{\rm d}\): \(1.2311\pm0.7545i\) | 0, 4; 0, 6 |

At four equal slabs (`s3norm.txt`; \(\lambda_0\approx1.591173\) is the one-step Perron eigenvalue):

| \(w\) | \(c=1\) | \(c=3/2\) (Haar mean) | \(c=\lambda_0\) |
|---|---|---|---|
| 4 | 0.18501 | 1.53626 | 1.65982 |
| 8 | 0.024846 | 1.06610 | 1.74025 |
| 16 | 0.00059 | 0.54966 | 1.74568 |

The S3 model shows the same large-width picture as §E4. At \(c=1\) the radius falls like \(\lambda_0^{-w}\). Haar centering leaves the residual drift \((\lambda_0/\tfrac32)^w\). At \(c=\lambda_0\) the radius is stable near \(1.746\), with nearest zeros near \(\operatorname{Re}z=\tfrac12\) (\(0.5098\pm1.7761i\) and \(0.5089\pm1.6642i\) at \(w=8\)). By §E4 this corresponds to \(\sigma^2\approx0.082\), which lies between \(0.067\) and \(\tfrac12\). The radius thus stays above one but cannot reach two for any scalar normalization in this limit.

### E4. One square at large width: a closed form

*Derivation.* Suppose the one-link chain mixes, so that \(p_e\to1\) and \(|X|K^w(x,y)\to1\) exponentially. Suppose also that \(DK\) on the gauge-invariant space has a simple dominant eigenvalue \(\lambda_0\), with spectral projection \(|r\rangle\langle l|\) and \(\langle l,r\rangle=1\) in \(L^2(\text{Haar})\). Then, uniformly on compact \(z\)-sets,
\[
A_w(z)\ \to\ A_\infty(z)=(1-z)\,\Pi_1+z\,s\,|r\rangle\langle l|,\qquad s=(\lambda_0/c)^w\ \text{held fixed},
\]
where \(\Pi_1\) projects onto constants. For \(\alpha|a\rangle\langle a|+\beta|r\rangle\langle l|\) with \(\|a\|=1\), the nonzero eigenvalues are those of \(\begin{pmatrix}\alpha&\alpha\langle a,r\rangle\\ \beta\langle l,a\rangle&\beta\end{pmatrix}\). Hence
\[
\tau=1+(s-1)z,\qquad \delta=s\,\sigma^2\,z(1-z),\qquad \sigma^2=1-\langle1,r\rangle\langle l,1\rangle ,
\]
\[
\tau^2-4\delta=\bigl[(s-1)^2+4s\sigma^2\bigr]z^2+\bigl[2(s-1)-4s\sigma^2\bigr]z+1 .
\]
For \(0<\sigma^2<1\) the discriminant of this quadratic is \(-16s^2\sigma^2(1-\sigma^2)<0\), so the zeros form a conjugate pair, with \(|z_b|^{-2}=(s-1)^2+4s\sigma^2\). On the equimodular set \(\tau^2=c'\delta\), \(0<c'\le4\), the same computation gives conjugate pairs with \(|z|^{-2}=(s-1)^2+c's\sigma^2\). This is decreasing in \(c'\), so \(z_b\) is the point of the set nearest \(0\). At \(s=1\) the set is the line \(\operatorname{Re}z=\tfrac12\), \(|\operatorname{Im}z|\ge\tfrac12(\sigma^{-2}-1)^{1/2}\). Minimizing \((s-1)^2+4s\sigma^2\) over \(s>0\) gives \(4\sigma^2(1-\sigma^2)\) at \(s=1-2\sigma^2\) when \(\sigma^2<\tfrac12\). When \(\sigma^2\ge\tfrac12\), the expression \(1+s(s-2+4\sigma^2)\) exceeds \(1\) for every \(s>0\). The bound \(|z_b|\ge2\) is attainable iff \(4\sigma^2(1-\sigma^2)\le\tfrac14\), that is \(\sigma^2\le(1-\sqrt3/2)/2=0.0670\). By Hurwitz's theorem the zeros of the finite-\(w\) discriminant converge to these. GAP: no rate in \(w\) is given and nothing is enclosed.

*One \(\mathbb Z_2\) square, \(u=\tfrac12\).* The one-step flux transfer is \(\begin{pmatrix}(1+v)a&(1+v)b\\(1-v)b&(1-v)a\end{pmatrix}\) with \(a=\tfrac{17}{32},b=\tfrac{15}{32}\). It gives \(\lambda_0=1.0512034\), \(1.0287481\), \(1.0163805\), \(1.0073498\) and \(\sigma^2=0.0492385\), \(0.0288927\), \(0.0168825\), \(0.0077187\) at \(v=9/10,2/3,1/2,1/3\) (computed with `bc`). With \(s=\lambda_0^w\) (that is, \(c=1\)), \(|z_b|=[(s-1)^2+4s\sigma^2]^{-1/2}\) gives

| \((v,w)\) | formula | R73 `branch.txt` |
|---|---|---|
| (9/10, 12) | 0.984296 | 0.98430 |
| (9/10, 64) | 0.0424915 | 0.04249 |
| (2/3, 24) | 0.921564 | 0.92156 |
| (1/2, 48) | 0.805139 | 0.80514 |
| (1/3, 32) | 3.03227 | 3.03227 |
| (1/10, 64) | 14.3473 | 14.3473 |
| (9/10, 8) | 1.36742 | 1.36824 |

All entries with \(w\ge12\) agree to the printed digits; at \(w=8\) the finite-width correction is visible. The exact computation with \(c=\lambda_0\) rounded to \(10^{-6}\) (`normalize.txt`):

```
v=9/10 w=12 ... | c=1: |z_b| in [0.9842997, 0.9842998) ... | c=lambda0: |z_b| in [2.2532807, 2.2532809) (2 zero(s)) ~+0.499987+2.197109i
v=2/3 w=24  ... | c=1: |z_b| in [0.9215643, 0.9215643) ... | c=lambda0: |z_b| in [2.9415474, 2.9415477) (2 zero(s)) ~+0.499984+2.898744i
v=1/2 w=48  ... | c=1: |z_b| in [0.8051387, 0.8051388) ... | c=lambda0: |z_b| in [3.8481014, 3.8481018) (2 zero(s)) ~+0.499679+3.815522i
v=9/10 w=24 ... | c=1: |z_b| in [0.4078377, 0.4078378) ... | c=lambda0: |z_b| in [2.2532823, 2.2532825) (2 zero(s)) ~+0.499951+2.197119i
v=9/10 w=64 ... | c=1: |z_b| in [0.0424915, 0.0424915) ... | c=lambda0: |z_b| in [2.2532642, 2.2532644) (2 zero(s)) ~+0.499869-2.197119i
v=1/3 w=64  ... | c=1: |z_b| in [1.5679214, 1.5679216) ... | c=lambda0: |z_b| in [5.6911436, 5.6911441) (2 zero(s)) ~+0.500439+5.669099i
```

The closed forms \(1/(2\sigma)\) are \(2.253293\), \(2.941550\), \(3.848143\), \(5.691105\). The best scalar normalization at \(v=9/10\) gives \(1/(2\sigma\sqrt{1-\sigma^2})=2.31090\).

*Placement of the slice weight.* R73 includes the left slice in each slab, so \(r\) and \(l\) are the right and left Perron vectors of \(DK\). Moving \(D^{1/2}\) to the other end is a similarity transformation. It leaves \(\kappa\) unchanged, gives \(r=l=\psi_0\), and gives \(\sigma^2_{\rm sym}=1-\langle1,\psi_0\rangle^2\). At \(v=9/10\), \(\sigma^2_{\rm sym}=0.30352\), so \(1/(2\sigma)=0.9076\) and the best scalar normalization gives only \(1.0875\) (hand computation with `bc`). The zero set thus depends on two free choices that do not affect \(\kappa\).

### E5. Witness rows, noncancellation and branch rows (`witness.txt`, `branch.txt`)

The exact Hermite counts of zeros of \(Z_{\rm s}\) in \(|z|<r\) for \(m=1,\ldots\), at \(c=1\), are all nonsingular. They are zero before the first period reported by R73 and positive at it (\((9/10,4)\), \(r=2\): \(0,0,0,0,0,0,0,2\); \((9/10,12)\), \(r=1\): \(0,0,0,0,0,2\); \((1/2,24),(2/3,24)\): \(0,2\); \((9/10,16)\), \(r=1\): \(1\)). For the next three periods the counts stay positive: \((9/10,4)\): \(2,2,2\) at \(m=9,10,11\); \((9/10,12)\): \(2,2,2\) at \(m=7,8,9\); \((1/2,24)\) and \((2/3,24)\): \(2,2,4\) at \(m=3,4,5\); \((9/10,16)\): \(2,3,4\) at \(m=2,3,4\). At \((9/10,12)\), \(m=3\), \(\gcd(Z_{\rm s},Z_{\rm d})\) has degree 0 over \(\mathbb Q\) and \(Z_{\rm d}\) has 2 zeros in \(|z|<1\). This supports "radius below one from \(m=3\)". \(\gcd(\tau,\delta)\) has degree 0, so Lemma (c) of R73 excludes common zeros there. The seven replayed branch rows have \(|z_b|\) inside the R73 values. `branch.txt` also reports \(\gcd(\tau^2-4\delta,(\tau^2-4\delta)')\): degree 0, so the nearest zeros are simple. R73's "from \(m=8\) on" and "from \(m=6\)" are certified for the first period and the next three periods. Beyond that they follow from Lemma (d) only for sufficiently large \(m\).

### E6. Equimodular limits and repeated roots (`equimodular.txt`)

```
u=1/2 v=0 w=2 m=5: ... disc deg 8 with repeated factor of degree 4; ... bracket [4.000000,4.000000) 8 zero(s); Z_short: nearest zero modulus in [3.999996,4.000004)
u=9/10 v=0 w=1 m=8: nu2/nu1 at z=1 = 0.656100; kappa(1) = 6.6343e-2; ... min |zero - 1| = 0.15181
u=99/100 v=0 w=1 m=8: nu2/nu1 at z=1 = 0.960596; kappa(1) = 6.6805e-1; ... min |zero - 1| = 0.09915
u=99/100 v=1/100 w=1 m=8: nu2/nu1 at z=1 = 0.956091; kappa(1) = 6.6206e-1; ... min |zero - 1| = 0.09927
u=99/100 v=1/3 w=1 m=8: nu2/nu1 at z=1 = 0.499395; ... nearest disc zero ~+0.000000+0.874801i ...; Z_short: nearest zero modulus in [0.904657,0.904658)
```

At \(v=0\) the slab matrix has the analytic eigenvalues \(1\) and \((u^wz)^4\). The discriminant is a constant times \((1-u^{4w}z^4)^2\), with four double zeros on \(|z|=u^{-w}\), and the zeros of \(Z_{\rm s}=1+(u^wz)^{4m}\) lie on that circle. As \(u\to1\), \(\nu_2(1)/\nu_1(1)\to1\), \(\kappa(1)\to\log2\), and zeros of \(Z_{\rm s}\) approach \(z=1\). The last row shows that at larger temporal weight \(u=99/100\), which R73 did not scan, the radius falls below one already at \(w=1\). There the electric marks \(\pm u^w\) are of order one.

### E7. Reading of the R73 code at `020cc19`

- `gcd_degree_mod_p` returns `None` when the reduction of \(Z_{\rm s}\) loses its leading coefficient (`x.len() != a.len()`), and otherwise runs Euclid in \(\mathbb F_p\). The deduction in the note is correct: a primitive common factor \(h\in\mathbb Z[z]\) has \(\operatorname{lc}(h)\mid\operatorname{lc}(Z_{\rm s})\) by Gauss's lemma. Preservation of \(\operatorname{lc}(Z_{\rm d})\) is not needed.
- `count_in_disk` implements the Schur–Cohn transform \(Tp=p(0)p-a_np^*\) with the offset bookkeeping \(N(p)=n-N(Tp)\) when \(|p(0)|<|a_n|\). Counts are with multiplicity, so repeated zeros cause no error. A completed count excludes zeros on the circle. A breakdown (\(p(0)^2=a_n^2\) at some step) returns `None`, and finding 6(c) concerns how callers treat it.
- `second_s3` prints `signs {fa} and {fb}` with \(fa\) the value at \(-3945627/10^7\), after printing the interval as `[-789127/2000000, -3945627/10000000]`. That is the origin of finding 6(a).

## Which YM-R73 assertions survive (initial verdict, `020cc19`)

| Item | Status | Change needed |
|---|---|---|
| R1 numbers (radius 0.38739, real zero, counts 5/10, \(\gcd=1\), \(\kappa\)) | survive (reproduced) | State the normalization (\(c=1\), slice weight of Haar mean 3/2). Add that the Haar-centered weight gives radius 1.548, with no zero in \(\lvert z\rvert<1\), at the same \(\kappa\). Withdraw "Obstruction at a YM-R71 control" as a statement about the cover. |
| R1 sign statement | needs correction | Signs are \(-\) at \(-789127/2000000\), \(+\) at \(-3945627/10000000\). |
| R2 Lemma (a)–(d) | survives (proof checked) | Replace "eigenvalue branch points" by "zeros of \(\tau^2-4\delta\)": at \(v=0\) they are double zeros and the eigenvalues are analytic. "Limiting radius \(=\lvert z_b\rvert\)" stays conjectured at finite \(w\); E4 proves the nearest-point property in the large-width limit. |
| R3 numbers (\(\lvert z_b\rvert\) table, witnesses) | survive (reproduced) | none |
| R3 conclusion "no uniform radius as the slab accumulates magnetic weight" | does not survive | The decrease is the scalar drift \(s=\lambda_0^w\). With \(c=\lambda_0\) the radius is uniform in \(w\) and above 2 on one square (E4). Restate it as a property of the \(c=1\) split, or replace it by the overlap condition of finding 5. |
| R4 (spatial size) | torus and S3 numbers survive (`torus.txt`, `s3.txt` replay byte for byte; not recomputed independently) | Supply `strips.txt` or remove the strip claim. Torus and S3 radii are at \(c=1\) and should say so. |
| R5 (positivity on \([0,1]\), \(\kappa\le2r^m\)) | survives at fixed couplings | Add that the distance from \([0,1]\) closes in the equimodular limit \(\nu_2(1)/\nu_1(1)\to1\) (E6). |
| R6 (missing step) | needs change | The large-width boundary of the zero-free region is governed by \(\sigma^2\) (weight of the mark-free state in the vacuum projection) as well as by the gap. Name the overlap condition (\(\sigma^2\le0.067\) for radius 2 in that limit). |
| Labels | mostly appropriate | "Certified" annuli are exact counts, as claimed; add that Schur–Cohn breakdowns are structural for lacunary polynomials. |

## YM-R72 at `70b31fd`: what the correlated-reference obstruction assumes

Read in full at the pin. Replayed: `one_square threshold` reproduces `threshold.txt` byte for byte (sources extracted from `70b31fd` with `git archive`, built with `rustc -O --edition 2021` in a private folder; `ledger/evidence/YM-R73r/replay.txt`), including the crossings at \(\beta=0.705723\), \(2.668530\) and \(7.345388\).

**R1. Lemma A** (rank-one floor \(\|T^w/c-\Pi_h\|\ge r^w/(1+r^w)\)). Re-derived. It assumes (a) \(T=V^{1/2}KV^{1/2}\) self-adjoint and positive on the gauge-invariant space (all \(\rho_n=I_n/I_1>0\) for the Wilson action), and (b) one rank-one reference for the whole slab, with the residual measured on the whole spatial box in operator norm, or in the sup norm of the kernel ratio, which dominates it. Symmetry of the reference is not needed: for an oblique reference \(|g\rangle\langle h|\) with \(\langle h,g\rangle=1\), the same two test vectors give the same bound. The "iff" of Result 2 holds in operator norm. In sup norm only the "only if" direction is shown, because the equality case \(h=\psi_0\) is an operator-norm statement. Lemma A constrains global rank-one residuals, which R71 does not use. R71 needs \(O(\text{volume})\) local marks, each of size at most \(\delta\), so the whole-slab residual is not small.

**R2. Floors as \(w\to\infty\) limits.** The tables report limits. A uniform-in-\(w\) version holds: with \(\cos\phi=\langle h,\psi_0\rangle\) and \(\psi_\perp\) the unit vector of \(\operatorname{span}(h,\psi_0)\) orthogonal to \(\psi_0\), \(\langle\psi_0,(T^w/c-\Pi_h)\psi_\perp\rangle=-\cos\phi\sin\phi\) for every \(w\) and \(c\). Hence every reported operator floor \(\sin\phi\) bounds the residual at every width up to the factor \(\cos\phi\). (re-derived here)

**R3. Lemma B** (an R71-type bound certifies a gap). Re-derived: \(\kappa=-\log\sum_ip_i^2\ge-\log p_0\ge\log(1+r^{m\ell})\). It assumes positivity of \(T\) and a bound for all large \(m\) at a fixed spatial box and width, with \(A\) independent of \(m\). R71's (5) satisfies this at a fixed box, because its mark bound is uniform. The lemma is a statement about the method, not an obstruction to it: a valid R71-type bound proves \(E_1\ge\log2/\ell\) in every volume where it applies.

**R4. The correlated-reference part** (Result 3, §3). This part is a reduction, not a theorem. Route (i), exact re-expansion, is shown to give no pointwise gain. Route (ii) is said to require strong mixing of the three-dimensional SU(2) Wilson measure at \(\mu\approx1.2\)–\(1.8\,\beta\). Its open status is cited from memory, unverified. The numerical obstruction on two squares covers product references \(f(A)g(B)\) only. Pair-factor (correlated) references were not tested, as YM-R72 itself states. So the obstruction to correlated references is conditional on route (ii) being both necessary and open.

**R5. Thresholds.** The comparison constant is R71's sufficient \(\delta_{\rm R71}=1.51\cdot10^{-7}\) (degree bound \(D=256\)). A sharper cluster expansion would raise the threshold toward \(1/(e(D+1))\approx1.4\cdot10^{-3}\) (Kotecký–Preiss type; from memory, unverified). That would move the one-square \(\beta\) threshold \(0.7057\). It would not change the two-square floors \(0.039\)–\(0.048\) or the verdict.

**R6. Side \(2t\).** The bond-factor multiplication \(0.9984^{N_b}\) is a heuristic, labeled conjectured in YM-R72; nothing in the note bounds torus marks by the toy floors. This survives as stated.

**R7. Relation to YM-R73.** Result 4 (E0.5) identifies the large-width zero-free radius of the R71 mark split with a function of \(\sigma\). In the symmetric convention \(\sigma\) is exactly YM-R72's operator floor for \(h=1\). For one SU(2) square at \(\lambda=\beta=4\), YM-R72 reports that floor as \(0.761\), so \(\sigma^2=0.58>\tfrac12\). If the formula of E4 is transferred to SU(2) in that convention, no scalar normalization would give a large-width radius of one or more. This transfer is **conjectured**: SU(2) was not computed here, and R73's left-included convention would give a different \(\sigma\).

**Verdict on YM-R72:** `accept` for Lemmas A and B and the algebra of §1. Wording changes: (1) state that the "iff" is in operator norm; (2) state the uniform-in-\(w\) bound R2 or say that the floors are limits; (3) in the Result, call the correlated-reference statement a reduction conditional on route (ii).

## Review of the YM-R73 author diff `020cc19..4872b31` (read after the initial verdict)

The branch gained one commit after the pin, `4872b31` ("YM-R73 correction: 1x2 strip radius at v=9/10, w=12, m=4"). I read it only after the initial verdict above was committed (`a35a1ed`).

**D1. Program.** The floating root finder gains Smith's complex division and Newton-polygon starting points, and every scan line gains a guard that compares the floating roots with the exact counts in \(|z|<1\) and \(|z|<2\). There is a new mode `bracket` and a case selector for `strips`. The exact parts (`circle`, `count_in_disk`, `gcd_degree_mod_p`, the slab constructions) are unchanged. This is an improvement; accept.

**D2. Evidence.** I compared the files with conjugate signs normalized. `torus.txt` and `witness.txt` change only in the order of conjugate roots, and `branch.txt` also in the sign of printed zero real parts. In `s3.txt` two uncertified floating radii at \(m=8\) move: \((v,w)=(1/3,3)\) from \(1.5419661\) to \(1.5426671\), and \((1,2)\) from \(0.7137665\) to \(0.7142883\). The note's S3 table still prints the old values \(1.5420\) and \(0.7138\). The exact disk counts in \(|z|<1\) and \(|z|<2\) of these rows are identical in both files, so the table's counts stand. My exact bracket of the two radii (`ym_r73r_zero_audit s3m8`, degree 48) had not finished when this section was committed. GAP: which of the two floating values is right is open here.

**D3. Note.**
- Result 1 now says that the S3 control lies outside the small-mark hypothesis of R71 (electric marks up to \(5/4\), square marks up to \(7\)). This is true and helpful. It does not state the normalization dependence of E0.3, so that change request stands.
- Lemma (d) is restated without the degree hypothesis and proved by Hurwitz's theorem. This is correct: every zero of the locally uniform limit is a limit of zeros.
- Result 3 now reads "first has zeros at \(m=8\)" and "stays below one for all large \(m\)". This fixes the wording point of E5, and my counts for the next three periods agree. The conclusion "no uniform radius as the slab accumulates magnetic weight" is unchanged, so E0.4 stands.
- The `STRIPS-TABLE` placeholder is replaced by a table with evidence `strips-a/b/c.txt`, all at \(c=1\). The \(1\times2\) correction rests on exact counts that the new `bracket` mode recomputes (`bracket.txt`). \(Z_{\rm d}\) has 0 zeros in \(|z|<437/512\) and 2 in \(|z|<219/256\). \(Z_{\rm s}\) has 0 in \(|z|<0.883998\) and 2 in \(|z|<89/100\). The modular gcd has degree 0. The finer radii \(448089/524288\) and \(224045/262144\) are marked provisional and are absent from `bracket.txt`; the note should either add them or quote only \([437/512,219/256)\). I did not recompute the strips: two plaquettes sharing a link need joint bridge moments, and my program handles one plaquette.
- Result 4 still asserts that "the radius decreases with the spatial graph" without naming the normalization. No normalization test exists for strips or the torus.
- The sign-order sentence (E0.6(a)) and Result 6 are unchanged.

**Verdict on the author diff at `4872b31`:** `changes`. Requested: (1) the normalization statement of E0.3–E0.5 in Results 1, 3, 4 and 6; (2) the corrected sign order; (3) the stale S3 \(m=8\) entries; (4) either complete or drop the provisional finer radii of the \(1\times2\) correction.

## Review of the final YM-R73 commit `d54fe1c` (`020cc19..d54fe1c`)

`d54fe1c` changes only the note and `bracket.txt`.

- **F1.** The finer \(1\times2\) bracket is now recounted in `bracket.txt`: \(Z_{\rm d}\) has 0 zeros in \(|z|<448089/524288\) and 2 in \(|z|<224045/262144\). With the modular gcd of degree 0 and \(Z_{\rm s}\) zero-free below \(0.883998\), the radius at \((9/10,12,4)\) on the \(1\times2\) strip is a conjugate pair of zeros of \(Z_{\rm d}\) with modulus in \([448089/524288,224045/262144)\). This satisfies request (4). I did not recount it with my own program, which handles one plaquette only.
- **F2.** Result 4 is restated with the strip numbers \(1.0103, 0.88222, 0.82147\) at \((9/10,12,2)\) and drops "S3 radius 1.54 at \(v=1/3\)". All of these are radii for \(c=1\). The sentence "at fixed slab data the radius decreases with the spatial graph" still does not name the normalization.
- **F3.** The note adds a Resume section that lists "the unshifted magnetic normalization" as future work. Results 1, 3 and 6 still do not state that the radius depends on a scalar normalization that leaves \(\kappa\) unchanged (E0.3–E0.5). Request (1) stands.
- **F4.** The sign-order sentence (line 60 at `d54fe1c`) is unchanged. Request (2) stands.
- **F5. New: the two S3 entries at \(m=8\) are wrong in the third or fourth digit in both versions.** Exact Hermite brackets (`ledger/evidence/YM-R73r/s3m8.txt`, 1473 s; degree 48) give the following.
  - \((v,w)=(1/3,3)\): no zero of \(Z_{\rm d}\) in \(|z|\le1.543399514\), and 2 zeros in \(|z|<1.543399558\). \(Z_{\rm s}\) is zero-free up to \(1.548566715\). The radius is therefore \(1.54340\), against the note's \(1.5420\) and the later floating value \(1.5427\).
  - \((1,2)\): the radius is \(0.714533\) (\(Z_{\rm d}\); \(Z_{\rm s}\) zero-free to \(0.716722\)), against \(0.7138\) and \(0.7143\).

  Both rows are marked "not certified" in `s3.txt`, but the note's table presents them as values. The disk counts in \(|z|<1\) and \(|z|<2\) agree in all three computations. My own floating roots for these degree-48 polynomials were also unreliable: the exact counts exclude the floating candidate \(-1.465\) of \(Z_{\rm d}\). This explains why the fast path failed and exact bisection was needed. Request (3) stands, with the exact values.

**Verdict on the final author diff `d54fe1c`:** `changes`. Requests (1)–(3) stand; (4) is met.

## Comparison with the PI's ARM work and YM-R74m (read after `a35a1ed`)

Material read: the executor's summary of the PI's 15:52 note (I did not open the PI queue file); YM-R74m at `2ff69f9` (`notes/YM-R74m-haar-centering.md`, `ledger/evidence/YM-R74m/s3.tsv`); the tracker comments on items 42 and 13 that cite them. The PI and YM-R74m use an independent method: a Cayley transform with integer Routh rows in Python, on a different machine for the PI. Mine is Hermite inertia in Rust.

- **C1. S3 normalization (my E0.3): confirmed independently.** The PI's bracket for the doubled polynomial of the five-slab control at the Haar mean \(c=3/2\) is \([50733/32768,3171/2048]=[1.548248,1.548340]\). It contains my bracket \([1.5482799,1.5482801]\) (`normalize.txt`). The short polynomial also agrees: YM-R74m gives \([26793/16384,53589/32768]\) and I give \([1.6353921,1.6353923]\). At \(c=1\), YM-R74m gives \([12693/32768,1587/4096]\ni0.3873894\) and \([12927/32768,6465/16384]\ni0.3945631\) with multiplicity one. The counts agree in every row: 5/10 → 0/0 in \(|z|<1\), and 5/10 → 2/4 in \(|z|<2\). The exact invariance of the physical ratio is confirmed by both. On the other two YM-R74m schedules, \(2^6\) and \(3^4\), my `segment.txt` reproduces the counts and brackets that had finished when this was written (for example, \(2^6\), \(c=1\), short: \([0.718232,0.718248)\) against \([23535/32768,11769/16384]\)).
- **C2. Disks about the physical segment.** YM-R74m and the PI report \(D(\tfrac12,\tfrac34)\) and \(D(\tfrac12,\tfrac{33}{64})\) zero-free for all twelve S3 polynomials, including the original marking. My shifted Hermite counts give 0 in both disks for each row completed in `segment.txt`. The distances from \(\tfrac12\) agree: \(0.89437\)–\(0.89474\) against YM-R74m's \([29313/32768,7329/8192]\), and \(0.88690\)–\(0.88722\) against \([3633/4096,29067/32768]\). This confirms the reading of R73 Result 5 and of my E0.6(e): at fixed couplings the obstruction concerns the disk about \(0\), not a neighborhood of \([0,1]\).
- **C3. Large width and the overlap condition (my E0.4–E0.5): not tested by the PI or YM-R74m.** These stand on my computation alone: the closed form reproduces R73's branch table, and at \(c=\lambda_0\) the radius is \(2.25328\) uniformly in \(w\). There is no disagreement. YM-R74m tests width 2 only, where the rank-two limit does not apply.
- **C4. The \(2\times2\) torus under local normalizations (YM-R74m).** The single-face mean, the local RMS and the exact slice Haar mean \(1+v^F\) all leave zeros inside the unit disk. This is consistent with my E0.5, which says that scalar normalization removes the drift but not the mismatch between the mark-free boundary state and the vacuum. YM-R74m did not test the Perron normalization \(c^F=\lambda_0\) (the transfer eigenvalue, not the Haar mean), and its note says the tested families do not exhaust positive normalizations. I did not compute the torus. The torus claim and my one-square claim are about different normalizations and widths, so they do not conflict.
- **C5. Disagreements: none on any number.** One difference of emphasis: YM-R74m calls Haar centering a restoration of convergence at \(z=1\) on the S3 schedules. By E0.4–E0.5 and the S3 large-width rows (\(c=3/2\) gives \(1.066\) at \(w=8\) and \(0.550\) at \(w=16\)), Haar centering alone does not survive large widths. Only the Perron normalization does, at \(1.746\). The YM-R74m statement is correct for the fixed schedules it tests.

**Which of my initial findings survive.** E0.1 and E0.2 survive, and the five-slab control numbers are also confirmed by YM-R74m. E0.3 survives and is confirmed independently by the PI's ARM work and YM-R74m. E0.4 and E0.5 survive; others neither confirmed nor contradicted them. Of E0.6, items (a)–(e) survive, and (f) is resolved by the author (`strips-a/b/c.txt`). The YM-R72 verdict is unchanged. New since the initial verdict: F5, the exact S3 \(m=8\) radii.

## Not done / not checked

- R73's author diff was reviewed by reading and by comparing evidence; the new strip outputs were not replayed.
- The \(2\times2\) torus was not recomputed independently. The program handles one-plaquette models only, because the torus needs joint moments of four plaquette marks. The R73 torus output replays byte for byte. No normalization test was run on the torus.
- No interval enclosure of floating roots; locations are descriptive. The large-width formula has no error bound in \(w\).
- SU(2) was not computed; no growing-volume computation of \(\sigma^2\).
- Of the YM-R72 programs only `one_square threshold` and the two-square truncation run were replayed; the grid runs `one-square-G128/G256` were not.
- Normalizations other than one scalar per slice (per-mark constants, electric rescaling, placement of the slice weight) were analyzed only in the large-width limit by hand.
- `segment.txt` was still running at the final commit. The committed copy holds the rows finished by then: the five-slab schedule at both \(c\), and the first \(2^6\) row. The remaining \(2^6\) and \(3^4\) rows of YM-R74m were not reproduced.
- The YM-R74m torus computations and the PI's ARM outputs were not replayed. They were compared only through their published brackets.
- The program runs on desktop CPU only. Process times were up to 25 min per mode (`s3m8`). Time stamps: computations through 16:27 UTC on 2026-12-06; the commits on 2026-12-07 from 02:51 UTC, after the day window.

## Questions for the strategist

1. Since the zeros in \(z\) depend on free choices that leave \(\kappa\) unchanged (scalar normalization, placement of the slice weight), should future zero tests report the supremum of the radius over a stated family of normalizations rather than a single split?
2. The large-width analysis reduces a uniform radius above one to \(\sigma^2<\tfrac12\), the weight of the mark-free boundary state in the vacuum projection. Is a growing-volume computation of \(\sigma^2\) in the \(\mathbb Z_2\) gauge model (dual representation on \(L\times L\) tori) worth a packet? It would decide R73's Question 1 for this split independently of the normalization.
