# YM-SEED71qd. Six real readings capture a late transverse patch

## Result

Use the actual one-bit restoration in SEED71f and the original terminal patch of SEED71qb. Here \(s\ge\beta\), \(2\le k\le s/2\), \(r=\lfloor c_0\beta^{1/3}\rfloor\), \(\delta=\beta^{-1/2}\), and \(\ell=\log(2r)\), with \(c_0\) sufficiently small and \(\beta\) sufficiently large. The N active links are on \(t=2s\) in directions a,b perpendicular to j, with transverse spatial coordinates in \([s/4,3s/4]\) and j coordinates in d consecutive levels in \(1,\ldots,k-1\). Their tails have maximum-distance diameter \(D_0-2\le r/\ell\). Let h be the true history immediately before these last links V, and \(A=S\) or the fixed sign decoder T.

In the pinned root frame of SEED71qb §1 use
\[
 L_e=g_xU_e g_y^{-1},\qquad
 X_e=\frac{2\operatorname{Im}L_e}{\delta(1+\operatorname{Re}L_e)}.
\]
Read just the three-vector sum of X in each active orientation. Call the resulting at most six real numbers C. I obtain
\[
 \boxed{\displaystyle
 E\left(E[A\mid h,V]-E[A\mid h,C]\right)^2
 \ \le\ 2I(A;V\mid h,C)
 \ \le\ C_1 d^2 N D_0^2\ell^2/r^3 .}                              \tag{1}
\]
For a full square of both orientations with side m at one j level, the upper bound is \(O(m^4\ell^2/r^3)\). It tends to zero through \(m=o(r^{3/4}/\sqrt{\ell})\), for example at \(m=\lfloor\beta^{1/5}\rfloor\). The bound on the entire patch in SEED71qb (1) at this example grows with the coupling.

C is an additional intermediate reading computed from the patch, with **its own signed gain**. For every order within the patch the sum of the original centered row gains equals
\[
 E\left(E[A\mid h,C]-E[A\mid h]\right)^2
       +E\left(E[A\mid h,V]-E[A\mid h,C]\right)^2 .               \tag{2}
\]
This is projection orthogonality between the same two endpoints, even though the filtration with C can differ from the one used to reveal the links.

## Labels

**Conjectured** pending independent review. **Source-claims** for the Wilson score and chart estimates, conditional observation identity and patch geometry. The PI checked the projection and the two-center Hessian sum. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED69-common-frame SEED71q-stereographic SEED71qb-dense SEED71qc-signed-interpolation
do
    git show b8c5f3765:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. A common component drops out exactly

Write \(D,B,\rho,M,Z\) for the actual matrix, shift, chart density, chart derivative and Wilson score of SEED71qb. Let
\[
 Y=D^{1/2}(X-D^{-1}B),\qquad
 R_0=DX-B+\nabla\log\rho(X)-M^{-\mathsf T}Z .
\]
In this formula X includes all active entries, and \(D\) includes the three colors. The subspace U of arrays constant separately on each active orientation has dimension at most six. Put \(L=D^{-1/2}U\). Given h the projection \(P_LY\) and C determine each other because
\[
          \langle D^{-1/2}u,Y\rangle=\langle u,X-D^{-1}B\rangle
                    \qquad(u\in U).
\]
By SEED71qb (6), the relative score of Y given \(h,A\) against standard normal is the conditional mean of \(D^{-1/2}R_0\) given \(h,A,Y\). In the complementary directions this identity still holds after fixing \(P_LY\), as in SEED71qc §2. The common Gaussian has independent orthogonal projections. Applying Gaussian logarithmic Sobolev on \(L^\perp\), averaging over \(h,C,A\) and dropping the divergence of the mixture to the same reference gives
\[
 2 I(A;V\mid h,C)\le E\|P_{L^\perp} D^{-1/2} R_0\|^2
 \le C_2 d^2 E\|R_0-W\|^2                                        \tag{3}
\]
for **any** square-integrable random array W in U. Indeed the projection kills its transformed value pointwise and SEED71qb (4) bounds the inverse. The Gaussian score identity and integrability hold before this subtraction. Binary Pinsker gives the first inequality of (1).

Choose a representative active link in each orientation and copy its \(R_0\) entry throughout the orientation to form W. It remains to prove for e and f of the same orientation
\[
                      \|R_{0,e}-R_{0,f}\|_2
                            \le C_3 D_0\ell\,r^{-3/2}.             \tag{4}
\]
Probability norms here and below are at the original Wilson law, with all history readings averaged under that law. Below, C multiplying a numerical bound denotes an absolute constant that may change from line to line.

### 2. Differences of the harmonic extensions

Use the same smooth cutoff profile translated to each tail in SEED71qb §2. Put \(b=a_e-a_f\), the difference of the unit cochains, and \(K=d_1^*d_1\). Define
\[
 t_x=1+\min(|x-x_e|_\infty,|x-x_f|_\infty),\qquad
 \eta_t=\min(1,D_0/t).
\]
Inside the support \(t_x\le C r\) the amplitude is at most \(C t_x^{-3}\eta_{t_x}\). First differences within either side cost at most \(C t_x^{-4}\eta_{t_x}\). At an interface use the amplitude bound. Indeed for \(t_x\ge4D_0\) telescope in tangential translation between e and f. An extra tangential difference gains one inverse distance in the dyadic Fourier proof of SEED71q §2, since it multiplies the symbols by another \(q_i\) or its conjugate. The same gain holds on the cutoff shell by the smooth profile. At smaller distances use the separate bounds.

There are \(O(t^4)\) cells in each dyadic shell \(t\le t_x<2t\), of which at most \(O(t^3)\) meet the interface. Thus
\[
 \sum |b|\le C D_0\ell,\qquad
 \sum_p |(d_1 b)(p)|(D_0+t_{x_p})\le C D_0\ell .                  \tag{5}
\]
In fact the first sum costs \(Ct\eta_t\) per shell, the second \(C(D_0+t)\eta_t\).

On the free off-plane links the two infinite extensions are harmonic. Their cutoff commutators are translates of the same array. A first tangential difference of this array costs \(C r^{-6}\) in the bulk and \(C r^{-5}\) at the interface. For the bulk use one cutoff difference times a first cochain difference and two cutoff differences times the amplitude, then difference these products once more, using profile differences through order three. At the interface start with one cutoff difference times the amplitude, allowing the normal jump. All translates stay at distance of order r from the centers. Consequently
\[
                     \sum_{\rm free,\ off\ plane}|Kb|
                           \le C D_0/r^2.                         \tag{6}
\]
All active plane stencils remain in both plateaus.

Write \(A'_l=\delta^{-1}\operatorname{Im}L_l\) and \(F(p)\) for the scaled framed imaginary face. In the common tree the edge chords at scale t have fourth norm at most \(C\delta\sqrt{D_0+t}\) by SEED71qb (2). Expanding the four edges to first order and using (5) gives
\[
      \|F(d_1 b)-\langle Kb,A'\rangle\|_2\le C\delta D_0\ell .
\]
By (6) the free off-plane part of this pairing has second norm at most \(C D_0 r^{-3/2}\). The rest is exactly the e minus f row of \(D A'-B\), interpreting the product as restricted to active entries.

### 3. Signed rotation error for the difference

In each tested component \(F(d_1 b)-(Z_e-Z_f)\) is a bounded sum of groups of the form \(\sum_i b_i Y_i F_c(p_i)\) as in SEED71qb §3. Here \(x_i\) is the face base, c a fixed color, \(t_i=t_{x_i}\), \(Y_i\) a difference of rotation entries, and \(b_i\) signed edge coefficients of b with bounded multiplicity per base. The prefix uses at most four framed edges. We have
\[
 |b_i|\le C t_i^{-3}\eta_{t_i},\qquad
 \|Y_i\|_4\le C\delta\sqrt{D_0+t_i},\qquad
 |b_i|\sqrt{D_0+t_i}\le C\sqrt{D_0}\, t_i^{-3}.
\]
Use the unrestricted point scores \(Z'_i\) at \(J=128r\) with this common tree and color, exactly as in SEED71qb §3. Replacing \(F_c(p_i)\) by \(Z'_i\) costs \(C/\sqrt J\) per entry in fourth norm by SEED69 (15). Since \(D_0+t_i\le C J\), the total second-norm error is at most \(C\delta D_0\ell\) by (5).

Set \(W'=\sum_i b_iY_i Z'_i\) and denote the auxiliary scaled derivatives by \(\partial_i\). Use the deterministic bounds from SEED69 (12)–(14). In particular
\[
 |\partial_iY_i|\le C\delta,\qquad
 \sum_i |b_i|\sqrt{D_0+t_i}\,|\partial_iY_j|\le C\delta\sqrt{D_0}.
\]
For the second estimate, \(t_i^{-3}\) is bounded by the sum of two translated inverse cubes. Each convolves against the potential majorant to an inverse square, summable uniformly along each of the four coordinate runs in a differentiated frame.

The parallel action Hessian gives \(|\partial_i Z_j'|\le C(1+|x_i-x_j|)^{-2}\). Here we need
\[
        \sum_{i,j}t_i^{-3}t_j^{-3}(1+|x_i-x_j|)^{-2}\le C\ell .    \tag{7}
\]
In four dimensions convolving one inverse cube with the inverse square gives at most an inverse first power. For center separation h this follows by summing in balls of radius \(h/2\) about each singularity and then on the remaining region of size \(O(h)\) and the exterior dyadic shells, using bounded weights at \(h\le2\). For the last sum use Hölder with powers \(4/3,4\) on the inverse cube and the inverse first power truncated to a box of diameter \(O(r)\). Each fourth-power reciprocal sum is \(O(\ell)\), also for distinct centers. This proves (7).

Integrate \(Z'_i\) against \(Y_i W'\) under the full original Wilson law. The derivative on \(Y_i\) costs \(C\delta D_0\ell\|W'\|_2\). On \(Y_j\) use \(\|Y_i Z'_j\|_1\le C\delta\sqrt{D_0+t_i}\) and the run estimate. On \(Z'_j\) use the two rotation moments and (7). In total
\[
      E(W')^2\le C\delta D_0\ell\|W'\|_2
                  + C\delta^2 D_0^{3/2}\ell+C\delta^2D_0\ell .
\]
This proves \(\|W'\|_2\le C\delta D_0\ell\). These auxiliary derivatives can move observed links. Only the main score in (3) is differentiated with the original observations fixed.

### 4. Chart terms and conclusion

The full tangential reaction symbol in SEED71qb §2 has uniformly summable spatial rows. Its plane part is a finite stencil. The remaining symbol \(2(1-\alpha)(I-qq^*/\lambda)\) has shell derivatives of order m bounded by \(C_m |k|^{1-m}\) near frequency zero. The same dyadic integration by parts as in §2 gives inverse fourth-power decay in the three plane coordinates. Restriction to active columns preserves the absolute row bound.

Consequently \(\|(D(X-A'))_e\|_2\le C\delta^2 D_0^{3/2}\) by the chart and pole bounds of SEED71qb §4. The inverse chart distortion against the score has second norm at most \(C\delta\sqrt{D_0}\) and the Haar term costs \(C\delta\) per row there. These three bounds also apply with f in place of e. Combining with §§2–3, using \(\delta\le C r^{-3/2}\), proves (4) and hence (1).

## Not done / not checked

**GAP:** The first term of (2) remains open, along with the gains before h. The readings use the same anchored root paths and nonlinear chart in every summand. Replacing them by raw quaternion sums, or revealing them at the initial cut with missing frame links, is outside the argument. The limits are those of SEED71qb, with the physical side fixed on the running family before the outer returns. No full sign or continuum gap follows.

## Resume here

For the common component examine the free annular residual in (6) for one cochain. Its divergence can be returned through plane tree links with zero framed imaginary part. A translated dyadic frame average could then estimate this closed pairing directly.
