# YM-SEED71p. Averaging spatial frames pays the intermediate spectral interval

## Result

Keep the raw corrected collar of SEED71n, the actual history \(\mathcal H_0=\sigma(O,B)\) and the one-bit geometry of SEED71oa. Let \(H\ge1\) be fixed, \(R=n-1,\ 1\le n\le\beta^{1/15},\ s\ge\beta\), with sufficiently large \(\beta\). Write
\[
 Y=\frac{\beta}{2}\sum_{\sigma}
 \langle F_\sigma,(f-f_R)(D_U)F_\sigma\rangle,\qquad
 L=-\log E_{\lambda_{f_R}}[e^{-Y}\mid\mathcal H_0].
\]
Here \(F_\sigma\) is the imaginary part of the bottom spatial plaquette with zero on missing faces. The Dirichlet operator \(D_U\) uses the same bottom links. With true Wilson outer expectation I obtain
\[
 \boxed{\begin{split}
 0\le\frac{E L}{s^3}
 &\le \frac{E E_{\lambda_{f_R}}[Y\mid\mathcal H_0]}{s^3}\\
 &\le C_H\left(n^{-1/2}
        +n^{3/4}\beta^{-1/14}\log^2(2\beta)
        +n^{43/4}\beta^{-1/2}
        +n^{11/4}\beta^{3/2}/s\right).
 \end{split}}                                                     \tag{1}
\]
For example \(n=\lfloor\beta^{2/45}\rfloor,\ s\ge\beta^{74/45}\) give \(O_H(\beta^{-1/45})\). This is the full omitted first moment and a one-sided conditional log estimate per site. The reference is evaluated on the original histories, without changing the pin distribution. Its signed comparison to the original experiment is still open.

The main step is an ordinary Wilson estimate. On a spatial cube of side b through \(\beta^{2/7}\), transport scaled face curvatures to the lower corner along coordinate paths. The second norm of a rectangular average with denominator \(b^3\) is at most \(C\log(2b)/b\). We average auxiliary paths as quaternions and keep their squared norms as weights. The error from the weights uses the higher moments of the entire original average.

## Labels

**Conjectured** pending independent review. **Source-claims** for R549 §2, SEED5, SEED60, SEED69, SEED71n, SEED71oa and SEED71ob. The PI suggested targeting the ordinary term in SEED71oa and checked the frame weights and grouped path costs. Two author-side readers examined the local arguments at a smaller power. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R549-native-coarse-reduction SEED5-middle SEED60-rotation SEED69-common-frame SEED71n-compensation SEED71oa-low-modes SEED71ob-holonomy
do
    git show d16dfda05:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Ordinary high moments in one frame

Work on the original pure SU(2) Wilson field on the \(4s,8s,8s,8s\) torus, with cost \(1-\operatorname{Re}U_p\) in unit quaternions and \(\delta=\beta^{-1/2}\). In the spatial plane at time \(2s+1\), choose a root o and the SEED69 signed coordinate paths \(g_x\) from o. For a positive spatial edge e from x to y and a fixed positive spatial face orientation write
\[
 L_e=g_x U_e^{\rm ext}g_y^{-1},\qquad
 L_p=\prod_{\partial p}L_e^{\pm1},\qquad
 F(p)=\delta^{-1}\operatorname{Im}L_p .
\]
The ordered plaquette starts at its positive base. These variables are on the ordinary exterior plane. The letter U without a superscript in the bottom problem will continue to mean the bottom links.

Take \(b\le\beta^{2/7}\) dyadic and a rectangular set of bases inside \(o+[0,b-1]^3\), allowing the empty set. Let \(h_p=b^{-3}\) on those faces and zero elsewhere, and put \(D_b=\sum h_p F(p)\). In probability norm,
\[
                \|D_b\|_{64}\le C(b^{-3/2}+\beta^{-1/6}).           \tag{2}
\]
For this step any subset works. Use \(J=\lfloor c\beta^{1/3}\rfloor\) with \(64J^3\le\beta\) and \(r=\lfloor 2^{-20}J\rfloor\). As in SEED71oa §1, SEED69 (15) starts at each displaced face and uses the same root until the recursion ends. The extra displacement \(b+1=o(J)\) leaves all the supports within J, since the subsequent displacements sum to at most \(3\sum_l\lfloor2^{-20-l}J\rfloor\) plus the incident-edge margin. With fixed initial order 64 that proof gives for each unit basis color i
\[
 Y_i=i\cdot D_b=Z_{a,i}+B_i,\quad
 a=\sum_p h_p v(p,r),\qquad \|B_i\|_{64}\le C J^{-1/2}.
\]
Here v and the scaled score and derivative are those of SEED69 (5)–(6). The inverse cube is square summable and \(\|a\|_\infty\le C\). The curl projection plus the cutoff tail gives
\(\|d_1 a\|_{\ell^2}\le b^{-3/2}+Cr^{-2}\) by SEED71oa §1. In \(\partial_{a,i}Y_i\) the change of base frame rotates about i and drops out of the i component. Replacing the four framed links in the direct insertions by identity gives \(\langle h,d_1a\rangle\). By SEED69 (4) this replacement costs \(C\delta\sqrt J\) in order 32, using the bounded cochain and \(\sum |h_p|\le1\). Thus
\[
 \|\partial_{a,i}Y_i\|_{32}\le C(b^{-3}+J^{-1}).
\]
Integrate \(Z_{a,i}\) against \(Y_i^{63}\) once. For \(v=\|Y_i\|_{64}\) this gives
\(v^{64}\le C J^{-1/2}v^{63}+63 C(b^{-3}+J^{-1})v^{62}\).
This proves (2) after summing the three components. All these operations precede any conditioning.

### 2. Auxiliary paths and their average

For an ordinary spatial rectangle of integral sides \(l_1,l_2\le 4b+4\), the holonomy satisfies
\[
              \|U_\square-1\|_2\le C\delta\sqrt{l_1 l_2}.          \tag{3}
\]
Indeed SEED5 (7) gives the site-reflection doubling proof in each axis, starting at \(E(1-\operatorname{Re}U_p)\le13/\beta\). For dyadic sides this bounds the squared chord by \(26 l_1 l_2/\beta\) in expectation. For arbitrary sides partition both into distinct powers of two. Each rectangular cut expresses the whole loop as a product of transported subloops. The sum of square roots of the pieces along an axis is at most a constant times the square root of its length. Apply Minkowski to the grid. The rectangles fit inside the half periods. Signs, translations and conjugations preserve the chord bound.

In particular merging two successive coordinate paths with runs of lengths at most \(l_1,l_2\), respectively, into a single coordinate path costs \(C\delta\sqrt{l_1 l_2}\) in second norm. Exchange out-of-order runs by boundedly many rectangles, then cancel immediate retracings.

On the vertices of \(o+[0,b]^3\) take a random shifted dyadic grid from unit cells through side b. One shift uniform modulo b in each axis, reduced modulo every smaller power of two, gives nested cells. Intersect with the vertex box, using the coordinatewise minimum as the anchor of each nonempty cell. Add a common top parent with anchor o. At a vertex x let \(q_x^\omega\) be path transport through the successive anchors down to x, each segment using coordinate order. Use this same shift for all vertices. The auxiliary expectation is a finite deterministic average of paths for every field. In canonical coordinates set
\[
  Q_x=E_\omega q_x^\omega g_x^{-1},\qquad
  Y_e=Q_x L_e-Q_y,\qquad |Q_x|\le1 .
\]
Then
\[
 \|Y_e\|_2\le C\delta\log(2b),\qquad
    0\le 1-|Q_x|^2\le1,\qquad E(1-|Q_x|^2)\le C\delta^2 b^2.      \tag{4}
\]
For fixed shift, compress the descending path starting at the finest scales. At side t, joining the segment to the child with the compressed child path costs \(C\delta t\) by (3). The geometric sum up to b, including the top parent, shows \(\|q_x^\omega-g_x\|_2\le C\delta b\). The variance of \(q_x^\omega\) in the auxiliary average is \(1-|Q_x|^2\), bounded by its mean squared distance from \(g_x\). This proves the last bound.

For adjacent x,y let t be the largest dyadic side at which they belong to different cells. The event has probability at most \(1/t\), since the grid separates that edge at side t with probability \(1/t\). The paths agree up to the anchor of their common parent (or o). Compress each remaining route from there, including the one-edge extension from x to y on the first route. Both now have the same coordinate path, with total second-norm error \(C\delta t\) for that shift. Multiply back by the common transports. Minkowski over shifts proves the first estimate in (4). Averaging before squaring is important here.

### 3. A weighted circulation identity

Put \(A_e=\overline Q_{\mathrm{tail}(e)}Y_e\) on positive edges. For the face p starting at x we have the pointwise estimate
\[
 \left||Q_x|^2(L_p-1)-\sum_{e\in\partial p}\epsilon_e A_e\right|
 \le C\left(\sum_{e\in p}|Y_e|\right)
              \left(\sum_{e\in p}|Y_e|+\sum_{e\in p}|1-L_e|\right). \tag{5}
\]
In \(Q_x L_p-Q_x\), telescope the four differences \(Y_e\) with the suffix transports on their right. A reverse traversal instead gives \(-Y_e L_e^{-1}\) times its suffix. Multiply the identity on the left by \(\overline Q_x\). Replacing each right multiplier by one costs at most the sum of the four chords times \(|Y_e|\). To replace \(\overline Q_x\) by the conjugate at the positive tail, walk along the plaquette and use
\(|Q_v-Q_w|\le |Y_{vw}|+|1-L_{vw}|\) on each positive edge. This proves (5), including at zeros of the auxiliary frame.

Take imaginary parts, multiply by \(h_p/\delta\), and sum. The cochain term cancels except on \(O(b^2)\) boundary edges, by the rectangular mask. Its second norm is at most \(C\log(2b)/b\) by (4). For the mixed term on the right of (5) use \(|Y_e|\le2\), hence \(\|Y_e\|_{64/31}\le C(\delta\log(2b))^{31/32}\), and \(\|1-L_e\|_{64}\le C\delta\sqrt b\) by the strip estimate SEED69 (4) at the local scale. Thus the scaled mixed term has second norm at most
\[
                    C\sqrt b\,(\delta\log(2b))^{31/32}.
\]
It is \(O(1/b)\) since \(3/7<31/64\). Write X for the sum of absolute bounds on the scaled boundary and mixed terms. The remaining nonnegative majorant Z comprises the scaled pure quadratic and the terms \(h_p(1-|Q_x|^2)|F(p)|\). Equations (4) and the ordinary order-64 face bound give
\[
 |D_b|\le X+Z,\quad
 \|X\|_2\le C\log(2b)/b,\quad
 \|Z\|_1\le C\left[\delta\log^2(2b)+(\delta b)^{2\cdot63/64}\right].
\]
The last power uses \(1-|Q_x|^2\le1\) before Hölder. This treatment leaves no boundary of a random good set to estimate.

For \(b\ge\beta^{1/9}\), the last norm is at most \(C\beta^{-27/64}\). The positive part \(W=(|D_b|-X)_+\) is bounded by both Z and \(|D_b|\). Interpolation with (2) gives
\[
 \|W\|_2\le\|Z\|_1^{31/63}\|D_b\|_{64}^{32/63}
   \le C\beta^{-[(27/64)(31/63)+(1/6)(32/63)]}\le C\beta^{-2/7}.
\]
For smaller b use (2) directly. This proves the ordinary estimate
\[
                      \|D_b\|_2\le C\log(2b)/b .                   \tag{6}
\]

### 4. Transport under the actual trial

Return to the bottom cube \(C=[0,s-1]^3\), in the vertical frames of SEED71oa §1. There \(R_e\) is the outward detour to the ordinary plane at \(2s+1\) and back, determined by O. Thus the template
\(G=\delta^{-1}\operatorname{Im}R_p\) and its R transports are precisely those of §§1–3 up to conjugation at the starting site. Set G to zero on missing faces. Let \(E_*\) use the original \(\mathcal H_0\) followed by the raw conditional draw under \(\lambda_{f_R}\). In particular (2) and (6) apply to the templates in this joint law. Use the already proved estimate SEED71oa §4
\[
                  A_2=s^{-3}\sum_e E_* \beta|U_e-R_e|^2\le C_H.    \tag{7}
\]
Here U is the actual trial bottom connection. The proof there needed only the earlier short-scale estimate in the independent cap filling.

Let \(S_i\) be the forward adjoint U shift on C, killed on exit. Define
\[
 G_0=G,\qquad G_{l+1}=\left[\prod_{i=1}^3(I+S_i^{2^l})/2\right]G_l .
\]
Use the coordinate order of §1. For \(b=2^l\) this averages over offsets in \([0,b-1]^3\) with paths in descending order of the binary scales. The admissible offsets at any start are a rectangular set after imposing both the box and the face mask. Positive paths to them stay inside C. For a random field Z write
\(\|Z\|_{[q]}^q=s^{-3}\sum_{x\in C}E_*|Z(x)|^q\).
We claim
\[
              \|G_l\|_{[2]}\le C_H\log(2b)/b,\qquad
                                      b\le\beta^{2/7}.              \tag{8}
\]

A path of fixed shape with length \(O(a)\) from a translated starting point has U and R transports differing by at most the sum of the individual chords. Its difference has \([2]\) norm at most \(C_H\delta a\) by (7), since each step reads each edge at most once as the start ranges over C. Give missing paths zero difference. For R alone the dyadic path of side a differs from the direct coordinate path by at most \(C\delta a\) in ordinary second norm by (3). Indeed compress the shortest runs first and spend \(C\delta t\) at each joining scale t. Both differences are bounded by 2 and their adjoint differences cost at most twice as much. When multiplying either difference by a variable of bounded \([64]\) norm, we may therefore charge \(C_H(\delta a)^{31/32}\) in \([2]\), by Hölder and interpolation.

Take h the largest power of two through \(\beta^{1/9}\), now a length. For \(b\le h\), apply these comparisons directly at each offset against its terminal curvature, which has bounded order 64. Averaging the errors costs \(C_H(\delta h)^{31/32}\). The remaining canonical mean has (6).

For \(b>h\), group each offset as \(z+y\) with z a vector of multiples of h and \(y\in[0,h-1]^3\). At fixed z the dyadic U path to z is common to the group. Keep the denominators \(h^3\) and \((b/h)^3\) inside and outside, respectively, even on partial boxes. Empty groups contribute zero.

1. Replace only the inner U paths from z by direct R coordinate paths. The preceding small-scale argument costs at most \(C_H(\delta h)^{31/32}\) in \([2]\), since the outer rotation preserves magnitude.
2. Change the common U prefix to an R coordinate prefix, first changing the connection and then merging the dyadic runs. This time the factor being rotated is the **whole** inner R average. Its \([64]\) norm is at most \(C\beta^{-1/6}\) by (2) with root translated to the group anchor. Thus the price is at most \(C_H(\delta b)^{31/32}\beta^{-1/6}\).
3. Join the two coordinate paths into the original single coordinate path. The swaps use rectangles with one side at most b and the other at most h. This change can depend on y. Use (3) against each individual terminal curvature as above, costing \(C(\delta\sqrt{bh})^{31/32}\).

The estimates apply to each fixed offset or group in the stated spatial average and hence to their normalized sums by Minkowski. The least decay exponents in the three bounds are
\[
 \frac{31}{32}\frac7{18},\quad
 \frac{31}{32}\frac3{14}+\frac16,\quad
 \frac{31}{32}\left(\frac12-\frac17-\frac1{18}\right),
\]
all greater than \(2/7\). The final R average satisfies (6). This proves (8) without a per-site version of (7), and without making the new paths into additional observations.

### 5. Integrating the remaining interval

Let \(2^m\) be the largest power of two through \(\beta^{2/7}\), and \(\Pi_u=1_{D_U\le u}\). Use the samplewise telescoping bound SEED71oa (4),
\[
 \|\Pi_u G\|_{\ell^2}\le C\sqrt u\sum_{l<m}2^l\|G_l\|_{\ell^2}
                                              +\|G_m\|_{\ell^2}.
\]
It follows by moving each shift difference to an arbitrary unit vector in the spectral subspace and using the Dirichlet energy. By (8) the normalized joint second norm of the first term costs at most \(C_H\sqrt u\log^2(2\beta)\), the last at most \(C_H\beta^{-2/7}\log(2\beta)\).

For \(X=\sqrt\beta F_\sigma\), use the same random operator in the replacement from SEED71oa (5) and (8). The difference \(X-G\) is the covariant curl of the column difference \(\sqrt\beta\operatorname{Im}(U_eR_e^{-1})\) plus an error. The projected curl has squared \([2]\) norm at most \(Cu A_2\), including the charge for missing faces. The squared error norm is at most \(C_H(n^{10}/\beta+n^2\beta/s)\). Thus for
\(M_R(u)=E_{\lambda_{f_R}}[\beta\sum_\sigma\|\Pi_u F_\sigma\|_{\ell^2}^2\mid\mathcal H_0]\)
and \(l_\beta=\log(2\beta)\),
\[
 \frac{E M_R(u)}{s^3}
    \le C_H\big[u l_\beta^4+\beta^{-4/7}l_\beta^2
                             +n^{10}/\beta+n^2\beta/s\big].        \tag{9}
\]
The expectation is over true histories. The trial randomness inside \(M_R\) still includes the dependence of the spectral space on the curvatures.

Split the single first moment \((2s^3)^{-1} E\int(f-f_R)(x)\,dM_R(x)\) at \(u_*=c/(\beta n^{3/2})\) as in SEED71ob and at \(v=\beta^{-1/3}\). Use \(0\le f-f_R\le x^{-1/2}e^{-nx/12}\) from SEED71n (5). For large \(\beta\) the three contributions have the following upper bounds.

* On \((0,u_*]\), SEED71ob (6) gives \(C\beta\exp[-c(\beta n^{3/2})^{3/2}]\).
* On \((u_*,v)\), apply (9) at the upper ends of dyadic intervals and use the inverse square root at the lower ends. The part linear in u costs \(C_H\sqrt v\,l_\beta^4\). The remainder costs
\[
              C_H\sqrt\beta\, n^{3/4}
                  (\beta^{-4/7}l_\beta^2+n^{10}/\beta+n^2\beta/s).
\]
* On \([v,12]\), use the earlier SEED71oa (10) with its original linear coefficient. The cost is
\[
             C_H[n^{-1/2}+(\beta^{-1/3}+n^{10}/\beta+n^2\beta/s)/\sqrt v].
\]

The term \(\beta^{-1/6}l_\beta^4\) is \(O(n^{-1/2})\) throughout the range. Combining the bounds and using conditional Jensen once for the full Y proves (1). In the displayed example \(n^{43/4}\beta^{-1/2}\) and \(n^{-1/2}\) are of order \(\beta^{-1/45}\). The frame term is \(O(\beta^{-4/105}\log^2(2\beta))\) and the side term is \(O(\beta^{-1/45})\).

### 6. Conditional comparison and scale

At each actual history,
\[
 \frac{d\lambda_f}{d\lambda_{f_R}}=e^{L-Y}\le e^L,\qquad
 D(\lambda_{f_R}\Vert\lambda_f)=E_{\lambda_{f_R}}[Y\mid\mathcal H_0]-L,
 \qquad D(\lambda_f\Vert\lambda_{f_R})\le L .                       \tag{10}
\]
Consequently (1) also pays the sum of the two relative entropies per site, averaged over the true histories, before or after visible projection with the same randomized signs. The upper density comparison survives the projection. In SEED71n (7) this gives \(\mathcal T_f\ge e^{-L}\mathcal T_{f_R}\). More precisely, if \(v=\bar V\) is the exposed layer reading, let \(K(v)=E_{\lambda_{f_R}}[e^{-Y}\mid\mathcal H_0,\bar V=v]\) with the same random signs. Then in the notation of SEED71n (7),
\[
 \frac{w_f(v)}{w_{f_R}(v)}=e^L K(v),\qquad
 \mathcal T_f=e^{-L}\int\frac{m(v)^2}{w_{f_R}(v)K(v)}\,d\mu(v).
                                                                    \tag{11}
\]
The reciprocal is inside the integral. An upper bound for \(\mathcal T_f\) requires its own estimate.

At \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) take the cutoff first at each fixed issued index, then the prescribed outer returns. For example, if \(\beta\to\infty\) and \(s/\beta^{3/2}\to\infty\) at the inner return, any integer \(n\to\infty\) with \(n\le\beta^{2/45}\) and \(n^{11/4}\beta^{3/2}/s\to0\) pays \(o(1)\) per site, both in outer mean and in probability. Such a choice exists by taking the integer part of the minimum of \(\beta^{2/45}\) and \((s/\beta^{3/2})^{1/4}\). The high-frequency split allows arbitrarily slow growth of n in this range.

For the issued SU(2) coupling, R549 §2 records the input from the running field of \(\mathtt{History.Selected}\) at \(m=N\),
\(\beta(N,p,N)=B_0\log(1/a_N)+o(\log(1/a_N))\), \(B_0>0\).
Thus at every fixed positive \(L_{\rm phys}\) the side \(\lceil L_{\rm phys}/a_N\rceil\) exceeds \(\beta^{74/45}\) eventually. This applies the example on the SEED2 test torus with that coupling. It uses only the coupling schedule and does not identify the physical volume of the source with the test torus.

## Not done / not checked

**GAP:** The result bounds the price per bottom site. The total log price may still grow with the volume. For a separating event of the truncated trial, the rate would have to beat L at the same order and histories to transfer by (10). There is no such rate comparison here, no upper bound on the actual signed moment, and no physical spectral-gap conclusion.

## Resume here

A useful next target is the change in the **visible** density after integrating the omitted action conditional on the visible data. At fixed history its log ratio is \(L+\log E_{\lambda_{f_R}}[e^{-Y}\mid\mathcal H_0,\bar V]\) with the common sign channel included. The conditional difference can be smaller than the raw first moment. It must be tested under the law appropriate to the signed comparison.
