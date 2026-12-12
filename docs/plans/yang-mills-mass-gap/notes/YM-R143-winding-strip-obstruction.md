# YM-R143. A winding obstruction to a small Wilson strip ratio

## Result

For the ordinary periodic Wilson action, a scalar center of order \(z\) gives a finite lower bound for the short strip ratio in terms of the expected mixed plaquette price in the long box.
In the fundamental representation of \(\mathrm{SU}(2)\), a six-percent strip would require \(m^4\varepsilon\ge(1-\sqrt{53/100})/12\).
The argument compares two exact midpoint laws with a Gram matrix of spatial winding holonomies.
An elementary packing estimate then excludes a frequent six-percent strip in a specified regime where \(\beta\) diverges sufficiently fast.
The comparison concerns finite Wilson partitions and imposes no upper bound on the ratio outside that regime.

## Labels

**Conjectured under the program's truth standard.** The full finite-volume argument, contour estimates and deductions below are paper mathematics. No complete kernel verification or named human expert acceptance is asserted. The finite plaquette input is independently stated in `YMR134B.Cold.uniform_price`. The formal check of the new finite Gram bound is a separate task within this packet.

## Evidence

### Statement and conventions

Let \(H\) be a compact matrix group in a fixed unitary representation of dimension \(d>0\). Write
\[
 \tau(U)=\operatorname{tr}(U)/d,\quad
 s(U)=1-\operatorname{Re}\tau(U),\quad
 D(U,V)=d^{-1/2}\|U-V\|_{\mathrm F}.
\]
Thus \(D(U,V)^2=2s(U^*V)\). The metric is bi-invariant on the image, invariant under inversion and subadditive along products in the sense
\[
 D(U_1\cdots U_j,V_1\cdots V_j)\le \sum_i D(U_i,V_i).
\]
This follows by replacing one factor at a time and using unitary invariance of the Frobenius norm.

Use probability Haar on each positive link and Wilson density \(\exp(-\beta S)\), where \(S\) sums \(s\) over sites and unordered coordinate planes. No twist or extra normalization is inserted. Let \(m\ge1\) be an integer, \(N=2m\), \(\beta\ge0\), and
\[
 X=Z_\beta(m,N,N,N),\qquad Y=Z_\beta(2m,N,N,N).
\]
Assume the group contains \(\omega I_d\) for a primitive \(z\)-th root of unity \(\omega\). Index the \(k=z^3\) charges by \(a\in(\mathbb Z/z)^3\). For each coordinate choose a representative \(r\) of least absolute value, with one fixed convention for ties, and put
\[
 \ell_a=\sum_{j=1}^3 |r(a_j)|,\qquad
 L_2=\frac1k\sum_a\ell_a^2 .
\]
Let \(\varepsilon\ge0\) bound the expectation of \(s\) of each mixed time-space plaquette on the long box. The proposed finite bound is
\[
 \boxed{\displaystyle
 \frac{X^2}{Y}\ \ge\ \frac{k}{d^2}
              \big(1-4L_2 m^4\varepsilon\big)_+^2 .}                   \tag{1}
\]
Here \(u_+=\max(0,u)\). This is independent of any cluster limit or transfer spectral gap. Only the long box needs a price bound.

### The two exact laws

Write \(dx\) for product spatial Haar on a single slice. Let \(T(x,y)\) be the one-step Wilson kernel. It multiplies both spatial half weights by the temporal Haar integral of the exponential of minus \(\beta\) times the mixed price sum. Its cyclic product integrates to the full partition function, since each spatial price occurs in the two neighboring halves and each mixed plaquette occurs in exactly one step. For one time slice those two halves use the same spatial field.

The kernel is real, symmetric and positive semidefinite. To see positivity directly, the unaveraged one-link factor is
\[
 e^{-\beta}\exp\!\left(\beta\,\operatorname{Re}\tau(u^*v)\right).
\]
The factor multiplying \(\beta\) in the exponential is a real Gram kernel. Its tensor powers are Gram kernels, and the exponential series converges uniformly with nonnegative coefficients. Products over links and the two real half weights preserve positivity. The unaveraged kernel is invariant under simultaneous vertex rotations of both slices. Averaging a rotation of the second slice therefore equals averaging independent rotations of both slices, by Haar invariance. The latter averages the two Gram vectors separately and preserves positivity. Equivalently one can approximate the two integrals by identical finite positive quadratures. This requires no gauge fixing.

Let \(L=T^m\), with powers using convolution over \(dx\). It is continuous, symmetric and positive semidefinite. For even powers this follows by splitting into two equal halves, and for odd powers from positivity of the middle factor integrated against the two half kernels. The integral quadratic form is nonnegative by approximation on the compact slice, with \(m=1\) already covered. Hence
\[
 |L(x,y)|^2\le L(x,x)L(y,y).
\]
The time-zero marginal in the short box and the joint law at times \(0,m\) in the long box are respectively
\[
 d\mu(x)=\frac{L(x,x)}{X}\,dx,\qquad
 dP(x,y)=\frac{|L(x,y)|^2}{Y}\,dx\,dy .
\]
The two arcs of length \(m\) in the long box are integrated separately with their endpoints fixed. Their product gives the numerator of \(P\). Consequently
\[
 \frac{Y}{X^2}\,dP\ \le\ d\mu\otimes d\mu .                          \tag{2}
\]
In particular \(X^2/Y\ge1\). The short-box law need not equal either marginal of \(P\).

### A matrix of distinct charges

Choose one spatial basepoint and let \(U_j(x)\) be the positively oriented holonomy winding once in spatial direction \(j\) on the time slice \(x\), returning to that point. Use the same basepoint for all three directions. Define
\[
 W_a(x)=U_1(x)^{r(a_1)}U_2(x)^{r(a_2)}U_3(x)^{r(a_3)},\qquad
 V_x(:,a)=\frac{\operatorname{vec}(W_a(x))}{\sqrt d},\qquad
 G_x=V_x^*V_x .
\]
No commutation between the three holonomies is assumed. Each column of \(V_x\) has norm one. The entries of \(G_x\) are gauge-invariant complex normalized traces of based words, and \(G_x\) has diagonal one, trace \(k\) and rank at most \(d^2\).

For a given direction \(j\), multiply every positive \(j\)-link starting on a fixed coordinate seam by \(\omega I_d\) on **every** time slice of the short box. Haar measure is unchanged. Each plaquette using that direction has two such factors with opposite exponents, or neither. This also works when the time circle has one step. Hence \(\mu\) is invariant. Each \(W_a\) picks up \(\omega^{a_j}\). For \(a\ne b\) at least one seam acts by a nontrivial phase on \(\tau(W_a^*W_b)\), giving
\[
 \mathbf E_\mu G_x=I_k,\qquad
 \mathbf E_{\mu\otimes\mu}\operatorname{tr}(G_xG_y)=k .
\]
The overlap \(\operatorname{tr}(G_xG_y)=\|V_x V_y^*\|_{\mathrm F}^2\) is nonnegative. Applying (2) to this one function gives
\[
 \frac{X^2}{Y}\ \ge\ \frac1k\,\mathbf E_P\operatorname{tr}(G_xG_y).    \tag{3}
\]

### Transport between the two long-box slices

Work under the full long-box Wilson law. Let \(C\) be the product of the \(m\) temporal links carrying the basepoint from time zero to time \(m\), in path order. Replace \(U_j(y)\) by \(\widetilde U_j=C U_j(y) C^{-1}\). This induces a **single** conjugation of every \(W_a(y)\) and therefore leaves \(G_y\) unchanged. In general the aligned matrix \(\widetilde V_y\) uses temporal links in addition to \(x,y\). Only the overlap in (3) needs to depend on the endpoints alone.

For one time step and one spatial winding path let \(X_b\) and \(Y_b\) be its lower and upper spatial links, and \(T_b\) the upward link at path vertex \(b\), with \(T_N=T_0\). The mixed plaquette at that position has chord
\[
 D(X_b,T_bY_b T_{b+1}^{-1}).
\]
Indeed its loop is \(X_b T_{b+1}Y_b^{-1}T_b^{-1}\), up to inversion or choice of basepoint. The product of the transported links telescopes to \(T_0(\prod_bY_b)T_0^{-1}\). Applying the product inequality along the path, then the triangle inequality across \(m\) steps, bounds \(D(U_j(x),\widetilde U_j)\) by a sum of \(Nm=2m^2\) mixed chords. Each has squared \(L^2\) norm at most \(2\varepsilon\). Minkowski's inequality needs no independence. Applying it again to the \(\ell_a\) factors of each word gives
\[
 \begin{aligned}
 \mathbf E D(U_j(x),\widetilde U_j)^2 &\le 8m^4\varepsilon,\\
 \mathbf E \Delta
 =\mathbf E\|V_x-\widetilde V_y\|_{\mathrm F}^2
 &\le 8kL_2m^4\varepsilon .
 \end{aligned}                                                        \tag{4}
\]
Negative powers obey the same bound because inversion preserves the metric.

### The overlap lower bound

The matrix \(V_x\widetilde V_y^*\) has \(d^2\) rows and columns. Cauchy–Schwarz with the identity matrix gives the pointwise inequality
\[
 \begin{aligned}
 \operatorname{tr}(G_x G_y)
 &=\|V_x\widetilde V_y^*\|_{\mathrm F}^2\\
 &\ge d^{-2}\big(\operatorname{Re}\operatorname{tr}
                       (V_x\widetilde V_y^*)\big)^2
 = d^{-2}(k-\Delta/2)^2 .
 \end{aligned}
\]
The last equality uses the two squared Frobenius norms \(k\). Average under the full long-box law. The left side then has mean \(\mathbf E_P\operatorname{tr}(G_x G_y)\), whereas the right side is bounded below by \(d^{-2}(k-\mathbf E\Delta/2)^2\) by Jensen. Substituting (4) is justified after taking the positive part on the lower bound for \(k-\mathbf E\Delta/2\). Division by \(k\) in (3) gives (1).

### An explicit volume-independent plaquette input

For \(\delta>0\), write \(a_\delta\) for the probability Haar mass of \(D(g,I)<\sqrt\delta/4\). The bound in `YMR134B.Cold.uniform_price` is
\[
 \mathbf E s(U_p)\le 16\delta-\frac{4\log a_\delta}{\beta}
 \quad(\beta>0).
\]
For completeness, the event that all links are in this ball has probability \(a_\delta^{4V}\) on a four-torus with \(V\) sites. It implies \(S\le16V\delta\) by the product inequality, with a harmless overcount of coordinate pairs. Thus \(Z\ge e^{-B}\) for \(B=V(16\delta\beta-4\log a_\delta)\). Applying \(1+u\le e^u\) at \(u=\beta S-B\), multiplying by \(e^{-\beta S}\), and integrating gives \(\beta\mathbf E S\le B\) under the Wilson law. By translation invariance all \(V\) translates of a fixed oriented price have equal expectation and their sum is bounded by \(S\). Reversing orientation preserves the price.

An explicit small-ball estimate requires only the ambient dimension. After scaling by \(d^{-1/2}\) every group matrix lies on the unit sphere in \(\mathbb R^{2d^2}\). A maximal set with mutual distances at least \(r>0\) gives a cover by **open** balls of radius \(r\) on the group. The open ambient balls of radius \(r/2\) about those points are disjoint and lie in a ball of radius \(1+r/2\), so the number of centers is at most \((1+2/r)^{2d^2}\). This also bounds the length of a greedy construction of the cover. Haar invariance gives every group ball the same mass. At \(r=\sqrt\delta/4\) this shows
\[
 a_\delta\ge (1+8/\sqrt\delta)^{-2d^2}.
\]
Consequently one valid choice in (1), for every \(\beta>0\), is
\[
 \varepsilon_\beta=\min\left\{2,\,
 \frac{16+8d^2\log(1+8\sqrt\beta)}{\beta}\right\},                    \tag{5}
\]
using \(\delta=1/\beta\). No estimate of the intrinsic dimension or curvature of the group was used.

### Implication for the short strip

For \(k/d^2>53/50\), a six-percent strip \(50X^2\le53Y\) requires
\[
 m^4\varepsilon\ge
 \frac{1-\sqrt{53d^2/(50k)}}{4L_2} .                                  \tag{6}
\]
In the fundamental representation of \(\mathrm{SU}(d)\), \(d\ge2\), one can take \(z=d\) and \(k/d^2=d\). For \(d=2\) the eight lengths have multiplicities \(1,3,3,1\) at \(0,1,2,3\), so \(L_2=(3+12+9)/8=3\). Equation (1) becomes \(X^2/Y\ge 2(1-12m^4\varepsilon)_+^2\). Equation (6) gives the threshold in the result.

On any filter along which \(\beta\to+\infty\) and \(m^4\log\beta/\beta\to0\), (5) makes \(m^4\varepsilon_\beta\to0\). When \(k/d^2>53/50\), (6) excludes the strip eventually, hence also excludes a frequent strip on that same filter. This concerns the stipulated relative rates only. For a fixed \(m\), (1) gives a lower limit of at least \(k/d^2\) as \(\beta\to+\infty\).

### Quantitative bounds for filled loops

Here the price assumption applies to **all plaquettes used in each filling**, which can include purely spatial plaquettes. Suppose a loop \(W\) is a product of \(A\) conjugates of oriented elementary plaquettes or their inverses. Multiplicities count. This condition holds whenever one reduces the contour to the empty word by \(A\) replacements across elementary squares and any number of free backtrack cancellations. Indeed, for a replacement \(p\,u\,q\to p\,v\,q\), the ratio of the two holonomies is the conjugate by \(p\) of \(u v^{-1}\). Multiplying the consecutive ratios telescopes. In particular, a rectangle of \(a\) by \(b\) cells can be filled by sliding one side across successive rows, using \(ab\) replacements.

By the product inequality and the \(L^2\) triangle inequality,
\[
 \mathbf E s(W)\le A^2\varepsilon,\qquad
 \mathbf E|1-\tau(W)|^2\le 2A^2\varepsilon .
\]
The second estimate follows from \(|\tau(W)|\le1\) or from Frobenius Cauchy–Schwarz. Thus
\[
 0\le 1-\mathbf E\operatorname{Re}\tau(W)\le A^2\varepsilon,\qquad
 |1-\mathbf E\tau(W)|\le A\sqrt{2\varepsilon}.
\]
The latter estimate makes no reflection assumption. In particular it does not bound a possible imaginary part by \(A^2\varepsilon\).

For any pair of such complex traces \(f,g\) with filling sizes \(A,B\) on a common probability space, Cauchy–Schwarz after subtracting their means gives
\[
 \big|\mathbf E(\overline f g)-\overline{\mathbf E f}\,\mathbf E g\big|
 \le 2AB\varepsilon .
\]
Indeed the squared distance to the mean is bounded by the squared distance to one. The same estimates apply to real parts. For real traces additionally \(|1-\mathbf E(fg)|\le(A^2+B^2)\varepsilon\) by the pointwise product estimate on \([-1,1]\). A sum of letters at two times with the same coefficients satisfies
\[
 \left|\operatorname{Cov}\left(\sum_i c_i f_i(0),\sum_j c_j f_j(t)\right)\right|
 \le 2\varepsilon\left(\sum_i |c_i| A_i\right)^2                         \tag{7}
\]
if the two copies of letter \(i\) admit the same filling bound \(A_i\). The covariance is conjugate-linear in its first input. For elementary real plaquettes this also applies to the one-step ratios at zero and delayed shift of YM-R134B. Indeed, in the closed word for the pair, the adjoint marks its right endpoint and the next mark uses its left endpoint, separated by exactly the unmarked \(t\) steps. Multiplication of the graph transfers and temporal integration gives the usual two-slice law, also at coincident endpoints for \(t=0\). The period must admit both marks and the indicated gap.

Thus \(\sqrt{\varepsilon}\sum_i|c_i|A_i\to0\) suffices for vanishing even for varying coefficients and contours. For a fixed family of elementary plaquettes multiplied by \(\lambda\), the sufficient condition using (5) at diverging \(\beta\) is \(|\lambda|\sqrt{\log\beta/\beta}\to0\). This gives no conclusion about faster rescalings. A single winding line has no such elementary filling on the torus. Its **difference under transport** was bounded by a strip of plaquettes in (4).

### Source and verification record

The paper proof above uses the following conventions and inputs. Paths start at `ledger/evidence` except for the pinned October checkout.

| Input | Locations |
|---|---|
| Price, chord, inversion and normalized Haar | `LEAN@3456e5e75cf8d4cd558955a5c7638fba2d68f464:YM/Gauge/MatrixGroup.lean:112–121,141–166,186–190` |
| Positive definiteness on arbitrary finite samples | `LEAN@3456e5e75cf8d4cd558955a5c7638fba2d68f464:YM/Analysis/Nonnegative.lean:17–19` and `YM-R54/GraphTorus.lean` lines 39–44 |
| Wilson graph transfer, half weights and periodic integral | `YM-R54/GraphTorus.lean` lines 10–24 and `YM-R54/GraphTrace.lean` lines 17–38 |
| Marking the first slice through the cut | `YM-R134B/MarkedCycle.lean` lines 32–82 and `YM-R134B/CutMean.lean` lines 22–66 |
| Real partition function and strip condition | `YM-R56/WilsonRecursion.lean` lines 10–32, `YM-R134L/Realization.lean` lines 20–32 and `YM-R134S/RawWilson.lean` lines 19–23 |
| Uniform price input to (5) | `YM-R134B/Entropy.lean` lines 17–46, `YM-R134B/FullAction.lean` lines 51–122 and `YM-R134B/TranslateAction.lean` lines 80–127 |
| Pair order and zero shift used for (7) | `YM-R134S/SliceOrders.lean` lines 18–29 and `YM-R134B/DiagonalWords.lean` lines 18–78 |

The arithmetic can be checked a second way. Let \(R\) be the absolute least residue of a uniformly chosen coordinate. Independence of the three charge labels gives \(L_2=3\mathbf E R^2+6(\mathbf E R)^2\). At \(z=2\) this gives \(3/2+6/4=3\). The threshold from (6) is equivalent to \(12m^4\varepsilon\ge1-\sqrt{53}/10\), recovered directly by taking the positive square root of \(2(1-12m^4\varepsilon)_+^2\le53/50\).

The new comparisons were derived symbolically. No numerical trial, model output or lattice measurement is used as evidence. The source replay of the prior uniform price input is recorded in `YM-R134B/lean-audit.txt` and its note.

## Not done / not checked

The comparison is a lower bound on the ratio, so it rules out a small strip in its stated range. It supplies no upper bound proving a strip in any other range. The scalar subgroup assumption is representation dependent. If \(z^3/d^2\le53/50\), this argument gives no six-percent obstruction. In particular one must check the actual representation before using (6).

No winding trace is assumed to fluctuate in a flat-connection limit. No moduli-space measure is used. No trajectory relating the lattice spacing to \(m,\beta\) is derived. The stated sufficient regime may have no overlap with the scaling trajectory of interest. Neither (1) nor a vanishing centered covariance in (7) is a physical spectral result.

## Resume here

The most direct independent checks are the positivity and normalization in (2), the action of all three seams on the short-box law and the use of the *same* temporal transport in every Gram column. Any stronger uniform price estimate may be substituted directly in (1) without using the packing estimate (5).
