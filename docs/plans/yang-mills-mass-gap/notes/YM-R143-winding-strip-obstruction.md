# YM-R143. A winding obstruction to a small Wilson strip ratio

## Result

For the ordinary periodic Wilson action, a scalar center of order \(z\) gives a finite lower bound for the short strip ratio in terms of the expected mixed plaquette price in the long box.
In the fundamental representation of \(\mathrm{SU}(2)\), a six-percent strip would require \(m^4\varepsilon\ge(1-\sqrt{53/100})/12\).
The argument compares two exact midpoint laws with a Gram matrix of spatial winding holonomies.
An elementary packing estimate then excludes a frequent six-percent strip in a specified regime where \(\beta\) diverges sufficiently fast.
The formal check identifies the program's exact Haar integrals and proves the two-color implication with the geometric inputs exposed.
The comparison gives no upper bound on the ratio.

## Labels

**Conjectured under the program's truth standard.** The full finite-volume argument, contour estimates and deductions below are paper mathematics. No complete kernel verification or named human expert acceptance is asserted. The finite plaquette input is independently stated in `YMR134B.Cold.uniform_price`. Two independent readings accepted the paper comparison subject to clarification of positivity, the strip definition and the marked-word identification. An independent source reading accepted the abstract Lean algebra and highlighted the unconstructed geometric data. These points are addressed explicitly below.

**Kernel-checked.** In `YMR143`, `aligned_bound`, `independent_overlap`, `integrated_overlap`, `total_bound` and `strip_bound` prove the abstract comparison with explicit cut, symmetry and path hypotheses. `Wilson.raw_as_integrals` unfolds the actual predicate. `Wilson.kernel_cont` and `Wilson.kernel_minor` prove continuity and the two-point minor of the projected Wilson chain. `Wilson.Model.lower`, `Wilson.Model.necessary`, `Wilson.excludes_raw` and `Wilson.excludes_fast` prove the implications for the two-color array given the data of `Wilson.Model`. The geometry supplying those data is treated separately below.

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

The kernel is real, symmetric and positive semidefinite. In the unaveraged kernel \(K_0\), take \(u,v\) to be the link matrices at the same spatial edge in the two endpoint fields. Before rotating either endpoint the one-link factor is
\[
 e^{-\beta}\exp\!\left(\beta\,\operatorname{Re}\tau(u^*v)\right).
\]
The factor multiplying \(\beta\) in the exponential is a real Gram kernel. Its tensor powers are Gram kernels, and the exponential series converges uniformly with nonnegative coefficients. Products over links and the two real half weights preserve positivity. For vertex field \(g\), write \((g\cdot y)_e=g_{\mathrm{src}(e)}y_e g_{\mathrm{dst}(e)}^{-1}\). The Wilson mixed factor evaluates \(K_0(x,g\cdot y)\). Invariance under simultaneous vertex rotations and the Haar change \(g=h^{-1}j\) give
\[
 T(x,y)=\int K_0(x,g\cdot y)\,dg
       =\iint K_0(h\cdot x,j\cdot y)\,dh\,dj .
\]
This averages the two Gram vectors separately. Equivalently one can approximate the double integral by identical finite positive quadratures on both sides. This requires no gauge fixing.

Positivity is asserted after projection. For instance, on a connected spatial torus of side at least two in the fundamental representation of \(\mathrm{SU}(2)\), choose a nonconstant vertex field \(g\) of signs times the identity, let \(x\) be the identity field and set \(y=g\cdot x\). Then \(g\cdot y=x\). Both fields have zero spatial energy. If \(\beta>0\), then \(a=K_0(x,y)<1\) because at least one edge changes sign. The fixed-rotation kernel \(K_0(u,g\cdot v)\) on \(x,y\) has diagonal \(a\) and off-diagonal one. Its eigenvalue \(a-1\) is negative.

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
In particular \(X^2/Y\ge1\). More generally each nonnegative measurable test \(F\) with \(0<\mathbf E_{\mu\otimes\mu}F<\infty\) gives
\[
 X^2/Y\ \ge\ \mathbf E_P F/\mathbf E_{\mu\otimes\mu}F .
\]
The short-box law need not equal either marginal of \(P\).

### A matrix of distinct charges

Choose one spatial basepoint and let \(U_j(x)\) be the positively oriented holonomy winding once in spatial direction \(j\) on the time slice \(x\), returning to that point. Use the same basepoint for all three directions. Define
\[
 W_a(x)=U_1(x)^{r(a_1)}U_2(x)^{r(a_2)}U_3(x)^{r(a_3)},\qquad
 V_x(:,a)=\frac{\operatorname{vec}(W_a(x))}{\sqrt d},\qquad
 G_x=V_x^*V_x .
\]
No commutation between the three holonomies is assumed. Each column of \(V_x\) has norm one. The entries of \(G_x\) are gauge-invariant complex normalized traces of based words, and \(G_x\) has diagonal one, trace \(k\) and rank at most \(d^2\).

For a given direction \(j\), multiply every positive \(j\)-link starting on a fixed coordinate seam by \(\omega I_d\) on **every** time slice of the short box. Haar measure is unchanged. Each plaquette using that direction has two such factors with opposite exponents, or neither. This also works when the time circle has one step. On the slice this map preserves product Haar and leaves the diagonal weight \(L(x,x)\) pointwise unchanged. Indeed the same seam rotation on both endpoints preserves the spatial half weights and every mixed price in \(T\). Applying the transformation to each interior slice proves the claim for \(L\). Hence \(\mu\) is invariant. Each \(W_a\) picks up \(\omega^{a_j}\). For \(a\ne b\) at least one seam acts by a nontrivial phase on \(\tau(W_a^*W_b)\), giving
\[
 \mathbf E_\mu G_x=I_k,\qquad
 \mathbf E_{\mu\otimes\mu}\operatorname{tr}(G_xG_y)=k .
\]
The overlap \(\operatorname{tr}(G_xG_y)=\|V_x V_y^*\|_{\mathrm F}^2\) is nonnegative. Applying (2) to this one function gives
\[
 \frac{X^2}{Y}\ \ge\ \frac1k\,\mathbf E_P\operatorname{tr}(G_xG_y).    \tag{3}
\]

### Transport between the two long-box slices

Work under the full long-box Wilson law. Let \(C\) be the product of the \(m\) temporal links carrying the basepoint from time zero to time \(m\), in path order. Replace \(U_j(y)\) by \(\widetilde U_j=C U_j(y) C^{-1}\). This induces a **single** conjugation of every \(W_a(y)\) and therefore leaves \(G_y\) unchanged. In general the aligned matrix \(\widetilde V_y\) uses temporal links in addition to \(x,y\). Only the overlap in (3) needs to depend on the endpoints alone. A gauge rotation of the full field conjugates both aligned words by the same matrix at the initial basepoint. Thus their squared distance, and also the sum \(\Delta\) below, are gauge invariant.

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

The matrix \(V_x\widetilde V_y^*\) has \(d^2\) rows and columns. The Frobenius norm of the identity in this dimension is \(d\). Cauchy–Schwarz with that identity gives the pointwise inequality
\[
 \begin{aligned}
 \operatorname{tr}(G_x G_y)
 &=\|V_x\widetilde V_y^*\|_{\mathrm F}^2\\
 &\ge d^{-2}\big(\operatorname{Re}\operatorname{tr}
                       (V_x\widetilde V_y^*)\big)^2
 = d^{-2}(k-\Delta/2)^2 .
 \end{aligned}
\]
The last equality uses the two squared Frobenius norms \(k\). Average under the full long-box law. Use the convex nondecreasing function \(\phi(u)=(u_+)^2\). Pointwise \(u^2\ge\phi(u)\). Jensen's inequality followed by (4) gives
\[
 \mathbf E_P\operatorname{tr}(G_x G_y)
 \ \ge\ d^{-2}\mathbf E\phi(k-\Delta/2)
 \ \ge\ d^{-2}\phi(k-\mathbf E\Delta/2)
 \ \ge\ d^{-2}k^2(1-4L_2m^4\varepsilon)_+^2 .
\]
Division by \(k\) in (3) gives (1).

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
using \(\delta=1/\beta\). No estimate of the intrinsic dimension or curvature of the group was used. The constant 16 keeps the prior uniform price input intact. The direct event argument also allows 3, counting the six planes at each site with price at most \(\delta/2\).

### Which short strip is excluded

Unfolding `YMR134S.RawSeed` gives a frequent conjunction at regulator \(r\). The conditions are \(\beta_r\ge0\) and
\[
 50\,\operatorname{wilson}(H,\beta_r,m_r,2m_r,2m_r,2m_r)^2
 \ \le\
 53\,\operatorname{wilson}(H,\beta_r,2m_r,2m_r,2m_r,2m_r).
\]
The function `YMR134.wilson` is `realBox` on `natDims` of the ordered tuple of lengths. Each length is replaced by its maximum with one, leaving both positive tuples unchanged. The integrand is \(\exp(-\beta S)\) with the same matrix representation of \(H\) on both sides, and `fullLaw` is the product of probability Haar measures. There is no seam modification in either partition function. The center seam above is a measure-preserving change of variables. Thus the condition under discussion is exactly \(50X^2\le53Y\) at a common coupling.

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
if the two copies of letter \(i\) admit the same filling bound \(A_i\). The covariance is conjugate-linear in its first input. For elementary real plaquettes this also applies to the one-step ratios at zero and delayed shift of YM-R134B. To check the identification, write \(M_i(x,y)=f_i(x)T(x,y)\), \(N'=2n\) and \(t=0\) or \(2m\). For \(t+2\le N'\), `unitPair` uses exactly
\[
 M_i^* T^t M_j T^{N'-t-2}
\]
in cyclic order. In an integral over slices \(x_0,\ldots,x_{N'-1}\), with cyclic subscripts, the first factor is \(\overline{f_i(x_1)}T(x_0,x_1)\) by symmetry of \(T\). The next mark is \(f_j(x_{1+t})T(x_{1+t},x_{2+t})\). The remaining factors complete the full unmarked cycle. Expanding the temporal Haar integral for each step and combining the half weights gives precisely the full Wilson law times \(\overline{f_i(x_1)}f_j(x_{1+t})\). A cyclic shift sends the marks to \(0,t\), including \(t=0\). The first word \(M_i T^{N'-1}\) integrates \(f_i(x_0)\) against the same law. All factors are continuous on compact spaces. These steps justify the repeated integrals even for coincident marks.

Thus \(\sqrt{\varepsilon}\sum_i|c_i|A_i\to0\) suffices for vanishing even for varying coefficients and contours. For a fixed family of elementary plaquettes multiplied by \(\lambda\), the sufficient condition using (5) at diverging \(\beta\) is \(|\lambda|\sqrt{\log\beta/\beta}\to0\). This gives no conclusion about faster rescalings. A single winding line has no such elementary filling on the torus. Its **difference under transport** was bounded by a strip of plaquettes in (4).

### Source and verification record

The paper proof above uses the following conventions and inputs. Paths start at `ledger/evidence` except for the pinned October checkout.

| Input | Locations |
|---|---|
| Four directions | `LEAN@3456e5e75cf8d4cd558955a5c7638fba2d68f464:YM/Space/Index.lean:18` |
| Price, chord, inversion and normalized Haar | `LEAN@3456e5e75cf8d4cd558955a5c7638fba2d68f464:YM/Gauge/MatrixGroup.lean:112–121,141–166,186–190` |
| Positive definiteness on arbitrary finite samples | `LEAN@3456e5e75cf8d4cd558955a5c7638fba2d68f464:YM/Analysis/Nonnegative.lean:17–19` and `YM-R54/GraphTorus.lean` lines 39–44 and `YM-R54/GraphHeat.lean` lines 27–34 and 69–90 |
| Wilson graph transfer, half weights and periodic integral | `YM-R54/GraphTorus.lean` lines 10–24 and `YM-R54/GraphTrace.lean` lines 11–38 |
| Native fields, product law and box identity | `YM-R55/AxisCut.lean` lines 14–21, 49–50 and 73–96 and `YM-R55/AxisEnergy.lean` lines 55–69 |
| Independent averaging in the folded chain | `LEAN@3456e5e75cf8d4cd558955a5c7638fba2d68f464:YM/Analysis/Projected.lean:43–67` |
| Marking the first slice through the cut | `YM-R134B/MarkedCycle.lean` lines 32–82 and `YM-R134B/CutMean.lean` lines 22–66 |
| Real partition function and strip condition | `YM-R56/WilsonRecursion.lean` lines 10–32, `YM-R134L/Realization.lean` lines 20–32 and `YM-R134S/RawWilson.lean` lines 19–23 |
| Uniform price input to (5) | `YM-R134B/Entropy.lean` lines 17–46, `YM-R134B/FullAction.lean` lines 51–122 and `YM-R134B/TranslateAction.lean` lines 80–127 |
| Pair order and zero shift used for (7) | `YM-R134S/SliceOrders.lean` lines 18–29, `YM-R134B/UnitSlice.lean` lines 39–49 and `YM-R134B/DiagonalWords.lean` lines 18–78 |

The arithmetic can be checked a second way. Let \(R\) be the absolute least residue of a uniformly chosen coordinate. Independence of the three charge labels gives \(L_2=3\mathbf E R^2+6(\mathbf E R)^2\). At \(z=2\) this gives \(3/2+6/4=3\). The threshold from (6) is equivalent to \(12m^4\varepsilon\ge1-\sqrt{53}/10\), recovered directly by taking the positive square root of \(2(1-12m^4\varepsilon)_+^2\le53/50\).

### What the formalization checks

In `Binding.lean`, `ordinary` is the product-Haar integral of the exponential of the explicit sum over sites and coordinate pairs \(i<j\), with price \(1-\operatorname{Re}\operatorname{tr}(U_p)/d\). Both `ordinary_eq` and `raw_as_integrals` hold by definitional equality. The length \(m\) and common coupling in the formal threshold therefore refer to those same integral values.

Here `Spatial d` means `Vertex d × I` for the chosen direction type \(I\). In `Field` the direction type is `Axis = Fin 4`, so `spaceEnergy` includes the mixed planes as well as the three transverse planes. The `base` measure in the Wilson specialization uses just the three transverse directions, whereas `fullLaw` is the product of probability Haar measures on all four directions. Both are reference measures before multiplying by the Boltzmann weight. The abstract `Midpoint` allows other base measures.

As a normalization check, `density` at the constant test one requires
\[
 Y=\int e^{-\beta S(U)}\,d\mathrm{fullLaw}(U).
\]
This is exactly the definition of the long partition function. The spatial and mixed factors occur inside \(S\), so there is no missing weight in the reference measure.

`Fold.chain` counts interior slices. Index zero gives \(T\), index one gives \(\int\overline{T(x,z)}T(y,z)\,dz\), and each further pair of slices replaces an inner kernel \(K\) with
\[
 (x,y)\longmapsto
 \iint\overline{T(x,u)}\,T(y,v)\,K(u,v)\,du\,dv .
\]
The first base case is the projected kernel, the second integrates Gram matrices, and the recursive step averages two independent labels of a product of positive kernels. This proves positivity directly for every index. The paper identification uses the fact that every `localWeight` in `transfer_weight` is real, hence so is the projected kernel. Integration preserves reality in both base cases and in the recursive formula above. Hermiticity then gives symmetry. Consequently index \(m-1\) for \(m\ge1\) gives the usual \(m\)-step convolution, and the product of reversed arcs is the square of the real part. This last identification is a paper step. The code takes the real part and derives the minor from the determinant of the two-point matrix, even before invoking that identification.

The abstract proof uses raw diagonal weights. `Charges.average` cancels the off-diagonal means using a measure-preserving transformation for each distinct pair of labels. `independent_overlap` proves \(Y\mathbf E_P\operatorname{tr}(G_xG_y)\le kX^2\) from those means and the cut law. The averaged lower bound uses a tangent to the square at \(k(1-a)\) when \(a=4L_2m^4\varepsilon\le1\), and nonnegativity otherwise. This gives the same positive part as the paper argument.

The generic `strip_bound` uses the ratio of the number of columns to the number of rows, with the lengths \(\ell_i\) supplied as data. For every `H : Gauge`, \(\beta\ge0\), \(m\) and \(\varepsilon\), each `Wilson.Model H β m ε` yields `Model.lower` and `Model.necessary`. The factor 2 comes from eight columns indexed by `(Fin 2)³` and four rows indexed by `Fin 2 × Fin 2`. These types impose no condition on the dimension of \(H\). The formal \(\varepsilon\) is a bound parameter in `Paths`, with a factor two in the bound for one increment. Identifying that parameter with a mixed plaquette price bound is part of the geometric argument.

The following are **inputs** to the specialization. The second column gives their intended paper choices, all still to be instantiated formally.

| Input in `Winding.lean` | Paper choice |
|---|---|
| `length_pos`, `P`, `normalized`, `density` | \(m>0\) and the probability law on the full long-box field with density \(\exp(-\beta S)/Y\) relative to product Haar. The identity is for every continuous test on the entire field. |
| `diagonal` and `cut` | Close the \(m\)-step chain, or split the \(2m\)-step cycle at slices \(0,m\). The latter equality tests every continuous function of the two visible slices. The kernel is fixed by `Wilson.kernel`. |
| `W` and `phases` | The eight columns in four complex coordinates on a single spatial field. Normalize each vectorized matrix by \(\sqrt2\). A seam gives the pairwise phase cancellation and preserves the diagonal weight. |
| `B`, `continuous_B` and `aligned` | Transport the midpoint columns back by the same basepoint path. The aligned Gram matrix agrees pointwise with the original midpoint Gram matrix. |
| `steps` | Replace individual links in each transported word one at a time, as detailed below. |

For a check of the geometric `cut` input, hold the two visible slices fixed in the long-box cyclic integral. The other spatial variables have index sets \(1,\ldots,m-1\) and \(m+1,\ldots,2m-1\). The two sets of temporal variables occur at \(0,\ldots,m-1\) and \(m,\ldots,2m-1\). Product Haar splits over all these disjoint sets. Integrating the temporal variables produces the step kernels. Each of the two directed chains has \(m-1\) interior slices, including zero when \(m=1\). The first chain gives \(L(x,y)\) and the second gives \(L(y,x)=L(x,y)\). A continuous endpoint test can be taken out of the interior integrations. This gives exactly the unnormalized test equality required by `cut`. In the short box set the two ends of the first chain equal, then integrate the common endpoint, to obtain `diagonal`.

In `Paths` a column difference must equal a sum of exactly \(2m^2\ell_a\) vector increments, each with expected squared norm at most \(2\varepsilon\). In the geometric construction make one replacement at each spatial link of each of the \(m\) time steps, for each occurrence of a winding factor. The adjacent words differ by unitary factors on the left and right of the two compared links. For an inverse winding factor replace the links in reverse order and use \(U^{-1}-V^{-1}=U^{-1}(V-U)V^{-1}\). Their normalized vector difference therefore has squared norm exactly twice the price of that mixed plaquette. The resulting increments are continuous and telescope. The zero-length column needs the empty sum. This explains the separate local assumptions of `Paths`. The code sums them by finite Cauchy–Schwarz and integration. The `unit` condition alone requires unit columns. It does not identify them with vectorized holonomies.

On a filter, `Wilson.excludes_raw` assumes that eventually, whenever \(\beta_r\ge0\), the corresponding model exists, and also that \(m_r^4 e_r\) is eventually strictly below the threshold in (6) for \(d=z=2\). The variant `Wilson.excludes_fast` replaces this last assumption by \(m_r^4 e_r\to0\). A model requires \(m_r>0\), so no nonnegative-coupling regulator covered by that eventual implication can use a zero length. Neither theorem assumes a particular rate for \(\beta\) or derives the choice \(e_r=\varepsilon_{\beta_r}\) in (5).

| Step | New source location in `YM-R143` |
|---|---|
| Pointwise comparison and averaging | `Gram.lean` lines 17–79 and `Average.lean` lines 20–64 |
| Character cancellation and the independent law | `Charge.lean` lines 36–98 and `Midpoint.lean` lines 24–68 |
| Path summation and abstract ratio | `Paths.lean` lines 22–96 and `Strip.lean` lines 28–58 |
| Native definitions, count and kernel | `Binding.lean` lines 20–67, `Fold.lean` lines 31–123 and `Winding.lean` lines 23–54 |
| Geometric data and actual conditional statements | `Winding.lean` lines 59–125 |

### Replay

Use absolute arguments for the October source, the evidence root and a new external staging directory. Run the second command in the approved offline Lean 4.35 image with both input trees mounted read-only. Capture the transcript externally.

```sh
python3 "$EVIDENCE/YM-R143/stage.py" "$SOURCE" "$STAGED"
sh "$EVIDENCE/YM-R143/check.sh" "$EVIDENCE" "$STAGED"
```

The staging script verifies the YM-R134S evidence manifest and invokes its pinned extractor. This reuses selected modules and prefixes with rewritten imports and the compatibility edits recorded in the YM-R134S note. The first 43 modules reproduce that transcript through `RawWilson.lean`. The full run compiled 52 modules with 167 axiom reports, including 44 in the nine new modules. Only `propext`, `Classical.choice` and `Quot.sound` appear in the reported lists. The SHA-256 of `lean-audit.txt` is `69005781c17b402a8c49f67be788817b389e2c725d28732b663de5560eb75d68`. The SHA-256 of `SHA256SUMS` is `771c40f8eb199bda08a0d5952b2d877ff697e08cf98d2d3449876db14ee68195`.

The static checks below compare the source hashes, order and declaration reports. Use a second new external scratch directory for `TRIALS`. All eight altered copies were rejected. The static comparison is separate from running the kernel. Five bounded review cards are in `weekend.md`.

```sh
cd "$EVIDENCE/YM-R143"
sha256sum -c SHA256SUMS
python3 verify-log.py "$EVIDENCE" "$STAGED" lean-audit.txt
python3 test-log.py "$EVIDENCE" "$STAGED" lean-audit.txt "$TRIALS"
```

## Not done / not checked

**GAP for a full Lean theorem.** The kernel proves the conditional result for every supplied `Wilson.Model`. There is no constructor here proving `Nonempty (Wilson.Model H β m ε)` from representation and plaquette assumptions alone. The construction of the normalized measure and the exact two marked arcs, the geometric realization of the seam action on the eight winding columns, and the individual transported increments still require formal proofs. The conditional statements could be vacuous where no such data exist. The formalization supplies no general representation-theoretic constructor, proof of the packing estimate (5), or proof of the contour and covariance bounds in (7). The earlier uniform price result is cited separately and is outside the R143 replay.

The comparison is a lower bound on the ratio, so it rules out a small strip in its stated range. It supplies no upper bound proving a strip in any other range. The scalar subgroup assumption is representation dependent. If \(z^3/d^2\le53/50\), this argument gives no six-percent obstruction. In particular one must check the actual representation before using (6).

No winding trace is assumed to fluctuate in a flat-connection limit. No moduli-space measure is used. No trajectory relating the lattice spacing to \(m,\beta\) is derived. The stated regime forces the unscaled elementary probes to have zero limiting centered form. The bound (5) gives no small parameter when \(\beta\) grows like \(\log m\). Whether any admissible scaling trajectory of interest satisfies the excluded regime is outside the comparison. Neither (1) nor a vanishing centered covariance in (7) is a physical spectral result.

## Resume here

The most direct independent checks are the positivity and normalization in (2), the action of all three seams on the short-box law and the use of the *same* temporal transport in every Gram column. Any stronger uniform price estimate may be substituted directly in (1) without using the packing estimate (5). The separate paper note `YM-R143-commuting-limit-addendum.md` gives an improved lower limit if both the three commutators and the three transported differences tend to zero in probability.
