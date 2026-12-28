# YM-SEED1. How much open Wilson evolution suffices at fixed physical size?

## Result

For the ordinary periodic fundamental SU(2) Wilson family, one can prescribe the dressing length in R57 without knowing any mass gap. The log error relative to the best possible open ratio is at most \(tD/(s-1)\), with explicit \(D=O((2t)^3+\log(1+\beta))\). This estimate holds at every coupling and regulator. The boundary vector with no dressing suffers a loss of order spatial volume times \(\log\beta\) at weak bare coupling.

On the same ordered family the R138b cost test at physical L implies the R57 open test at physical \(4096L\) with the specified finite dressing. Conversely the R57 test implies the R138b premise at its own length. The forward statement uses R138 and R138b as paper inputs. The missing physical estimate is the total thermal weight relative to the vacuum. Section 5 gives an additional obstruction for the literal temporal-link version of the R58 switch.

## Labels

**Conjectured** pending independent review. Paper derivations for the finite Wilson integrals and conditional implications. **Source-claims** for the existing kernel checks and for the ordered construction. No new run. The estimates do not establish the seed at any fixed physical L on the selected family.

## Evidence

Sources at 76a75868f, relative to the Yang–Mills plan. R53 supplies the open trial and its monotonicity. O08 identifies the fixed-regulator limit. The independent spatial faces used below are from R79, section “Two uniform bounds on one face.” R145 §1 gives the transfer convention. R58 specifies the two joins.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 76a75868f:"$N/YM-R53-open-wilson-seed.md"
git show 76a75868f:"$N/YM-R79-magnetic-reference.md" | head -45
git show 76a75868f:"$N/YM-R145-layer-angle.md" | head -42
git show 76a75868f:"$N/YM-R138b-diagonal.md" | sed -n '137,161p'
git show 76a75868f:"$N/YM-R58-open-seam-observer.md" | head -8
git show 76a75868f:docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R57/SingleOpen.lean | sed -n '60,94p'
~~~

### 1. The quantities that must be separated

Fix \(t\ge3\) integer, spatial torus of side \(2t\), \(V=(2t)^3\) sites and \(B=3V\) positive spatial links. Use product probability Haar, \(P(U)=1-\operatorname{ReTr}(U)/2\), the same \(\beta\ge0\) on every square, \(W(x)=\exp(-\beta\sum_{\rm spatial} P)\). Let E have kernel
\[
 E(x,y)=\exp\left(-\beta\sum_e P(x_e y_e^{-1})\right).
\]
Write \(T_0=\sqrt W E\sqrt W\) and \(T=T_0\mathcal G\), where \(\mathcal G\) averages spatial site gauges. The simultaneous gauge symmetry makes this a commuting projection. The integral over these gauges inserts the actual time links. Both transfers are positive semidefinite by the exponential series in quaternion dot products. Their continuous kernels are strictly positive. Compactness gives the top eigenvalue \(\lambda>0\) of \(T_0\). Taking absolute values in its Rayleigh quotient shows a real top vector cannot change sign, and the kernel then makes it strictly positive. This proves simplicity by orthogonality. The positive normalized vector \(\psi\) is invariant by uniqueness. Thus T has the same simple top and the same vector.

For this one spatial box put
\[
 A_j=O_j/\lambda^j=\langle 1,(T/\lambda)^j1\rangle,\quad
 a=|\langle 1,\psi\rangle|^2,\quad
 H_t=\log(Z_t/\lambda^t),\qquad Z_t=\operatorname{Tr}T^t .
\]
Here \(A_0=1\) and \(A_j\downarrow a>0\). The traces exist by the Hilbert–Schmidt property and the lengths used. For \(H_{2t}\) keep the same spatial box. With \(K_t=2\log Z_t-\log Z_{2t}\) and the R57 ratio,
\[
 -\log q_{s,t}= H_t+\log(A_s/A_{s+t}),\qquad
 K_t=2H_t-H_{2t}.                                                   \tag{1}
\]
The open loss is nonnegative. The full thermal trace includes states orthogonal to the trial vector, including center-charged states. Its normalization removes every scalar exponential per time step.

### 2. Upper and lower bounds with matching boundary powers

Set \(b=\max(1,\beta)\), \(c=e^{-10}/16\), \(r=B-V+1\), \(k=2V-2=r-3\). The following bounds hold simultaneously for every \(j\ge1\),
\[
 c^B4^{-(V-1)} b^{-3r/2}\ \le\ a\ \le\ A_j\ \le\
 A_1\ \le\ (4/c)^B 4^k b^{-3k/2}.                                  \tag{2}
\]
The dimension loss of three links on the upper side is explicit.

Write \(J(\beta)=\int e^{-\beta P(U)}dU\). The angle density is \(2\sin^2\theta/\pi\) on \([0,\pi]\). The ball of radius \(b^{-1/2}\) has mass at least \(b^{-3/2}/16\) by \(\sin\theta\ge2\theta/\pi\) there. Also \(J(\beta)\le4b^{-3/2}\). For \(\beta\ge1\) use \(P\ge2\theta^2/\pi^2\), \(\sin\theta\le\theta\) and extend the Gaussian integral to infinity. For smaller coupling use \(J\le1\).

Test \(T_0\) on the normalized indicator of this ball on all links. Each spatial face has angle at most \(4b^{-1/2}\) by the bi-invariant distance, each temporal difference at most \(2b^{-1/2}\). There are B spatial squares per slice and B temporal ones per step. Since \(1-\cos\theta\le\theta^2/2\), both spatial halves together cost at most \(8B\) and the temporal part at most \(2B\) in the negative log weight. Hence
\[
                   \lambda\ge c^B b^{-3B/2}.
\]
For the opposite estimate on the **kernel** of T discard the spatial multipliers and all temporal factors except those over a spatial spanning tree. Integrating a leaf gauge gives J independently of the parent and the endpoint links. Thus \(T(x,y)\le J^{V-1}\). Evaluating on the positive top vector gives \(\lambda\le J^{V-1}a\). These two inequalities give the first bound of (2).

The row integral of E is \(J^B\) and its norm is at most this by symmetry and Cauchy–Schwarz. Consequently \(O_1\le J^B\int W\). For clarity, to bound the spatial integral use the following independent Haar face holonomies on a side n torus, \(n=2t\).

* On the base horizontal layer take \(n^2-1\) faces using a dual spanning tree, omitting its root face. Condition on the non-tree edges in the dual description. Reveal each leaf's crossing edge to its parent, going inward. Each new face has one fresh Haar factor.
* Reveal all vertical edges except those crossing the wrap. At each of the \(n-1\) ordinary ascents take the \(2n^2\) vertical faces, each with a fresh top horizontal edge.
* At the wrap take a horizontal spanning tree in the base graph. Reveal the root's vertical wrap link and then take one vertical face per tree edge going outward, with a fresh wrap link at the child.

Each conditional face law is Haar even given all earlier reveals. This gives k independent faces. Every discarded factor is at most one, so \(\int W\le J^k\). The lower estimate on \(\lambda\) proves (2).

In particular, uniformly in the duration t used on the indicated boxes as \(t,\beta\to\infty\),
\[
 \frac{-\log(q_{0,t}/e^{-H_t})}{V\log\beta}
 =\frac{-\log A_t}{V\log\beta}\longrightarrow 3 .
\]
Indeed the two leading coefficients are \(3k/(2V)\) and \(3r/(2V)\) and the remaining errors are \(O(1/\log\beta)\). Even a thermally perfect vacuum approximation would have to address this Haar boundary loss.

### 3. A uniform price for finite dressing

Put
\[
 D=B\log(4/c^2)+(k+V-1)\log4+\tfrac92\log b .
\]
By (2), \(\log(A_1/a)\le D\). The sequence \(\log A_j\) is convex by Cauchy–Schwarz on the spectral moments. Its successive downward differences are nonnegative and decreasing. For \(s>1\) the mean of the next t differences is bounded by the mean of the preceding \(s-1\) differences starting at 1. Hence
\[
 0\le-\log q_{s,t}-H_t\le\frac{tD}{s-1},\qquad
 s_\epsilon=1+\lceil tD/\epsilon\rceil .                            \tag{3}
\]
At \(s_\epsilon\) the error is at most \(\epsilon\) independent of the regulator. In particular \(H_t\le 1/90-\epsilon\) suffices for the R57 test at this prescribed length, and \(H_t>1/90\) rules it out at every length. Equality at the threshold need not imply a finite success by a limiting argument. The allowed dressing can be much longer than the native period. Only the artificial open integral uses this length. The test time t and spatial sides stay fixed at their issued physical values.

The order in the abstract convexity argument can matter. For two normalized eigenvalues \(1,e^{-\gamma}\) give the trial squared overlap \(e^{-d}\) at the top and the remainder at the second. If \(d\ge2\) and \(\gamma=d/[2(s+t)]\), the second term of \(A_j\) exceeds the first through \(s+t\). The negative derivative of \(\log A_j\) in real j is therefore at least \(\gamma/2\) there. The log loss is at least \(td/[4(s+t)]\). This checks the dependence on the prior overlap for arbitrary spectra. It asserts no Wilson lower bound on the necessary dressing time.

### 4. Relating the thresholds on the original family

Write \(x_i=(\lambda_i/\lambda)^t\) off the vacuum and \(S=\sum_i x_i\). On this box,
\[
 H_t=\log(1+S),\qquad
 K_t=2\log(1+S)-\log(1+\sum_i x_i^2),\qquad
 \max\{H_t,\phi(S)\}\le K_t\le2H_t ,
 \quad \phi(z)=2\log(1+z)-\log(1+z^2).
                                                                    \tag{4}
\]
This uses \(\sum x_i^2\le\min(S,S^2)\). For \(K_t<\log2\), \(S<1\), where \(\phi\) is increasing. More precisely, at any such threshold d the vacuum probability \(p_0=e^{-H_t}\) must be at least \((1+\sqrt{2e^{-d}-1})/2\) for \(K_t\le d\), and \(p_0\ge e^{-d/2}\) suffices. The necessary extreme has one excited weight and the sufficient extreme is approached by dispersing a given total over increasingly many small weights.

Here is the threshold comparison with all length changes explicit.

1. An R57 hit gives \(K_t\le1/45\) by (1) and (4). This fits the R134 and R134L growth bounds and the R138 and R138b windows once t is sufficiently large. In particular the published local allowance \(591/10000\) of R138 and the diagonal allowance \(61/1000\) of R138b refer to \(K_t\), **not** \(H_t\).
2. Conversely assume \(t\ge16384,\ K_t\le61/1000\). At the *same coupling* apply R138b (8) with \(n=4096t\). Now change the spatial side to \(2n\) as well. With \(q_*=99879/100000\),
\[
 K_n\le(10/169)q_*^{8192/9}<100/4563<180/8191\le\phi(1/90).
\]
Indeed \(q_*^{-910}>1+910h+\binom{910}{2}h^2>27/10\) with \(h=121/100000\), and \(8192/9>910\). The last inequality uses \(\log x\ge2(x-1)/(x+1)\) at \(x=(1+z)^2/(1+z^2)\). Thus on the new box, \(S<1/90\) by (4), and
\[
 H_n<\log(91/90)\le1/90-1/(2\cdot91^2)<1/90-1/20000 .
\]
The middle bound follows by integrating \(1/(1+x)\) or using the second derivative. Use (3) with \(t\) replaced everywhere by n, including in D, and \(\epsilon=1/20000\). This proves a literal finite R57 hit.

Take a fixed positive integer physical L and \(t=LM\) on the original order, M the issued mesh denominator. Require the initial bound frequently on that order with nonnegative coupling. A sufficient nested condition is frequency in the returned outer volume indices and eventual validity at the inner cutoffs for those indices. Intersect with the eventual size conditions there. The implication is pointwise on the same good regulators, with no change of coupling or extraction. If the native periods eventually have form \(2\cdot2^j L,\ j\to\infty\), then the replacement \(L'=4096L\) uses \(j-12\) eventually. The ordinary finite boxes supply the seed, and the selected conclusion uses R57 and O09 with their reconstruction, matching and period hypotheses. Under these hypotheses the above route gives the conditional exclusion \(0<E\le u\) for \(u<\log(45/44)/L'\). This deliberately uses the older interface. It gives no improvement of the rate from direct growth estimates.

### 5. A failure mode of the raw join measurement

Consider R58 with time links present as variables. Under the normalized old law A take independent open and periodic strips of lengths s and t. Under the normalized new law B' concatenate them as in R58, moving the closing join from \(Y_{t-1}\to Y_0\) to \(X_s\to Y_0\), with the spatial half weights changed too. The new law is an open strip of length \(s+t\). Let U be the sum of the B temporal prices at the **new** join, evaluated with the same time links under either law. For any \(d\ge0\),
\[
 E_A e^{-dU}\le J(d)^{V-1}.
\]
In A the open component admits independent spatial site gauges on its last slice, acting also on the incident open links. They leave the closing time links of the separate periodic component alone. Average the observable over those gauges, discard all but a tree and integrate the leaves. This includes \(s=0\) by Haar invariance.

Under B', inserting \(e^{\beta U/2}\) replaces one step by \(T'\) with temporal coupling \(\beta/2\) and unchanged spatial weights. By the row bound and the projection,
\[
 E_{B'}e^{\beta U/2}
 =\frac{\langle 1,T^s T' T^{t-1}1\rangle}{O_{s+t}}
 \le \frac{J(\beta/2)^B}{\lambda}
       \frac{\sqrt{A_{2s}A_{2(t-1)}}}{A_{s+t}}
 \le C_0^B e^D,\qquad C_0=4\cdot 2^{3/2}/c,\quad s\ge1 .
\]
Thus the normalized Hellinger affinity satisfies
\[
 \int\sqrt{dA\,dB'}\le
  \left[J(\beta/2)^{V-1} C_0^B e^D\right]^{1/2}.                 \tag{5}
\]
Apply Cauchy–Schwarz after inserting reciprocal square-root weights. The upper log bound is \(-\frac34(V-1)\log b+\frac94\log b+O(V)\). It tends to minus infinity uniformly in **all** positive dressing lengths as \(t,\beta\to\infty\). In the arithmetic mixture with the actual unnormalized partition weights the label-switch probability is bounded by this affinity. Indeed \(2xy/(x+y)\le\sqrt{xy}\) for the two densities before dividing by the total mass.

For \(s=0\) the factor \(A_{2s}=1\) spoils this particular estimate. For all \(s\ge0\) use instead \(E_{B'}e^{\beta U/2}\le C_0^B/a\). With \(\beta>1\), the event \(G=\{U\le16V\log\beta/\beta\}\) has
\[
 A(G)\le e^{16V}J(\beta/\log\beta)^{V-1},\qquad
 B'(G^c)\le C_0^B a^{-1}\beta^{-8V}.
\]
Both vanish by (2) and the bound on J. The affinity is at most \(\sqrt{A(G)}+\sqrt{B'(G^c)}\). These statements concern the raw switch. Integrating the time gauges can increase affinity. Neither the gauge-integrated switch nor a staged algorithm such as R66 is ruled out. Poor overlap here is compatible with a partition ratio near one.

### 6. Gaussian U(1) comparison and the remaining inequality

Take the free noncompact Maxwell fluctuation control with zero modes removed and Gauss law imposed. A real transverse oscillator of spatial momentum magnitude \(\pi/t\) exists on side \(2t\). In lattice units its time action is the sum of \(\tfrac12(x'-x)^2\) and a mass term \(\tfrac12\mu^2x^2\) shared between adjacent steps, with \(\mu=2\sin(\pi/(2t))\). Its symmetric Gaussian kernel is proportional to
\[
  \exp[-(\cosh\omega)(x^2+y^2)/2+xy],\qquad
  \omega=2\operatorname{asinh}(\mu/2).
\]
For a direct check, acting on \(e^{-y^2\sinh\omega/2}\) reproduces the same Gaussian up to a constant. Acting also on polynomials of degree j preserves the degree filtration with diagonal factor \(e^{-j\omega}\) times that constant by completing the square. Orthogonalizing and using completeness of the Hermite functions gives the oscillator spectrum. This is the dispersion convention of R79, “Soft modes surviving the color singlet projection,” here with one Abelian polarization and no color projection.

Its thermal parameter \(x=e^{-t\omega}\ge e^{-\pi}\) yields
\[
 H_t^{\rm osc}=-\log(1-x),\qquad K_t^{\rm osc}
 =\log((1+x)/(1-x))\ge2x>1/16>61/1000 .
\]
For example \(e^\pi< (11/4)^3(7/6)<32\) from \(\pi<22/7\), \(e<11/4\) and the geometric series. Independent modes add nonnegative costs. Even the exact vacuum boundary therefore fails the open threshold, since \(H_t^{\rm osc}\ge x>1/32\). This comparison uses no fictitious uniform probability Haar boundary on a real oscillator. It tests the thermal step that would remain after a perfect dressing. It does not assert the same spectrum in compact SU(2).

## Not done / not checked

**GAP:** On the ordinary SU(2) boxes of the selected construction let
\(N_t(u)=\#\{i\ne0:\ -t\log(\lambda_i/\lambda)\le u\}\), counting multiplicities of positive eigenvalues off the vacuum. A precise sufficient estimate for the diagonal route, on the ordered good set of §4, is
\[
 \int_0^\infty e^{-u}N_t(u)\,du \ \le\ e^{61/2000}-1 .              \tag{6}
\]
The integral equals S by nonnegative summation. At the same t a necessary bound for \(K_t\le61/1000\) replaces the right side by \(\phi^{-1}(61/1000)\) on the small branch. Equation (4) explains the narrow difference between these thresholds. Neither bound follows from the overlap estimates. They require all physical modes, including the neutral ones. No twisted small-volume spectrum, independently tuned box, or growing physical L has been substituted. No formal replay or lattice acquisition was undertaken.

## Resume here

The open trial now has a prescribed finite accuracy budget. A new physical input must distinguish the thermal count from the Gaussian control. For a proposed upper count through energy U also pay the remaining integral above U. A bound only on the first excited eigenvalue cannot generally price that remainder.
