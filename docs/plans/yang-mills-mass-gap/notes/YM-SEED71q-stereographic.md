# YM-SEED71q. A signed estimate for late links on a Wilson boundary

## Result

Consider an isolated opening in a plane of pinned tangential links. On the original periodic SU(2) Wilson field I obtain a Gaussian conditional relative entropy bound with a common center before and after supplying the remote sign. Here the error is averaged under the original histories, including the original sign. It controls **all** one-link tests and pays a portion of the actual signed sum in SEED71f–g.

Take the assumptions of SEED71f on the \(4s,8s,8s,8s\) torus with sufficiently large \(\beta\) and \(s\ge\beta\). For \(4\le r\le\beta^{1/4}\) integral, use one of these schedules.

* Start at the translated observations of SEED71pc, with any deterministic array of holes whose centers have mutual maximum distance at least \(20r\), at most \(s^2/100\) per longitudinal layer. Supply the signed exposed links elsewhere, then read these holes in any fixed order. The additional sign is \(S^\dagger=S\prod_j\xi_j\), with the product over the longitudinal layers. The same estimate applies directly with raw pins and S.
* Start at the actual blind cut \(\mathcal C=(B,D_{\partial,k})\) of SEED71f, \(2\le k\le s/2\). Leave a deterministic list of \(N_*\) transverse links for last, positive in a transverse spatial direction a, with \(t=2s,\ 0<x_j<k\) and both transverse spatial coordinates in \([s/4,3s/4]\). Require mutual maximum distance at least \(20r\). Restore the other coordinates first in any fixed order, then these links in any fixed order. Use either S or the fixed decoder T of SEED71f as additional sign.

For either schedule let h be the true prefix at a listed step, A the additional sign and V the new link in its observed coordinates. Write \(p=E[A\mid h]\), \(Q_h\) for the conditional Haar density of V and \(C_h=Q_h(E[A\mid h,V=\cdot]-p)\). Then
\[
 \boxed{\displaystyle
 E\int \frac{C_h(v)^2}{Q_h(v)}\,dv
       \ \le\ 2 I(A;V\mid h)
       \ \le\ C(r^{-1}+\beta^{-1}r^3) .}                           \tag{1}
\]
Conditional mutual information here includes the history average. Thus at \(r=\lfloor\beta^{1/4}\rfloor\) the selected late portion of the restoration sum is at most \(C N_*\beta^{-1/4}\), vanishing if \(N_*=o(\beta^{1/4})\). The remaining steps of that sum are open.

## Labels

**Conjectured** pending independent review. **Source-claims** for the strip bound, the geometry and the signed row identity. The PI suggested the half-space potential for SEED71j, checked the two-sided stiffness and suggested keeping the inverse chart distortion throughout. Author-side readers checked the half-space equations and the local pins. We use the standard Gaussian logarithmic Sobolev inequality. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R549-native-coarse-reduction SEED60-rotation SEED69-common-frame SEED71d-blanket SEED71f-restoration SEED71g-row-tests SEED71m-collar SEED71pc-translated-test SEED71pd-continuation
do
    git show 7f877ad00:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Local pins and the common root

Use \(\delta=\beta^{-1/2}\) and a lift at the hole tail, the root. Write l for the hole direction in the plane and n for the signed normal coordinate, zero on the plane. We need the following pinned and movable edges within maximum distance \(4r\).

In the first case the longitudinal hole has the high-plane geometry of SEED71pc §1. Every other tangential edge on the plane is pinned. The half with times below \(2s\) is free, including the normal bond into it. The other half and its outgoing normal bond are pinned. Work at the original law, with **no** deletion or bottom correction. In the exposed version hold the latent signs fixed during integration by parts. The actual readings h and \(S^\dagger\) are invariant in the allowed moves.

In the second case the opening is a restored transverse link. Every other nearby tangential edge of the plane is supplied. Indeed all such edges have inward parallel neighbors in F even across the ends of the erased interval. The anchors at times just below \(2s\) are in the neighboring time cell with no earlier pins. The outward time link at \(2s\) has no plaquette touching F. The links strictly above this plane within the patch also miss F. They are unobserved under the **sufficient** shell reading. Thus both normal halves including the normal bonds from the plane are free. The full unsimplified cut \(D_k\) or the extra O of the first schedule could change this fact. The low-plane pivot vertices are remote from the patch, as are the target, contact chart, connector and all P pins. The decoder uses the prism of SEED71f with one transverse spatial coordinate zero, so the patch misses its label support. It uses only the cut observations and those labels. The local moves therefore preserve h and either sign. One may do the entire construction on the original raw field, since both the previously read pivot products and the current tangent coordinate are unchanged by the local shifts except for the intended new reading.

Take a tangential plaquette t starting with the positive hole e, and let R be the three-edge detour between its endpoints. All three links are pinned. Fix paths \(g_x\) from the root to each vertex, first along the plane in coordinate order, then normal. Whenever the plane path uses the hole, replace that step with its detour. For a positive edge f from x to y let
\[
 L_f=g_x U_f g_y^{-1},\qquad A_f'=\delta^{-1}\operatorname{Im}L_f .
\]
On the raw field and at each fixed moment order \(p\ge2\), for all edges needed below,
\[
   \|L_f-1\|_p\le C_p\delta\sqrt r,\qquad
   \|U_{\square}-1\|_p\le C_p\delta                              \tag{2}
\]
for elementary squares. As in SEED69 (4), moving a step across a coordinate path uses a bounded number of unit-width strips of lengths \(O(r)\). Each detour changes a path by at most one plaquette chord. The paths to the tails of varied edges avoid that edge or end by its inverse. The only reroutings are on pinned edges. Thus the parallel left-generator identity of SEED69 (5) still holds. In particular the path for the hole generator is empty. Paths to the pinned edges use only the pinned graph in both geometries.

### 2. A single free tangential entry

Use the infinite planar model in one real color. In a free half orient the normal bonds from depth h to \(h+1\), with h now distance into that half. Reverse their coefficients on conversion to any opposite lattice orientation. Use \(d\) for link-to-plaquette difference, \(K=d^*d\), and normalized tangential Fourier measure on the three-torus. Put
\[
 q_i=e^{ik_i}-1,\quad\lambda=|q|^2,\quad L=\lambda-|q_l|^2,
 \quad \alpha+\alpha^{-1}=2+\lambda,\quad 0<\alpha<1 .
\]
Let \(s_f=1\) or 2 be the number of free halves and define
\[
 v^{-1}=\int\left[L+s_f(1-\alpha)L/\lambda+2-s_f\right]\,dk .
                                                                    \tag{3}
\]
Values at zero frequency are immaterial. This is bounded above and below by positive constants. On the plane take the tangential cochain \(a_t(0)=v\,{\bf e}_l\) in Fourier variables, a single link in position space. In every free half put
\[
 a_t(h)=v\alpha^h{\bf e}_l,\qquad
 a_n(h)=v(\alpha-1)\alpha^h\bar q_l/\lambda,\qquad h\ge0 .
\]
Take all other coefficients zero. The normal-tangential curl is
\(v(\alpha-1)\alpha^h(I-qq^*/\lambda){\bf e}_l\).
It is transverse, giving the normal equation. The interior tangential equation follows by \((1-\alpha)^2=\lambda\alpha\). At the hole the plane curl contributes the integral of \(vL\), each free side the integral of \(v(1-\alpha)L/\lambda\), and a pinned side contributes v. Hence \(K a=1\) on the hole and zero on all other free links. The pinned equations may have nonzero reactions.

For \(d_x=1+\|x\|_\infty\), coefficients are \(O(d_x^{-3})\), with first differences \(O(d_x^{-4})\) within each side. Indeed on tangential shells \(|k|\asymp\rho\) near zero, derivatives of order m of either symbol are bounded by \(C_m\rho^{-m}e^{-c h\rho}\). Use \(-\log\alpha=2\operatorname{arsinh}(\sqrt\lambda/2)\), and absorb powers of \(h\rho\) into the exponential. One difference inserts \(q_i\) or \(\alpha-1\), gaining a factor \(\rho\). Smooth dyadic cutoffs and Fourier integration by parts give at most \(C_M\rho^3(1+\rho|x_t|)^{-M} e^{-c h\rho}\) per shell, with the extra factor for a difference. Sum with \(M>4\), treating the smooth part away from zero by the same integration by parts.

Multiply the cochain at bond midpoints by a smooth cutoff equal to one through radius r and zero past \(2r\), with first and second difference bounds \(C/r,C/r^2\). Denote the result by a, reusing the symbol, and put \(w=d^*t-Ka\) with t the unit oriented face of §1. Then
\[
 \|a\|_1\le Cr,\quad \|a\|_2\le C,\quad
 \|da\|_1\le C\log(2r),\quad
 \sum_{\rm free}|w_f|\le C/r,\qquad a(e)=v .                       \tag{4}
\]
These are counting norms. The first two follow by shell counting. The third uses the first differences, allowing \(O(d_x^{-3})\) on an interface layer of dimension three. For the last sum, \(d^*t\) on the free set is exactly the unit hole. The cutoff commutator is supported in the annulus with a bounded stencil margin. In the bulk each entry is \(O(r^{-5})\) since K takes second differences, including mixed differences, and a differentiated cutoff multiplies one difference of the cochain or a twice-differentiated cutoff multiplies its value. On the \(O(r^3)\) interface bonds use \(O(r^{-4})\) from one cutoff difference and the amplitude bound, allowing a jump of normal components. This proves (4).

### 3. Common shift and score residual

Take the vector of three scaled scores \(Z_i=\delta^{-1}D_{a,i}S_{\rm act}\) for the Wilson action sum \(S_{\rm act}\) and the basis imaginary colors i. The generator uses coefficient \(a(f)g_x^{-1}i g_x\) at the tail of f, as in SEED69 (5). By (2) and the bounded parallel Hessian there, \(\|Z\|_4\le C\). The score law and all ordinary moments in this section are taken **before** conditioning.

For the raw link take \(q=U_e R^{-1}\) (reusing q for a quaternion) and put \(B=\sum_{\rm pinned} w_f A'_f\), a vector. Here B denotes a proxy, distinct from the boundary chart of SEED71f. This proxy reads only pinned links. We have
\[
          \|\delta^{-1}\operatorname{Im}q-B-Z\|_2
                       \le C(r^{-1/2}+\delta r^{3/2}).             \tag{5}
\]
For a face p let \(F(p)=\delta^{-1}\operatorname{Im}L_p\). In \(Z_i\), each direct insertion at a positive edge f contributes the oriented coefficient times \(F(p)\) paired with the i direction rotated by the boundary prefix, ending after the traversal for a negative edge. Replacing this rotation by identity costs \(C\delta\sqrt r\) in second norm per unit coefficient by (2) and Hölder. Thus the entire cost is at most \(C\delta r^{3/2}\) by (4). This leaves the vector pairing \(F(da)\). Next
\[
       \|F(p)-(d A')(p)\|_2\le C\delta r
\]
by the four-link expansion and (2). In \(F(t)-F(da)\) this costs at most \(C\delta r\log(2r)\), absorbed in (5). Now pair by parts. The result is \(\sum w_f A'_f\), whose free part costs at most \(C\sqrt r/r\) by (2),(4). The face t starts at the root so its framed holonomy is q. This proves (5).

In the first schedule with exposed readings, orient all supplied visible links by the estimates of SEED71pc §1. Form B with these oriented pins and let \(q=(\hat\xi_{r_e}\bar V_e) R^{-1}\), using the detour from those same oriented pins, where \(r_e\) is the longitudinal layer. At fixed auxiliary signs this changes q by at most a central sign. The proxy and the scaled imaginary q agree with their raw versions except with probability \(s e^{-c\beta s^2}\). The deterministic sizes are at most \(C\delta^{-1}(1+r)\) by (4) and bounded incidence. Thus (5) still holds. All following derivatives hold the signs fixed. No derivative of an orientation selector or a previously read link is taken.

### 4. Stereographic score and conditional information

Use the single chart
\[
        X=\frac{2\operatorname{Im}q}{\delta(1+\operatorname{Re}q)} .
\]
The pole has probability zero. Haar in these coordinates has Lebesgue density \(\rho(x)=c_\delta(1+\delta^2|x|^2/4)^{-3}\). If \(M(X)\) takes the three scaled unit left rotations of q to the coordinate variations of X (its columns), then
\[
 M(x)=(1+\delta^2|x|^2/4)\,O(x),\qquad
 \|M^{-1}\|\le1,\qquad \|I-M^{-1}\|\le C\min(1,\delta |x|).
\]
Indeed the inverse map has real and imaginary parts
\((1-u)/(1+u),\delta x/(1+u)\), \(u=\delta^2|x|^2/4\). Its metric is \(\delta^2 I/(1+u)^2\). The orthogonal part is smooth at zero with \(O(0)=I\), giving the last bound using compactness on \(\delta|x|\le1\). Also \(|\nabla\log\rho|\le C\delta\).

We need
\[
    \|X-\delta^{-1}\operatorname{Im}q\|_2\le C\delta^2,
            \qquad \|X\|_2\le C.                                  \tag{6}
\]
On the correct-orientation positive hemisphere the difference is at most \(C\delta^{-1}|1-q|^3\). Use the true sixth moment of the elementary chord. The other event has probability at most \(Ce^{-c\beta}+s e^{-c\beta s^2}\) by the one-face exponential bound and the orientation estimate. For \(2<p<3\) the Haar integral of \(|X|^p\) is \(O_p(\delta^{-p})\) by the pole dimension three. Conditional on every other link and signs the chart uses a fixed right translation and possible central sign. The link law has Haar peak \(C\beta^{3/2}\). Hence its p-th moment costs only a polynomial in \(\beta\). Hölder pays the exceptional second moment, proving (6).

At each prefix h and sign A let \(p_*(x)\) be the conditional Lebesgue density of X. It is smooth and positive on finite x by the one-link mixture with bounded field at each regulator. For compactly supported smooth tests in x, the scaled parallel integration by parts of §3 leaves h and A fixed. Its action on X is exactly \(v M(X)\), since the generator at the hole tail is in the root frame and R is pinned. The columns of \(M\) are divergence free for \(\rho\,dx\), being the images of scaled Haar rotations. Therefore
\[
 \nabla\log p_*=\nabla\log\rho
                  -v^{-1}M^{-\mathsf T} E[Z\mid X,h,A].
\]
This also follows by using arbitrary bounded tests of the invariant pins and sign in the original Haar identity. In particular one need not first estimate the probability of either sign.

Let \(\gamma_h=N(B,v I_3)\), the same Gaussian for both sign values. Put \(D=X-B-Z\). The exact score difference is
\[
 v\nabla\log(p_*/\gamma_h)
  =v\nabla\log\rho+E[D\mid X,h,A]
                  +(I-M^{-\mathsf T})E[Z\mid X,h,A].
\]
The second norm of the middle term is at most \(C(r^{-1/2}+\delta r^{3/2})\) by (5)–(6). The last term has second norm at most \(C\delta\) by the fourth moment of Z and
\(\|\min(1,\delta |X|)\|_4\le C\delta\), the latter by the positive hemisphere chord bound and the exceptional probability. This uses no fourth moment of the full stereographic coordinate.

Apply the Gaussian logarithmic Sobolev inequality in the form
\(D_{\rm KL}(p_*\Vert\gamma_h)\le(v/2)\int |\nabla\log(p_*/\gamma_h)|^2p_*\,dx\).
The integrated score estimate gives finite conditional Fisher information almost surely, so the square-root density is in the Gaussian Sobolev domain. For example, on a smooth positive bounded density ratio bounded away from zero, the Gaussian Ornstein–Uhlenbeck evolution with generator \(v\Delta-(x-B)\cdot\nabla\) has entropy derivative minus v times its relative Fisher information by integration by parts. The Gaussian averaging formula commutes the gradient through the semigroup with coefficient \(e^{-t}\). Conditional Cauchy then bounds the information at time t by \(e^{-2t}\) times its initial value. Integrating to equilibrium gives the stated constant, and Sobolev approximation of the square root with entropy lower semicontinuity extends the inequality. We get
\[
 E D_{\rm KL}(p_*\Vert\gamma_h)\le C(r^{-1}+\delta^2 r^3).
\]
This dominates \(I(A;X\mid h)=I(A;V\mid h)\) by the common-reference chain rule and the almost surely invertible h-dependent chart. The first inequality of (1) follows by Pinsker on the binary posterior relative to the prefix prior, since the absolute mean change is twice total variation.

### 5. The signed numerator under the blind-cut histories

For the second schedule take exactly the SEED71f order with the indicated list last. For row i write \(E_0\) for the law omitting the six squares of the current link and b for its staple including \(\beta\). Denote \(a(v)=E_0[e^{b\cdot v}\mid h]\), \(Z_h=\int a(v)\,dv\). Both the actual sign and the fixed parity are measurable off this link. The exact estimate on the centered omitted numerator is
\[
 \sum_{i\ {\rm last}} E
 \left[\frac1{Z_h}\int
 \frac{\big(E_0[(A-E[A\mid h]) e^{b\cdot v}\mid h]\big)^2}
      {a(v)}\,dv\right]
           \le C N_* (r^{-1}+\beta^{-1}r^3).                       \tag{7}
\]
The centering and outer expectations use the original law. The identity with the gains follows by restoring the actual factors as in SEED71f (7). Equation (1) proves the bound while retaining the conditional average inside each square.

More generally, on the **entire** fixed order, the sum of squared differences of the martingale increments for S and T is at most \(E(S-T)^2\le4\eta\), by orthogonality. This comparison costs no factor counting the restored links. For S itself let \(M_-\) be the conditional mean immediately before the last list. SEED71d and the pivot reduction give exactly
\[
 0\le E[E[S\mid B_{\rm chart},D_{\rm shell}]^2]-E M_-^2
                       \le C N_* (r^{-1}+\beta^{-1}r^3) .
\]
Here \(B_{\rm chart}=(P,W,[K])\) and \(D_{\rm shell}\) denotes the full distance-two shell. The cut bound of SEED71f (1) holds at the start of the order. It does not bound \(M_-\).

The issued coupling in R549 §2 allows \(r=\lfloor\beta^{1/4}\rfloor\) and \(k=\lceil5(1+6\beta)\log s\rceil\) on the test torus with \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) and fixed positive physical width. For example \(\lfloor\beta^{1/8}\rfloor\) holes fit at one internal level by taking spacing \(20r\) along one transverse coordinate. Their **total** squared gain is \(O(\beta^{-1/8})\). Take the cutoff at the issued index first, followed by the original outer returns.

## Not done / not checked

**GAP:** The last links have all nearby tangential pins. Earlier ones can lack them. Even if the per-link bound alone extended to every step, summing it over \(O(s^2 k)\) coordinates would be unaffordable. This proves a small late contribution only. No sign bound for the complete restoration, unsigned chart estimate, or physical seed follows.

## Resume here

The next estimate needs to exploit the joint structure of many restorations. The common score in §4 tests the actual signed gain after conditioning. An aggregate estimate must control the remaining strip without multiplying an ordinary one-hole error by its full area.
