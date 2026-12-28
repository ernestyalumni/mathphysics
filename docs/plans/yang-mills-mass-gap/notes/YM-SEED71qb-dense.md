# YM-SEED71qb. Joint signed restoration on a dense transverse patch

## Result

Keep the actual blind-cut order in SEED71f and the two-sided geometry of SEED71q. As before \(s\ge\beta\), \(2\le k\le s/2\) and the coupling is sufficiently large. Take \(r=\lfloor c_0\beta^{1/3}\rfloor\) for a sufficiently small fixed positive constant. Leave a nonempty set of N transverse links for last, with these conditions.

* Each link is on the high time plane \(t=2s\), in either of the two spatial directions a,b other than j. Its transverse spatial coordinates are between \(s/4\) and \(3s/4\). The longitudinal coordinates lie in d consecutive levels within \(1,\ldots,k-1\), using the smallest such interval.
* The tails have maximum-distance diameter at most \(r/\log(2r)\). There is no minimum separation.

Write h for the original reading just before these links, V for their joint reading, and A for S or the fixed decoder T. I obtain
\[
 \boxed{\displaystyle
 E\left(E[A\mid h,V]-E[A\mid h]\right)^2
     \le 2 I(A;V\mid h)\le C\,d^2 N\,\beta^{-1/3}.}                \tag{1}
\]
The left side equals the sum of the original centered row gains over the patch in **every** internal order. In particular an entire square of both orientations of side \(\lfloor\beta^{1/8}\rfloor\) at one level costs \(O(\beta^{-1/12})\) in total. One may take contiguous levels as well when \(d^2N=o(\beta^{1/3})\) within the stated geometry.

The proof uses the full matrix of the tangential response and an ordinary signed Wilson estimate for the nonlinear score error. There is no estimate in (1) on the signal already present at h.

## Labels

**Conjectured** pending independent review. **Source-claims** for the score estimates and history geometry. The PI suggested applying SEED69 §3 to the rotation error, checked the rail stiffness inequality and emphasized using unit boundary entries in the cochains. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED60-rotation SEED69-common-frame SEED71f-restoration SEED71g-row-tests SEED71q-stereographic
do
    git show 35f6870cc:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. A single pinned tree for all active coordinates

Use the local lift, the two free normal halves and the true sufficient shell of SEED71q §1. In particular there are no normal or off-plane pins in the patch. All remote data, including the pivot-coordinate readings and the prism variables needed for T, are fixed by the variations below. Take the root on the plane at the transverse coordinates of a chosen tail and the longitudinal level immediately preceding the first active level. At this root level both tangent directions a,b are supplied, even if the level is zero. All j rails in the patch are supplied. Use the **ordinary** signed coordinate tree from that root, with axes ordered a,b,j,normal. All plane paths are pinned and none uses an active link. This is also a valid unrestricted tree for ordinary scores, without rerouting. Beyond the plane the paths continue by a straight normal run. The local estimates of SEED69 use only coordinate ordering and hold after this permutation, on a lift well within all four periods.

Use \(g_x\) for these transports, \(L_e=g_xU_e g_y^{-1}\) on a positive link \(e=(x,y)\), \(\delta=\beta^{-1/2}\), and \(A'_e=\delta^{-1}\operatorname{Im} L_e\). Put \(D_0=2+\operatorname{diam}\) for the tail set. At distance t from any active tail, SEED69 (4), or directly the unit-width strips of SEED60, give at fixed orders p
\[
           \|1-L_e\|_p\le C_p\delta\sqrt{D_0+t},\qquad
           \|F(p')\|_p\le C_p,                                    \tag{2}
\]
where \(F(p')\) is the framed scaled imaginary part of the elementary plaquette \(p'\). These are ordinary original-law norms. The first bound follows by moving one step past at most three coordinate runs. For active links, for every fixed small \(\epsilon>0\),
\[
                  \Pr(|1-L_e|>\epsilon)\le C_\epsilon
                                    \exp(-c_\epsilon\beta/D_0)      \tag{3}
\]
by the same strips and SEED60 (1).

### 2. The full boundary reaction matrix

For each active e use the translated two-sided cochain \(a_e\) of SEED71q §2 with boundary value **one** at e. Its tangential values on the plane vanish everywhere else. Use the same cutoff radius r. Write \(K=d_1^*d_1\) with \(d_1\) the link-to-face difference. Let
\[
                 D_{ef}=(K a_e)(f)\quad (e,f\ {\rm active}).
\]
The cutoff has no effect on any of these entries. The one-plaquette stencils at all active links lie within the constant part of every cutoff.

For tangential Fourier variables \(q_i=e^{ik_i}-1,\lambda=|q|^2,\alpha+\alpha^{-1}=2+\lambda,\ 0<\alpha<1\), the infinite-plane reaction on a boundary vector has symbol
\[
            [\lambda+2(1-\alpha)](I-qq^*/\lambda) .
\]
Indeed the plane supplies the curl form and each normal side contributes the transverse first difference of the minimizing extension, as in SEED71q (3). Thus D is the real symmetric restriction of this operator. On vectors with no j component the plane alone bounds the quadratic form below by \(|q_j|^2\) times the squared amplitude, by Cauchy on a,b. Extending the active vector by zero, the resulting j differences include the Dirichlet end bonds of the d levels. The one-dimensional sine bound therefore gives
\[
                4\sin^2(\pi/(2(d+1)))I\le D\le14 I.              \tag{4}
\]
The same notation includes the tensor product with the identity on three colors.

Define the three-vector \(Z_e\) by the scaled parallel scores of \(a_e\). The generator inputs for its components have coefficient \(g_x^{-1}i g_x\) in basis color i multiplied by the cochain. Each input moves only one active coordinate on the plane and moves only free links off it. Put
\[
     B_e=-\sum_{f\ {\rm pinned}}(Ka_e)(f)A_f'.
\]
The sum uses the pinned plane links in the support. Thus B is h-measurable and does not use the choice of A. By the cutoff argument in SEED71q (4),
\[
     \sum_{f\ {\rm free,\ off\ plane}}|(Ka_e)(f)|\le C/r .
\]
All these free coefficients occur only near the cutoff annulus. In the next two sections the goal is to compare \(Z_e\) to \((D A')_e-B_e\), using only the active entries in the matrix product.

### 3. Signed rotation error at radius of order \(\beta^{1/3}\)

I claim the following estimate per active e at the original probability law:
\[
         \|Z_e-(D A')_e+B_e\|_2
                 \le C\left[r^{-1/2}+\delta(r+D_0\log(2r))\right].
                                                                    \tag{5}
\]
The cochain has inverse-cube amplitude about e. In a dyadic shell of size t about e the sum of \(|d_1 a_e|\) is bounded by a constant, using the inverse-fourth difference bound and \(O(t^3)\) interface entries of size \(O(t^{-3})\), including in the cutoff shell. Therefore the four-link expansion using (2) gives
\[
 \|F(d_1 a_e)-\langle Ka_e,A'\rangle\|_2
    \le C\delta\sum_{t\ {\rm dyadic}\le 8r}(t+D_0)
    \le C\delta(r+D_0\log(2r)).
\]
The free off-plane part of this pairing has second norm at most \(C/\sqrt r\) by (2) and §2.

It remains to replace \(F(d_1 a_e)\) by \(Z_e\). Take \(J=128r\) with \(4J^3\le\beta\), choosing \(c_0\) accordingly. The difference in each tested component is a bounded number of groups
\[
                        \sum_j b_j Y_j F_i(f_j).
\]
Here i is a fixed component within the group, \(f_j\) an incident face based at \(x_j\) and \(b_j\) the signed cochain value at its edge occurrence. The rotation difference \(Y_j\) is a component of the difference of the tested generator and its rotation by the appropriate framed boundary prefix. This is the action incidence identity of SEED69 §2. In particular the multiplicity per base is bounded,
\[
 |b_j|\le C(1+|x_j-x_e|)^{-3},\quad
 \sum_j |b_j|\le Cr,\quad
 \|Y_j\|_4\le C\delta\sqrt J .
\]

At each face use the **unrestricted** auxiliary score \(Z_j'\) of SEED69 (6), with its point potential of initial radius \(\lfloor2^{-20}J\rfloor\) and this same tree and color i. The displaced version of (15) there gives
\[
                     \|F_i(f_j)-Z_j'\|_4\le C/\sqrt J .
\]
Indeed every starting face lies within \(D_0+2r+O(1)\) of the root. The subsequent displacements sum to at most \(3\sum_l\lfloor 2^{-20-l}J\rfloor\) up to the incidence margins. All supports stay within J. No new conditioning has been imposed on these estimates. By Hölder the summed residual costs \(C\delta r\).

For the score part \(W=\sum b_jY_j Z_j'\) apply SEED69 §3 at order two. To specify the applicability, let \(\partial_j\) be the auxiliary scaled derivative. The inverse-cube coefficients are summable on each of the four monotone runs, so \(|\partial_j Y_j|\le C\delta\). The weighted deterministic majorants for \(|\partial_j Y_k|\) sum over j with \(|b_j|\) to at most \(C\delta\) uniformly in k. Indeed the inverse cubes convolve to an inverse square, also summable on each run. Parallel site terms cancel from the real action Hessian, giving
\[
        |\partial_j Z_k'|\le C(1+|x_j-x_k|)^{-2},\qquad
        \sum_{j,k}|b_j b_k|\,|\partial_j Z_k'|\le Cr .
\]
These are SEED69 (12)–(14), using only a deterministic majorant in the second estimate. Integrating \(Z_j'\) against \(Y_j W\) thus gives
\[
 E W^2\le C\delta r\|W\|_2+
                 C\delta^2 r\sqrt J + C\delta^2 J r .
\]
The crossed derivative on a rotation uses \(\|Y_j Z_k'\|_1\le C\delta\sqrt J\), and that on a score uses \(\|Y_j Y_k\|_1\le C\delta^2 J\). Since \(J=128r\), this proves \(\|W\|_2\le C\delta r\), finishing (5). It is essential that the auxiliary integration is over the original full field. It can vary links of h. Only the main cochains are used in the conditional differentiation.

### 4. Joint Gaussian comparison

Use the pinned root frames to define, for every active edge,
\[
        X_e=\frac{2\operatorname{Im} L_e}{\delta(1+\operatorname{Re}L_e)} .
\]
Together these are an h-dependent invertible reading of V up to null sets. At fixed h the frame paths contain no active coordinate. By (3) and the same conditional Haar peak argument as in SEED71q (6),
\[
        \|X_e-A'_e\|_2\le C\delta^2 D_0^{3/2},\qquad
        \|\min(1,\delta|X_e|)\|_4\le C\delta\sqrt{D_0}.
\]
Indeed on the positive hemisphere use the cubic error and the sixth moment in (2) at active edges. Off it use a fixed order strictly between two and three under the unconditioned chart. Conditioning on every other link fixes the frames, giving a Haar peak at most \(C\beta^{3/2}\), and the probability in (3) pays every fixed polynomial loss here.

Let \(\rho\) be product stereographic Haar density, M block diagonal with the scaled left-generator matrices of SEED71q §4, and set
\[
                R_0=DX-B+\nabla\log\rho(X)-M^{-\mathsf T} Z .
\]
The free unit entry on the plane and invariance of all frame paths for the main cochains ensure this block-diagonal derivative. Write \(\gamma_h=N(D^{-1}B,D^{-1})\). Conditional Haar integration by parts gives
\[
            \nabla\log(p_{X\mid h,A}/\gamma_h)(X)
                                      =E[R_0\mid X,h,A].            \tag{6}
\]
The proof is the columnwise identity of SEED71q §4, using the joint conditional density and holding every pin and A fixed. The density is smooth and positive at finite chart coordinates by integration of the positive action against the fixed hidden fibers.

From (5), the squared norm in mean of \(DA'-B-Z\) is \(O(N/r)\), since \(D_0\log(2r)\le C r\) and \(\delta^2r^3\le C\). For the change from \(A'\) to X use the upper operator bound in (4), costing at most \(CN\delta^4 D_0^3\) in squared mean. Each inverse distortion error against Z has second norm at most \(C\delta\sqrt{D_0}\) by Hölder and the bounded fourth norm of \(Z_e\) from SEED69 (5). Each Haar score costs \(C\delta\). Consequently
\[
       E\|R_0\|^2\le C N/r,\qquad
       E\|D^{-1/2}R_0\|^2\le C d^2 N/r .                           \tag{7}
\]
Whiten (6) and apply Gaussian logarithmic Sobolev as in SEED71q. The average relative entropy against the common \(\gamma_h\) is at most half the second bound. This proves (1) by the chain rule and binary Pinsker. No independence of the openings under the original law or the comparison is required.

By martingale orthogonality the same joint update is the sum of the conditional gains in SEED71q (7) in any order on the remaining patch. The number of conditioned rows in the full strip does not multiply the right side of (1). The bound prices only this terminal patch. For instance d and both transverse side lengths can all be \(\lfloor\beta^{1/20}\rfloor\) when k fits. With both orientations \(d^2 N=O(\beta^{1/4})\) in this case as well.

## Not done / not checked

**GAP:** The signed gains before h are unpriced here. The estimate uses a fully supplied root plane and no unobserved transverse variables elsewhere in the local plateaus. It cannot be applied independently to successive dense panels without checking those conditions. Keep the cutoff at \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) for each fixed issued index before the original outer returns. No full sign or mass-gap estimate follows.

## Resume here

The square in (7) is an ordinary score error. To exploit signs, retain the centered conditional covariance of the whitened error with the actual parity during a Gaussian observation of X.
