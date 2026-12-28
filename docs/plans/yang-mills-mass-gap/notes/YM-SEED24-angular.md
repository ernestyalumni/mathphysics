# YM-SEED24. What the low angular modes see at a Wilson crossing

## Result

There are reachable orders with \(\Theta(s^3)\) matched crossings in one pair of lists at \(w=d=1\). Use the earlier Poisson field of SEED19 and both actual reveal prefixes. On each such crossing write \(a_{je}\) for the incoming squared increment and \(P_{je}\) for the squared directional prediction, **before** division by \(a_{je}\). Write \(M^{\rm p}_{je}(n), M^{\rm w}_{je}(n)\) for the integrated squared projected predictions of SEED23b, respectively using polynomial tests with their actual Gram matrix and Haar harmonics divided by the square root of the true marginal density. For all sufficiently large \(\beta\), uniformly over the geometry below,
\[
 \begin{split}
 P_{je}&\ge c\,a_{je}/\beta ,\\
 M^{\rm p}_{je}(2)&\ge (1-C/\beta) P_{je},\\
 M^{\rm w}_{je}(n)&\le C d_n\beta^{-3/2}P_{je},
                  \qquad d_n=\sum_{\ell=0}^n(\ell+1)^2.             \tag{1}
 \end{split}
\]
Constants c and C are absolute and may change. This also applies to sums over the matched crossings. In particular a small fixed-degree result in the density-weighted tests can coexist with a nearly complete recovery by quadratic polynomials. The proof pays exceptional prefixes relative to the same force block. It does not assume that block carries a specified share of the total cost.

These are adjacent layers. They provide a control on the interpretation of low angular degree. At physical separation the exact block restrictions of §1 still apply. The finite-pair law used in (1) generally changes there.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED19–23b. The PI review of SEED23b supplied the stabilizer test. A same-family collaborator contributed the three-link curvature argument, derivative test and comparison of the two projections. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED19-field SEED20b-swaps SEED21-staples SEED23b-modes
do
    git show 71bde93d1:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Exact angular restrictions at a raw prefix

Use the ordinary periodic Wilson field and the ordered raw lists J and S of SEED20b. The earlier full pin R is at h, J at \(h+w\) and S at \(h+w+d\). Keep the original noisy history \(\mathcal D\), \(\mathcal E=(\mathcal D,R)\) and the common conditioning
\(\mathcal C=(\mathcal E,u_{<j},z_{<e})\). The fresh output is \(z=z_e\) and the input \(u=u_j\). The SEED23b conditional quantities are
\[
 \begin{split}
 H&=E[v_0(K^--E[K^-\mid R])\mid\mathcal E,J],\\
 A&=E[H\mid\mathcal C,u]-E[H\mid\mathcal C],\qquad
 T(z)=E[A\mid\mathcal C,z],\\
 a_{je}&=[|A|^2],\qquad P_{je}=[|T|^2],\qquad
 [f]=\tfrac12\int E[\sigma^2 f]\,dt .                                \tag{2}
 \end{split}
\]
Write p for the conditional Haar density of z given \(\mathcal C\). For the polynomial version project T in \(L^2(p)\) onto restrictions of polynomials of degree at most n on \(S^3\). For the weighted version project \(\sqrt p\,T\) onto the same space in Haar measure. In (1) take the bracket of the corresponding conditional squared projected norm. The true constant test has zero moment by centering. The weighted degree zero tests \(p^{-1/2}\) and can have a nonzero moment.

For this paragraph suppose the S vertices are disjoint from J, R and the fixed observations, as for \(d\ge2\). Include the two output endpoints as possibly isolated vertices of the graph of pinned \(z_{<e}\). A gauge preserving one connected component is determined along a spanning tree by its root value. In the tree frame the admissible root group is the common centralizer of the pinned cycle holonomies. Such gauges acting independently on components extend by the identity elsewhere. They leave the input and the conditioning unchanged and preserve the Wilson integral by change of variables. Thus the density given u, its mixture p, T and \(\sqrt p\,T\) are invariant under the induced action on z. Harmonic projections commute with the action. For the polynomial Gram test, the subspace and the true probability inner product are invariant as well.

* Different components permit a relative central sign. Odd degrees vanish. If one component is a tree, the action is transitive and the density given u is Haar, giving \(P_{je}=0\) for that geometry.
* Within one component use tree transports on both sides of z. The root group acts by conjugation. A tree gives one invariant character per degree. A single noncentral axis gives the diagonal matrix entries in its weight basis. Two noncommuting cycles leave only the center, acting trivially by conjugation.

Indeed degree \(\ell\) consists of matrix coefficients of the \((\ell+1)\)-dimensional irreducible of SU(2). They have the stated degree by the symmetric power construction, with their \((\ell+1)^2\) independent coefficients exhausting that spherical degree. Conjugation invariance selects commuting matrices. The torus weights \(-\ell,-\ell+2,\ldots,\ell\) are distinct. Independent chord coordinates at product Haar show that two independent cycles in a pinned component almost surely have noncommuting fundamental holonomies. Strict finite Wilson densities preserve that null-set conclusion. No smallness of the remaining modes follows from this symmetry test.

### 2. A reachable adjacent geometry and the actual matrix

Take \(w=d=1\), \(h\ge2,\ h+2\le D\) with D the distance from the outer to the inner endpoint in SEED19. If S is the terminal, use its raw list before projection. Choose the positive time facets of S, J, R at consecutive times. In the interior of the S facet, with margin at least five from its rim, choose base sites y at mutual spatial max distance at least six. One can use a spacing-six grid. At each base choose
\[
       u=U_1(y+e_0),\quad z=U_0(y+e_1),\quad
       z'=U_0(y+2e_1),\quad r=U_1(y+2e_0) .                         \tag{3}
\]
Here \(e_0\) is the time step, and the prime is a neighboring link on the same field. Put the selected u links last on J and the selected z links last on S in matching order. In particular every \(z'\) is already exposed. The matched crossing is the one moving z past u from the same base. The orders need not be fresh-square orders.

Every face of u is on J or meets S or R in the two time directions. Its upper face has just one R link, r. The two vertical connectors there are on J. Every face of z or \(z'\) uses only S and J links. The two shared squares are the time-direction-1 squares based at y and \(y+e_1\), with pairs \(u,z\) and \(z,z'\) respectively. There is no square containing \(u,z'\). No such square meets another selected patch. All nonselected partners are already pinned at the crossing, with \(z'\) temporarily freed below for an estimate. Thus later unexposed selected pairs factor off, and other free interior links have no incident face with the displayed variables. The argument uses only the local positive-anchor geometry.

Conditional on the prefix except for \(z'\), make separate orthogonal changes of the three quaternion variables, writing them as \(X,Z,Y\) respectively for \(u,z,z'\). These letters are local to the three-link integral. The conditional density relative to product Haar is proportional to
\[
 \exp\{\beta(b\cdot X+c_0\cdot Z+d_0\cdot Y+X\cdot Z+Y\cdot Z)\},
 \qquad |b|,|d_0|\le5,\quad |c_0|\le4.                              \tag{4}
\]
A shared real trace is an orthogonal bilinear pairing, by quaternion multiplication by the two fixed unit links and possible inversion. Keep the frame of Z fixed and rotate X and Y to remove these two matrices. All remaining terms are unit linear forms. The frames in (4) are fixed without \(X,Z,Y\). The actual crossing still conditions on Y, so it uses \(c=c_0+Y\) in the two-link law.

Since \(w=1\), the inward force at R is known given R and J. Its only dependence on this u is through the upper face in the r slot. In an orthonormal tangent frame at r the gradient of the normalized trace in that face is a linear function of X with three orthonormal rows. This follows by restricting an orthogonal bilinear form to the tangent space at r. Every term depending on a later pair has conditional expectation independent of u at this crossing. All other terms cancel, including the force centering at R. Consequently for the **actual** increment and the true prefix,
\[
             A=L(X-E[X\mid\mathcal C]),\qquad
             \|L\|_{\rm HS}^2=\beta^2\|(v_0)_r\|_{\rm HS}^2 .        \tag{5}
\]
Here L is the corresponding matrix after applying the field to the tangent slot, including its sign. Its squared norm is fixed before Y is given. These arguments are conditional on the noisy observations throughout. Among the three free variables the history has no further effect once R is fixed. The order of averaging in §5 uses the ordinary marginal of Y in (4).

### 3. An exceptional-set estimate uniform over the other pins

For a fixed Y let
\[
      f_Y(X,Z)=b\cdot X+c\cdot Z+X\cdot Z .
\]
At a maximizer \(X_*,Z_*\) write \(\lambda=|b+Z_*|,\ \eta=|c+X_*|\). Call Y exceptional if there exists a maximizer with \(\lambda\eta\le1+1/72\). Under (4),
\[
         \Pr(Y\text{ exceptional}\mid\text{other pins})
                                   \le C\exp(-c_1\beta)             \tag{6}
\]
for absolute \(c_1>0\). The other pins here exclude all three variables of (4).

Indeed at any maximizer of the full three-link exponent divided by \(\beta\), write \(\rho=|d_0+Z_*|\). A common perpendicular to the three maximizing unit vectors in four real dimensions supplies a unit tangent at all three. Along the three great circles with this common initial tangent the negative Hessian in order X, Z, Y is
\[
              \begin{pmatrix}
                 \lambda&-1&0\\ -1&\eta&-1\\0&-1&\rho
              \end{pmatrix}\succeq0 .
\]
The diagonal formulas use maximization in each spin separately. Thus \(\lambda,\rho>0\) and \(\lambda\eta\ge1+\lambda/\rho\ge1+1/36\) since \(\eta,\rho\le6\). Any other maximizing pair at this same Y would also maximize the triple, so none can be exceptional.

The parameter ranges in (4) are compact. The set of triples with exceptional Y is closed jointly with the parameters by retaining the pair witness, using continuity of the maximum over a compact set, and projecting the compact witness set. The deficit from the triple maximum is therefore at least a fixed positive number on this set if nonempty. In a product ball of sufficiently small fixed radius at any triple maximum the deficit is at most half this number, by uniform continuity. The Haar mass of this ball is uniformly positive. Comparison of the normalized integrals proves (6). This argument requires the third link to have its true distribution.

### 4. Two projections at an ordinary prefix outside the exception

Hereafter constants are uniform on the nonexceptional set. Each pair maximizer satisfies \(1/6\le\lambda,\eta\le6\). For \(\Delta X=X-X_*,\ \Delta Z=Z-Z_*\) one has the exact equality
\[
 f_Y(X_*,Z_*)-f_Y(X,Z)
   =\tfrac12\lambda|\Delta X|^2+\tfrac12\eta|\Delta Z|^2
                                         -\Delta X\cdot\Delta Z .   \tag{7}
\]
The right side is between absolute positive multiples of \(|\Delta X|^2+|\Delta Z|^2\), by the determinant margin and the trace bound 12. The maximizer is unique. Integrating the upper and lower Gaussian bounds in local sphere coordinates shows that the pair integral after removal of the peak exponential is comparable to \(\beta^{-3}\). In particular the Z marginal is bounded by \(C\beta^{3/2}\exp(-c_2\beta|\Delta Z|^2)\), and bounded below by \(c_3\beta^{3/2}\) on a cap of radius \(c_4/\sqrt\beta\). The latter follows by integrating the corresponding X cap. The same upper bound holds on the X side at its center.

Write \(E_c\) for expectation at this prefix,
\(a_c=E_c|A|^2,\ P_c=E_c|T|^2\). Then \(a_c\le C\|L\|_{\rm HS}^2/\beta\) by (7). The conditional mean of X given Z is
\[
 m_\beta(Z)=G(Z)\,m(\beta|b+Z|),\qquad
 G(Z)=\frac{b+Z}{|b+Z|},\qquad
 m(t)=\frac{\int x_1 e^{t x_1}dx}{\int e^{t x_1}dx} ,
\]
with zero mean at vanishing field. In this scalar integral \(x_1\) is a fixed real coordinate on the unit sphere. Hence \(T=L(m_\beta-E_c m_\beta)\). Uniformly near \(Z_*\),
\[
     m_\beta(Z)=G(Z)-\frac{3G(Z)}{2\beta|b+Z|}+O(\beta^{-2}).       \tag{8}
\]
For the derivation, integration by parts on the unit three-sphere gives \(tE(1-x_1^2)=3 E x_1\) in the tilt t. The same cap integration as in (7) gives \(E(1-x_1)^2=O(t^{-2})\). Substitute \(1-x_1^2=2(1-x_1)-(1-x_1)^2\). The lower bound on \(\lambda\) gives a common neighborhood for (8).

Use the tangent coordinate \(v=\Pi_{Z_*^\perp}Z\) in the positive chart. Denote the first and second derivatives of G there at zero by \(G_1,G_2\). For
\[
           U=\beta^{-1}\|L G_1\|_{\rm HS}^2+
                              \beta^{-2}\|L\|_{\rm HS}^2
\]
we claim, with an absolute \(c_5>0\),
\[
 P_c\ge c_5 U,\qquad E_c[e^{c_5\beta|\Delta Z|^2}|T|^2]\le C U .     \tag{9}
\]
First, the images of \(G_1,G_2\) together span \(\mathbb R^4\). The derivative is \(G_1 v=\Pi_{X_*^\perp}v/\lambda\). When \(X_*\cdot Z_*\ne0\) it maps onto \(X_*^\perp\), and unit length gives \(X_*\cdot G_2[v,v]=-|G_1 v|^2\). When the dot product is zero, the derivative spans the common perpendicular. Along \(v=X_*\) the second derivative is \(-Z_*/\lambda\), and along any unit common perpendicular it is \(-Z_*/\lambda-X_*/\lambda^2\), by differentiating the normalization. Compactness over \(\lambda\in[1/6,6]\) and unit directions gives
\(\|L G_1\|^2+\|L G_2\|^2\ge c_6\|L\|^2\) in Hilbert–Schmidt norms, first for one row and then by summation.

Up to a constant, \(L m_\beta(Z)\) is approximated by the polynomial
\[
                     Q(Z)=L G_1v+\tfrac12 L G_2[v,v].
\]
Use the constant \(L(G(Z_*)-3G(Z_*)/(2\beta\lambda))\). The local error is at most
\(C\|L\|_{\rm HS}(|v|^3+\beta^{-1}|v|+\beta^{-2})\)
by (8) and uniform bounded derivatives of the two displayed smooth functions there. The polynomial extends to the entire sphere, where the error is at most \(C\|L\|_{\rm HS}\). The marginal estimate after (7) makes the mean squared error at most \(C\beta^{-3}\|L\|_{\rm HS}^2\), also with the exponential weight in (9) for small enough \(c_5\).

On the lower cap, the law of \(\sqrt\beta\,v\) dominates a fixed positive multiple of Lebesgue measure on a fixed ball. On that ball the infimum of the squared polynomial norm over additive constants controls the sum of the squared linear and quadratic coefficients, by finite-dimensional norm equivalence modulo constants. Therefore
\[
      \operatorname{Var}_c Q\ge c_7
        \big(\beta^{-1}\|L G_1\|^2+\beta^{-2}\|L G_2\|^2\big)
        \ge c_8 U .
\]
Here vector variance is the sum of component variances. The error is \(O(U/\beta)\) in squared norm, which proves the lower bound in (9) for sufficiently large \(\beta\). For the upper bound use the upper cap estimate to integrate the two terms of Q with the weight. Subtraction of the unweighted mean preserves the stated order by Cauchy and bounded mean of the exponential weight. This proves (9).

Thus the centered quadratic trial omits at most \(C P_c/\beta\) in squared norm. On the other hand, for the density-weighted harmonics,
\[
 \begin{split}
 \|\Pi_n(\sqrt p\,T)\|_{L^2(dx)}^2
 &\le d_n\left(\int\sqrt p\,|T|\,dx\right)^2\\
 &\le d_n E_c[e^{c_5\beta|\Delta Z|^2}|T|^2]
                      \int e^{-c_5\beta|\Delta Z|^2}dx
       \le C d_n\beta^{-3/2}P_c .                                  \tag{10}
 \end{split}
\]
Here x is Z in its rotated frame and \(dx\) is normalized Haar. For the first line the sum of squares of a Haar-orthonormal basis is constant by rotations and integrates to \(d_n\). Both test spaces are preserved by the frame change.

### 5. Putting the actual weight back

At arbitrary Y, \(P_c\le a_c\le\|L\|_{\rm HS}^2\) by unit length. Average first in Y given the other pins of (4). By (5) the norm of L is unchanged. The nonexceptional set contributes at least \(c\beta^{-2}\|L\|_{\rm HS}^2\) to the average of \(P_c\) by (6),(9). The average of \(a_c\) is at most \(C\beta^{-1}\|L\|_{\rm HS}^2\). The exceptional contribution to either projected price or to the omitted polynomial price is at most \(C e^{-c_1\beta}\|L\|_{\rm HS}^2\). Its ratio to the lower bound for the average of \(P_c\) is \(O(\beta^2 e^{-c_1\beta})\) whenever L is nonzero. For zero L all these contributions vanish.

Multiply by the original history weight and integrate. This proves (1), including at infinite observation time by nonnegative integration and SEED19 §1. In particular the matched crossing is active exactly when \([\,\|(v_0)_r\|_{\rm HS}^2\,]>0\) in this range. The comparison is homogeneous in this mass. It imposes no lower cutoff on the mass of an active row.

## Not done / not checked

**GAP:** The distinction between a fixed Gram degree and a fixed density-weighted degree is proved at adjacent layers. Formula (1) does not show the matched slots have a positive fraction of the full field norm. The lower bounds are on conditional tests within the ordered comparison and imply no lower bound on the final predicted fraction. At \(d\) proportional to s, integrating the intervening links changes (4), and neither its three-link Hessian nor (9) has been justified there. The physical-width signed prediction and the continuum mass gap remain open.

## Resume here

At physical width use a fresh-square order and bound the mass of the actual increment on outputs of high curvature. A small low-degree density-weighted projection alone can also reflect concentration of the output law, as (1) illustrates.
