# YM-R442b. A negative transverse coefficient for noncentral holonomies

## Result

Take one transverse square, period two in the x direction, common mixed
Wilson coupling \(t>0\), and a transverse Wilson coefficient \(u\) multiplying
the sum of the two fundamental half traces on that square. Fix every
x-holonomy magnitude at \(b\in(0,1)\), independently choosing its center sign.
For each fixed b and all sufficiently large t, the coefficient of \(u^2\)
in the log holonomy weight has a **negative Walsh coefficient** on each
adjacent pair of corners. With \(b=1/\sqrt{2}\) the adjacent coefficient is
\(-[17/2-9/\sqrt{2}]/(8t)+O(t^{-2})\). This concerns the full second-order
coefficient, including both equal- and distinct-layer terms. It is compatible
with strict positivity at the central configurations and its continuity at
each fixed t.

## Labels

**Conjectured** under the program's review convention. The result is a paper
asymptotic derivation at fixed b and period two.

## Evidence

### 1. Two-layer cylinder, orientations, and center choices

Use probability Haar measure on \(SU(2)\) and \(\tau(U)=\operatorname{Tr}(U)/2\).
Identify the unit-quaternion sphere with matrices
\[
 V=\begin{pmatrix}a&c\\-\bar c&\bar a\end{pmatrix},
 \qquad |a|^2+|c|^2=1.
\]
Write \(\mathbf i=\operatorname{diag}(i,-i)\). Set \(y=(1-b^2)^{1/2}\).
The independent center choices at vertices r are
\(\sigma_r(b\mathbf1+y\mathbf i)\). For \(\sigma_r=-1\), conjugation by
\(\begin{pmatrix}0&1\\-1&0\end{pmatrix}\) changes \(-b\mathbf1-y\mathbf i\)
to \(-b\mathbf1+y\mathbf i\). Hence one may take all representatives
\[
 H_r=\operatorname{diag}(e^{i\theta_r},e^{-i\theta_r}),
 \qquad \cos\theta_r=\sigma_r b,\quad \sin\theta_r=y,\quad
 0<\theta_r<\pi.
\]
Independent site conjugations of the holonomies change each transverse link
by the corresponding left and right endpoint actions. These changes preserve
its Haar measure, the seam weight and the plaquette traces.

Orient all four transverse edges \(e=(r,s)\) cyclically around the square,
and denote the two layers of a link by \(V\) and \(W\). If the original
orientation of a link is reversed, invert both links and exchange its
endpoints. The new seam argument is \(H_s V^{-1}H_r^{-1}W\). Its inverse
has the same real trace as the original \(H_r V H_s^{-1}W^{-1}\) by
cyclicity. The untwisted factor also has the same real trace. The cyclic
orientation is therefore valid on every edge.

In axial coordinates the two mixed plaquettes have weights proportional to
\(\exp(t\tau(WV^{-1}))\) and
\(\exp(t\tau(H_r V H_s^{-1}W^{-1}))\). Introduce
\[
 Q=WV^{-1},\qquad S(V)=H_r V H_s^{-1}V^{-1},\qquad
 R(V)=|1+S(V)|.
\]
Multiplication preserves conditional Haar at fixed V. The identity
\(\tau(Q)+\tau(SQ^{-1})=(1+S)\cdot Q\) uses the Euclidean scalar
product on the quaternion sphere. Define
\[
 Z_1(w)=\int e^{w\tau(U)}\,dU,\qquad A(w)=Z_1'(w)/Z_1(w).
\]
The conditional law of Q given V is the density
\(\exp[t(1+S(V))\cdot Q]/Z_1(tR(V))\) relative to Haar. Consequently
the law of V has density \(Z_1(tR(V))/\int Z_1(tR(V'))dV'\), and
\[
 \mathbb E[W\mid V]
      =\gamma(V)(V+H_r V H_s^{-1}),\qquad
 \gamma(V)=A(tR(V))/R(V).                                      \tag{1}
\]
Rotational symmetry of the conditional sphere law gives this first moment.
At \(R=0\) the continuous value of \(\gamma\) is \(t/4\). The factor
\(Z_1(t)^{-2}\) that normalizes the two individual Wilson factors cancels
from these conditional laws. Distinct transverse edges are independent at
fixed holonomies when \(u=0\).

### 2. Endpoint expansion for the earlier link

Let
\[
 Y=y^2,\quad T(V)=|a|^2-|c|^2,\quad
 \Delta_e=\theta_r-\theta_s,\quad R_e=2\cos(\Delta_e/2).
\]
The variable T is uniform on \([-1,1]\) under Haar. It is the scalar
projection of the conjugated imaginary unit \(\operatorname{Ad}_V\mathbf i\)
onto \(\mathbf i\), and the former is uniform on the two-sphere. Here
\(\tau(S(V))=\sigma_r\sigma_s b^2+Y T(V)\) and
\(R(V)^2=R_e^2-2Y(1-T(V))\). In particular \(R_e=2\) when the signs
match and \(R_e=2y\) when they differ. By (1), the earlier-link law of
\(R=R(V)\) has density proportional to \(R Z_1(tR)\) on
\([\sqrt{R_e^2-4Y},R_e]\), since \(dT=R\,dR/Y\).

The single-coordinate Haar density on \(S^3\) gives the exact formula
\[
 Z_1(w)=\frac{2e^w}{\pi}\int_0^2 e^{-w h}h^{1/2}(2-h)^{1/2}\,dh .
\]
The expansion \((2-h)^{1/2}=\sqrt{2}+O(h)\) on \([0,1]\) and an
exponential bound on the remaining integral give
\(Z_1(w)=C e^w w^{-3/2}(1+O(w^{-1}))\), for a positive constant C.
The numerator for the mean of \(1-\tau(U)\) has one extra power of h.
The two leading gamma integrals have ratio \(3/2\), so
\(A(w)=1-3/(2w)+O(w^{-2})\).

For fixed b, restrict R first to a fixed small neighborhood of \(R_e>0\).
The part outside this neighborhood has exponentially small probability
up to a polynomial in t. This follows from \(Z_1(tR)\le e^{tR}\) and
the lower bound obtained by integrating \(R Z_1(tR)\) for
\(R_e-1/t\le R\le R_e\). On the neighborhood the density is proportional
to \(e^{tR}R^{-1/2}(1+O_b(t^{-1}))\). Expand \(R^{-1/2}\) at \(R_e\)
and integrate \(R_e-R\) and its square against the exponential. This yields
\(\mathbb E(R_e-R)=t^{-1}+O_b(t^{-2})\) and
\(\mathbb E[(R_e-R)^2]=O_b(t^{-2})\). The identity
\(1-T=(R_e^2-R^2)/(2Y)\) therefore gives
\[
 \mathbb E(1-T)=\frac{R_e}{tY}+O_b(t^{-2}),
 \qquad \mathbb E[(1-T)^2]=O_b(t^{-2}).                           \tag{2}
\]
All errors here are uniform over the two sign choices at an edge for fixed b.
For terms involving \(\gamma\), the tail estimate also applies because
\(0\le A(w)\le w\) for \(w\ge0\). Indeed \(A(0)=0\) and the derivative
is a variance at most one, so \(0\le\gamma\le t\) on the full interval.

### 3. Both contributions to the log coefficient

Let \(F_j=\tau(\prod_{e\in\partial p} V_{e,j})\) at layers \(j=0,1\),
with the cyclic orientations already chosen. Multiplying both links on
one cylinder by \(-\mathbf1\) leaves the \(u=0\) law invariant and reverses
the sign of either \(F_j\). Thus the first log derivative vanishes.
Both layers have the same fixed-holonomy one-link law. To see this,
integrate at fixed W after \(Q=WV^{-1}\) and conjugate Q by \(H_r\).
Cyclicity of the seam real trace gives the marginal
proportional to \(Z_1(t|1+H_r W H_s^{-1}W^{-1}|)\).
The coefficient of \(u^2\) is therefore
\[
 W_2(\sigma)=\tfrac12\mathbb E(F_0+F_1)^2
              =\mathbb E F_0^2+\mathbb E F_0F_1.               \tag{3}
\]
The log normalization in (3) is relative to the unperturbed holonomy
weight at the same signs. With more transverse plaquettes of distinct
edge footprints, mixed-footprint second moments vanish by the same
simultaneous cylinder sign flip.

**Same layer.** The identity
\(\tau(U)^2=(1+\chi_2(U))/4\) uses the spin-one character.
The one-link spin-one mean is supported in weight zero on both ends.
Indeed the earlier-link density is invariant under separate left and
right multiplication by diagonal matrices, which commute with its
endpoint holonomies. Averaging the two circle actions projects onto
the two weight-zero spaces. The spin-one weight-zero matrix
coefficient is \(T(V)\), under the adjoint representation. Independence
around the square gives, by (2),
\[
 \mathbb E F_0^2
   =\tfrac14\bigl(1+\prod_e\mathbb E_e T\bigr)
   =\tfrac12-\frac1{4t}\sum_e R_e/Y+O_b(t^{-2}).                \tag{4}
\]

**Distinct layers.** The joint cylinder law is invariant under the
simultaneous left diagonal action at r on V and W and the simultaneous
right diagonal action at s. Hence \(B_e=\mathbb E_e[V\otimes W]\)
has only the weight-zero block on each end, in the ordered
basis \((\uparrow\downarrow,\downarrow\uparrow)\).
In that block \(V\otimes V\) has diagonal entries \((1+T)/2\)
and off-diagonal entries \(-(1-T)/2\). Inserting (1) therefore gives
\[
 B_e=
 \begin{pmatrix}
 D_e e^{-i\Delta_e/2} & -C_e(1+e^{-i(\theta_r+\theta_s)})\\
 -C_e(1+e^{i(\theta_r+\theta_s)}) & D_e e^{i\Delta_e/2}
 \end{pmatrix},
 \quad
 D_e=R_e\,\mathbb E_e[\gamma(1+T)/2],\qquad
 C_e=\mathbb E_e[\gamma(1-T)/2].
\]
In particular \(C_e=O_b(t^{-1})\), by boundedness of \(\gamma\)
near \(R_e\), (2), and the tail estimate. In the endpoint neighborhood
write \(d=1-T\). Use
\(R_e/R=1+(Y/R_e^2)d+O_b(d^2)\) and
\(A(tR)=1-3/(2tR)+O_b(t^{-2})\). This gives
\[
 \begin{aligned}
 D_e
 &=1+\left(\frac{Y}{R_e^2}-\frac12\right)\mathbb E_e d
                       -\frac{3}{2tR_e}+O_b(t^{-2})\\
 &=1-\frac1{2t}\left(\frac1{R_e}+\frac{R_e}{Y}\right)
                       +O_b(t^{-2}).
 \end{aligned}
\]
The first line uses (2) for the quadratic error in d and for
the mixed error \(d/t\).
By independence,
\(\mathbb E F_0 F_1=\tfrac14\operatorname{Tr}(\prod_e B_e)\).
A term in the trace using off-diagonal entries needs at least two,
so its contribution is \(O_b(t^{-2})\). The phases of each all-diagonal
term telescope in the cyclic orientation, since \(\sum_e\Delta_e=0\).
It follows that
\[
 \mathbb E F_0F_1=\tfrac12-\frac1{4t}\sum_e
             \left(\frac1{R_e}+\frac{R_e}{Y}\right)
                       +O_b(t^{-2}).                          \tag{5}
\]

### 4. Walsh coefficient

Equations (3)–(5) give
\[
 W_2(\sigma)=1-\frac1{4t}\sum_e h(R_e)+O_b(t^{-2}),\qquad
 h(R)=1/R+2R/Y.
\]
For an adjacent pair \(r,s\), average this expression against
\(\sigma_r\sigma_s\) over the sixteen equally weighted sign assignments.
Only the edge with endpoints r and s contributes to the leading term by
Walsh orthogonality. Its coefficient is
\[
 2^{-4}\sum_{\sigma}W_2(\sigma)\sigma_r\sigma_s
  =-\frac{h(2)-h(2y)}{8t}+O_b(t^{-2}),\qquad
 h(2)-h(2y)=(1-y)\left(\frac{4}{y^2}-\frac{1}{2y}\right)>0.    \tag{6}
\]
At \(y=1/\sqrt2\) the difference is \(17/2-9/\sqrt2\).
This proves strictly negative coefficients at sufficiently large t for every
fixed \(0<b<1\).
In particular there is no fixed center neighborhood that works for
every mixed coupling t. The endpoint estimates in (2) allow their
constants to depend on b, and the claim leaves the fixed-t continuity
conclusion of the central argument intact.

## Not done / not checked

The proof does not give a numerical lower threshold on t at a given b,
a sign statement at nonzero transverse coupling u, or a conclusion
about noncentral holonomy signs on an isotropic weak-coupling route.
No numerical measurement was used.

## Resume here

Independently audit the two cylinder moments, the two-dimensional invariant
block, and the uniformity of the endpoint remainder over the sixteen sign
choices. If a finite threshold is useful, bound the errors in (2), (4), and
(5) for one fixed b and compare them to the explicit coefficient in (6).
