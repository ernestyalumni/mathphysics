# YM-R505. Local covariance at small nonflat coarse observations

Use the SU(2) hard factor-two fiber and principal logarithms
centered at the unique constrained minimizer of R483b.
There are two extensions of the local cutoff bound R501.
For an arbitrary small background, a finite angular budget
gives a finite-period estimate. For a time-static spatial
background with identity temporal observations, a one-axis
slab argument replaces the total budget by its cost per
coarse-time step. The latter bound survives the exact
conditional vacuum limit. The flat joint moment estimate
R487 and the local weighted covariance estimate R501 are
inputs.

## 1. Angular budgets and normalized tails

Let \(w_E=\operatorname{dist}(W_E,1)\le\epsilon_*\) and
\(A(W)=\sum_E w_E\). Constants through this note depend
only on dimension, except for the indicated mark supports.
Let \(y_e\) be principal logarithms relative to \(u^*(W)\).
In the same Euclidean coordinates let \(H_0\) be the exact
flat fiber energy. There are nonnegative \(a_e\) with
\[
 \left| H_W(e^y u^*)-H_W(u^*)-H_0(e^y)\right|
       \le \sum_e a_e |y_e|^2,\qquad
 \|a\|_\infty\le C\epsilon_*,\qquad
 \|a\|_1\le C A(W).                                    \tag{1}
\]
Use the uniform stationary inverse with summable row
and column bounds to follow the geodesic \(W(t)\) from
identity to \(W\). Its \(\ell^1\) stationary displacement
bound is \(C A(W)\): the source is a sum of finite-range
terms of total norm \(C\sum_E w_E\), and the stationary
Hessian inverse has a uniformly bounded \(\ell^1\)
norm by its finite range and positive lower bound as
in R483b. Each plaquette Taylor Hessian difference in
the two frames is bounded by a constant times the
neighboring \(w_E\) and minimizer displacements. The flat
and moved centered energies agree through degree one
at the origin. Twice integrating the local Taylor
Hessian difference gives (1) on the full product
logarithm chart. This is the local estimate of R493
with the total bound retained explicitly.

For \(X_e=\sqrt\beta y_e\), write the Wilson density
ratio as \(e^{-\beta\Phi}/D_W\). Equation (1) bounds
\(|\beta\Phi|\) by \(\sum a_e|X_e|^2\). The R493
Bernoulli-selector consequence of R487 gives
\[
 {\mathbb E}_0 e^{\sum_e b_e|X_e|^2}
 \le e^{C\sum_e b_e}\qquad
             (0\le b_e\le c_0).
\]
Jensen and the flat second moments give
\(D_W\ge e^{-C A(W)}\). In particular, after choosing
\(\epsilon_*\) sufficiently small, for any such deterministic
\(b\) with \(b_e\le c_0/2\),
\[
 {\mathbb E}_W e^{\sum_e b_e |X_e|^2}
       \le e^{C(A(W)+\sum_e b_e)}.                     \tag{2}
\]
The ratio uses centered Haar coordinates in both laws and
thus the same exact product Jacobian. There is no
volume factor in the constant of (2).

For arbitrary \(W\), use \(A=A(W)\). Equation (2)
gives \({\mathbb P}_W(|y_e|>r)\le C e^{CA-c\beta r^2}\).
If \(A\le c_*\beta\) with \(c_*\) sufficiently small
relative to R501's good-chart radius \(r_0\), this
yields exponentially small bad events at radius \(r_0\).
For each fixed moment order integration of the minimum
of one and the displayed exponential bound gives
\(\|y_e\|_{p}\le C_p \sqrt{(1+A)/\beta}\).

## 2. Time-static backgrounds and a per-step budget

Suppose the prescribed spatial \(W_E\) are the same
on all even times, temporal \(W_E=1\), and the coarse
time period \(M\ge2\) is even. Define
\(A_s=\sum_{E\ {\rm spatial\ in\ one\ slice}}w_E\).
Then \(A(W)=M A_s\). The bound (2) alone has a poor
factor as \(M\to\infty\). Instead disseminate one mark
along time before applying it.

With the same spatial observations on each even
boundary, the two fine temporal crossings of a slab
are identical after translation, and reversing the
temporal observation preserves its fixed value one.
As in R487/R488 the unmarked site average is \(\Pi\),
the slab transfer is \(K=\Pi A_{\rm cross}^*A_{\rm cross}\Pi\),
and its kernel on the common conditioned space is
positivity improving. This construction uses no
spatial translation of the \(W_E\). The functions below
are invariant under site gauges fixed at the coarse
roots because the rooted forest transports both endpoints.

Take one free link in a closed slab, reconstructing its
rooted link word. The word remains inside that slab,
including at the two boundaries. Take the positive-valued slab
insertion \(f_e=e^{c\beta |y_e|^2}\) with \(c>0\) small,
and call the marked integral kernel \(B\).
For an even-plane boundary mark one may use a one-sided
boundary insertion, which is still a bounded marked slab
kernel. At finite lattice and beta these kernels are
Hilbert–Schmidt. Thus for even \(M\) Schatten Hölder
applied before taking any cutoff or limits gives
\[
  {\mathbb E}_W f_e
   = \frac{\operatorname{Tr}(B K^{M-1})}{\operatorname{Tr}K^M}
   \le \left[
     \frac{\operatorname{Tr}(B^*B)^{M/2}}
          {\operatorname{Tr}K^M}
    \right]^{1/M}.                                    \tag{3}
\]
Here \(B^*\) reflects the marked slab in time, including
its shifted reference word and its two boundaries.
The trace ratio on the right is an ordinary product
of the original and the time-reflected insertions in
alternating slabs. Gauge invariance under the unmarked
site averages leaves the same constrained Gibbs
integral. This also holds at two coarse slabs, with
distinct fine crossing labels.

Reflection and coarse temporal translation preserve
the constrained minimizer up to the rooted gauge.
Indeed they preserve the energy and observations on
the quotient, and R483b gives a unique minimizer.
The rooted chart is equivariant under coarse-time shifts,
so that minimizer is a one-slab profile. On replicated
profiles the action is exactly (M) times the same
one-slab action, including at (M=2) where the same
boundary values have distinct labels in the two slabs.
Each finite-period minimizer therefore minimizes the
same replicated-profile action. Uniqueness on any one
period proves that the profile used in the mark is
independent of (M).
Consequently the reflected marked cost compares a
bounded word in the links with the same word evaluated
at that minimizer. Its squared distance is bounded by
\(C_d\) times the sum of the squared link displacements
within that word, by bi-invariance and the triangle
inequality. Prescribed and forest factors are fixed and
make no displacement contribution. Across the
alternating collection there are at most \(C_d M\)
occurrences, with bounded overlap in the two successive
slabs. Choose \(c\) so the resulting coefficients in
(2) are at most \(c_0/2\). Equations (2) and (3) now give
\[
       {\mathbb E}_W e^{c\beta |y_e|^2}
                         \le e^{C(1+A_s)}              \tag{4}
\]
uniformly in even \(M\). This applies to even, odd and
crossing free links via the corresponding slab word.
It gives exactly the tail and moment bounds of §1 with
\(A=A_s\), independently of total elapsed coarse time.

## 3. Local cutoff and transfer consequence

Let \(A=A(W)\) in the finite-period setting, and let
\(A=A_s\) in the static spatial setting with even
coarse periods. Require \(A\le c_*\beta\). In the
moving chart the Hessian on a product of sufficiently
small balls has a uniform positive lower bound.
Indeed its difference from the flat center in absolute
block row and column sums is \(O(\epsilon_*+r_0)\).
Apply R501's convex wall and weighted covariance argument
to any inner set \(Q\) with its interaction boundary
inside the small chart. Mixed exterior-interior
derivatives remain uniformly bounded and finite range.
For chart Lipschitz functions of fixed supports,
the local event removal proof uses
\[
 \|f-f(0)\|_{4}\le C L_f\sqrt{(1+A)/\beta},
 \qquad
 {\mathbb P}\{\text{bad link in }Q\cup\partial Q\}
     \le C|Q\cup\partial Q|e^{-c'\beta}.
\]
The boundary interpolation in R501 uses the same
first and second moments of exterior displacements.
It follows that
\[
 |\operatorname{Cov}_W(f,g)|
 \le C L_f L_g\frac{1+A}{\beta}
       \left(e^{-c\,d(F,G)}+e^{-b\beta}\right)           \tag{5}
\]
for fixed support sizes, including contact with an
enlarged constant. The cutoff is removed in this
bound before any temporal limit. Geometry requires
fine extents at least four and even.

In the time-static setting in dimension at least three, use the even-plane observable
\(\min\{1,\beta(1-\tau(V_e(u_e^*)^{-1}))\}\) is
gauge invariant in the rooted frame and has principal
chart Lipschitz constant at most \(\sqrt{2\beta}\).
Take \(M\to\infty\) along even periods at each fixed
beta and transverse torus, using the positive compact
transfer in §2 and the same vacuum centering argument
as R501. Its marked weight below any fixed rate
\(0\le h<c\) obeys
\[
        \mu_{\beta,W}([0,h])
              \le C(1+A_s)e^{-b\beta(1-h/c)}.          \tag{6}
\]
The fixed physical coarse-step conversion multiplies
the rate threshold by the coarse time spacing as in
R488. If \(A_s\) is bounded the prefactor is uniform.
For \(A_s\le c_*\beta\) the polynomial prefactor still
allows an exponential bound at any fixed interior
rate. Arbitrary time-dependent fixed backgrounds
have no translation-invariant transfer assertion in
this argument.

The per-step hypothesis can hold on growing transverse
boxes with sparse data or small total angular cost.
The ordinary Wilson distribution on coarse configurations
has no proved estimate of that cost after a suitable frame
choice. Averaging these conditional estimates would also
leave the covariance of the conditional means, for which
R505 gives no bound. The marked weight estimate leaves
support exclusion and the continuum input open.
