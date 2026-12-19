# YM-N35Cr. Scoped audit of the positive polynomial SU(2) angle pencil

## Verdict

REVIEW changes (two narrow specification clarifications),
same-family paper audit of N35C at
e8dc7c5b7dcc82e7c01e16287ef855acfea95981 and its supplement
420bd757d240ac8bc49f08b35b83da28e0995bcb.
The analytic polynomial transfer, normalized prediction
pencil and whole-ring degree estimate are correct with
the intended nonnegative Wilson couplings and consistent
elementary time conventions. I found no conceptual gap
in the finite-rank approximation argument. Before
implementation, clarify:

1. Explicitly impose \(\beta_t,\beta_s\ge0\) in Section 1.
   The positive Taylor coefficients and lower bound one
   require this.
2. In Section 3 use the elementary powers
   \(P_{\rm elem},th,(t-j)h,jh,P_{\rm elem}-th,
   P_{\rm elem}-(t-j)h\) for stride \(h\).
   Section 1 uses \(P\) for the elementary period,
   whereas Section 3's time indices are in stride units.
   The issued period need not be a multiple of the
   stride, so the actual elementary return arc should
   be explicit.

Additionally distinguish exact Haar gauge averaging
from a nonexact positive double quadrature: the latter
preserves kernel PSD, but has no automatically exact
gauge invariance or certified pointwise/Hellinger
comparison with the ordinary law. This distinction
is already implicit in the method and should be
kept as an implementation gate.

A different model family's review remains required.
No measurement, model call or Lean replay was made.

## 1. Gauge average, tree frames and positivity

For unit quaternions \(u,v\),
\(\tau(UV^{-1})=u\cdot v\). The elementary degree-one
kernel \(1+u\cdot v\) is the inner product of the
features \((1,u)\) and \((1,v)\), and takes values in
\([0,2]\). Its integer powers have tensor-power
feature maps. For \(\gamma\ge0\), adding these with
coefficients \(\gamma^n/n!\) gives a PSD kernel
with all pointwise values at least one, since the
degree-zero summand is one. Products over links
are PSD by tensor products and multiplication
by the same real endpoint factor at both ends
preserves PSD. The polynomial spatial factor is
positive pointwise at the stated nonnegative
coupling.

The bare temporal feature kernel \(K(U,V)\) is
unchanged by simultaneous gauge transformations
of both endpoints: left and right multiplication
of each quaternion by the same endpoints' group
elements are orthogonal maps. Let \(\phi\) be its
finite feature map. For exact gauge Haar,
\[
 \int K(U,gV)\,dg=\iint K(hU,gV)\,dh\,dg
       =\left\langle\int\phi(hU)\,dh,\int\phi(gV)\,dg\right\rangle .
\]
The first equality is by the simultaneous gauge
invariance and Haar translation invariance.
This proves PSD and independent endpoint gauge
invariance of the exact single- or double-averaged
kernel. Multiplying by the gauge-invariant
spatial endpoint functions retains both
properties.

The tree-frame assertion in the supplement is
also sound. Keep the root frame fixed to identity
and build the other vertex frames successively
from the tree edge variables, taking their
inverses if traversed backward. Conditional on
the preceding frames, the next tree edge is
independent Haar, so its new frame obtained
by multiplication is independent Haar as well.
This triangular change of variables takes
product tree-edge Haar into product nonroot
frame Haar. Conditional on the frames, the
independent chord link variables are translated
on the left and right to their tree-gauge
representatives, each preserving Haar. Hence
their joint law is product chord Haar,
independent of the nonroot frames. Independent
endpoint gauge invariance of the exact temporal
kernel permits integrating the redundant frames
separately at each slice without changing the
periodic product law or the predictions of
gauge-invariant tests. The latter means tests
invariant under the gauge action at their
respective slice endpoints, as in the gauge
physical setting. The residual simultaneous
conjugation of the chord variables by the
root group has not been removed; it remains
averaged in the physical kernel.

One additional false-positivity control:
a **positive one-sided** but nonexact quadrature
can also destroy PSD. On a single link use the
degree-one full-link kernel
\(K(u,v)=1+\gamma+\gamma u\cdot v\).
A positive single-node gauge quadrature
which takes the central element \(-1\) at
one vertex of one endpoint and the identity
at the other gives
\[
                      K_{\rm bad}(u,v)=1+\gamma-\gamma u\cdot v.
\]
It is pointwise at least one, yet on the
first quaternion-coordinate function its
Haar operator has eigenvalue \(-\gamma/4\).
Indeed \(\int v_1\,dv=0\) and
\(\int v_i v_1\,dv=\delta_{i1}/4\).
In contrast, the same double independent
finite positive quadrature on each endpoint
is exactly the inner product of two
equally averaged feature maps and preserves
PSD even before exactness. This supplies
a concrete implementation stress test.

Likewise pointwise order of two PSD
kernels is not operator order. For example
the entrywise difference of
\(\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)\)
and
\(\left(\begin{smallmatrix}2&1/2\\1/2&2\end{smallmatrix}\right)\)
has nonnegative entries but eigenvalues
\(1/2,-1/2\), even though both matrices
are PSD. The use of pointwise ring-law
comparison in N35C rather than an
operator-order eigenvalue comparison is
therefore essential.

## 2. Relative factors and the total original ring

After the common scalar shift, the temporal
link argument is at most \(2\beta_t\),
and each spatial half-weight argument
is at most \(\beta_s\). The positive
exponential tail from degree \(d+1\)
has successive term ratio at most
\(a/(d+2)\) when \(0\le u\le a\).
The geometric majorant, with the
factor \(e^{-u}\le1\), is exactly N35C
(2).

The elementary kernel has \(E\) temporal
link factors and two sets of \(S\) spatial
endpoint half-weights. Hence
\[
 c=(1-\delta_{d_t}(2\beta_t))^E
       (1-\delta_{d_s}(\beta_s))^{2S}
\]
is the correct constant. Exact Haar
gauge integration preserves those
pointwise relative bounds because all
integrands are positive. The shifted
kernel upper bound is
\(U=\exp(2\beta_t E+2\beta_s S)\),
and the lower bound of one for the
approximation is pointwise, not an
operator positive-definiteness assertion.
The finite-rank operator has an
infinite-dimensional zero space if
the remaining compact coordinate
space is continuous.

Over \(P_{\rm elem}\) ordinary steps,
the unnormalized ring density ratio
lies in \([c^{P_{\rm elem}},1]\).
Its partition ratio has the same bounds.
After normalization the probability
density ratio lies in
\([c^{P_{\rm elem}},c^{-P_{\rm elem}}]\),
so the squared-root pointwise maximum
difference bounds the Hellinger norm
by \(c^{-P_{\rm elem}/2}-1\).
Marginalization can decrease this
Hellinger norm, by Cauchy--Schwarz
on the conditional affinity. This
bound counts all elementary steps
and therefore accounts for the
actual closing arc, not just the
observed stride count.

The supplemental degree estimate
checks exactly. For \(m=d+1\ge6a\),
\(a/(m+1)\le1/6\), so the geometric
prefactor is at most 2. By
\(m!\ge(m/e)^m\) and \(e<3\),
\(\delta_d(a)\le2(3a/m)^m\le2^{1-m}\).
The rule \(m\ge\lceil\log_2(2K/\varepsilon)\rceil\)
for \(K=P_{\rm elem}(E+2S)>0\)
then gives \(K\delta_d(a)\le\varepsilon\).
By the elementary product bound
\(c^{P_{\rm elem}}\ge1-\varepsilon\).
The claimed
\(H\le(1-\varepsilon)^{-1/2}-1\le\varepsilon\)
follows from
\((1-\varepsilon)(1+\varepsilon)^2
=1+\varepsilon-\varepsilon^2-\varepsilon^3\ge1\)
for \(0\le\varepsilon\le1/2\).
If there are no local factors (\(K=0\)),
the kernel is already the constant rank-one
kernel and no degree estimate is required.
The earlier R428c L6f Section 1 at
cfa0858c does indeed use the shifted
positive Taylor spatial multiplier.

## 3. Haar polynomial integration and basis

The quaternion Haar moment formula
\(\prod_i(1/2)_{a_i}/(2)_{\sum a_i}\)
and the vanishing odd-coordinate moments
follow from the uniform direction of
four independent real standard Gaussians.
Grouping the coordinate pairs gives
the independent uniform radial ratio
\(s\in[0,1]\) (Beta(1,1)) and their two
independent uniform phases.

For a monomial of total quaternion
coordinate degree \(D\), the two
trigonometric phase polynomials
have all integral frequencies
of absolute value at most \(D\).
More than \(D\) equally spaced phase
nodes therefore integrate each
exactly. A phase pair with odd sum
of coordinate exponents averages
to zero; otherwise the radial factor
has integer degree equal to half
the total degree, no more than
\(\lfloor D/2\rfloor\). The stated
Gauss--Legendre rule integrates this
remaining factor exactly. Its algebraic
nodes, phase values and weights
still need certified evaluation
for a directed numerical result.

In implementation \(D\) must apply to
the **actual variable degree at the
given contraction**, rather than
only the Taylor degree of one
factor. As a simple safe count for
ordinary distinct links, a gauge
quaternion's degree is at most
\(d_t\) times its incident temporal
link count in the one-sided average
(count a self-link with multiplicity
two). Each chord quaternion in
one endpoint of the resulting
transfer has degree at most
\(d_t+d_s n_e\), where \(n_e\)
counts occurrences of that link
in the endpoint spatial face
polynomials. The same endpoint
count applies after gauge integration.
Intermediate Haar Gram integration
of two such kernel factors needs
twice the corresponding bound.
A reciprocal composition in the
later prediction Gram increases
the required degree again. Positive
cubature is exact if its specific
degree budget covers all those
polynomial products.

On the exact chord Haar space,
with a basis of polynomial
functions independent on the
quaternion spheres, the Gram
\(S\) is positive definite.
The restricted polynomials are
continuous and Haar has full
support, so pointwise independence
implies independence in \(L^2\).
Write the kernel as \(v(x)^T A v(y)\)
on a basis containing its entire
coordinate span. Symmetry gives
\(A=A^T\), and testing it with
\(v^T d\) yields \(d^T S A S d\ge0\).
Since \(S\) is invertible,
\(A\) is PSD. Kernel composition
against **exact chord Haar**
has coefficients
\(A_l=A(SA)^{l-1}
=S^{-1/2}(S^{1/2}AS^{1/2})^l S^{-1/2}\).
Thus every positive-time power is
symmetric and PSD. This identity
uses the true Haar Gram, not an
inexact sampled one without error
control.

## 4. Full normalized conditional pencil

For clarity at stride \(h\) let \(P_0\)
be the elementary period and \(t,j\)
be observed times in stride units.
Use
\(F=T_{th}(b,y)\),
\(R=T_{P_0-th}(y,b)\),
\(a_j=T_{(t-j)h}(b,x)\),
\(h_j=T_{P_0-(t-j)h}(x,b)\),
and transfer-power coefficient
\(A_{jh}\) in place of \(A_j\)
when subscripts count elementary
steps. All the remaining formulas
are exactly those of N35C under
that convention.

The prediction kernel relative
to the two actual marginals is
\[
       \ell_j(x,y)=\frac{Z_b v(x)^T A_{jh}v(y)}
                                     {h_j(x)F(y)}.
\]
Put \(\psi=v/F\). Its terminal
Gram relative to
\(\nu_b(dy)=F(y)R(y)\,dy/Z_b\)
is \(G=Z_b^{-1}\int (R/F) vv^T\),
positive definite since \(R/F>0\).
Integrating the two copies of
\(\ell_j\) against ancestor law
\(a_j h_j\,dx/Z_b\) gives the
coefficient matrix
\(B_j=Z_b A_{jh}J_j A_{jh}\), with
\(J_j=\int(a_j/h_j) vv^T\).
These are exactly (6), with the
single surviving factor \(Z_b\)
and single power of the ancestor
denominator.

For any terminal function orthogonal
to all components of \(\psi\), the
prediction \(L_j f\) vanishes
identically. The normalized finite
span is therefore complete for
all nonzero prediction modes, not
merely a chosen finite polynomial
trial span. In particular \(F\)
belongs to the original polynomial
basis span, so the normalized
span contains the constant.
Its \(f=\psi^T c\) has squared norm
\(c^TGc\) and \(M\)-quadratic form
\(c^T GBG c\), where
\(B=(1+q_0)B_1-B_2\).
Thus \(q_0G-GBG\succeq0\)
is exactly the full upper-edge
condition on this finite-rank
polynomial comparison law, since
the orthogonal complement has
zero \(M\).

The exact prediction operators
preserve constants by normalized
Markov composition on the ring,
so the corresponding coefficient
\(c_F\) lies in the literal nullspace
of \(q_0G-GBG\). The cross terms to
it vanish by symmetry. Testing
any linear complement then suffices.
This removes the unavoidable
analytic zero eigenvalue from
strict directed PSD tests; an
implementation must prove the
constant identity exactly, rather
than dropping a small numerically
computed eigenvalue without control.
Replacing the first \(q_0\) by
\(q_0+\eta_b\) bounds the exact
centered upper defect by \(\eta_b\),
while holding the original \(M\)
coefficient \(B\) fixed.

Finally the shifted transfer kernel
has pointwise \(1\le T_l\le U^l\)
under probability Haar convolution.
The Chebyshev polynomial residual
of (8) applies to each positive
scalar reciprocal in the Gram
matrices. Directing its range and
absolute integration errors,
and propagating them to the PSD
complement or defect test, is a
genuine separate numerical task.
Sampling favorable pins cannot
control the average: the weights
and sup defects must cover the
actual full pin law or be bounded
by another certified mean method.

In summary, the exact Haar
polynomial ring and its complete
normalized pencil are a valid
finite-regulator route to the
N35 weak comparison. The listed
clarifications avoid time-index
and quadrature errors in a future
implementation. No pointwise
truncation or finite-pencil result
alone establishes a physical
returned mass-gap estimate.
