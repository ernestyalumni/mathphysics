# YM-SEED71qvzxb. A finite signed integral on the full Wilson window

## Result

Use the fundamental SU(2) physical transfer T of SEED71qvzx on
spatial side \(2m\), \(N=(2m)^3\), with \(C=T^m\), \(\lambda=\|T\|\).
Write \(W=\beta N\). Assume rational \(\beta>0\), \(m\ge2b\),
and \(2\le h<b\). We allow the additional spatial half-translation
projection in T. The two smoothing operations considered here are

* the independent link heat of SEED71qvzi on \(3N\) raw spatial links, with
  degree \(\ell\) weighted by \(\ell(\ell+2)/\beta\),
* the ordered spherical Poisson smoothing of SEED71qvzg on \(2N+1\)
  triangular spatial coordinates, with degree \(\ell\) on coordinate j
  weighted by \(j\ell\).

Use the operator on the appropriate Haar space in each case and set
\[
 B_t=S_{t/2} C S_{t/2},\qquad
 K(t)=2\log\operatorname{Tr}B_t-\log\operatorname{Tr} B_t^2 .
\]
Here \(S_t\) applies the indicated exponential weights. In both cases
\(K(0)=K_m,\ K(\infty)=0\).

For \(0\le t_0\le t_1\le\infty\) and \(\alpha\le\omega\) consider
\[
 \begin{split}
 I_+ &=\int_{t_0}^{t_1}1_{\{\alpha\le K(t)\le\omega\}}
                                      (-K'(t))_+\,dt,\\
 I_- &=\int_{t_0}^{t_1}1_{\{\alpha\le K(t)\le\omega\}}
                                        K'(t)_+\,dt .
 \end{split}                                                       \tag{1}
\]
Either level can be rational, and the lower or upper edge can
also be \(-\infty\) or \(+\infty\), respectively. At coincident times
or coincident finite levels return zero directly. For the latter use
that a differentiable function has derivative zero almost everywhere
on each level set. For the endpoints take rational
\(z=e^{-t/\beta}\) in the heat case or \(z=e^{-t}\) in the Poisson case.
Section 5 also treats effectively given endpoints. This includes the
interior window with \(x=t\sqrt\beta\) of SEED71qvzi and SEED71qvzk.
For example the first integral is the integral of the positive part of
the inward response \(-tK'(t)\) against \(d\log x\) in the specified band.

For integer \(v\ge1\) there are deterministic rational intervals of
length \(2^{-v}\) for (1), with the same bound also available for
their sum and difference. The algorithm charges all matrix entries.
Put
\[
  V=1000(1+v+\lceil W\rceil+\lceil\log_2(2m)\rceil),\qquad
  F=\log\operatorname{Tr}[(T/\lambda)^h].
\]
Up to a polynomial in the input bit lengths, m and V, the bit cost is at most
\[
           \exp\{C_0[bm^2\log(mV)+F+
                          h(F+V)/(b-h)]\}.                        \tag{2}
\]

In particular the subvolume rates of SEED71qvzx §7 survive when
\(v=O(\beta N),\ \log m\asymp\beta\to\infty\). These are complexity
bounds. A calculation large enough to use this result at physical
coupling can still be infeasible.

## Labels

**Conjectured** pending independent review. **Source-claims** for the
Wilson transfer convention, SEED71qvzx, the signed stability estimate of
SEED71qvzl and the short-period entropy inputs for the quoted rates.
Independent readers checked §§1–6 on paper. The integer sandwich follows the parallel suggestion to keep the
signed contractions rational. This is a paper calculation.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvzx-deterministic-thermal-count SEED71qvzl-short-cylinder SEED71qvze-thermal-cubature SEED71qvzg-poisson-seam SEED71qvzi-signed-heat SEED71qvzk-two-end-scores SEED71qvzo-mixed-transverse-entropy
do
    git show 19c482e7f:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Rational reconstruction

Use SEED71qvzx §§1–6 with accuracy \(2^{-V}\). Write
\(\widetilde T=c_0 T_0\) for the continuous polynomial transfer with
the common scalar included. Let \(K=\widetilde T^b/\widetilde Z_b\)
and \(A\preceq K\) the selected positive operator there. The definition
of K in this paragraph is a kernel normalization. We use \(K(t)\)
for the log cost in (1). Exactness of the polynomial Gram rule leaves
\(\operatorname{Tr}(K-A)\le\tau\) also on the continuous space. Put
\[
 a=\lfloor m/(2b)\rfloor,\qquad r=m-2ab,\qquad
             C_*=\widetilde Z_b^{\,2a} A^a\widetilde T^r A^a .
\]

Write \(\rho,\tau,\sigma\) as in SEED71qvzx (4), §3.
Both approximating operators are positive semidefinite. By the
trace-norm bound of §7 of that note and integer telescoping,
\[
 \lambda^{-m}\|C-C_*\|_1\le
     3m\rho Z_1/\lambda+2a\tau/\sigma
                  \le 2^{-V} e^{12W}.                            \tag{3}
\]
In fact \(Z_1\le1,\ \lambda\ge e^{-12W}\) and replacing a normalized
power \((K/\sigma)^a\) by \((A/\sigma)^a\) costs at most
\(a\tau/\sigma\) in trace norm. The other factors divided by their
norm bounds are contractions. No commutation with A is required.

By the Perron equation and the pointwise upper bound 1 for T,
the positive unit top vector \(\phi\) satisfies
\(\lambda\phi\le\int\phi\). Integrating against \(\phi\) gives
\(\langle 1,C1\rangle/\lambda^m\ge\lambda\).
Consequently the analogous constant for \(C_*\) is at least
\(e^{-12W}-2^{-V}e^{12W}>0\). Apply SEED71qvzl §5 to these two
operators divided by \(\lambda^m\), passing through the common
positive upper operator from the Jordan decomposition of the
difference. If k is the cost function for \(C_*\), then
\[
 \sup_t|K(t)-k(t)|+\int_0^\infty|K'(t)-k'(t)|\,dt
                \le 2^{-V/2}=:\delta.                            \tag{4}
\]
Both costs tend to zero at infinite time, by projection to the
constant and the two strictly positive denominators.

Let \(X\) be the selected list, \(\mathcal W=K(:,X)\),
\(G=K(X,X),\ J=K^2(X,X)\), and \(Z_{0,b}=\operatorname{Tr}T_0^b\).
The common scalar \(c_0^m\) cancels from k. Its removal leaves
\[
 c_0^{-m}C_*=\mathcal W H\mathcal W^*,\qquad
 H= Z_{0,b}^{2a-2}D_a T_0^{2b+r}(X,X)D_a,\qquad
 D_a=G^{-1}(JG^{-1})^{a-1}.                                       \tag{5}
\]
Indeed \(A^a=\mathcal W D_a\mathcal W^*\) and
\(\mathcal W^*T_0^r\mathcal W=T_0^{2b+r}(X,X)/Z_{0,b}^2\).
Formula (5) uses only integer powers and cylinders of length \(<4b\).
It also holds at \(r=0\).

### 2. Polynomial smoothing in a local contraction

Let l be the actual truncation degree from SEED71qvzx (4) at
accuracy \(2^{-V}\), so \(l\le 256V\). Every column of \(\mathcal W\)
is a polynomial of degree at most \(5l\) on each boundary link. On
a single unit-quaternion coordinate the projection to degree d has
kernel
\[
             (d+1) U_d(x\cdot y),\quad
 U_0(u)=1,\quad U_1(u)=2u,\quad U_{d+1}(u)=2uU_d(u)-U_{d-1}(u)
\]
by SEED71qvzg §1. A polynomial of degree D has no spherical degree
above D. Thus in the raw heat case take \(D=5l\) and insert on
each boundary link
\[
             \sum_{d=0}^D z^{d(d+2)}(d+1) U_d(x\cdot y).
\]

For Poisson first restrict each column to the spatial tree of
SEED71qvzg §1 set to the identity. This leaves product Haar on
the chords because the column is site invariant, and the rotations
at the nonroot sites remove precisely the Haar tree coordinates.
This argument takes place on the continuous polynomial kernel before
integrating by cubature. The ordered change from these chords to the
pivots of that note also preserves product Haar. Each pivot is a
single chord or a face involving at most four chords. Conversely each
chord can be written as a word of at most \(100m^3\) pivots and inverses.
For an ordinary chord the two later-axis edges of the predecessor
square are tree edges. At most \(6m\) steps decreasing the base sum
reach a tree edge. For a wrap chord there are at most \(4m^2\)
transverse predecessor steps, each adding a pivot and at most two
ordinary edges. Inversion is linear on unit quaternions. Consequently
the pivot degrees of a column are at most
\(D=100m^3(3N)5l\). Insert at position j
\[
             \sum_{d=0}^D z^{jd}(d+1) U_d(x_j\cdot y_j),
\]
where both arguments are now evaluated as local functions of the
two sets of chords. No long inverse word is used in the contraction.
The translation projection, if requested, occurs in the original
transfer. The Poisson operator need not commute with it.

In both cases compute
\[
          L(z)=\mathcal W^* S_t\mathcal W.                        \tag{6}
\]
The two outer arguments integrated at the smoothing cut can use a
new positive rational Haar rule exact through \(20(D+l)\) separately
per independent link. A chord is in at most four spatial face pivots
and at most one single-link pivot. All remaining integrations on
the two b-cylinders use the original rules. This proves exactness
including the endpoints \(z=0,1\).

The degree of L is bounded respectively by
\[
  g=3N D(D+2)\quad\text{or}\quad g=n(n+1)D,\qquad n=2N+1.
\]
In either case \(1\le g\le2^{100}(2m)^{40}V^4\).
Use coefficient arithmetic or interpolate at \(g+1\) rational points.
The interaction supports meet either one spatial plane or two
neighboring planes in the sweep of SEED71qvzx §5. In the optional
translation case sweep in a direction perpendicular to the shift.
Each variable has at most a polynomial in \(mV\) possible labels,
and the plane cost is \(\exp[O(bm^2\log(mV))]\). The number of
polynomial evaluations adds only polynomial factors. Local entries
have common denominators with polynomially many bits by the recurrence,
the Haar rule and SEED71qvzx §6. Clearing them as in that section
bounds the bit lengths of a full contraction by a polynomial in
\(m,V\) and input bit lengths. The same applies with polynomial
dependence on the selected rank after (5), (6) and interpolation by
a rational Vandermonde system. This proves (2) up to the final scalar
processing.

### 3. Two positive polynomials and a signed test

Set
\[
 P(z)=\operatorname{Tr}[H L(z)],\qquad
 Q(z)=\operatorname{Tr}[(H L(z))^2],\qquad
 k(t)=2\log P(z)-\log Q(z).                                       \tag{7}
\]
The last identity follows from (5) by cyclicity. Both polynomials
are rational and have strictly positive constant terms. In an
orthonormal product harmonic basis write the finite matrix of (5)
as \(C_{ij}^0\) and the associated integer degrees as \(w_i\).
Then
\[
 P=\sum_i C_{ii}^0 z^{w_i},\qquad
 Q=\sum_{i,j}|C_{ij}^0|^2 z^{w_i+w_j}.
\]

Consequently \(P,Q\) and \(P^2-Q\) all have nonnegative coefficients.
In the third case this uses the two-by-two principal minors, and the
constant coefficient is zero. In particular \(1-e^{-k}=(P^2-Q)/P^2\)
admits coefficient-ratio bounds on any chosen set of powers. No
monotonicity of those ratios is assumed.

As z increases from the value at \(t_1\) to that at \(t_0\), the
sign for the first integral in (1) is the sign of
\[
                 D_0(z)=2P'(z)Q(z)-P(z)Q'(z).                     \tag{8}
\]
Unless this polynomial vanishes identically there are at most
\(3g+1\) monotone pieces. If it does vanish identically, k is zero.
This also provides a rigorous characterization of the sign changes
of the approximant without claiming the same zero count for K.

### 4. The threshold edges

Replacing K by k in either integral in (1) costs at most
\[
                   \delta+4\delta(3g+1)\le 2^{-v-10}.             \tag{9}
\]
Indeed, at fixed indicator pay the first term by (4) and
1-Lipschitz continuity of positive part. A change of indicator
requires k within \(\delta\) of a finite band edge. On any monotone
piece the integral of \(|k'|\) over this set is at most \(4\delta\),
also with coincident edges. Equality on a constant stretch costs
nothing there. The last inequality follows by substitution of V
and the upper bound for g. This gives the original closed band in
(1) directly. No lower bound on a crossing slope is needed.

### 5. Rational intervals

For clarity the following root-count algorithm suffices even for
multiple roots. Handle a constant (8) directly. Otherwise let
\(d_0=\deg D_0\), and on the rational algebra
\(\mathbb Q[x]/(D_0)\) form the symmetric matrix with entries
\[
   H_{ij}(w)=\operatorname{tr}(\text{multiplication by } x^{i+j}w),
              \quad 0\le i,j<d_0 .
\]
Its signature counts distinct real roots with weight
\(\operatorname{sign}w\) at each root. Indeed, after extension
to the reals the factors at distinct roots or conjugate pairs split.
At a real root of multiplicity h the trace of multiplication by
a polynomial is h times its value there, as seen in local powers
of the displacement. The trace form on that summand therefore
has rank at most one and the stated sign. At a nonreal pair the
corresponding form is a multiple of the real part of a complex
weighted product, which vanishes or has one sign of each kind.
Taking \(w=1\) and \(w=(x-a_0)(b_0-x)\) gives the number in the
open interval \((a_0,b_0)\) as half the sum of signatures minus
half the number of endpoint roots. Rational power reductions and
symmetric elimination as in SEED71qvzx §6 have polynomial bit cost.
In particular one can compute traces using powers of the rational
companion matrix through \(2d_0+2\).

Bisect only intervals with interior roots. The Lipschitz bound for
(7) in z
\[
             L_0=2P'(1)/P(0)+Q'(1)/Q(0)
\]
has polynomial bit length. Stop at depth
\(v+12+\lceil\log_2[1+3g L_0]\rceil\), using the next integer bit
bound if convenient. At most \(3g\) intervals per level require
bisection. On unresolved intervals at the last level bound variation
by \(L_0\) times total length.
On each remaining interval k is monotone. Clip its two endpoint
values into \([\alpha,\omega]\) and take the positive and negative
parts of the oriented difference. These are the two contributions
in (1) for the approximant. The logarithms can be enclosed by
SEED71qvzx §6. For M processed intervals, use absolute endpoint
error \(2^{-v-12}/(M+1)\). Clipping and positive part preserve
the error bounds without deciding equality. All errors together
including (9) fit within the requested lengths.

Endpoints specified by z oracles of polynomial cost in bit precision
also work. Pay \(2^{-v-12}/(1+L_0)\) absolute error in each z and
integrate over the ordered approximating interval in \([0,1]\).
This adds at most \(2^{-v-11}\) to each error. The change in the
**true** integral is handled by (9) on the exact interval and by
this Lipschitz bound on the approximant. This applies, for example,
to Poisson \(x=t\sqrt\beta\) equal to \(m^{-8}\) and
\(\beta^{-99/1000}\). Rational powers with fixed denominator
use integer powering and bisection. For \(e^{-y}\), \(y\ge0\),
truncate to zero beyond the requested bit precision plus a
constant, and on the remaining linear-size range use Taylor with
a constant multiple of that precision in terms, bounding the tail
by the ratio test. Uncertainty across the truncation point can be
covered by the same absolute error with two guard bits.

### 6. A physical threshold implication

In the ordinary full sector and under the hypotheses of SEED71qvzk,
use the monotone coordinate wrap trees of SEED71qvzi §5. The
incidence estimate at the inner endpoint there uses monotonicity.
Take the Poisson interval just specified and choose fixed
\(0<\alpha<\omega\). If \(\limsup I_+<\omega-\alpha\) along the tested
boxes, then \(\limsup K_m<\omega\). Indeed k is unnecessary for this
implication. The true upper endpoint of the interval has cost below
\(\alpha\) eventually. The change of the true clipped cost on traveling
inward is \(I_+-I_-\). Hence the cost at the inner endpoint is at
most \(\alpha+I_+\) when this is strictly below \(\omega\).
SEED71qvzi (7) pays \(o(1)\) between that endpoint and zero time.
For instance one can take \(\alpha=0.0324,\ \omega=0.0648\) with
the eventual propagation test of SEED71qvzo. The other native
hypotheses, including bounded physical size of the initial boxes,
are still required for the continuum application.

## Not done / not checked

**GAP.** This gives directed finite intervals for the positive and
negative parts separately. I have no bound on their computed magnitudes
at the relevant couplings. A finite set of enclosures by itself cannot
give the required asymptotic control. Neither a matched physical
thermal threshold nor a continuum gap has been proved.
