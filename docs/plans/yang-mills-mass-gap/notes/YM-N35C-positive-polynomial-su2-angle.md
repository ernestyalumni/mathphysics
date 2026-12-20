# YM-N35C. Positive polynomial SU(2) transfer and a complete finite conditional-angle calculation

**Status:** paper derivation and implementation proposal, awaiting independent
review. N35 ea6ba8fc7 supplies the finite-regulator comparison and bounded-test
Hellinger stability. N35A and N35B validated the binary ring and interacting
three-face Z2 corner exactly. This packet supplies a continuous-group method
with an explicit finite-kernel approximation charge. No new SU(2) angle data
have been acquired.

## 1. A positive polynomial approximation of the actual gauge transfer

Let a connected finite spatial graph carry the usual SU(2) link variables.
Use a spanning tree, rooted at a vertex, and fix its tree links to the identity.
Write \(x\) for the independent chord variables in \(G^c\), \(G=SU(2)\),
with probability product Haar. Integrating the tree frames takes the full-link
Haar law to this chord Haar law; the temporal gauge average still includes
the gauge group at every spatial vertex. A representative is \(U(x)\).
The unshifted ordinary Wilson temporal kernel is, up to a common scalar,
the gauge average of
\[
 \prod_{e} \exp(\beta_t \tau(U_e(x) V_e(y)^{-1})),
 \qquad \tau(g)=\tfrac12{\rm tr}\,g.
\]
Here one of the two link fields is gauge-transformed before the product.
The multiplication at the two endpoints is
\(h(x)=\exp(\beta_s\sum_{f}\tau(U_f(x))/2)\).
This is the usual positive symmetric physical transfer, with the temporal
links integrated out; the same bare couplings are used in every time step.

For \(\gamma\ge0\) put \(p_d(u)=\sum_{n=0}^d u^n/n!\) and replace
each shifted link factor by
\[
              k_{d,\gamma}(U,V)
                    =p_d(\gamma[1+\tau(UV^{-1})]).                  \tag{1}
\]
The scalar shift changes the exact transfer by only a common constant.
In the quaternion realization \(\tau(UV^{-1})=u\cdot v\),
so \(1+u\cdot v\) is a positive semidefinite kernel with nonnegative
pointwise values. Each power in (1) is positive semidefinite by its
direct tensor feature map, with nonnegative coefficients. Thus (1)
and its full-link product are positive semidefinite, and (1) is
pointwise at least one. The true shifted exponential is their
positive series limit.

Gauge averaging preserves positive semidefiniteness here. The full-link
kernel is unchanged by a simultaneous gauge transformation of both
arguments, because each link's quaternion inner product is invariant
under common left and right multiplication. The single gauge average
is therefore equal to the double independent average, by invariance
of gauge Haar. Applying the two averages to the two feature maps
proves positivity. This argument also shows that the double average
implemented using the same finite positive quadrature at both ends
preserves positivity, even before one has proved the quadrature
exact. An arbitrary signed one-sided approximation has no such
guarantee.

Use the analogous positive spatial polynomial
\[
 h_d(x)=\prod_f p_{d_s}\big((\beta_s/2)[1+\tau(U_f(x))]\big).
\]
Let \(\widetilde T\) denote the resulting gauge-averaged temporal
polynomial with \(h_d\) at the endpoints. It is a real symmetric,
strictly positive, finite-rank, positive-semidefinite kernel on the
exact product chord Haar space. The finite rank follows because every
factor is a polynomial of finite coordinate degree in each
quaternion variable, and Haar gauge integration acts coefficientwise.
No spin or singular-value clipping is required to obtain positivity.

For \(0\le u\le a\), the exponential series gives
\[
  0\le1-p_d(u)e^{-u}
       \le \delta_d(a),\qquad
 \delta_d(a)=\min\left(1,\frac{a^{d+1}}{(d+1)!}
                          \frac1{1-a/(d+2)}\right)                 \tag{2}
\]
when \(d+2>a\). Indeed the tail after degree \(d\) has consecutive
term ratio at most \(a/(d+2)\), and \(e^{-u}\le1\).
One may use the sharper true Poisson-tail bound when available.
With \(E\) links and \(S\) spatial faces, define
\[
 c=(1-\delta_{d_t}(2\beta_t))^E
                 (1-\delta_{d_s}(\beta_s))^{2S}.
\]
Use degrees so \(c>0\). Every factor and both endpoint multipliers
satisfy the relative bounds pointwise, hence so does their positive
gauge average:
\[
                    cT(x,y)\le\widetilde T(x,y)\le T(x,y).         \tag{3}
\]
Here \(T\) denotes the exact shifted transfer, using the same
scalar convention. This is a pointwise kernel comparison, not
an operator inequality between the two gauge Hamiltonians.

Over an ordinary ring of \(P\) elementary steps, (3) compares the
positive unnormalized joint densities by factors in \([c^P,1]\).
After normalization, if \(\mathbb P\) and \(\widetilde{\mathbb P}\)
are the two ring laws, then
\[
 \frac{d\widetilde{\mathbb P}}{d\mathbb P}\in[c^P,c^{-P}],
 \qquad H(\mathbb P,\widetilde{\mathbb P})
                   \le c^{-P/2}-1 .                              \tag{4}
\]
The Hellinger convention is the square-root-density \(L^2\) norm in
N35 (9). The bound follows pointwise from the normalized density
ratio and holds also for any slice marginal by the usual
Cauchy–Schwarz affinity contraction. If the elementary transfer
is iterated to a stride of several steps, the same original ring
comparison (4) applies to its subsampled slices. Equation (9) of
N35 now transfers a weak two-slice comparison for the polynomial
ring, at \(q_0<q<1\), to the actual ring with the explicit additive
defect from (4). The exponent \(P\) is the total elementary
period, not merely the number of observed slices.

This means a finite-volume continuous-group truncation can be
controlled at the level of a normalized joint path law, which is
the input for the bounded-test comparison. The number of factors
and the physical period may both grow; a fixed polynomial
degree gives no uniform error in that regime.

## 2. Exact Haar integration and a finite positive factor

Every gauge average of the polynomial can be computed by
exact quaternion moments. For \(u\) uniform on \(S^3\), a
monomial with any odd coordinate exponent has zero integral,
while
\[
 E\prod_{i=1}^4 u_i^{2a_i}
        =\frac{\prod_{i=1}^4(1/2)_{a_i}}{(2)_{\sum_i a_i}} .        \tag{5}
\]
For example independent standard real Gaussians have squared
coordinates proportional to independent shape-\(1/2\) Gamma
variables with common scale; their normalized direction is
uniform on \(S^3\) and independent of radius. Comparing their
even moments gives (5), without a numerical quadrature.
All moments are rational. For rational \(\beta_s,\beta_t\),
expanding the polynomial and contracting Haar moments is
therefore exact rational arithmetic.

There is also a positive cubature route for a finite coordinate
degree \(D\), useful for independent verification and GPU
evaluation. The Hopf coordinates
\[
 u=(\sqrt{s}\cos\alpha,\sqrt{s}\sin\alpha,
              \sqrt{1-s}\cos\gamma,\sqrt{1-s}\sin\gamma)
\]
use independent uniform \(s\in[0,1]\) and phases in \([0,2\pi)\).
This follows from the same Gaussian argument after grouping the
coordinates into two pairs. Use equally spaced phase quadratures
with more than \(D\) nodes per phase and Gauss-Legendre in \(s\)
exact on polynomials of degree \(\lfloor D/2\rfloor\).
For a monomial of total degree at most \(D\), the phase sums
integrate each trigonometric polynomial exactly. If either
pair-degree is odd, its phase average vanishes. Otherwise
the radial part is a polynomial of degree at most
\(\lfloor D/2\rfloor\). Thus the cubature has positive weights
and integrates the required polynomial space exactly. An
implementation must still account for algebraic node and
floating evaluation errors.

Take a finite **linearly independent** real polynomial basis
\(v(x)\) containing the kernel coordinate space of \(\widetilde T\).
Remove linear relations on the unit spheres, for instance by its
exact Haar Gram matrix
\[
 S=\int v(x)v(x)^T\,dx>0.
\]
The transfer can be written
\(\widetilde T(x,y)=v(x)^T A v(y)\) with \(A=A^T\ge0\).
The PSD coefficient claim follows from the PSD kernel and
invertibility of \(S\) by testing the kernel against each
linear combination of \(v\). All powers then have coefficient
matrices \(A_l=A(SA)^{l-1}\); their symmetry follows from
alternating \(A\) and \(S\), and PSD follows by whitening with
\(S\). This is a finite positive-factor transfer network,
possibly with very large basis dimension.

## 3. The full normalized conditional operator is finite rank as well

Use the polynomial transfer at the original period, stride
and early pin \(b\). For notation, write its time kernel powers
as \(T_l\) in this section only, with coefficient matrices \(A_l\).
Use the symbols \(F,R,Z_b\) of N35:
\[
 F(y)=T_t(b,y),\ R(y)=T_{P-t}(y,b),\
 Z_b=T_P(b,b),\quad
 a_j(x)=T_{t-j}(b,x),\ h_j(x)=T_{P-t+j}(x,b).
\]
The expressions \(a_j,h_j\) are scalar functions; both time
indices \(j=1,2\) use the chosen stride units. The terminal
marginal is \(\nu_b=FR/Z_b\). All factors are strictly positive
continuous functions, with the same exact chord Haar reference.

Let \(\psi_b(y)=v(y)/F(y)\). It need not be a polynomial.
The normalized prediction kernel in N35 is
\[
 \ell_j(x,y)=Z_b v(x)^T A_j\psi_b(y)/h_j(x).
\]
Define the finite matrices
\[
 G_b=\frac1{Z_b}\int\frac{R(y)}{F(y)}v(y)v(y)^T\,dy,\qquad
 J_{j,b}=\int\frac{a_j(x)}{h_j(x)}v(x)v(x)^T\,dx,\qquad
 B_{j,b}=Z_b A_j J_{j,b} A_j .                                  \tag{6}
\]
If the time stride is an integer number of elementary steps,
\(A_j\) denotes the coefficient of the corresponding stride power.
All integrals are actual normalized-marginal integrals expressed
with the finite Haar reference. \(G_b>0\) by basis independence
and the positive continuous weight. \(B_{j,b}\ge0\).

The operator \(K_{j,b}=L_{j,b}^*L_{j,b}\) has kernel
\(\psi_b(y)^T B_{j,b}\psi_b(y')\) relative to \(\nu_b\), by the
direct expansion of the ancestral integral in N35 (2).
Both \(K_j\) vanish on the orthogonal complement of
\({\rm span}\{\psi_{b,i}\}\). The latter contains the constant
since \(F\) is in the polynomial space. There is no omitted
continuum of eigenmodes for this approximate transfer:
all remaining eigenvalues of \(K_j\) are exactly zero outside
the span, including any redundancies already removed.

For a trial \(q_0\), write \(B_b=(1+q_0)B_{1,b}-B_{2,b}\).
For \(f=\psi_b^T c\), the squared norm is \(c^T G_b c\)
and its \(M\)-quadratic form is \(c^T G_b B_b G_b c\).
Consequently the full all-functions conditional comparison
is exactly the finite pencil
\[
                     q_0G_b-G_b B_b G_b\succeq0.                 \tag{7}
\]
No inverse of the Gram matrix is necessary for this test.
It suffices because the orthogonal complement of the span
has \(M=0\), and conversely follows by testing its span.
The identity (7) may have a zero direction for the constant:
if \(F=v^T c_F\), then \(\psi_b^T c_F=1\) and
\([q_0G_b-G_b B_b G_b]c_F=0\) exactly. A positive
upper defect \(\eta_b\) can be certified by replacing \(q_0\)
in the first term of (7) by \(q_0+\eta_b\), retaining the
same \(B_b\). For a strict zero-defect certificate, one can test
a complement of the known constant vector, since the exact
quadratic form kills it and has zero cross terms with it.
This removes the difficulty of demanding a strict positive
rounding margin on an identically zero eigenvalue.

Equations (6) and (7) are complete for the polynomial kernel,
not merely Ritz trial upper bounds on a gap. Approximate
further compression of the polynomial basis, if necessary,
needs an omitted-state charge such as N35 (6)–(7).

## 4. Directed reciprocal integration

The remaining nonpolynomial quantities in (6) are scalar reciprocals.
At the exact finite geometry the shifted polynomial local factors
are at least one, so \(T_l(x,y)\ge1\) in probability Haar.
An upper bound \(T(x,y)\le U=\exp(2\beta_t E+2\beta_s S)\)
gives \(T_l(x,y)\le U^l\), or one can use rational polynomial
coefficient upper bounds and sharper local ranges. The crude
bound can be very expensive at large coupling/volume.

Given a polynomial denominator \(g\) with a directed range
\(0<a\le g\le b\), one may use the polynomial reciprocal
\[
 p_{n-1}(x)=\frac{1-\mathcal T_n((a+b-2x)/(b-a))/
                           \mathcal T_n((a+b)/(b-a))}{x}.
\]
The numerator vanishes at zero, so this is a polynomial.
On \([a,b]\) the residual gives
\[
 \|1/x-p_{n-1}(x)\|_\infty
       \le [a\,\mathcal T_n((a+b)/(b-a))]^{-1}.                   \tag{8}
\]
If \(a=b\) use the exact constant inverse. Hence replace
the reciprocal in each Gram integral by \(p_{n-1}(g)\),
integrate the polynomial by (5), and bound each omitted
integrand by the reciprocal residual times its absolute
polynomial moment or a directed uniform bound. One can
then enclose matrix entries of (6), propagate the matrix
products in (7) with directed errors, and certify PSD by a
finite-dimensional interval spectral or Schur bound.
The same reciprocal construction is in the separate
N34D scalar-integration plan; here it is applied to the
normalized kernel's complete prediction space.

One needs an all-pin or **averaged** enclosure of these
defects with pin density \(Z_b/\int Z_b\). For example a
finite partition of the chord pin space with directed
coefficient/reciprocal bounds and certified weights gives
\(\sum_C \Pr(B\in C)\sup_{b\in C}\eta_b\).
A finite list of sampled favorable pins alone cannot certify
the average or sup. The compactness and strict positivity
at each finite regulator allow arbitrarily fine certified
partitions in principle, with no asserted useful uniform
size or conditioning. The defect then transfers to the
ordinary transfer via (4) and N35 (9), using slack
\(q_0<q<1\).

## 5. Concrete weekend implementation

The next controlled task should reuse the N35B three-face
corner graph in SU(2) with tree links fixed and three independent
chords. Use simpler one-square and two-face prefixes first.
Use \(\beta_s=\beta_t=0,1/10,1/2\) and a very small degree
ladder, with periodic time \(P=9,18\), \(t=P/3\), then
test a separate electric-only control. Register a concrete
degree and arithmetic grid and error budget before any run.
At Haar the kernel is rank one, and at degree zero the
polynomial kernel is rank one independent of the formal
input beta; the latter only proves an ordinary-law estimate
when its (4) charge passes. Retain this difference in the
decision rule.

A CPU reference can expand the three gauge embeddings
(quaternion multiplication is polynomial with integer coefficients),
use exact moments (5), remove Gram null vectors and compare
one or two transfer powers. A CUDA reader can use separated
local polynomial feature factors and weighted symmetric
Gram contractions, with modular arithmetic for exact
rational fixtures or independently bounded floating evaluation.
The independent reader should start from the positive cubature
rather than copy the monomial contraction. Test both kernels
on fixed chord values, check symmetry, nonnegative values,
Gram positivity, polynomial rank and transfer power agreement.
Next construct the two normalized conditional pencils (6),
including the exact constant mode. At small degree test a
complete dense matrix, then compare the retained/omitted
decomposition of a compressed factor using the N24C
positive-factor and N35 tail certificates.

For a physical numerator/denominator integration, compute
directed reciprocal ranges and Gram errors. Record the
positivity of the Gram and the complement or defect
certificate in (7), the cost of covering pins, and the
whole-ring (4) error separately. A passing finite pencil with
an unresolved pin cover or Hellinger charge is only a
finite-polynomial result. A degree failure may be addressed
by a new registered higher-degree design. The required
cutoff-uniform physical-size result in ordinary periodic
four-dimensional SU(2) remains open.

## Claim boundary

This derives a positivity-preserving finite-rank approximation
on a genuinely continuous compact group and an exact
finite normalized prediction-space certificate for that
approximation. Its elementary inputs are the exponential
positive feature expansion, Haar moments, and conditional
expectation, without a novelty assertion about those
ingredients. The pointwise approximation error and operator
test do not measure the physical mass; in particular they do
not establish the uniform scale-dependent weak variance
estimate or the returned native spectral exclusion.


## 6. Degree budget and relation to earlier finite transfer work

The shifted positive Taylor multiplier and its one-sided Poisson
tail already appear in R428c L6f, YM-R428c-wilson-finite-transfer.md
at cfa0858c, Section 1. L6f uses spatial multipliers after an electric
mask to control thermal traces and ordered levels. Here the same
multiplier is also applied to the temporal link kernel itself,
retaining kernel positivity and finite rank, and is used in the
original normalized ring law and its prediction-space calculation.

A convenient explicit whole-ring degree rule follows from (2).
Let \(K=P(E+2S)\) be the total number of local factors in the
product of elementary transfer kernels, counting both endpoint
half-weight factors. Set \(a=\max(2\beta_t,\beta_s)\) and choose
\(m=d+1\) for both cutoffs with
\[
 m\ge\max\{1,\,6a,\,\lceil\log_2(2K/\varepsilon)\rceil\},
                   \qquad 0<\varepsilon\le1/2.
\]
Indeed \(m!\ge(m/e)^m\) by the integral bound on the logarithm
and \(e<3\). The geometric tail bound then gives
\(\delta_d(a)\le2(3a/m)^m\le 2^{1-m}\).
Consequently \(K\delta_d(a)\le\varepsilon\) and, by the elementary
product bound, \(c^P\ge1-\varepsilon\). Equation (4) gives
\(H\le(1-\varepsilon)^{-1/2}-1\le\varepsilon\), the last inequality
following from \((1-\varepsilon)(1+\varepsilon)^2\ge1\)
on \(0\le\varepsilon\le1/2\).

Thus, when the couplings grow at most logarithmically in the total
factor count, a local polynomial degree logarithmic in that count
suffices for a vanishing full normalized path-law approximation error,
for example by choosing \(\varepsilon=K^{-\xi}\) with fixed
\(\xi>0\) and large \(K\). The dimension of a product quaternion
basis and the reciprocal/pin certificate can still grow very
rapidly. This controls a local continuous-group regulator at the
level of the required joint law; it establishes no bound on the
conditional spectrum of the polynomial law itself.

In the tree-gauge construction the tree-frame variables are
integrated with their product Haar law. Each ordinary transfer
kernel before gauge fixing is invariant under independent spatial
gauge transformations at its two endpoints, due to the integrated
temporal links. This holds for the double-averaged polynomial
kernel as well. Hence any gauge-invariant bounded slice test
in R552bp can be evaluated on the chord representatives, with
the same conditional predictions after the redundant frames are
integrated. The remaining simultaneous root conjugation is still
averaged in the physical kernel. No new gauge condition on the
original periodic time law has been imposed.


## 7. Review clarifications

All couplings in Sections 1–6 are nonnegative. In Section 3,
let \(P_{\rm elem}\) be the elementary time period and \(h\)
the positive integer number of elementary steps per selected stride.
The symbols \(t\) and \(j=1,2\) number selected strides.
In the kernel definitions read
\[
 F=T_{th}(b,\cdot),\quad R=T_{P_{\rm elem}-th}(\cdot,b),\quad
 Z_b=T_{P_{\rm elem}}(b,b),\quad
 a_j=T_{(t-j)h}(b,\cdot),\quad
 h_j=T_{P_{\rm elem}-(t-j)h}(\cdot,b),\quad A_j=A_{jh}.
\]
Require positive times as in R552bp. There is no additional
divisibility condition on the closing return arc.
The whole-ring error uses \(P_{\rm elem}\) steps.
For the exact coefficient contractions, "double-averaged"
means the exact Haar integral at both endpoints (or an exact
cubature for that polynomial). The finite positive-weight
double average without an exactness proof establishes PSD
only; its gauge invariance and pointwise relative error
require separate estimates. The constant, conditional Gram
and native gauge statements use exact averaging.
