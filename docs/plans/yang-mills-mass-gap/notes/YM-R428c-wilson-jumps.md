# YM-R428c K3a. Fractional Wilson steps and the physical link norm

## Result

One temporal SU(2) Wilson bond of coupling \(t>0\) has
normalized density proportional to \(\exp(t\operatorname{Tr}U/2)\).
Write \(d_i=i+1\) for the dimension at twice-spin i,
\(\chi_i\) for the unnormalized character and
\[
 a_i(t)=I_{i+1}(t)/I_1(t),\qquad L_i=-\log a_i(t),
 \qquad \kappa=L_1,\qquad \theta=8-3L_2/\kappa .
\]
In particular \(L_0=0,\ \kappa>0\). The normalized electric
convolution has eigenvalues \(a_i\), as follows from the
angular Haar integral in R98. This note derives three facts.

1. The multipliers \(a_i^\tau\) give central probability
   convolutions for all real \(\tau\ge0\). Their generator
   with positive sign \(L\) is a limit of sums of jump defects
   on Fourier polynomials. The associated central moment
   tests below are strictly positive definite at finite t.
2. On one edge of a bipartite lattice, for physical functions
   the quadratic product defect has coefficient at most
   \(L_i L_j/\kappa\) in K1's Fourier trace norm.
3. For \(n\ge3\) the n-fold product additionally has a
   bound tending to zero **relative to**
   \(\kappa^{1-n}\prod_j L_{i_j}\) as \(t\to\infty\).
   Explicit factors are \(\sqrt{2\theta}\) at three and
   \(2^{n-4}\theta\) at higher orders. In particular
   \(0<\theta<2\).

These are statements on the electric link and products over
a finite spatial graph. They do not require a truncation of
the Wilson action. A time-dependent ground state and magnetic
interactions are separate work.

## Labels

**Conjectured** for the proposed analytic estimates pending
independent review. **Reproduced** for 26,580 finite
arithmetic records. **Inconclusive** for a continuum mass gap.

## Evidence

### 1. Radial probability kernels

Identify SU(2) with the unit three-sphere. Its matrix
coefficients of twice-spin i are precisely the restrictions
of degree-i harmonic polynomials. For example, their
Laplacian eigenvalue is \(-i(i+2)\), with \(d_i^2\) independent
coefficients, the full dimension of that eigenspace on the
sphere. For finite \(T>t>0\) prescribe boundary data on
the sphere of radius T and solve \((\Delta-1)u=0\) inside
that ball in four-dimensional Euclidean space. For a
spherical harmonic \(Y_i\), the regular solution is
\[
 u(r,\omega)=
 \frac{I_{i+1}(r)/r}{I_{i+1}(T)/T}\,Y_i(\omega).
\]
Substitution in the radial equation gives the modified
Bessel equation. At zero the series is a degree-i harmonic
polynomial times a convergent power series in \(r^2\).

Extend finite harmonic sums by linearity. Nonnegative
boundary data give nonnegative values inside since a negative
interior minimum would give \(\Delta u=u<0\) there. Divide the
evaluation at radius t by the value for constant boundary
data, which is strictly positive. This operation preserves
one, is positive and has supremum norm one. Harmonic
polynomials are dense in continuous boundary data, so it
extends to a probability kernel. It commutes with both left
and right multiplication by SU(2), since those are ambient
rotations. It is therefore convolution by a central
probability \(\mu_{t,T}\), with multipliers
\[
                   a_i(t)/a_i(T).
\]
The kernel is also inversion symmetric. In particular all
these ratios lie in \((0,1]\).

Partition a finite radial interval \([t,T]\) at \(t_j\)
and set \(\nu=\sum_j\mu_{t_j,t_{j+1}}\), a finite positive
measure whose mass depends on the partition. Its jump defect
on a single link, with \(R_V f(U)=f(UV)\), is
\[
 L^{(\nu)}=\int (I-R_V)\,d\nu(V),\qquad
 L^{(\nu)}_i=\sum_j[1-a_i(t_j)/a_i(t_{j+1})].
\]
At any fixed i the sum tends to \(\log(a_i(T)/a_i(t))\)
as the mesh tends to zero. In fact the logarithmic increments
are nonnegative and their sum is fixed, while their maximum
tends to zero. Replacing each y by \(1-e^{-y}\) changes the
sum by at most \(\max y\sum y/2\). Next take \(T\to\infty\).
The normalized Wilson density concentrates at the identity,
so \(a_i(T)\to1\). Take a diagonal sequence covering every
finite label set. Then \(L_i^{(\nu)}\to L_i\). No uniform
bound on the total masses of \(\nu\) is used.

For \(\tau\ge0\), \(\exp(-\tau L^{(\nu)})\) is convolution
by the Poisson mixture of the convolution powers of
\(\nu/\nu(G)\), with mean \(\tau\nu(G)\). On every Fourier
polynomial the limit has multipliers \(e^{-\tau L_i}\).
Density and the uniform supremum contraction give a positive
strongly continuous probability semigroup on continuous
functions. Its value at \(\tau=1\) is the Wilson step by
uniqueness of Fourier coefficients. This also supplies a
direct proof of the needed divisibility without positing
a fractional time kernel.

For background on the general connection of modified Bessel
functions with infinitely divisible distributions see Philip
Hartman, [Completely Monotone Families of Solutions of n-th
Order Linear Differential Equations and Infinitely Divisible
Distributions](https://www.numdam.org/article/ASNSP_1976_4_3_2_267_0.pdf),
Theorem 1.0. Only the elementary radial argument above is
used here.

### 2. Bessel increments and strict central positivity

Set \(r_j=I_{j+1}(t)/I_j(t)\), \(h_j=-\log r_j\), so
\(L_i=\sum_{j=1}^i h_j\). For \(j\ge1\),
\[
 \operatorname{asinh}((j+1/2)/t)\le h_j
             \le \operatorname{asinh}((j+1)/t).                \tag{1}
\]
Indeed \(r_j\) is the mean of x under the exponential tilt
by \(e^{tx}\) of the probability density proportional to
\((1-x^2)^{j-1/2}\) on \([-1,1]\). This follows by differentiating
the integral proportional to \(t^{-j}I_j(t)\), also obtained
by integrating the Taylor series. Its derivative in t is the
strictly positive variance. The mean decreases strictly with
j by folding to \(x\ge0\) and reweighting the increasing
conditional mean \(x\tanh(tx)\) by the decreasing \(1-x^2\).
The Bessel identities
\[
 r_j'=1-r_j^2-(2j+1)r_j/t,\qquad
 1/r_j=2(j+1)/t+r_{j+1}
\]
give (1) by \(2\sinh h_j=1/r_j-r_j\).
Thus \(L_i\ge i\kappa\), with strict inequality for \(i>1\).
At fixed t the upper bound gives \(L_i=O_t(i\log(2+i))\).

Write \(x=\chi_1(V)/2\) and let
\(\rho_i(V)=[2(1-\chi_i(V)/d_i)]^{1/2}\).
These functions depend only on x. For \(x=\cos\phi\) the
normalized character is the average of
\(\cos((i-2j)\phi)\) over \(0\le j\le i\).
Since \(1-\cos(m\phi)\le m^2(1-\cos\phi)\) for integer m,
\[
 \rho_i^2\le \frac{i(i+2)}3\rho_1^2,\qquad
 \rho_i\le i\rho_1\quad(i\ge1),\qquad
 \rho_1^2=2(1-x).                                             \tag{2}
\]
Consider the pushforwards of \(\rho_1^2\,d\nu\) to
\([-1,1]\). Their mass tends to \(2\kappa\).
Pass to a weak subsequential limit \(\sigma\). For each
\(i\ge1\),
\[
 L_i=\int\frac{1-\chi_i/d_i}{2(1-x)}\,d\sigma(x).              \tag{3}
\]
The quotient here extends to a polynomial with endpoint
value \(i(i+2)/6\) at 1 by the same cosine average. These
polynomials have successive degrees \(i-1\) and nonzero
leading coefficients since \(\chi_i=U_i(x)\), the Chebyshev
polynomial of the second kind. Thus (3) also determines the
limit uniquely. Its mass at 1 vanishes by the subquadratic
growth in (1) and nonnegativity of the integrand. Its support
is infinite. A finite support away from 1 would give uniformly
bounded \(L_i\) by (3), contradicting \(L_i\ge i\kappa\).

For any finite positive indices \(1,\ldots,m\) the matrix
\[
 G_{ij}=d_i d_j(L_i+L_j)-\sum_{l=|i-j|,\,{\rm step}\,2}^{i+j} d_l L_l
       =\int\frac{(\chi_i-d_i)(\chi_j-d_j)}{2(1-x)}\,d\sigma
                                                                    \tag{4}
\]
is **strictly** positive definite. The identity follows
from the character product and (3), or by integrating the
product of differences against \(\nu\) before taking the
limit. A nonzero linear combination of the centered
characters is a nonzero polynomial vanishing at 1, so its
squared absolute value divided by \(2(1-x)\) integrates
strictly positively. In particular the fourth moment of the
fundamental defect is
\[
 \lim_\nu\int\rho_1^4\,d\nu
       =G_{11}=8\kappa-3L_2=\theta\kappa>0.                     \tag{5}
\]
We have \(2\kappa<L_2<8\kappa/3\). The second inequality
also follows non-strictly from (2). Hence \(0<\theta<2\).
As \(t\to\infty\), \(t L_i\to i(i+2)/2\) for fixed i
by R98's normalized Wilson angular moment computation.
Indeed \(t\mathbb E \phi^2\to3\) and
\(t\mathbb E\phi^4\to0\) from \(\sqrt t\,\phi\) scaling
with the Gaussian majorant from \(1-\cos\phi\ge
2\phi^2/\pi^2\). Expanding the normalized character and
then the logarithm gives the stated limit. Thus
\(\theta\to0\). This limit for two fixed spins will suffice
to control **all** higher products.

### 3. Physical Fourier products

Use K1 at `101f71bf` for the black-to-white orientation of a
bipartite finite graph. The physical Fourier norm sums
the trace norms of the coefficient matrices in
\(f=\sum_\alpha\operatorname{Tr}(C_\alpha\pi_\alpha)\).
The product norm is submultiplicative by unitary
decomposition followed by pinching. For fixed label i at
one edge e, both singular vectors of every nonzero singular
term in a physical block have one-edge density \(I/d_i\).
Consequently for that block
\[
 \|(R_{e,V}-I)f_\alpha\|_{\mathcal A}
                    \le \rho_i(V)\|C_\alpha\|_1 .               \tag{6}
\]
In fact right translation multiplies the coefficient on
one side by \(\pi_i(V)\) on that leg. The squared vector
difference in a normalized singular term is the trace of
\(2I-\pi_i(V)-\pi_i(V)^*\) against \(I/d_i\). Sum by the
triangle inequality. The translated function itself need
not be gauge invariant.

For \(n\ge2\) define the polarized defect on polynomials
\[
 D_{n,e}(f_1,\ldots,f_n)
        =\lim_\nu\int\prod_{j=1}^n(R_{e,V}-I)f_j\,d\nu(V).
\]
It exists by expanding the product, grouping jointly
translated factors, and using \(L^{(\nu)}\to L\) on the
finite collection of products. The contributions of
\(\int I\,d\nu\) cancel before passage to the limit.
The result is gauge invariant for physical inputs since
the measures are central. Write \(\mathcal L=\sum_e L_e\)
for the positive Fourier multiplier with eigenvalues
\(L_\alpha=\sum_e L_{\alpha_e}\).
In particular
\[
 D_{2,e}(g,f)=(L_e g)f+g(L_e f)-L_e(gf).
\]
We do not use a pointwise integral of a single first
difference against an infinite jump measure.

For \(n\ge3\), one block per input and edge labels \(i_j\)
there, (2), (5) and (6) give
\[
 \|D_{n,e}(f_1,\ldots,f_n)\|_{\mathcal A}
 \le c_n\kappa^{1-n}
              \prod_{j=1}^n \left(L_{i_j}\|C_{\alpha_j}(f_j)\|_1\right),
 \qquad
 c_3=\sqrt{2\theta},\quad c_n=2^{n-4}\theta\quad(n\ge4).        \tag{7}
\]
Indeed a zero label gives zero. Otherwise replace
\(\rho_i\) by \((L_i/\kappa)\rho_1\). At degree three
apply Cauchy-Schwarz to the second and fourth moments.
For \(n\ge4\) use \(\rho_1^n\le2^{n-4}\rho_1^4\).
All integrals here use the finite positive measures before
taking limits. The products of norms in (7) include every
input matrix.

### 4. The sharper quadratic constant

We show (7) also holds at \(n=2\) with \(c_2=1\).
On two blocks of spins i and j the output label l on e
carries the signed multiplier \(L_i+L_j-L_l\).
With all other labels summed, the trace norm of the
component in this channel is bounded by \(d_l/(d_i d_j)\)
times the input norms. Indeed at each end of the product
of two normalized singular terms the squared lengths of
all projections with label l sum to \(d_l/(d_i d_j)\),
by the one-edge reduced matrices. Apply Cauchy-Schwarz at
the two ends exactly as in K1. It suffices to show
\[
 A_{ij}=\sum_l\frac{d_l}{d_i d_j}|L_i+L_j-L_l|
                       \le L_i L_j/\kappa .                     \tag{8}
\]
For \(i,j\ge2\), the **scalar average** on the left
can itself be bounded by \(2\sqrt{L_i L_j}\).
To see this on the full two-leg representation consider
the matrix
\[
 \int(\pi_i(V)-I)\otimes(\pi_j(V)-I)\,d\nu(V).
\]
It is central and has eigenvalues
\(L_i^{(\nu)}+L_j^{(\nu)}-L_l^{(\nu)}\) on the l summands.
Its normalized trace norm is bounded by
\(\int\rho_i\rho_j\,d\nu\), because the normalized
trace norm of either factor is at most its normalized
Hilbert-Schmidt norm. Cauchy-Schwarz and passage to the limit
give the assertion. Both \(L_i,L_j\ge2\kappa\), as required.
At \(i=j=1\), (8) follows from
\(A_{11}=3L_2/4-\kappa\le\kappa\).

At \(i=1,\ j\ge2\), the two differences have opposite
signs by the monotone increments, so
\[
 A_{1j}=\frac{j h_j+(j+2)h_{j+1}-2\kappa}{2(j+1)} .
\]
By (1) and concavity of the inverse hyperbolic sine on
positive arguments,
\(h_{j+1}/h_j\le(j+2)/(j+1/2)\le8/5\) and
\(h_j/h_{j-1}\le(j+1)/(j-1/2)\le2\).
It follows that \(A_{1j}\le(7/5)h_j\) while
\(L_j\ge(3/2)h_j\). Symmetry and the trivial zero-label case
complete the proof. This treatment at low labels avoids
a factor two in the quadratic bound.

### 5. Domain and the exponential identity

Let \(D_n=\sum_e D_{n,e}\),
\(E_e(f)=\sum_\alpha L_{\alpha_e}\|C_\alpha(f)\|_1\).
Summing (7), now including \(n=2\), gives
\[
 \|D_n(f_1,\ldots,f_n)\|_{\mathcal A}
       \le c_n\kappa^{1-n}\sum_e\prod_j E_e(f_j).                \tag{9}
\]
The physical graph space with norm
\(\|f\|_{\mathcal A}+\kappa^{-1}\|\mathcal L f\|_{\mathcal A}\)
is complete by the block definition. It is a Banach
algebra since the product rule and (9) at two give the
product bound. Fourier truncation converges in that norm.
The exponential series converges there as well. Thus
\[
 \mathcal N(g):=-e^{-g}\mathcal L e^g+\mathcal L g
          =\sum_{n\ge2}\frac{D_n(g,\ldots,g)}{n!}.              \tag{10}
\]
For finite polynomial g this follows by matching powers
of a scalar variable multiplying g. For each finite \(\nu\)
one expands \(\exp((R_{e,V}-I)g)\) in each jump term, and
each coefficient passes to the limit by polynomial
convergence. Both limiting series are entire in the scalar
variable by the graph algebra and (9). Their equality
extends to the graph domain by continuity. The same
estimates allow termwise differentiation. Equation (10)
produces only products joined at a common link, which
avoids a norm of \(e^g\) on the whole lattice in the
coefficient estimates. Real and complex inputs are both
allowed.

### 6. Directed checks

The registration is `dc1f4c4c`. Both readers were frozen
at `28a03e13`. The first run stopped at the first barrier
test before writing rows. It used \(1/t\) in place of t
after clearing denominators in \(t\sinh h_j\). The
implementation correction `30563637` preserved the design
and the independent reader.

The first program brackets the continued fraction backwards
from a terminal interval \([0,1]\) at label 1025 with
outward rounding at \(10^{-66}\). It uses the C5b logarithm.
The Claude Sonnet program sums the positive Bessel series
at precision \(10^{-70}\) with a geometric tail and uses
its own logarithm. Both agree on the floors of \(10^{24}r_j\)
and \(10^{24}h_j\) for 128 increments at twelve t values.
After summing the h integers to \(H_i\), the error in
\(H_i+H_j-H_l\), measured in those same units, is at most
\(i+j\). The two nonnegative omitted terms separately
satisfy that bound. Apply absolute values and sum the
multiplicities to test (8) from above. The largest tested
ratio to its right side occurs at \((1,1)\) for each t.

For (4), the error bound in entry ij is
\(d_i d_j(i+j)\) in the same units. Subtract the maximum
absolute error row sum on the tested block times the
identity before checking positivity. The two readers use
integer leading determinants and rational symmetric
elimination. They agree at sizes \(1,2,4,6,8,12\) on
every first nonpositive pivot or successful completion.
A negative decision at limited precision is kept separate
from the strict analytical result in Section 2.

| t | Upper for \(\theta\) | Upper ratio in (8) | Largest size certified numerically |
|---:|---:|---:|---:|
| 0.25 | 1.563092 | 0.609228 | 12 |
| 1 | 1.188495 | 0.702877 | 12 |
| 2.3898 | 0.658644 | 0.835340 | 12 |
| 4 | 0.307256 | 0.923187 | 12 |
| 8 | 0.069938 | 0.982516 | 12 |
| 16 | 0.015196 | 0.996202 | 12 |
| 32 | 0.003519 | 0.999121 | 6 |
| 64 | 0.000847 | 0.999789 | 4 |
| 128 | 0.000208 | 0.999949 | 2 |
| 256 | 0.000052 | 0.999988 | 2 |

The files agree bytewise on all 1,536 increments, 12
moment intervals, 24,960 fusion rows and 72 covariance
decisions. All five predictions held. The test also
rejects \(L_i=i^3\kappa\) by a negative entry at \((1,1)\).
Other negative checks exercise the recurrence, increments,
fusion channels, multiplicity, error guard, value and sign.
The finite grid alone implies no claim at other parameters
or on the infinite set of spins.

Run in `ledger/evidence/YM-R428c/radial` with OUT an existing absolute directory,
Python 3.10 or later and assertions enabled.

```sh
python3 -I -B radial.py create "$OUT" > "$OUT/producer.txt"
python3 -I -B independent.py > "$OUT/independent.txt"
python3 -I -B radial.py verify "$OUT" > "$OUT/verify.log"
HASHFILE="$PWD/results.sha256"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

## Not done / not checked

This proves candidate input estimates for the exact Wilson
link. It estimates neither a finite magnetic plaquette
coupling nor an interacting spectral remainder by itself.
Sol checked the argument for the fractional convolution,
quadratic cases and higher moments on paper. Independent
source review of the full argument remains open.
