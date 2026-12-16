# YM-R428c K9a. A local plaquette sees the limiting physical gap

## Proposed theorem

Take the fixed-spatial-mesh SU(2) models of K8a at
`482104f7` on even periodic cubes, \(L\ge6\).
Fix \(t_0>0\). Use Wilson time with \(t\ge t_0\)
and \(s=\xi(1-e^{-4\kappa})/8\), or the rotor with
\(u=3\xi/4,\ \kappa=3/2\). Time r is normalized so
that a free fundamental square has energy four.
For Wilson take \(r=n\kappa\) with n a nonnegative
integer. For the rotor r is \(3/2\) times the time
parameter multiplying the dimensionless Hamiltonian.
Write \(\psi_L>0\) for the unit vacuum of the symmetric
physical problem. Center the local fundamental
character \(\chi_P\) by its expectation in this vacuum.

For sufficiently small **nonzero** real \(|\xi|\),
the connected correlation at fixed spatial location
has a spatial limit and the following large-time
asymptotic,
\[
 \boxed{\displaystyle
     C(r)=\lim_{L\to\infty} C_L(r)
        \sim \frac{\omega\, e^{-rg}}
            {3(2\pi r\xi^2)^{3/2}\sqrt{\det\mathcal M}},
                     \qquad \omega=1+O(|\xi|)>0 .}             \tag{1}
\]
The observable is the full trace. For the half trace
divide (1) by four. Here \(g=g(\xi,t)\) is the limiting
normalized energy minimum and \(\mathcal M\) the
Hessian of the divided splitting in K8a. The vacuum
parameter \(\xi\) and t are held fixed in taking the
time limit. In the free case the entire first band is
flat and \(C(r)=e^{-4r}\) exactly.

The normalized spectral gap on the limiting Hilbert
space of physical spatial observables constructed below
is **exactly g**. For the rotor the energy gap in
dimensionless Hamiltonian units is \((3/2)g\).
For Wilson the largest spectral value of the normalized
one-step map off the vacuum is \(e^{-\kappa g}\).
In particular the physical Hilbert-space estimate
from the finite tori cannot be improved in that
limit. The bottom of the centered spectrum is a
threshold with no normalizable eigenvector in
this infinite-volume reconstruction.

The proof also constructs orthonormal first-band
columns on the finite graphs, written as the exact
vacuum times exponentially localized physical
functions, with a Hermitian one-particle matrix.
These supply the single-excitation input for
subsequent tensor approximations.

## Labels and scope

**Conjectured** pending source review. K1 at `101f71bf`,
K3a at `92d59987`, K3b at `4ea6a8a2` and the first
group in K6 at `37670cf0` underlie the argument.
Use K7 §1 at `23c9bae3` for drift and subgraph
bounds and K8a for the spectral minimum. K7's
pressure comparison is not needed. R433 at `6f491112`
uses the rotor ground logarithm to obtain a local
Gibbs limit and a lower gap estimate in a path
reconstruction. Here we use a potentially smaller
coupling window and explicitly compute the leading
behavior of a local correlation. No spatial
continuum limit is asserted.

## Evidence

### 1. Local ground expectations and propagation

For a finite graph use the full physical Fourier
sum algebra \(\mathcal A\) of K1 with the Haar
constant included. The norm of each block is
its matrix trace norm. In ground coordinates
the symmetric normalized physical evolution is
\[
 V_L(r)=\psi_L^{-1}\mathscr T_L(r)\psi_L ,
\]
where \(\mathscr T_L(r)\) is the rotor heat operator
relative to the true vacuum or the nth power of
the Wilson step divided by its top eigenvalue
to that power. Use the analytic vacuum logarithm
for complex \(\xi\), without any Hilbert normalization.
For Wilson, multiplying the pre-kick vacuum of
K3b by \(e^{sM/2}\) gives the symmetric transfer
vacuum up to a scalar. This same multiplier cancels
from the ratio. Thus \(V_L\) is exactly the ratio
evolution of K6. It fixes constants.

For the rotor let A be the normalized generator of
this ratio evolution. For Wilson use
\(A=(1-V_L(\kappa))/\kappa\). Use the contours
of K8a, also adding one about the free zero, with
Riesz projections \(R_1\) for the first group and
\(R_0\) for zero. The bound in K6 (8) holds on a
complex disk uniformly for \(t\ge t_0\) and every
edge subgraph of the torus. Indeed K7 §1 bounds
the input sums before any constant projection.
The relation of K6 (8) to the time-integrated
drift is unchanged on a subgraph. Nonempty
physical labels still have free normalized
energy at least four and only the complete
elementary faces contribute at four. Hence the
contours have uniform norm bounds. The zero
projection has rank one with range the constants,
so write
\[
            R_0 f=1\,\ell_L(f).
\]
For real coupling this is
\(\ell_L(f)=\langle\psi_L,f\psi_L\rangle\).
To identify the functional one may apply it first
to the resolvent on the Fourier space. The physical
vacuum expectation annihilates A on its domain,
so applied to \((z-A)^{-1}\) it gives itself
divided by z. Integrate at zero and use
\(\ell_L(1)=1\). This also avoids an assertion
that all Hilbert spectral projections are bounded
on the Fourier space.

The operators \(V_L(r)\) are analytic and bounded
by one on the same small complex disk, uniformly
in r. For a finite Fourier input use the ratio
path of K7, now including the constant output.
The derivative of the sum norm has nonpositive
upper right derivative by the drift bound with
\(\delta<1\), including at zero blocks. The
integrated Volterra expansion gives analyticity
by the same norm estimate for \(K_0 y\) as in
K6 (8), where \(K_0=K/\kappa\) in normalized time.
For the Wilson evolution repeat the period.
Density extends the estimate to the algebra.

We use locality in the following precise sense.
For a finite Fourier polynomial supported on
links S, the order-n coefficient of \(V_L(r)\),
of the two Riesz maps, or of the restricted
normalized energy calculus of K8a depends only
on the graph and complete faces within distance
\(C(n+1)\) of S. Its nonconstant output is supported
in the same neighborhood. Indeed the Duhamel and
resolvent expansions in K8a §1 attach each
multilinear drift insertion to an active link.
All ancestral faces of that insertion are connected
to that link. Free multipliers and block projections
do not enlarge support. No insertion starts from
the constant. The same statement holds on a
subgraph away from its boundary. For each fixed
order only finitely many labels occur. If a graph
is replaced by a union of separated neighborhoods
containing the required balls, the coefficients
are identical after adjoining trivial labels.

For estimates with polynomial label weights one may
multiply each block norm by
\((1+d_\beta)^h\), where \(d_\beta=\sum_e\beta_e\)
and h is a fixed nonnegative integer. Denote the
resulting sum norm by \([h]\). It is submultiplicative
by the fusion rule. On a degree-D input each order-n
path has degree at most \(D+4n\). Hence a uniform
geometric coefficient bound in \(\mathcal A\)
gives the same on a smaller disk in every fixed
\([h]\) norm for bounded input degree. This fact
will also be used for columns below.

### 2. Infinite-volume physical spatial observables

Use the completion \(\mathcal A_\infty\) of the
gauge-invariant local Fourier polynomials on the
infinite cubic spatial lattice in the sum norm.
Each embedding by adding unused link variables
preserves this norm. Define \(\ell\) and \(V(r)\)
first on local polynomials by summing their
stabilized Taylor coefficients from §1. For each
order the neighborhood about the fixed input
embeds on all sufficiently large tori. The
remainder at any smaller disk is uniformly
geometric in \(\mathcal A\), independently of L
and r. In particular one may compare a finite
and infinite output by a common local polynomial
with both remainders arbitrarily small in their
respective algebra norms. There is no identification
of entire periodic and infinite Fourier spaces.
The bounds in §1 extend the maps to
\(\mathcal A_\infty\).

At real coupling \(\ell\) is a positive normalized
state on the physical local algebra by finite-volume
convergence, bounded by the supremum norm there.
It defines the Hilbert completion of physical
observables modulo null vectors with inner product
\(\ell(\overline f h)\). Equivalently extend
local expectations by gauge averaging and use the
corresponding probability law on the compact
product of SU(2) links. The gauge-invariant local
polynomials are dense in the physical completion.
For a local continuous function one can approximate
on its finite product by matrix polynomials and
apply gauge averaging, which keeps its finite link
support. The construction only uses the cyclic
space of spatial observables with unit vector 1.

On this space \(V(r)\) is a self-adjoint positive
contraction fixing 1, and
\(V(r+s)=V(r)V(s)\) for allowed times. To see this,
test on two local polynomials and use the finite
properties in the ground inner product. Products,
a second application of \(V_L\), and \(\ell_L\)
all preserve the common approximations above
by their uniform bounds. Thus the identities and
the contraction inequality pass to the limit.
They descend through null vectors and extend by
density. For the rotor the dependence on r is
strongly continuous. On a local polynomial the
finite-order coefficient paths are continuous
in r, with locally uniform convergence of the
series, and contraction gives the extension.
All finite strings of local multiplication and
time propagation have the same limiting matrix
elements by iteration. In particular these
stationary correlations have no dependence on a
choice of subsequence of the even tori.

For centered f the finite and limiting estimates give
\[
                \|V(r) f\|_2\le e^{-rg}\|f\|_2 .               \tag{2}
\]
In detail, center a local polynomial separately
using \(\ell_L\) at each size, apply the physical
finite-volume gap estimate with the actual ordered
gap, then use K8a's convergence of its value in
normalized units. Extend to all centered vectors.
This proves the lower bound on the spectral edge.
An upper requires a nonvanishing local overlap.

### 3. Exact first-band columns and locality of the Gram matrix

Let P now denote the free first-band projection and
use p and s as face indices within this section.
Identify its range with face coefficient vectors
by \(\chi_p\). Use the K6 chart
\[
 J=R_1|_P(P R_1|_P)^{-1},\qquad
 f_p=J e_p,\qquad P J=1_P .
\]
At real coupling \(\ell_L(f_p)=0\) by the first-band
projection. The columns are real for real coupling
by reality of the contour functions. On subgraphs
use only the complete faces. On an empty first group
no column is needed. The uniform contour estimate
gives \(f_p=\chi_p+O(|\xi|)\) in the algebra norm.
The coefficients of \(\xi^n\) have support within
distance \(C(n+1)\) of p, by §1 and expansion of
the inverse in the chart as in K8a §1.

For real coupling let G be their Gram matrix in
the ground inner product. Extend analytically by
\[
                   G_{ps}=\ell_L(f_p f_s).
\]
Use the bilinear expression in the complex disk.
Each entry is uniformly bounded on a common disk,
but this alone would not control a whole column.
For distance larger than \(C'(n+1)\), the nth
coefficient of \(G_{ps}\) vanishes. To see this,
all inputs to this coefficient, including the
applications of the vacuum projection to products,
depend only on two disjoint balls about p and s,
by §1. Take the corresponding subgraph with these
two components, enlarging each ball by a fixed
margin, keeping their vertex sets disjoint. On
that subgraph at real coupling the ground factors.
The first group is obtained by exciting just one
component with all other components in their
vacua, since a pair of excitations lies higher.
Equivalently the first Riesz projection there is
\[
     R_{1,A}\otimes R_{0,B}+R_{0,A}\otimes R_{1,B}.
\]
On an input face in A the second term is zero
because \(R_{1,B}1=0\), and the first leaves the
B coordinate constant. Thus the inverse in J
also preserves each component's face coordinates.
The two columns belong to separate components and
have separately zero means. Their Gram entry is
zero for a real interval and hence coefficientwise.
The graph can be disconnected in this comparison
because the two neighborhoods have disjoint
**vertices**. The first-group separation used here
follows from the K7b drift bound, taking the present
disk smaller if necessary.

Only \(O((n+1)^3)\) faces can therefore have nonzero
nth coefficient in a given Gram column. Cauchy's
bound per entry and a slightly smaller disk give
\[
             \|G-1\|_1+\|G-1\|_\infty=O(|\xi|).                 \tag{3}
\]
Both are induced matrix norms, and \(G=1\) at the
free point. This argument also applies on edge
subgraphs, with the distance of the ambient graph
for the upper on the number of neighbors. All
nonzero coefficient entries depend only on a
ball of radius \(O(n+1)\) about the input face.
The same is true of \(G^{\pm1/2}\) by their binomial
series. Each product in an order-n term concatenates
positive-order hops of length \(O(r+1)\) at order r,
with total order n.

Write
\[
 \begin{aligned}
 O&=J G^{-1/2},\qquad o_p=O e_p,\\
 D&=G^{1/2} B_L G^{-1/2},\\
 A_{\rm loc}&=G^{1/2}P R_1|_P .
 \end{aligned}                                                  \tag{4}
\]
Here \(B_L\) is the normalized energy matrix of K8a.
Its three by three momentum representation need not
be Hermitian in the original Fourier coordinates.
The columns \(\psi_L o_p\) are orthonormal in Haar
space. D represents the actual normalized excitation
energy on this basis, and is Hermitian for real
coupling. For Wilson this means the negative log
of the first-group transfer ratios divided by
\(\kappa\), well defined on this finite range.
The last matrix is the overlap with the **bare**
face inputs. Indeed
\(R_1|_P=J P R_1|_P=O A_{\rm loc}\).
At real coupling the Riesz group coincides with
the physical orthogonal spectral projection in
the ground inner product. One can see this by
integrating the resolvent acting on Fourier
polynomials, which solves the same equation as
the Hilbert resolvent on the separating contour
by the domain identification in K6.

The matrices D and \(A_{\rm loc}\), and the columns
\(o_p\) in every fixed \([h]\) norm, have uniformly
bounded analytic series on a smaller disk with
the same linear-in-order support and stabilization
properties. In particular \(A_{\rm loc}=1+O(|\xi|)\)
in the column norm and in each three by three
momentum matrix. Reality and covariance give the
same spatial symmetries as the original model.
Their infinite-lattice kernels are obtained by the
coefficientwise stabilization of K8a §1. Write
\(D(k)\) and \(A_{\rm loc}(k)\) for the limiting
symbols. The finite errors at grid momenta decay
exponentially in L. The infinite \(D(k)\) is
Hermitian by the dense grids and has eigenvalues
\(4+\xi^2 w_i(k,\xi,t)\).

### 4. The entire low subspace in infinite space

For a fixed anchored face the stabilized column
\(o_p\) belongs to \(\mathcal A_\infty\). Its
inner products with other such columns pass to
the limit by §2. Thus the map O on finite face
coefficient lists extends isometrically from
\(\ell^2(\mathbb Z^3;\mathbb C^3)\) onto a
closed centered subspace. The evolution on it
is multiplication by \(e^{-r D(k)}\) after Fourier
transform. For example use the finite identity
\(V_L(r)O=O e^{-rD}\). At each fixed r the matrix
exponential has the coefficient support and
convergence properties above, by its power series
with \(D|_{\xi=0}=4\mathbf1\). Its columns
converge in the sum norm using local truncations.
Apply §2 to conclude the identity on the infinite
space first on individual columns and then by
continuity. This is a reducing subspace by
self-adjointness.

Here is also a completeness check below the next
energy threshold. For a fixed local physical
Fourier polynomial f, the coefficients
\(\ell_L(o_p f)\) are exponentially small in
the distance of p from its support, uniformly
in L. The argument is the same disconnected
comparison as for (3). When the balls are disjoint
the component containing p has expectation zero.
Use Cauchy's estimate on a common disk, with the
size and norm of f fixed. Thus the vectors of
overlaps converge in the square sum norm, using
a fixed spatial cutoff about f first. The number
of faces in balls grows at most cubically.
Consequently the finite projections onto the first
band converge on f in the common local approximation
sense of §2, or in the ground Hilbert norms by
orthonormality and the square-summable tail.

Subtract the vacuum and these first projections
from f. At finite size the evolution on the
remainder has norm at most \(e^{-c_*r}\), with
\(c_*=6(1-71/360)=289/60\) by K7b (4).
All the inner products and norms in this inequality
pass to the limit by the preceding approximations.
Extending by density proves the same estimate on
the entire complement of the vacuum and
\(\operatorname{ran}O\). This proves that no
additional low spectral component entered the
cyclic space in the limit. In particular the
spectral point at the exact lower edge is not
an eigenvalue for the stipulated nonzero couplings.
The minimizing set in the first group is the
single momentum zero of measure zero, and the
rest of the spectrum is separated above it.

### 5. The local correlation and the sharp edge

Return to a fixed plaquette P and write
\(\chi_P^c=\chi_P-\ell_L(\chi_P)\). At finite
volume use
\(C_L(r)=\ell_L(\chi_P^c V_L(r)\chi_P^c)\),
meaning the product of the first factor with
the evolved second one. All faces have identical
diagonal correlations by cubic symmetry. The
vacuum component has been removed, and by (4)
and the bound on the higher spectrum,
\[
 C_L(r)=
    \frac1N\operatorname{Tr}\big(A_{\rm loc}^*
                      e^{-rD} A_{\rm loc}\big)+R_L(r),
       \qquad 0\le R_L(r)\le4e^{-c_*r}.                         \tag{5}
\]
The upper uses the variance bound by \(\|\chi_P\|_\infty^2\).
This is an ordinary zero-temperature connected
correlator. The factor \(1/N\) comes from averaging
over possible measuring faces. It is unrelated
to division by a finite-temperature partition sum.

Pass first to \(L\to\infty\) at fixed r. The left
side has a limit by §2. The trace term converges to
\[
       \frac1{3(2\pi)^3}\int_{[-\pi,\pi]^3}
          \operatorname{Tr}\!\left[
              e^{-rD(k)} A_{\rm loc}(k)A_{\rm loc}(k)^*
                         \right]\,d^3k .
\]
The remaining term obeys the same high threshold
bound. Near k zero let \(\pi_1(k)\) be the
simple lowest projection of the Hermitian symbol.
The weight multiplying its exponential is continuous
there and has value
\[
          \omega=\operatorname{Tr}\big[
                 \pi_1(0) A_{\rm loc}(0)A_{\rm loc}(0)^*
                                     \big]=1+O(|\xi|).
\]
This is bounded away from zero by taking the
coupling radius small enough. K8a gives a unique
nondegenerate minimum with positive Hessian
\(\xi^2\mathcal M\) in normalized energy units.
The other branches and the complement of a small
neighborhood are exponentially smaller at fixed
nonzero coupling. Substitute \(y=\sqrt{r\xi^2}\,k\)
near the minimum, use the uniform quadratic lower
and integrate the Gaussian. This gives (1).
At the free point the character itself is a
unit first-band eigenvector with mean zero.

In particular \(-r^{-1}\log C(r)\to g\).
Together with (2) this identifies the edge on
the **full centered spatial space**, with or
without the stronger projection conclusion of §4.
The power prefactor is necessary at fixed spatial
location. This limit does not mean that the
spectral mass of the local observable at energy
exactly g is positive.

## Review and limitations

A Sol paper check considered factorization on
disjoint balls, the Gram and overlap matrices,
passage to the physical Hilbert space, and the
Gaussian normalization. Independent source review
is pending, including the completeness step.
The positivity of \(V(r)\) as a Hilbert operator
means positive semidefiniteness. In Wilson time
the reconstruction only uses the discrete steps.
It need not define the log of the entire
infinite-space operator at a possible zero
spectral value.

The limit is constructed on the observables of the
even-torus vacuum and says nothing about uniqueness
among unrelated boundary states. The spatial
lattice spacing is fixed. No continuum coupling
flow or continuum mass normalization is supplied.
