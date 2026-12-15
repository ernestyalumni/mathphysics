# YM-R466. Proposed fixed-mesh neutral rotor spectral limit

Fix a three-dimensional periodic spatial rectangle of volume N
with sides at least two. On SU(2) spatial links take the unit-radius
metric and ordinary untwisted rotor
\[
 H(u)=-\tfrac12\Delta-u\sum_P\tau(U_P).
\]
Restrict to site-gauge-invariant states even under the three
electric center cuts. Let \(E_j^{(0)}(u)\) be its ordered
eigenvalues with multiplicity. Set \(e_* = 3 S(0)\) in the
notation of R464. The proposed fixed-rectangle comparison is
\[
 E_j^{(0)}(u)+u\#\{P\}
   =\sqrt u\,e_*+u^{1/3}\nu_j(N)+o(u^{1/3})                \tag{1}
\]
for every fixed j. Here \(\nu_j(N)\) are the ordered eigenvalues
in the simultaneous adjoint-invariant subspace of
\[
 Q_N=-\tfrac12\sum_{i=1}^{3}\Delta_{y_i}
             +\frac2N\sum_{i<j}|y_i\times y_j|^2,
 \qquad y\in(\mathbb R^3)^3 .                              \tag{2}
\]
The one-scale relation is \(\nu_j(N)=N^{-1/3}\nu_j(1)\).
If accepted, (1) gives a regulated neutral gap asymptotic
\(u^{1/3}N^{-1/3}(\nu_1(1)-\nu_0(1))\).
The known Lüscher finite-volume zero-mode mechanism and
\(g^{2/3}\) scale motivate (2). See Lüscher, Nucl. Phys.
B 219 (1983), 233–261, and van Baal, Nucl. Phys. B 264
(1986), 548–578. This note addresses a compact lattice rotor
at fixed graph and makes no claim of priority.

## 1. Coordinates near the central flat representatives

Put \(h=u^{-1/2}\) and \(G_h=-h^2\Delta/2+V\), where
\(V=\sum_P(1-\tau(U_P))\). The eight central-holonomy flat
orbits are precisely the minima of the harmonic trace on the
untwisted zero set by R464's strict phase comparison. A
center cut sends any one of them to another with the same
potential and local geometry. At the identity representative
write links as \(\exp X_\ell\) and use the Coulomb linear
slice \(d_0^* X=0\), with \(d_0\) the ordinary spatial
coboundary. The based gauge group fixes one vertex, acts
freely, and has vertical space of dimension \(3(N-1)\).
Its derivative together with the slice tangent is invertible
at the identity. The implicit function theorem gives a
smooth slice chart on a neighborhood of that orbit.
The remaining global SU(2) acts by simultaneous adjoint
rotation of the slice variables. Physical functions are
invariant under this action.

Split the slice into constant modes \(Y_i/\sqrt N\),
one vector per direction, and nonzero spatial Fourier modes X.
They are orthogonal in the electric metric at the identity.
Both are invariant under translations and global rotations.
In these exponential coordinates the product metric is
\(I+O((|X|+|Y|)^2)\). The orthogonal projection of a slice
tangent onto the based vertical subspace is O(|X|+|Y|).
Removing it changes the quadratic form of the slice metric
by O((|X|+|Y|)^2). Thus the quotient inverse metric has the
same order of deviation from identity. Integration over
based orbits gives a positive smooth density. Let the density be \(\rho\) and set \(a_i=\partial_i\log\rho/2\).
Writing the local wavefunction as \(\rho^{-1/2}f\) replaces
each \(\partial_i\) in the kinetic form by \(\partial_i-a_i\).
The cross term is \(-g^{ij}a_i\partial_j|f|^2\).
Integration by parts adds the potential
\(h^2[\partial_j(g^{ij}a_i)+g^{ij}a_i a_j]/2\),
bounded by O(h²) on closed smaller charts. The spatial
translation invariance of the Wilson potential on the linear
slice makes its gradient in nonconstant directions vanish
at \(X=0\) for every Y. Hence
\[
 V(X,Y)=V_0(Y)+\tfrac12\langle X,A(Y)X\rangle+O(|X|^3),
 \qquad A(0)>0 .                                         \tag{3}
\]
Positivity of A(0) is the nonzero Fourier curl eigenvalue
on the transverse Coulomb slice. Shrink the chart to keep
\(A(Y)\) uniformly positive.

For unit quaternions U,V with imaginary coordinates a,b,
\(1-\tau(UVU^{-1}V^{-1})=2|a\times b|^2\).
Consequently the constant part \(V_0(Y)\) lies between
\(1-C|Y|^2\) and 1 times the quartic homogeneous expression
in (2). The comparison is multiplicative even arbitrarily
near the commuting valleys. The oscillator on X with unit
kinetic metric and Hessian A(Y) has bottom coefficient
\(e_f(Y)=\tfrac12\operatorname{tr}\sqrt{A(Y)}\).
It is analytic, globally adjoint-invariant, and has
\(e_f(Y)=e_*+O(|Y|^2)\), since there is no invariant linear
form of the triple of adjoint vectors. Its first excited
level is uniformly separated in this chart.

## 2. Localization near the constant modes

The support-restricted harmonic lower bound away from fixed
small neighborhoods of the eight central orbits is
\(h(e_*+c)\) for some fixed c>0 and all small h. Cover the
compact remaining flat set by charts in which the local
oscillator lower bound of R464 is at least \(h(e_*+2c)\),
choosing c below half its strict minimum harmonic margin.
Use a partition supported in those charts and away from
the zero set, where V has a positive minimum on the
support. The fixed IMS error is O(h²). Apply this form
estimate to the exterior function in a fixed partition
into the exterior and the eight central charts.

In the charts (3) gives \(V\ge c_X |X|^2+V_0(Y)\).
On fixed smaller charts use an Agmon weight
\(F=a\chi(X,Y)|X|^2\) with nonnegative smooth cutoff,
equal to \(a|X|^2\) on the support of the local IMS chart
and extended by zero outside a larger chart. Use invariant
cutoffs and take a small enough that
\(|\nabla F|^2/2\le V/2\) everywhere. Also \(F\le C V\)
on its support. For eigenstates with eigenvalue O(h), the
weighted eigenfunction identity and the region \(V\lesssim h\)
give \(\|e^{F/h}\psi\|\le C\). Indeed the negative part of
the weighted potential is bounded by Ch on that region,
where the weight is bounded, and the positive complement
dominates a multiple of h. For a fixed finite span the
same estimate follows by summing the bounds for its
eigenvectors. An X cutoff at radius \(h^\rho\), \(4/9<\rho<1/2\),
uses the small exterior norm on its derivative annulus.
There \(F\ge a' h^{2\rho}\), so the shrinking IMS energy
cost is at most \(C h^{2-2\rho}\exp(-2a'/h^{1-2\rho})\)
on each fixed low span. Its cubic Taylor remainder in (3)
is \(o(h^{4/3})\) throughout the localized region.

The form \(-h^2\Delta_Y/2+(2/N)\sum|Y_i\times Y_j|^2\)
dominates a multiple of \(h\sum_i|Y_i|\) and retains
a positive fraction of its kinetic energy. To see this,
allocate one quarter of the kinetic energy in each vector
to the oscillator in that vector perpendicular to its
cyclic predecessor. Each of the three potential pairs is
then used once. In the same region the oscillator in X,
including the lower kinetic metric factor, contributes at
least \(h(e_*-C|Y|^2)-o(h^{4/3})\). The quartic form
still dominates \(c_Y h\sum_i|Y_i|\) upon retaining
slightly smaller coefficients. Shrink the fixed chart so
that the quadratic loss is at most half the linear lower
bound. Now localize Y to radius \(h^\gamma\), with
\(1/6<\gamma<1/3\). The exterior chart region pays
\(c h^{1+\gamma}\) above \(he_*\) up to the small errors,
and the Y IMS cost \(O(h^{2-2\gamma})\) is \(o(h^{4/3})\).
The upper-bound trials below place every fixed list of low
eigenvalues at most \(he_*+C_jh^{4/3}\). The exterior norm
of their span therefore tends to zero by these form bounds.

## 3. Spectral comparison on the inner chart

On both shrinking cutoffs the metric error in the fast
energy is O(h) times O(h^{2\gamma}+h^{2\rho}) and hence
\(o(h^{4/3})\). More precisely, lower each kinetic block
by the common scalar factor
\(1-C(h^{2\gamma}+h^{2\rho})\); the resulting fast
oscillator has bottom \(he_*+o(h^{4/3})\) uniformly and a
gap at least ch. For each Y use its normalized positive
Gaussian \(\phi_Y(X)\), whose Y derivatives are bounded
in X-L² uniformly in h. The X wavefunctions on the
localized chart are extended by zero for the oscillator
form comparison. If \(f(Y)=\langle\phi_Y,\psi(\cdot,Y)\rangle\),
the projected kinetic inequality is
\[
 \int\|\partial_Y\psi\|^2
 \ge (1-\epsilon)\int |\partial_Yf|^2
                   -C\epsilon^{-1}\int\|\psi\|^2 .
\]
This follows by differentiating f and using the uniform
Gaussian derivative bound. Choose \(\epsilon\to0\)
slowly enough that \(h^2/\epsilon=o(h^{4/3})\).
Retain the baseline \(he_*\|\psi\|^2\) on the *entire* low
spectral span before subtracting it. Each piece of the
partition-of-squares, including every fixed-chart and
Y-exterior region, supplies this baseline on its own norm.
On an inner patch the relative form controls the projected
quartic form after the rescaling \(Y=h^{1/3}y\), plus a
positive fast orthogonal cost at least ch times its mass.
The exterior pieces have further costs at least
\(ch^{1+\gamma}\) on the Y-exterior mass and ch on the
fixed-chart exterior mass. All negative errors after the
global subtraction are \(o(h^{4/3})\|\psi\|^2\).
The exponential X discard is absorbed in this error. In
particular none of the baseline is estimated by the projected
norm alone.

The exact center invariance identifies the eight local
projected maps by unitary translation. Normalize one local
map by \(\sqrt 8\), so its squared norm and quartic form are
the sums over all charts. The lost fast and exterior norms
tend to zero on each fixed low spectral span by the relative
form estimate. The covariance of the fast positive Gaussian
under global rotations places f in the adjoint-invariant
subspace. The one-copy map is an asymptotic isometry on every fixed
low span. Construct the upper trials below first, fixing j so
the first j+1 physical levels lie below \(he_*+C_jh^{4/3}\).
Project their span into the slow space. The image has dimension
j+1 for small h. After subtracting the global baseline, the
relative form estimate gives a slow Rayleigh upper bound
\((E_j(G_h)-he_*)h^{-4/3}+o(1)\) uniformly on the image.
The slow min-max principle makes \(\nu_j\) no larger than
this value. This yields the lower comparison with multiplicity.

For the upper bound choose any fixed finite family of
smooth, compactly supported, adjoint-invariant slow
trial functions, rescale them by \(Y=h^{1/3}y\), and
multiply by the normalized fast Gaussian at Y with
unit kinetic metric and Hessian A(Y). It has negligible
tail beyond the X cutoff. The derivative contributions
from the fast state in the slow kinetic energy are O(h²).
All potential and metric errors on these trials are
\(o(h^{4/3})\), and the chart is filled out as a physical
function with identical translates on the eight center
charts. Use min-max and approximate each fixed slow
eigenspace in the form core. This gives (1) in the
neutral sector.

The oscillator allocation above implies compact
resolvent for (2) by local Rellich compactness and a
linear growth form bound. Its full ground state is unique,
strictly positive and invariant under rotations, so the
first neutral excited level is strictly above it. This
comparison takes the spatial graph fixed throughout.
Uniform spectral remainders and renormalization along a
shrinking lattice spacing are additional research
requirements. Status: proposed derivation. Independent
review is needed in particular for the gauge-slice kinetic
form, the joint localization and the neutral multiplicity.

An independent Kimi K3.1 source review of `1f15684e`
recomputed the quartic normalization, metric cancellation and
localization exponents. Its verdict required the
support-restricted estimate, quotient-density form,
weighted shrinking IMS and ordered spectral min-max steps made
explicit here. Independent response SHA-256
`cce5f1c9b2b1b05a2cd5522cb06e20be4a052aa46d9290bd52cef909a57ed89d`.
