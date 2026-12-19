# YM-N28c — Conditional matrix inertia and multiple excitation weights

## Result (proposed paper extension)

Under the N28 seed hypothesis, one can use the full smearing correlation
matrix to certify several vacuum excitation weights in a physical
momentum, flux or cubic symmetry sector. The dimension of a positive
subspace of a matrix cosh-ratio test bounds the number of excitations
above a specified transfer-eigenvalue threshold. The procedure uses
exact rational interval bounds and explicitly accounts for the orbit
average in the measured glueball operator. It yields a conditional
finite-box exclusion when the counted lower weights contradict the
proposed seed. Its inference retains the uncertainty and equilibrium
assumptions of N28.

## 1. A matrix vacuum decomposition

Use the N28 normalization of the positive physical transfer, with unique
vacuum eigenvalue 1 and period \(T=4n\). For a measured class let \(C_t\)
be the real symmetric \(4\times4\) matrix formed from the four spatially
smeared operators at separation t. In the G0 class use the exact thermal
mean subtraction of N28, so \(C_{ij,t}=A_{ij,t}-m_i m_j\). For every
real coefficient vector \(v\), \(v^T C_t v\) is the correlator of the
linear combination of the smearing operators. The class and adjoint
averages are positive sums of such correlators.

The spectral decomposition gives
\[
 Z C_t=B_t+N_t,\qquad Z=1+g(T)\ge1 .
\]
Here \(B_t\) is the sum of the vacuum-to-excited and excited-to-vacuum
terms, and \(N_t\) is the sum of the remaining terms including the
vacuum-to-vacuum term if present. Both are positive semidefinite as
real matrices. For example, the real part of a complex vector outer
product is positive semidefinite on real vectors. Under the candidate
seed of N28 its nuisance estimate for the L1-normalized combination
implies
\[
 0\preceq N_t\preceq 4\Delta I .
\]
Indeed for every real \(v\), \(\|v\|_1^2\le4\|v\|_2^2\), and the N28
bound scales quadratically in the coefficient norm. The \(\Delta\)
here is exactly the channel-appropriate absolute allowance of the
original N28 registration. It incorporates the rest-scalar mean
subtraction and the E norm bound.

For a given class write its vacuum spectrum in the form
\[
 B_t=\sum_a W_a(\lambda_a^t+\lambda_a^{T-t}),\qquad W_a\succeq0,
\]
where \(\lambda_a=\exp(-E_a)\) are single-step transfer eigenvalues
above the vacuum. The index includes the representatives and
multiplicities in the class average, with their averaging weights
incorporated in \(W_a\). The equality of forward and backward
coefficient matrices follows from the adjoint average of N28.
For \(0\le t<t+1\le T/2\) let
\(r=r_t(x)=(x+x^{T-2t-1})/(1+x^{T-2t})\) with \(0\le x\le1\).
The matrix difference \(D=B_{t+1}-rB_t\) is \(D_+-D_-\) with both
parts positive semidefinite. The \(D_+\) terms can only come from
\(\lambda_a>x\), by the strict monotonicity of the ratio proved in
N28. Zero coefficients can be omitted. If \(D\) has a positive
subspace of dimension p, then \(D_+\) has rank at least p, since
a vector in its nullspace has nonpositive quadratic form under D.

## 2. Physical state counts in a measured class

Let \(d(x)\) be the number of physical excited eigenstates per sector
with \(\lambda>x\), or the number of E multiplets at rest for E0.
The pure-state spectrum is that of the whole corresponding sector.
It can include states the measured operators do not reach. We show that
the rank of the positive vacuum part in section 1 is at most \(f d(x)\),
with the following explicit class factor \(f\).

**One complex momentum.** The lattice transfer commutes with real
complex conjugation K in the gauge-invariant configuration realization.
The vacuum can be taken real and positive. For a Fourier multiplication
operator built from a real spatial field, \(K O_i(k)K=O_i(-k)=O_i(k)^*\).
Conjugation maps a momentum k eigenspace onto the opposite momentum
eigenspace, preserving energy and the real electric-flux character.
Choose conjugate bases for the paired momenta. The vacuum coefficient
matrices for the forward and backward terms agree in these bases.
For instance if \(b_-\) is the conjugate of \(b_+\), then
\(\langle 0|O_i(k)|b_-\rangle=\langle b_+|O_i(k)|0\rangle\) by
multiplication and the real vacuum. Thus for each state of one
momentum spectrum there is one complex overlap vector \(u\in\mathbb C^4\).
The real matrix \(\operatorname{Re}(uu^*)\) has rank at most two.
For self-conjugate momentum all Fourier coefficients are real and a real
orthonormal eigenbasis exists. Its coefficient matrices have rank at
most one. These rank statements include arbitrary energy degeneracy.

For the actual fields see dispersion_scan.rs at 57903b51, functions
plaquette_field, polyakov_field, epp_components and accumulate.
The implementation uses the same spatial APE update at every level.
The up and down staples in glueball.rs at the same pin show that this
update is covariant under spatial lattice automorphisms, with link
orientation reversal represented by quaternion conjugation.

**G orbits with nonzero momentum.** The plaquette field is the average
of the three positively based plaquettes at a site. A permutation of
the positive coordinate axes maps it covariantly, since interchanging
the order of the two face axes reverses the loop with the same real
half trace. Signed reflections require extra care. Reversing an axis
changes the base corner of an affected face and induces
orientation-dependent Fourier phases. Consequently one cannot identify
all members of a signed-permutation class with a single smearing
overlap vector.

The correlation matrices for k and -k are identical already at the
per-configuration real-product level, since the underlying field is
real. Therefore enumerate the given signed-permutation orbit in
\((\mathbb Z/L)^3\) and quotient by positive-axis permutations and
simultaneous momentum inversion. Explicitly, for each actual momentum
k form
\[
 [k]=\min\{\operatorname{sort}(k),\,\operatorname{sort}((-k)\bmod L)\}
\]
with coordinates represented in \(\{0,\ldots,L-1\}\).
Let b be the number of different such representatives. The vacuum
part can be averaged over these b representatives, with their exact
positive weights. Full signed-permutation symmetry of the Wilson
transfer equates the sector spectrum, hence \(d(x)\), throughout the
entire signed orbit even though the operators differ. Each of the b
representatives has rank at most \(a d(x)\), with \(a=1\) if every
orbit momentum is self-conjugate and \(a=2\) otherwise. Therefore
\(f=ab\). For example, an orbit of three distinct folded coordinates
strictly between 0 and L/2 has 48 momenta and four representatives
after the quotient, giving \(f=8\). In such an orbit a four-dimensional
smearing matrix can certify at most one state per momentum. Its
multiplicity in the final count is still the original 48 momenta.

**G0.** This is a real A1 operator at rest. The subtraction of the
thermal mean changes no vacuum-to-excited overlap. Its vacuum
coefficient matrices have rank one per reached A1 eigenstate, so
\(f=1\). The count excludes the vacuum and is confined to A1.

**P orbits.** The Polyakov field is one real half trace per transverse
coordinate. The trace is independent of base point along the closed
winding axis and is unchanged by orientation reversal in SU(2).
Transverse reflections act on its transverse coordinate without the
plaquette base-corner shifts. Full signed coordinate permutations map
the operator covariantly together with its direction. The APE
construction preserves this transformation. Consequently the
correlation class average over transverse signed-permutation momenta
and the three directions has the spectrum and overlap matrices of one
representative. Take \(f=1\) for self-conjugate transverse momentum
and \(f=2\) otherwise, using the conservative rank of a complex
overlap vector. The final multiplicity is three times the transverse
momentum orbit size, with the three winding charges distinct.

**E0.** The two real components of the E operator are the plane-sum
contrasts given at the source. Under positive-axis permutations of the
three planes they transform in the two-dimensional standard
irreducible real representation of \(S_3\). The vacuum is a real
invariant vector. On an energy eigenspace, the covariant map from
the two-dimensional component space into its E isotypic component
is an intertwiner. Decompose the real isotypic component into
orthogonal copies of E. The intertwiner in each copy is a scalar
multiple of the identity in common orthonormal representation
coordinates, since the real commutant of this standard representation
is the scalars. The four smearing levels give a real vector of
these scalar coefficients for each copy. Averaging the overlap
matrices over the two components gives one such rank-one matrix
per copy, as follows by summing the squared component norms and
dividing by two. Hence \(f=1\) when d counts E copies. Each counted
copy supplies two actual eigenstates. This is disjoint from G0,
whose representation is trivial under the same axis permutations.

It follows that any p-dimensional positive subspace of D proves
\[
 d(x)\ge\left\lceil p/f\right\rceil .
\]
In particular a positive dimension larger than \(f(j-1)\) certifies
the j-th largest single-step excitation eigenvalue in the sector
as strictly larger than x. For E it certifies the j-th largest such
eigenvalue of the multiplet spectrum.

## 3. Exact intervals and positive inertia

Let each entry of \(C_t\) lie in an exact rational interval and let
\(M_t\) be the entrywise midpoint matrix, \(R_t\) the nonnegative
matrix of entrywise half widths. Define
\[
 L_t=M_t-\operatorname{diag}(R_t\mathbf1),\qquad
 U_t=M_t+\operatorname{diag}(R_t\mathbf1).
\]
Then \(L_t\preceq C_t\preceq U_t\). The proof is the bound
\(\sum_{ij}R_{ij}|v_i v_j|\le\sum_i (\sum_jR_{ij})v_i^2\)
from the elementary inequality \(2|v_i v_j|\le v_i^2+v_j^2\).
For G0 first subtract the interval product of its two GB means
from each entry of A. On a diagonal use the interval square.

For any x and t as above set
\[
 H(x,t)=L_{t+1}-r_t(x)U_t-4\Delta I .
\]
The exact decomposition of section 1 implies
\[
 \begin{aligned}
 D&=Z(C_{t+1}-r_t(x)C_t)-N_{t+1}+r_t(x)N_t\\
  &\succeq ZH(x,t)+(Z-1)4\Delta I
  \succeq ZH(x,t).
 \end{aligned}
\]
The positive inertia of H is therefore a lower bound on that of D.
This step does not require that H be positive semidefinite on the
whole smearing space.

All entries of \(H(x,t)\) are rational for rational x. Compute its
inertia by symmetric rational congruence. A nonzero diagonal pivot
a contributes the sign of a and leaves its Schur complement. If the
remaining diagonal is all zero but an off-diagonal b is nonzero,
the pivot \(\begin{psmallmatrix}0&b\\b&0\end{psmallmatrix}\) has one
positive and one negative direction and leaves its Schur complement.
An all-zero remaining matrix contributes only null directions.
This is Sylvester's inertia invariance under nonsingular congruence.
Under a valid interval event \(U_t\succeq0\), since the correlator
itself is positive semidefinite. After checking this condition by
exact inertia, \(H(x,t)\) is Loewner nonincreasing in x.
The predicate \(p(H)>f(j-1)\) is thus monotone and can be inverted by
the original N28 rational grid bisection. If \(p(H(1,t))>0\), there
is interval incompatibility under the conditional seed. The
registered procedure flags this case.

## 4. Assembling multiple lower weights

At each class and each rank j obtain the largest grid value passing
the positive-inertia test for each delay, using zero if none does.
Take the maximum over the delays. Since the test is nested in j,
the maxima form a nonincreasing ordered lower list of transfer
eigenvalues for that class. Also retain the original N28 scalar
candidate for the first eigenvalue if it is larger. The assignments
refer throughout to the ordered *actual* sector eigenvalues
(counting multiplets for E), so neither the delay maximization nor
the original single-state candidate adds a duplicate state.

Raise each grid value to the power n and repeat it with the original
class multiplicity (two for E0 multiplets). Count no further states.
The resulting vector lies coordinatewise below a list of distinct
actual excited weights. The N28 exact g and purity-ratio comparisons
then apply without change by their established coordinatewise
monotonicity under the seed.

The proposed registration uses the original one-stage N28 nuisance
allowance. Neither the iterative tightening of N28b nor an
unregistered choice of matrix subspace is needed. The matrix
extension may certify no extra state when orbit averaging, signal
size or interval width restricts positive inertia. Its numerical
result is conditional on the same simultaneous interval event as
N28 and carries no continuum conclusion.
