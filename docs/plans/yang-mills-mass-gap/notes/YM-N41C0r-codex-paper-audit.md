# N41 C0r independent paper audit of post-radial rim-tail bounds

## Result

**ACCEPT** the paper estimates (1)--(7) at 7fd72fd94,
including both actual nonshared-frame averages, the
cross-label magnetic operator norm, and the mean and
two-replica moment tail bounds. The translated-character
normalization and partial trace calculation preserve
the shared rim's entanglement correctly. The stated
post-radial allowances are uniform in the row and shared
frames. The proof applies to the full spin sums and
absolute signed moment errors. It does not establish
a cap-three row comparison without the actual finite-cap
uniform signed margin.

## Labels

Independent same-family paper audit of a natural-language
proof. The program's truth standard still treats this as
conjectured until the required independent-family proof
review/formalization. The 105 directed arithmetic fields
reported by the PI as matching are not independently
recomputed in this paper audit. No numerical acquisition,
GPU, or master edit.

## Evidence

Reviewed pinned note 7fd72fd94, C0r sections 1--4.
Opened N41-connected-corner.md at b8f661b6b lines
518--558 (common-frame representation), 949--1014
(pre-radial cutoff) and YM-N38b-all-spin-corner.md at
087cfdb1a lines 21--25 (positive factorial spin tail
and Schur partial trace). Opened YM-R72-correlated-slab-reference.md
at 087cfdb1a line 107 (theta basis and normalization).
The following checks use these conventions and no
numerical run.

### 1. Frame reduction and Haar sector norms

With n2=n3=I, the three arguments are
x12 Y12^-1 g^-1, x13 Y13^-1 g^-1,
x23 g Y23^-1 g^-1. Substituting C0r's three
transformed Y matrices into these base arguments gives
x12 Y12^-1 g^-1 n2^-1,
x13 Y13^-1 g^-1 n3^-1, and
x23 n2 g Y23^-1 g^-1 n3^-1 exactly.
For example the third new inverse is
g^-1 n2 g Y23^-1 g^-1 n3^-1 g. This confirms
that n2 and n3 act on opposite legs of rim 23,
each coupled to one leg of its own other rim.
Left or right actions, with inverse pullback,
can be represented in a dual slot. The two
actions commute even with the same Y23 because
translations on its two sides commute. The central
Wilson law is inverse symmetric. Each averaged
operator is self-adjoint on product Haar and
central, with scalar alpha_J on fusion spin J.

On a Haar-orthonormal matrix coefficient space of
spin n, the function Tr(U D^n(Y)) with U unitary
has vector of coefficients U^T/sqrt(d_n), up to
a simultaneous duality/transposition for Y^-1.
Its norm is one by Schur orthogonality. Either
single matrix index has reduced density I_n/d_n.
Thus the base product of three translated characters
has independent single-leg uniform reduced states
on the used legs of the two outside rims. The two
legs of rim 23 itself need not be independent.

For the squared central operator on the first pair,
K2* K2=sum_J alpha_J^2 P_J^(a,c).
Take the partial trace over the used leg of rim 12
against I_a/d_a. It is proportional to the identity
on the relevant rim-23 leg, since
Tr_a P_J commutes with the irreducible V_c and
Tr P_J=d_J. The scalar is
d_J/(d_a d_c). The same argument over rim 13
produces d_J'/(d_b d_c) on the other rim-23 leg.
The product of these scalar identities is an identity
on its full two-leg space. Its expectation is therefore
the same in any translated-character vector, irrespective
of its two-leg entanglement. This proves exactly

    ||F_ell||_Haar^2
      = (w_a w_b w_c)^2 R(a,c) R(b,c).

No extra dimension factor is missing. For c=0, the two
R factors reduce to alpha_a^2,alpha_b^2; this equals the
direct independent nonshared-frame average of the two
translated detour characters in the theta restriction.
For a=c=1 the first factor is specifically
R(1,1)=(1+3 alpha_2^2)/4, a strict improvement over
bounding by the surviving spin-zero scalar one when
alpha_2<1. The factorial Wilson coefficient bound and
R<=1 justify all subsequent sums by absolute convergence,
independently of the row or frame. Distinct rim triples
remain orthogonal under Haar because the averages
do not alter their three irreducible labels.

### 2. Magnetic cross-sector norm and an additional color check

For f_A=sqrt(d_n) Tr(A D^n), Haar norm is the
Hilbert--Schmidt norm of A. Multiplying by chi_r
and selecting the sector m in the multiplicity-one
decomposition n tensor r gives the normalized
coefficient matrix of C0r,

    sqrt(d_n/d_m) J* (A tensor I_r) J.

For an isometric inclusion J, the compression
obeys the Schwarz operator inequality

    (J* (A tensor I)J)* (J* (A tensor I)J)
                      <= J* (A* A tensor I) J,

by inserting J J*<=I. The partial trace of JJ*
over V_r is (d_m/d_n) I_n. Consequently taking
traces proves the contraction in Hilbert--Schmidt
norm after the displayed sqrt(d_n/d_m) normalization.
This is true for arbitrary complex A. On the
unit Haar-norm character chi_n, the output for
every allowed r is chi_m by the exact SU(2)
character fusion rule. The operator norm sum
for magnetic multiplication is therefore attained
on the same vector for all allowed r, with
nonnegative d_r c_r. This establishes exactly

    ||P_m W_s P_n|| = sum_(r triangle n,m) d_r c_r.

As an independent additional check, take n=m=1.
Only r=0 and r=2 contribute. On the scalar
coefficient matrix the normalized compression
of chi_2 acts by one. On a traceless matrix it
acts by -1/3, which can be checked without
numerics: use the highest vector of the
spin-one-half subspace of V_1 tensor V_2,
in the unnormalized monomial basis,

    e0 tensor (Y0 Y1) - e1 tensor Y0^2.

The two squared basis norms are 1/2 and 1.
For diag(1,-1) on V_1, its normalized expectation
is (1/2-1)/(3/2)=-1/3. Covariance under conjugation
makes the whole traceless irreducible coefficient
subspace have this scalar. Hence P_1 W_s P_1
acts by 1+3c_2 on characters and 1-c_2 on
traceless coefficients. At positive Wilson
coupling the exact norm is 1+3c_2, as (2)
predicts; the noncentral component has a
different eigenvalue. This independently
confirms why the normalized coefficient-space
factor and the dimension d_r both matter.

### 3. Mixed magnetic terms, means and error transfer

For a pair of rim triples the product magnetic
multiplication has cross-sector norm bounded by
the product G_aa' G_bb' G_cc': product Haar
is the tensor Hilbert space, and the three
local cross maps are independent tensor factors.
Using the exact each-leg Haar norms gamma
therefore bounds every absolute cross inner
product by its nonnegative summand in B.
This works for arbitrary row-dependent signs
or coefficient matrices, not just the
central-character span.

The common Y conjugation is a unitary Haar
operation preserving each fixed triple sector,
and it preserves the central magnetic reference.
It cannot enlarge the relevant each-term Haar
norm. Thus for any fixed pair of independent
or equal shared frames and any common rotation,
the full minus cutoff bilinear moment omits
exactly the pairs with at least one label in T.
Their absolute sum is 2 B_TL+B_TT by symmetry.
Integration of the frames and common rotation
does not enlarge this uniform upper. This
verifies (4)--(5), including the actual common
r and the cross-label magnetic terms.

For the raw mean, the constant Haar sector
has unit norm, and the magnetic cross bound
from that sector is the product of G_0a etc.
It gives gamma times those factors even
for noncentral functions. Summing provides
m_T and m_L exactly as allowable upper bounds.
The independent Y copies in Z require the
square of the conditional mean before
averaging the same g. Applying
|m^2-m_K^2|<=2|m_K||m-m_K|+|m-m_K|^2
gives (6). It is not the same estimate as the
shared-Y two-replica moment.

For the connected six-rim open row the
two factor errors telescope in H_A H_B.
Given g their output reference measures are
independent and the L2 norm of a product factors.
Using each corner's uniform row-loss norm
sqrt(B_TT) and full or retained norm
sqrt(B_OmegaOmega) gives
2 sqrt(B_TT B_OmegaOmega), as in (7).
Integration of the shared g and the final common
conjugation contracts the L2 upper. This retains
the actual common frame rather than multiplying
independently averaged rows.

The comparison to the pre-radial bound is
also valid. Dropping R and applying a union
bound over the marked omitted index in each
triple gives nine pair terms. For equal marked
indices the bound is Delta_0^2 L_0^4.
For distinct marked indices, the mixed
positive sum is bounded by the same expression
via the positive semidefinite scalar G matrix
and Cauchy--Schwarz, using the vectors of
weights w on all labels and on omitted labels.
This proves B_TT<=9 Delta_0^2 L_0^4.
Likewise B_OmegaOmega<=L_0^6, and
B_TOmega^2<=B_TT B_OmegaOmega via the tensor
product positive-semidefinite G in (3).
Hence 2B_TL+B_TT = 2B_TOmega-B_TT
<=2 sqrt(B_TT B_OmegaOmega).

For a signed-test error, the full M upper
36/25 and |M-M_K|<=m_T yield
|M^2-M_K^2|<=m_T(72/25+m_T). The stated
error charges follow by linear combinations
of these absolute raw moment allowances.
Dividing this signed charge by the *full*
mean lower squared gives a sufficient
normalized margin test. A comparison of
finite-cap normalized ratios would need
the finite-cap mean enclosure explicitly
rather than silently treating M_K=M.
The note states the signed-error use, which
is valid.

### 4. Cartesian rotation addendum

The sphere moment formula counts all pairings
with z cross contractions, z of the specified
parity, and divides by the S2 pairing norm
(i+j+1)!!. The scalar Legendre monomial
expansion coefficient
(2ell+1)p!/[(p-ell)!!(p+ell+1)!!]
follows by Rodrigues integration and gives
the stated low-degree controls. Haar rotation
orthogonality pairs equal irreducible degrees
and contributes 1/(2ell+1). After restoring
vector radii, the two solid-zonal factors
and the remaining powers are polynomials.
They extend continuously to zero radii with
no division by a norm and retain the common
rotation. This is an exact two-rim formula;
it supplies no general three-rim computational
bound.

## Not done / not checked

The registered directed arithmetic and the reported
105-field match were not independently rerun here.
No numerical tail value, cap-three uniform row bound,
or actual connected sign is certified by this proof
audit alone. The arithmetic outputs need their own
sealed receipt. The improved tail may permit a
smaller rim cutoff, but the actual cap-three signed
margin and its global input-chart enclosure remain
separate inputs. No continuum inference.
