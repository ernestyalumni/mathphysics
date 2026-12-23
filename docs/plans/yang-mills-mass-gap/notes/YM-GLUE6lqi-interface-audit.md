# YM-GLUE6lqi. Independent audit of the four-interface harmonic reduction

Review of GLUE6lq ec33d3cf7, Sections 1–4, using the
independently checked isolated free-source geometry of
GLUE6li and the binary shell-odds definitions of GLUE6j
49c0cffc9. The exact interface reduction, field upper
bound, black-pair conditional integration, J10 relative
tail, normalized overlap comparison, finite polynomial
moment inequalities and pin/mixing net bounds are accepted.
Below is also an explicit sufficient finite-net margin
combining those bounds. No source/hidden moments or physical
cross ratios were evaluated.

## 1. Complete shared-face incidence

The free-source anchor set C consists of the sixteen
sites in {0,1}^4. The hidden anchor set H of its
isolated free diagonal neighbor is the four sites
(2,-1,u,v) with u,v in {0,1}. Every site owns all four
outgoing positive links. Thus C owns64 variables,
H owns16, and the remaining48 free neighbor links
lie on the separator.

For a fixed plane i,j and an anchor set A, the base
anchors of all plaquettes meeting owned links of A are

    A union (A-e_i) union (A-e_j).

For C this union contains 16+8+8=32 sites per plane,
so there are 192 source-touch plaquettes. For H the
counts by plane tx,tu,tv,xu,xv,uv are
12,10,10,10,10,8, totaling 60. These counts are
independent of the common pin values.

A plaquette with anchors in both C and H must span
a time coordinate step between1 and2 and an x
coordinate step between-1 and0. An elementary square
has only two distinct directions. Its plane must
therefore be tx. The other coordinates agree, with
u,v in {0,1}. The four base anchors are precisely
a_i=h-t+i for i in {0,u,v,u+v}, h=(2,-1,0,0).
No wrapping identification occurs in the fitting
geometry. The two source/hidden links on each square
are D_i=U_t(a_i+x), X_i=U_x(a_i+t)=U_x(h+i).
The other two links P_i=U_x(a_i), Q_i=U_t(a_i) are
common pins because their anchor lies in a pinned
cell. All squares are distinct. The action therefore
splits into 188 source-only, 56 hidden-only and four
shared plaquettes (248 total).

In group multiplication order the shared scalar
is Re(P_i D_i X_i^(-1) Q_i^(-1)). Cyclic invariance
of the scalar part gives

    Re(D_i X_i^(-1) Q_i^(-1) P_i)
      = Re(D_i Xi_i^(-1))
      = D_i dot Xi_i,

where Xi_i=P_i^(-1)Q_i X_i. This fixed left
translation preserves probability Haar, regardless
of the values or orientation convention used for
the pinned SU(2) quaternions. No y-dependent
transformation of the source D_i variables occurs.

## 2. Exact sufficiency for the normalized overlap

Write x=(D,W) for the complete source, with W
representing its other60 variables. The normalized
source-only measure can be disintegrated as

    A_z(dD) A_z(dW | D).

There is no separator dependence in this source-only
measure, since the source anchors are at distance at
least two from the free separator, larger than an
elementary plaquette's anchor diameter. The normalized
hidden-only measure depends on common pins and the
separator, and after its other12 variables are
integrated its quartet law is B_(z,y)(dXi). The only
factor joining the two measures is the product of
the four shared factors exp(beta D_i dot Xi_i).

Normalizing B_(z,y) separately for each y is legitimate
because its missing partition factor is constant in
the source variables within a fixed conditional
row. The normalization J_y in GLUE6lq (3) is still
required. Thus the full conditional source row is

    P_y(dD,dW) = A_z(dD) A_z(dW | D) ell_y(D).

The positive conditional density of W at fixed D is
identical for both y and y'. In the harmonic overlap
integrand the common D/W density factor cancels once
from its product numerator and mixture denominator.
Integration over W leaves precisely the overlap
formula (4) against A_z(dD). This is an equality of
normalized two-row overlaps for every mixing ratio,
including the endpoints, and therefore preserves the
maximal odds q exactly. There is no assumption of
independent source links, a Haar source quartet, or a
fixed-source prediction experiment.

## 3. Five-staple bound

Each X_i belongs to six actual Wilson plaquettes.
Removing its one shared square leaves five terms
in the hidden-only action. Conditional on every
other hidden link, its transported variable Xi_i
has a spherical tilt with four-vector field S,
|S|<=5 beta. The bound uses only five unit-staple
norms and the fact that the transport is orthogonal.

Write Z(r) for the single-quaternion normalized Haar
tilt partition function and A(r)=(log Z)'(r).
Rotational invariance gives Z(|S+beta D_i|)/Z(|S|)
for the conditional expectation of one shared factor.
For fixed r=|S| this ratio is between

    Z(|r-beta|)/Z(r)   and   Z(r+beta)/Z(r).

The function A(r) is nonnegative for r>=0 and
monotone by the variance identity. The log derivative
of the upper ratio is A(r+beta)-A(r)>=0.
For the lower ratio the log derivative is
-A(beta-r)-A(r)<=0 on r<=beta, and
A(r-beta)-A(r)<=0 on r>=beta. Thus m_- and m_+
are obtained exactly by evaluating the two bounding
ratios at r=5 beta, as claimed.

For fixed D,y,z all shared factors are functions of
their respective quartet variables. Conditioning on
all hidden links except one Xi leaves the other three
factors measurable. The single conditional expectation
bound gives a lower/upper factor m_-/m_+ times the
product over the remaining subset under the ORIGINAL
hidden-only measure. Repeating does not change the
conditional fields to those of a tilted or modified
hidden action and does not assume independence.
Consequently m_-^4<=F_y(D)<=m_+^4.

Two numerator factors and two denominator factors
in the four-point ratio give

    Delta <= 8 log(m_+/m_-)
           = 8 log[Z(6 beta)/Z(4 beta)].

Source-only densities and each row's normalization
cancel from this ratio. The established GLUE6j
cross-ratio-to-odds inequality q<=sinh^2(Delta/4)
therefore yields exactly GLUE6lq (1). Since
A(r)<1 for finite r>0, the tilt log ratio is less
than2 beta, giving the stated strict improvement
over the crude four-shared-face bound. This
bound alone has no asserted contraction at the
benchmark. Normalizing F against the probability
measure A_z keeps the same lower/upper range for
its mean, hence C^-1<=ell_y<=C with
C=(m_+/m_-)^4.

## 4. Black-pair exact integration

The four x links at the transverse sites h+i
have shared-plaquette adjacency the four-cycle:
unit transverse u or v displacement gives an edge;
the diagonal displacement does not. No two of the
chosen black pair (0,u+v) occur in any common square.
The surrounding geometry does not alter this
incidence, even though the other12 hidden directions
are free.

Fix the white pair and all other hidden variables,
the source and separator arguments and the common
pins. The complete hidden/shared action is a sum of
the terms not containing a black variable plus two
independent linear spherical fields, one in each
black variable. The fields are the ordinary unscaled
six-staple sums with the shared source arguments
included. Integrating the independent reference Haar
variables yields the product Z(beta |S_i|) and the
remaining action exactly as in GLUE6lq (6).
For the hidden-only normalization delete the shared
faces and use the five-staple fields instead.
The remaining hidden integral has exactly14 SU(2)
variables. There is no field expansion or marginal
independence assumption beyond the conditional
absence of joint plaquettes for the black pair.

## 5. Harmonic normalization and strict J10 tail

With the normalized SU(2) axial Haar measure the
character polynomial U_j(cos theta) is orthonormal
by sine orthogonality. Multiplying the two exponential
series in e^(±i theta) gives the expansion of
e^(beta cos theta). Its U_j coefficient is
I_j(beta)-I_(j+2)(beta)=2(j+1)I_(j+1)(beta)/beta.
The zeroth coefficient is 2I_1(beta)/beta=Z(beta).
Thus normalizing gives the stated
(j+1)rho_j coefficient, with rho_j=I_(j+1)/I_1.
This agrees with GLUE6o's normalization.

Termwise in the positive Bessel series, the ratio
of the m-th summand of I_(j+1) to that of I_1 is

    (beta/2)^j (m+1)!/(m+j+1)!
      <= (beta/2)^j/(j+1)!.

Together with |U_j(s)|<=j+1 this proves the stated
absolute uniform tail sum T_J. The positive series
also justifies interchange with finite probability
integration as used later.

At beta<12/5 and J=10, the first term j=11 is less
than

    12 (6/5)^11 / 11! < 96/39,000,000.

Here 6^11<8*5^11 and 11!=39,916,800.
The next-term ratio at arbitrary j>=11 is at most

    (6/5)(j+2)/(j+1)^2 <= (6/5)*13/144 < 3/25.

Hence T_10< (96/39,000,000)*(25/22).
Also Z(beta)<=e^beta, and e^(2 beta)<3^5=243.
The relative bound, using the minimum exact
normalized tilt e^(-beta)/Z(beta), is strictly

    T_10 e^beta Z(beta)
       < (96*25*243)/(39,000,000*22)
       < 1/1000.

The last inequality is a direct integer comparison.
Thus K_J is strictly positive throughout the
quaternion dot interval. This is a verified bound
on the real harmonic truncation, not a positivity
assumption inferred from a sampled set of dots.

For the four interfaces, their product relative to
the exact product of normalized K_beta factors lies
between (1-eta)^4 and (1+eta)^4 with eta=1/1000.
The common constant Z(beta)^(-4) multiplying the
unscaled exact factors cancels in row normalization.
Integrating the product against B_(z,y) preserves
that multiplicative interval. Integrating again
against A_z for each row normalization pays the
same interval in the denominator. Consequently
R^-1 ell_y<=ell_y^J<=R ell_y, with exactly
R=((1+eta)/(1-eta))^4, as in (8). There is no
additional exponent from the hidden integral.

For a,b>0, the map ab/[(1-v)a+vb] is increasing in
each argument and homogeneous of degree one,
including v=0,1 by the endpoint formulas. Thus
R^-1 h<=h_J<=R h simultaneously for all actual
normalized row choices and v. Taking minima and
then reciprocal preserves the two-sided relative
bounds on 1+q, as stated in (9). The strict test
h_J>R/2 is therefore sufficient for q<1, uniformly
over all the pair arguments.

## 6. Finite polynomial criteria

Each K_J(D_i dot Xi_i) has coordinate degree at most
J in either variable. The four-factor product has
degree at most J separately in each source quartet
link and degree at most4J overall. Exact coefficients
after hidden integration are finite linear
combinations of B_(z,y) monomial moments.
After dividing by the exact positive A_z-mean the
row remains a polynomial in the source coordinates.
This leaves all A_z and B_(z,y) moments under their
original actions; no independence of their
coordinates is required.

With H=RC in GLUE6lq's notation, both truncated row
densities and their mixture c=(1-v)a+vb lie in
[H^-1,H]. The geometric series

    1/c=(1/H) sum_(n>=0)(1-c/H)^n

has a nonnegative termwise integrand after
multiplication by ab. Its omitted ratio power is
r^(N+1) with 0<=r<=1-H^-2, so

    0<=h_J-h_(J,N)<=(1-H^-2)^(N+1) h_J
                  <=(1-H^-2)^(N+1).

The last bound follows from
ab/c<=v a+(1-v)b and normalized rows. Each term
uses finite source moments of degree at most
(n+2)J per source quartet link, at most4(n+2)J
overall. This proves the finite monotone lower
approximation in (10).

The exact scalar identity

    v a+(1-v)b-ab/c = v(1-v)(a-b)^2/c

gives the stated expression for 1-h_J after
integration. If c>=a0>0, the factor v(1-v) is
at most1/4; condition (11) is sufficient for
h_J>R/2. Its left side only needs source moments
of degree at most2J per quartet link. The
global a0=1/H is always valid. A stronger
pair-specific lower bound on c could improve
OVER this conservative global choice. The
original wording at the end of GLUE6lq (11)
can be read in this sense; no sign change in the
inequality is needed. Both finite criteria
remain formal until the source/hidden moments
and coefficients are bounded with sufficient
numerical or exact accuracy.

## 7. All-pin and mixing-ratio net

There are 248 active plaquettes and80 active free
link variables, each with six incident plaquettes.
There are exactly 4*248-6*80=512 pin incidences in
the active exponent. This includes repeated incidences
of the same pinned link and includes separator as
well as common pins. The independently checked
compact geometry reads314 distinct common pins and
32 distinct shell links; the other pinned positions
are irrelevant to this active exponent.

If each active pinned quaternion has chord distance
at most delta to its replacement, the change of
the scalar of an active plaquette is at most the
sum of those incidence distances. Unit group
multiplication and inversion preserve chord, so a
telescoping replacement proves this directly.
The complete exponent on the actual source+hidden
variables changes uniformly by at most512 beta delta.
Normalization of the positive joint density pays
at most another identical factor. With

    kappa = 1024 beta,

the normalized joint density ratio is in
[e^(-kappa delta),e^(kappa delta)] for each
fixed row. Projecting to the full source or its
D quartet preserves these bounds. This argument
compares the densities in their ORIGINAL Haar
coordinates before projection. It remains valid
even though A_z and the change to Xi_i both depend
on the common pins. Approximate the common pins
once, identically for the two rows; the separator
argument of each row can be approximated separately.
Then monotonicity and homogeneity of the harmonic
integrand give the same relative bound on h.

For fixed exact pins, with a,b in [C^-1,C] and
c=(1-v)a+vb, differentiation gives

    |partial_v h| <= integral (ab/c) |b-a|/c
                  <= (C^2-1) h <= C^2-1.

The bound is valid at the endpoints by continuity.
A truncated-version derivative bound could instead
use H^2-1. The exact-row derivative above suffices
and avoids a second truncation ratio.

To combine the finite approximation steps explicitly,
choose compact chord delta-nets of all relevant
common and separator variables, and a mixing-ratio
net of covering radius epsilon on [0,1]. Suppose M
is a VERIFIED lower bound on h_(J,N) at every net
point, with the common pins shared between its two
row arguments. For arbitrary arguments compare
first the exact h to its nearest v-net point,
then to the nearest common/row pin-net triple,
and finally to h_J and its monotone lower h_(J,N).
The preceding inequalities give

    h >= e^(-kappa delta) R^(-1) M - (C^2-1) epsilon.       (A)

Thus a strict lower margin above1/2 on the right
of (A) is an explicit sufficient all-pin test for
the true unit-weight singleton q<1. This includes
the normalization, truncation and net costs in
one formula and uses no assumption that neighboring
pin tuples have nearly equal source-only measures.
It remains a finite, potentially enormous net;
there is no claim of feasibility or evaluation.

## Verdict and scope

ACCEPT the exact four-link sufficient statistic,
five-staple bound, black-pair integration, J10
relative truncation, normalized overlap transfer,
finite polynomial criteria and pin/mixing net
estimates of GLUE6lq. Clarify only the comparison
between a pair-specific mixture lower bound and
the conservative global bound H^-1. Formula (A)
makes the final finite margin explicit.

The audit is for the isolated width-two diagonal
neighbor and the uniform singleton sign test.
Neither the finite input moments, actual physical
all-pin maximum q, smoothed-prior construction,
PSD numerical design, nor dense masks or a joint
path estimate have been evaluated. No physical
or synthetic runs, source execution, or hardware
claim were used.
