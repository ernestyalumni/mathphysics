# Arithmetic Gauss projection for Wilson transfers

## Result and scope

A finite average of arithmetic rotations can replace the full site
Haar projection in a Wilson thermal trace. The physical invariant
spectrum is unchanged exactly. The extra non-invariant trace is
bounded by an exponential in an explicit local contraction raised to
the time period. The construction extends from SU(2) to each fixed
SU(N) by coordinate-pair rotations. It gives neither an upper bound
on the excited gauge-invariant trace nor a continuum construction.

**Source-claims** for the compact character conventions of
constantterm/gln at 9924a353b, and the six-rotation estimate in
[Lubotzky–Phillips–Sarnak II, Theorem 2.1](https://ma.huji.ac.il/~alexlub/PAPERS/Hecke%20Operators%20and%20Distributing%20Points%20on%20S2%20II.pdf).
**Conjectured** under the program paper-audit convention for the
Wilson seam estimate below. This is an application of a prior theorem,
not a use of the new reciprocity claim.

## SU(2) site average and the finite trace

Use probability Haar and fundamental Wilson weight at coupling beta.
Let Q be the raw positive semidefinite trace-class spatial transfer,
commuting with each site gauge group, and let P_x be its Haar gauge
projection at site x. The physical transfer extended by zero is
T=Q product_x P_x. Assume spatial periods are at least two, so a
single seam gauge coordinate does not meet both ends of a self-link.

The LPS p=5 measure averages the six rotations represented by
(1±2i)/sqrt(5) and the j,k pairs. Lift by including both central
signs with equal weights. On even symmetric-power degrees, LPS
Theorem 2.1 gives normalized operator norm at most r=sqrt(5)/3
off the trivial representation by the harmonic decomposition of
L^2(S^2). On odd degrees the central average is zero. Peter–Weyl
then gives the exact same bound in every unitary representation.
Let M_x denote the corresponding finite gauge average. It is
self-adjoint and fixes every local gauge invariant.

For k>=1 put T_k=Q product_x M_x^(2k). All the site operators
commute with one another and with Q, so the result is positive
semidefinite. Its kernel is an average of gauge translates of the
positive Wilson kernel. It agrees exactly with T on the invariant
subspace, and off that subspace its operator norm is at most
||Q|| r^(2k). Indeed at least one site is in a nontrivial isotype.
The Wilson kernel is strictly positive at finite box and coupling.
A top eigenvector can be chosen nonnegative, and averaging it over
gauge has nonzero norm. Thus ||Q||=||T||=||T_k||. Every added
nonphysical state has vacuum-normalized one-step log energy at least
2k log(1/r). The center symmetries commute with the construction,
including noncontractible center sectors of the gauge-invariant space.

At integer period h set gamma=r^(2kh). Positivity and commuting
operator multiplication give
    product_x P_x <= product_x M_x^(2kh)
                  <= product_x ((1-gamma) P_x+gamma I).
Expanding the upper product marks a set S of omitted projectors.
The trace with these projectors omitted is the ordinary temporal
seam integral with u_x=1 at x in S. At fixed other fields and seam
variables, u_x has a linear-exponential quaternion density whose
field norm is at most 6 beta. At its maximum, integration over a
three-dimensional ball of radius (1+beta)^(-1/2) bounds its
normalized density above by C(1+beta)^(3/2). Marginalization and
successive conditioning preserve the upper bound, including at
the identity by continuity. The marked trace ratio is consequently
at most [C(1+beta)^(3/2)]^|S|. Summing the product gives
    1 <= Tr(T_k^h)/Tr(T^h)
      <= exp[C V (1+beta)^(3/2) r^(2kh)].
The estimate concerns h fixed while the gauge projection is
compared. At physical h on the specified exponentially large
regulator widths, k=1 makes this error exponentially small.
All multiplicities are included. No relative error for an
individual nearly empty symmetry sector is asserted.

For bounded gauge-invariant insertions the same defect bounds the
absolute numerator difference. Write C_h=product_x M_x^(2kh)-
product_x P_x >=0 and split C_h among positive time intervals h_i
summing to h. It commutes with the insertions and Q. Schatten
Holder with exponents h/h_i gives numerator error at most
Tr(Q^h C_h) times the product of the insertion norms. After dividing
by the normalizers the error is bounded by twice the relative
thermal trace error times those norms.

## Explicit fixed-rank extension

Embed the same SU(2) average on each of J=N(N-1)/2 coordinate
pairs of SU(N), and average their squares to form L_N. With
P_i the pair-Haar invariant projection, one has
    I-L_N >= (1-r^2)/J times sum_i (I-P_i).
Ordinary unitary Givens elimination and diagonal cleanup write
each SU(N) matrix as at most K=J+N-1 pair rotations, using each
pair at most twice. Telescoping the action on any vector v and
applying Cauchy–Schwarz gives
    ||(U_g-I)v||^2 <= 8 K sum_i ||(I-P_i)v||^2.
On v orthogonal to full SU(N) invariants, the Haar average of
the left side equals 2||v||^2. Hence the positive finite average
has centered norm at most 1-Delta_N, where
    Delta_N=(1-r^2)/(4 K J).
This gives an explicit construction for N=3 as well as other
fixed N. In the seam proof replace the quaternion density bound
by C_N(1+beta)^((N^2-1)/2). The exponent follows by integrating a
small Haar ball near the maximum with the local second derivative
bounded by C_N beta. This extension uses rank-one arithmetic and
no higher-rank reciprocity assumption.

## Evidence and numerical scope

The registered YM-GLN-GPU1 CUDA control uses the LPS generators in
symmetric powers through degree 128. A separate integer-quaternion
word oracle checks trace moments at degrees through 48. The
one-site electric example adds exact Clebsch–Gordan sector counts
and an analytic factorial tail. That example exercises the local
arithmetic contraction and symmetry bookkeeping. It has self-links
and zero spatial magnetic coupling, so it does not numerically
test the interacting seam estimate.
