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
projection at site x. For the standard transfer, view the whole spatial
slice in real Frobenius coordinates X. Up to a common scalar the electric
kernel is exp[(beta/N) X dot Y] in SU(N). Its tensor-power feature map
has uniformly bounded squared norm on the compact slice and yields a
Hilbert–Schmidt feature operator. Including positive magnetic half weights
then gives trace-class Q with strictly positive entries at beta>=0.
The physical transfer extended by zero is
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
seam integral with u_x=1 at x in S. For a link (x,y), its seam
term uses Re Tr(X_last u_y X_first^(-1) u_x^(-1)).
Gauge invariance recombines the magnetic half weights, also for h=1. At fixed other fields and seam
variables, u_x has a linear-exponential quaternion density whose
field norm is at most 6 beta. At its maximum, integration over a
three-dimensional ball of radius (1+beta)^(-1/2) bounds its
normalized density above by C(1+beta)^(3/2). At every frozen value of the other variables, the weight at identity
is bounded by this constant times the integral over u_x. Iterate
this inequality by Fubini for the successive identity pins. The marked trace ratio is consequently
at most [C(1+beta)^(3/2)]^|S|. Summing the product gives
    1 <= Tr(T_k^h)/Tr(T^h)
      <= exp[C V (1+beta)^(3/2) r^(2kh)].
The estimate concerns h fixed while the gauge projection is
compared. When log V+log(1+beta)=o(h), k=1 makes this error exponentially
small in h. This includes the specified physical regulator widths.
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
Use L_N^k instead of M_x^(2k), since L_N is already positive
semidefinite. The factor gamma is now (1-Delta_N)^(kh).
This gives an explicit construction for N=3, with certified
Delta_3=1/135, as well as other fixed N. In the seam proof replace the quaternion density bound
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

## Numerical outcomes and independent controls

The RTX 3060 ran registered GPU1 (9804e55d6, source 0062a0742) and
GPU2 (f4c503262, source c6c1f1fa1). The gathered commits preserve the
registered files byte for byte. The archives retain the original
execution commit identifiers. Raw output directories are
Data/Reviews/YM-GLN-GPU1-2026-12-30 and
Data/Reviews/YM-GLN-GPU2-2026-12-30 under the workspace data drive.
Each contains the executable inputs or matrix archive, source and
output hashes, CUDA identity, and reductions. Check source code
under ledger/evidence/YM-GLN-GPU1 and YM-GLN-GPU2.

GPU1 gave maximum centered norm 0.7434390766890563 through degree
128, below the theorem's 0.7453559924999299. The normalized
integer-word character comparisons through degree 48 differed by
at most 5.56e-16. Removing the central signs failed in degree
one. The all-sector one-site electric trace test rejected a
missing sector. At beta=2.3898 and h=6, one squared walk per
transfer had relative non-invariant trace 4.5517688300141e-7.
A Kimi K3.1 reducer used integer Laurent-weight convolution in
place of Clebsch–Gordan loops, and a direct Bessel series in
place of SciPy's special function. With the exact Haar
projector provided as its Haar argument, all sectors agreed
and the displayed relative trace agreed within 1.70e-21.
The review caught a false factorization of simultaneous gauge
actions across loops and a raw versus Haar input mix-up. The
review outputs preserve the original code and the explicit
Haar input adapter.

GPU2 evaluated the 24-link periodic spatial 2^3 electric cube
at beta=2.3898 through spin cap six, with eight center twists
and h=4,6,8,12. This is noncollapsed but has zero magnetic
coupling. At h=4 its Haar and arithmetic traces were
1.043588263774351 and 1.0435921975741882, an excess
3.9337998369e-6. At h=6 the excess was 6.3606635237e-10.
Both methods kept the archived opposite purity decisions between
h=4 and h=6. At h=12 the difference was below the FP64 scale.
The analytically bounded omitted-spin excess at h=4 is
1.640e-10 before floating-point effects in retained data.
The exact references for the Haar branch are the archived
R428c C2 intervals. All registered numerical checks passed.

Kimi K3.1 independently contracted the h=4 cube by summing out
the four odd vertices before the four even vertices. Its
original axis index at corner 001 exchanged x and y. That
mutation differed by 1.377335e-4 across twisted cases. After the
explicit index correction, all sixteen Haar and arithmetic
twists agreed with CUDA within 2.23e-16. This comparison used
the same vertex and edge inputs and a different contraction.
The FP64 trace controls are not directed full Wilson estimates.
The interacting theorem above is a paper argument and has
separate scope from these electric controls.

Nearby published work uses finite gauge rotations for real-time
gauge-drift suppression, or Euler-grid Haar symmetrization for
dynamical decoupling. The comparison here concerns a relative
Euclidean thermal trace of the unchanged pure Wilson action.
The targeted source audit found no matching seam estimate.
[Gauge-drift control](https://arxiv.org/abs/2005.12688),
[dynamical decoupling](https://arxiv.org/abs/2012.08620).

The arithmetic average is finite in one step, but its generators
must not be replaced by an average over a fixed finite subgroup.
For a finite subgroup, the invariant multiplicity of sufficiently
high even symmetric powers grows. Central subgroup elements
each contribute the full dimension in even degrees while each
noncentral character is bounded by its fixed reciprocal sine.
The p=5 result instead gives a uniform contraction on all
nontrivial degrees. For k=1 its squared lifted measure has 62
rational unit-quaternion atoms. The six inverse pairs give
identity and the thirty reduced two-letter products give the
other rotations, with both signs included.

## Exact low-rank controls beyond the uniform gap

The uniform bound on the coordinate-pair average can be checked
against exact small representations. In the fundamental of SU(N),
the chosen pair is an odd SU(2) doublet and the other coordinates
are invariant. The averaged square of the lifted walk is therefore
the scalar 1-2/N on the fundamental.

For the adjoint use traceless complex matrices and conjugation.
The spin-one SU(2) average on the selected two-by-two traceless
block is -I/15. Each of the three axis pairs contributes the
reflection-symmetric rotation average with cosine -3/5, so the
combined scalar is (1+2(-3/5))/3. Its square is s=1/225.
The mixed blocks joining the selected pair to its complement
are odd doublets and vanish. All entries supported completely
outside the pair and the scalar on the selected block stay fixed.

For the traceless diagonal coordinates the pair subtracts
(1-s) times the orthogonal projector on e_i-e_j. The sum of
these projectors is N/2 times identity on the sum-zero subspace.
For an off-diagonal matrix unit E_ij, only the pair {i,j} and
pairs disjoint from {i,j} contribute. Thus the two exact ratios
of L_N on the adjoint are
    diagonal: 1-(1-s)/(N-1);
    off diagonal: [binom(N-2,2)+s]/binom(N,2),
with binom(0,2)=binom(1,2)=0. In SU(3) these give 113/225
with multiplicity two and 1/675 with multiplicity six.
The fundamental ratio is 1/3. These elementary controls use
the arithmetic six axes and the central lift, and illustrate
that their coordinate-pair average is not a central convolution
on SU(3). The Givens argument above remains necessary to bound
all remaining representations.
