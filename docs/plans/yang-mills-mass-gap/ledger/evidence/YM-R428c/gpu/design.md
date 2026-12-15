# YM-R428c B. Symmetric spatial blocking through bond dimension 96

## Pre-run specification

Use the probability-area O(3) model, both temporal and spatial links
truncated at ell=3 or 4. Use beta 0.6, 1.2, 1.4, 1.5, 1.6 and 2.0.
For each ell, beta, compare D=32,64,96 and j=0,1 at widths 2,4,8,16,32,64.
Total 432 records. The two ell values use separate GPU runs. Repeat
beta 1.4, ell=3, D=32, j=1 on the other GPU as an architecture control.
No fitting. The comparisons hold rank and width fixed while switching j.
An equal rank does not imply identical total arithmetic.

Normalize f by its constant coefficient. At degree l use leg features
sqrt(i_l(beta)/i_0(beta)) times real spherical harmonics orthonormal
in probability measure. Use 10 Gauss-Legendre nodes and 20 azimuths.
The zeroth azimuthal part of a fourfold product has degree at most 16.
Use a local rank-four tensor of integrals A[l,r,a,c] with two horizontal
letters l,r of dimension d=(ell+1)^2, and two vertical indices a,c of
current dimension s. The initial s=d. Retain the horizontal letters.

Define the pair B_lr=sum_k A_lk tensor A_kr. The transfer at the next width
is K=sum_l B_ll on s^2 states. The one-face Gram operator is
G=sum_lr B_lr B_lr^T. For K and G form the O(3) multiplicity matrices
by coupling the two s legs to spin J, at M=0 and parity pi. Each eigenvalue
counts 2J+1 times. Compress B to U^T B U, using the same real isometry U
on both vertical faces. Apply a common Frobenius rescaling, tracking all
scalars. At j=0 choose U from leading multiplets of G. At j=1 use K G K,
a power-filtered density on the spatial pair. Keep the leading scalar
(0,+) and vector (1,-), then maximize retained density weight with a
0-1 knapsack over complete multiplets to give the exact remaining rank.
A scalar multiplier of G or K in this step does not affect the choice.
Neither case uses alternating time blocking. This is a spatial tree of
isometries. The transfer stride remains one. No arbitrary selection
within an angular multiplet is permitted.

At each L report the signed spectrum in each multiplicity block,
the natural log of the scale restoring K, the minimum of the truncated
link polynomial, and symmetry and projection diagnostics. Obtain the
full HS mass log S=log Tr(T_2^L) from the width-2 spectrum in the same
run. For the compressed singular values s_i ordered with multiplicities
define r_i=s_i/sqrt(S), and lost=1-sum r_i^2. Report
g=log(r_0/r_1), lower=max(0,log(r_0/sqrt(r_1^2+lost))),
upper=log(sqrt(r_0^2+lost)/r_1), purity floor=sum r_i^4.
These are diagnostics of exact finite-model inequalities. Restore all
scale factors before the comparison. In the signed case use the magnitude
gap only. Do not use negative lost inside a square root. Clamp rounding
losses within tolerance to zero and reject larger violations. Report
retained mass via its logarithm when subtraction loses precision.

## Hardware and numerical gates

Use FP64 without fast math. Never form the d^2 s^4 array of all B_lr at
large s. The largest single dense pair has 96^4 doubles. Use a streamed
internal bond for the vertical compression. Hold one pair operator at
a time on the host. Target device work space below 5 GiB, host RSS below
2.8 GiB. Start with d=s=4 and full d=s=16 controls before the sweep.
Stop a lane before a larger case if the control fails. Log errors, record
technical repairs on the same design, and do not select cells by result.

1. On beta=1.2 ell=1 and beta=1.4 ell=3 compare the device K,G and
   compressed A against explicit CPU pair products at the first step,
   relative Frobenius differences <=1e-10. At ell=1 with all 16 states
   verify the width-four spectrum against the directly contracted matrix
   to absolute 1e-9 in units of the largest eigenvalue. A removed
   horizontal channel and a single broken multiplet must fail.
2. At every step require finite values, correct multiplicities summing to
   s^2, relative asymmetry and relative discrepancy between full and
   symmetry-reconstructed squared Frobenius norms <=1e-8. Check the face
   isometry, inversion and one non-axial rotation to relative 1e-8.
   Require loss >=-1e-8. If link minimum is nonnegative require minimum
   transfer eigenvalue divided by spectral radius >=-1e-8.
3. The width-two gap must agree with the separate degree-3 R428 control
   within 2e-7 where beta is shared. At L=4 the eigenvalues of the truncated
   model must agree with or interlace the corresponding uncompressed
   bounds. Use exact summed squares and the registered loss inequality,
   not a claim of equality after compression. Check the repeated GPU
   control for L=2,4,8 with absolute differences <=1e-6 in g and lost.
   Report differences at every width. A failed comparison withholds the
   joint decision. No hidden substitution by a different cutoff.
4. An independent model family must reduce the raw records without the
   producer's answers. Use the same scales and multiplicities. Inject a
   missing record, wrong multiplicity, and a scale error making retained
   mass greater than one. Require rejection of all three.

## Predictions and decision

B1 At beta=1.4 ell=3 D=96 L=4 j=1, the gap differs by less than
5% from the prior R428 n=4 quadrature z rate, separately regulated.
B2 At beta=2 ell=4 L=32, even D=96 j=1 loses more than 90% of
the single-step squared mass. B3 At beta=1.4 ell=4 D=64 L=4,
j=1 gives at least as much retained mass as j=0. This tests a conjecture,
not a monotonicity assumption about projected density matrices.
B4 At beta=1.4 ell=4 D=96 j=1 a positive lower endpoint survives to
a smaller width than 64. Record the largest passing width in each case.

Tabulate whether changing j reduces lost at equal D for L>=4. At L=32,64
compare D=64 vs 96, ell=3 vs 4 and the two widths using the second value
as denominator. An exploratory beta candidate requires (i) positive link
minimum and a positive gap lower endpoint for ell=4 D=96 j=1 on both
widths and (ii) all these changes at j=1 within 2% (change D at ell=4,
ell at D=96 and width at ell=4 D=96). A pass is only an engineering check.
No claim of continuum scaling or a mass gap follows.

Each JSONL record has keys beta,ell,D,j,L,s,log_scale,kmin,blocks,asym,
normerr,gramerr,isoerr,roterr,parerr. blocks is a list [J,pi,[eigenvalues]]
per nonempty (J,pi), pi=+1 or -1. Multiply eigenvalues by exp(log_scale)
for physical scale. Each reported eigenvalue has multiplicity 2J+1. Record
s is d at L=2 and D otherwise. Diagnostics for a compression used to reach
the next width may be zero at L=64. Other keys allowed. For checksums
archive raw files and preserve the execution log with measured memory.
