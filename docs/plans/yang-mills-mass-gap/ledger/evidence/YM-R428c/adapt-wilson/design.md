# YM-R428c G. An adaptive finite-spin vacuum at increasing time

## Scope and decision before running

Use the full Wilson normalization, electric labels and D1 estimate
of R428c D at a068e134 unchanged. Isotropic spatial sides L=2,4,
beta=m/1000 for m in 0,100,250,300,352,395,450,500,523,545,
550,575,600,625,650,675,700,750. Use p=2,4,8,16,32,64,128,256.
The retained Hilbert space P_K includes every gauge-invariant
network with all twice-spins <=K. Compare K=1,2,3,4,5,6,7,8.
Its local link dimension (before Gauss) is sum_{i=0..K}(i+1)^2,
not a global rank cap. Emphasize K=3,4,5 with dimensions 30,55,91.
There is no claim that storing the full spatial tensor is affordable.
This experiment is an arithmetic sufficiency test of the proposed
algorithm, not a numerical diagonalization of the 4^3 transfer.

Let A=sqrt(D) W sqrt(D)/int W as in D, e the empty electric network.
Use the trial direction (P_K A P_K)^j e. A power costs one exact
compressed transfer application. No truncations within this map are
assumed. Choose smallest K, then smallest j in 0..64 that certify
at most 10^-6 relative vacuum loss at time p. Also report the choices
for 10^-4 and 10^-8. Use the same rules per fixed K and retain every
cell. Distinguish this vacuum loss from the omitted fraction of the
full trace and from the excited weight.

## Bounds

For t=beta use x=h(t), r=h(4t), E=3L^3, Z,F,H and F0 from R428c D.
Denote by M half the D1 sufficient cost, bounding ||QAQ||_HS^2 and
the normalized second excited sum. Test only M<1 for the power
certificate. Upper square root w is the least multiple of 10^-18
at least sqrt(M). Withhold when w>=1. A rational upper for squared
initial angle tangent is B=r^2 F0/(1-w)^2. Here F0 excludes the
empty coefficient. Prove this from the nonempty neutral coupling
to e, integrating one positive label per network.

Let C be the ordinary 6-regular adjacency, allowing distinct parallel
edges at L=2. Put G=(I-x C+5x^2 I)^(-1), g=G_aa, h1=G_ab for a
neighbor b. Write v=x[(1-x)(g+h1)-1]/(1+x). This is the row sum
of the two-orientation submatrix of (I-x B_nb)^(-1)-I at a marked
bond, where B_nb is the unweighted nonbacktracking adjacency.
At zero use v=0. Check the two graph calculations independently.
The nonempty upper tail after imposing K is
  Y_K = E Z binom(K+4,3) v^(K+1).
Derive this by a factorial moment of the marked-edge determinant.
It is an upper bound on Tr((1-P_K) A), so the retained top eigenvalue
is at least (1-Y_K) times the full top eigenvalue.

Use the conservative vacuum upper
  V=min(1, p [Y_K+B w^(2j)])
for 1-(Ritz/full_top)^p. The implementation can round w upward
and then use this form. For small exponents keep exact products.
If v>=1 or Y_K>=1 take the vacuum bound one at that cell.
At w=0 use 0^0=1. The normalized excited sum is at most w^p.
For the chosen direction the upper on the lost trace fraction is
min(1,V+w^p). Independently the full purity cost at p is at most
2 w^p. Use strict tests below 1/45 and 1/80. These are period-p
comparisons on a fixed spatial graph, NOT physical scaling tests.

## Preregistered predictions

G1. L=4 beta=.545 p=64 will meet the 10^-6 vacuum target at
K<=5 and j<=6. G2. K=3 fails that target at the same fixture even
with j=64. G3. At L=4 beta=.600 the p=2 cost test fails 1/45
but p=8 passes. G4. At L=2 beta=.352 p=64 K=5 fails 10^-6.
G5. At L=4 beta=.545 the p=2 omitted-trace bound remains above
10^-6 for every K,j while p=8 admits a bound below 10^-6 at K<=6.
This is a prediction about the registered sufficient expressions.
No threshold tuning after the run.

## Replay

Compare all 36 graph/coupling cells, 288 Y_K and every target/period
selection with another model-family reader blinded to the results.
The independent reader must recover the marked return via an
alternative resolvent, or equivalent independent derivation.
Compare the input M,F0 to D1 at the overlapping fixtures. Include
faults changing the parallel degree or orientation, a factorial
coefficient, and the period exponent. Require detection. Report
the first and last working caps and any unavailable certificates.
The maximal tested K and j are search caps, not error lower bounds.
