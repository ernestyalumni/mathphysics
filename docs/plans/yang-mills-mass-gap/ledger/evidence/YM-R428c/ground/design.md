# YM-R428c K1. Uniform control of the compact SU(2) ground logarithm

## Scope and decisions before any checks

Fixed spatial mesh. Continuous time. On a periodic even spatial
cube of side at least four use the physical Hamiltonian K-u M of
R100 in units where an electric edge of twice-spin i costs
k_i=i(i+2)/2 and M is the sum of spatial fundamental half traces.
Orient all independent SU(2) links from black to white. Study
the full untruncated ground logarithm g in the norm
  R=||K g||_A/N,
where N=3 L^3 is both the number of links and the number of
plaquettes. A sums the trace norms of unnormalized matrix
coefficients in the independent-link Fourier expansion. Project
constants out of the logarithm. Restrict g to cubic and
translation symmetry. Test the proposed estimates
  ||Γ(g,f)||_A <= (2/3) R ||K f||_A,
  R_new <= 2|u| + R^2/3,
for Γ(g,f)=(Kg)f+g(Kf)-K(gf). The first inequality is on
physical f without a spatial symmetry restriction on f.
Use it to justify the contraction and drift comparison. Claim
a gap lower 6 sqrt(1-8|u|/3) for |u|<3/8 if the argument
holds. Separately test using the exact degree-two upper 9/8
in the Taylor majorant instead of 4/3, with discriminant
1-8|u|/3+5u^2/18 and the smaller positive zero as cutoff.
Keep the volume-uniform remainder for R100 separate as K2.
No isotropic or spatial continuum conclusion.

## Exact controls

Use one niced desktop CPU, independent integer and rational
programs by two model families. The paper claim needs source
review irrespective of the numerical checks. Use twice-spins
i,j from 0 through 96 inclusive, d_i=i+1, c_i=i(i+2).
For every allowed fusion output l in |i-j|, |i-j|+2, ..., i+j
put b=c_i+c_j-c_l. Compute the sums of d_l times
1, b, |b|, b^2 respectively. The normalized first moment
should vanish and the second should be 4 c_i c_j/3. Require
3 times the absolute sum <= d_i d_j c_i c_j. Among nonzero
i,j expect equality exactly at (1,1). Record the largest
nonexceptional ratio.

For i,j<=12 test the spectrum sector by sector directly in the
monomial basis of the two spins without tracing over the
magnetic components first. At fixed total lowering n=0..i+j,
basis indices a=0..i, b'=n-a in 0..j. The matrix -8 J_i·J_j
has diagonal -2(i-2a)(j-2b'), transitions from a to a+1 of
-4(i-a)b' and a to a-1 of -4a(j-b'). Compare exact characteristic
polynomial evaluations against the predicted factors for
all outputs with l>=|i+j-2n|. Evaluate at 0..block dimension
inclusive so equality fixes the monic polynomials. The
coordinator will use tridiagonal determinants. Check this
independently from the output eigenvalues.

In a directed four-edge square use forward, inverse, forward,
inverse. For i=0..10 reconstruct the coefficient support of
the **unscaled** character by expanding the matrix product
using inverse(A)[v,w]=(-1)^(v-w) A[i-w,i-v]. Compare every
entry to the separate black and white endpoint singlets
directly. Test rank one, trace norm d_i^2 and the fundamental
half trace norm two. Check explicitly that a single-edge
partial transpose can change the norm, while transposing
all edges preserves it.

For side 4,6,8,12 check the orientation and incidence conditions
of the lattice argument, including face and adjacency counts,
the action of odd shifts on all edges, and distinct pair
signatures. At second order test the constant and adjoint from
one face and the two channels of a shared edge. Use 6N unordered
neighbor pairs. Verify the claimed 9/8 upper using Cauchy and
the exact single-face calculation. No higher-order matrix
contractions are assumed.

Check the first 64 coefficients of both scalar majorants
independently. Compare the radius, discriminant and gap lower
at |u|=0,1/256,1/32,1/16,1/10,1/8,1/4,1/3,3/8,39/100,2/5.
Round the gap down in units of 10^-20 via integer square root.
Return unavailable when the positive analytic interval is
exceeded or at its boundary. Check negative controls for a
lost fusion dimension, the highest output omitted, a wrong
inverse, a collapsed edge, the sign of the second-order
correction and an unsafe extension past the positive radius.

## Predictions

All exact controls agree. A single partial transpose doubles
the fundamental character norm. Both bounds are above three
at 1/4. The improved radius lies strictly between .39 and .4.
Only the refined majorant succeeds at .39. At 1/256 both
dimensionless physical gap lowers exceed 5.96.
Numerical and formal tests are not substitutes for the analytic
infinite-spin argument.
