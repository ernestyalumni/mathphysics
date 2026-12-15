# YM-R428c A2. Whole-ring adaptive states against exact thermal traces

## Scope and predictions before the run

Extend A at e02854cb to widths L in 4, 8, 16, 32, 64. Use the same
degree-one O(3) action 1+3r s.t in both directions with r=1/q,
q in 10, 4, 3, 2. The last is a signed-weight stress test. The
other three give positive semidefinite transfer, including q=3
by nonnegativity of the spatial product. This test is independent
of the ell=3,4 scans and carries no full Wilson interpretation.

At each width keep one empty word and one single-letter triplet
in each momentum k, rank 1+3L. Compare P0, P1, P2 and K1, K2.
Pj uses T^j applied to the entire trial space. Kj uses the largest
algebraic Ritz value in the span through j separately in each
starting channel and retains one direction per channel. Same
space of starting channels and final rank. All three colors are
retained. These are global updates. Report separately the degree
and the cost of forming the moments. Do not treat larger rank
as fixed bond dimension.

1. At q=4, L=64, p=6, K2 has at least ten times less lost mass
   than P0. This is an explicit test of the small-ring improvement.
2. On all three nonnegative inputs K2 has a strictly larger
   retained fraction than P2 at L>=8 and p=6.
3. At q=4, L=64, K2, p=2, more than half the mass is still absent.
4. At q=10, L=64, K2 the period-six information suffices to make
   the ratio upper strictly below one and the leading-mode
   deficit bound at time 96 less than 0.01.
5. At q=3, L=64, K2 even period six gives ratio upper one.
6. At q=4 and L=32 or 64 the time-96 deficit bound from p=6
   remains above 10^-6 for K2 at both widths.

On all nonnegative inputs check P0<=P1<=P2, K1<=K2, Pj<=Kj
on the retained fractions and on the vacuum estimates. Allow
overlap of directed rounding intervals in checks of weak ordering.
For a strict prediction, output INCONCLUSIVE if the enclosure
does not decide, other than a rigorously clipped endpoint.

## Integer network and independent checks

Scale each local tensor by c=5 q^2. Each of its four letters is
empty or x,y,z. Nonzero entries have even multiplicities of each
color. Use c for four empty, 5q for two identical nonempty, and
9 or 3 for one or two colors with no empty. Let T denote the
unscaled transfer. Use integer data for c^(nL) times

- S_n=Tr T^n at n=2,4,6, including all sectors and all momenta.
- V_n=<empty,T^n empty> and H_n(d)=<x at site 0,T^n x at d>
  for n=1..5, d=0..L/2. Use reflection for the other distances.

Rotate the torus or strip into columns of height n. Closed columns
have an internal trace and open columns have prescribed endpoints.
Resolve the parity of each Cartesian color. An off-diagonal
insertion connects masks differing by the x bit. Use nonnegative
integer matrix products modulo distinct primes on each GPU.
Each fixed input determines the output of a vertex when three
letters are known. A spanning tree then determines its edge
letters from the others. The closed and open contractions are
bounded by 4 (4c)^(nL). Use a strictly larger product of distinct
primes for the CRT reconstruction even at L=64. Retain the raw
residues. Check prime sizes, multiplication overflow, completeness,
nonnegativity, reconstruction and magnitude. Repeat the entire
table on the second device if available. On the CPU independently
recompute all moments modulo at least one additional prime.
Check A's archived width-four V and nonzero-momentum Rayleigh
quotients through depth two, plus both available S2 and S4.
Do not use measured values to choose the trial space.

One low-priority host thread per device, under 2 GiB host RAM
and 2 GiB device allocation. Limit the GPU acquisition to 30
minutes per device. Use an independent model family to reconstruct
the integer moments and reduce the spectra. Freeze both readers
and the numerical contracts before launching. Recheck available
resources and branch status before a run.

## Directed analysis

Normalize V0=1 and H0(d)=1 if d=0, zero otherwise. In a momentum k
use m_n=sum_d H_n(d) cos(2 pi k d/L), or m_n=V_n for the empty
channel. Include the full sum over placements on the circle with
the factor 1/L from the two normalized trial vectors. Pj takes
m_(2j+1)/m_(2j). Kj uses the pencil with entries m_(a+b+1) and
m_(a+b), 0<=a,b<=j. Check positive Gram matrices. Reject unclear
signs and do not report a certified endpoint if an interval test
fails. Use absolute quotient values for the signed stress input.

For each channel enclose the selected value with exact arithmetic,
dyadic root intervals and tests of definiteness or characteristic
roots. The independent numerical reader should use high precision
and a different solution of the Ritz problem. Include the empty
channel with multiplicity one and momentum k=0..L/2 with
multiplicities 3 at 0 and L/2, 6 otherwise. Denote the selected
empty magnitude by a and maximum vector magnitude by b.
For p=2,4,6 use normalized quantities
  x=a^p/S_p, y=b^p/S_p, z=sum(selected absolute powers)/S_p,
  D=1-z, U=max(x+D,y+D/3), V=max(D,y+D/3).
At most one singular value belongs to the selected scalar. Each
selected vector belongs to a complete triplet and additional
unselected singular powers sum to at most D in these units.
Prove the resulting interval on (sigma1/sigma0)^p
  y/U <= ratio <= min(1,V/max(x,y)).
Also bound the time-96 leading-mode deficit of the scalar trial
by 1-(x/U)^(96/p). Do not present that quantity as a state angle.
The action, projection, powers, exact traces and bounds stay at
the specified finite regulator.

Report each channel, the normalized x,y,z,D, lower and upper ratio
powers and the time-96 bound at scale 10^14. Use downward endpoints
for channel magnitudes, x,y,z and ratio lower and upward for D,
ratio upper and deficit. Require directed intervals of width below
10^-16 and agreement to one last unit with the independent reader.
Cross-check every reconstructed integer exactly. Reject at least
a deleted residue, altered boundary term, incorrect multiplicity,
wrong scale or a missing singular-weight term. Preserve all failed
predictions. No gap scaling claim follows from the signed input.
