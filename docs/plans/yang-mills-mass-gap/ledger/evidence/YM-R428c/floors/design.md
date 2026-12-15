# K5c2 registration. Physical SU(2) complement on the open spatial cube

Use the exact K5c1 trivalent graph at 8745f2a9, canonical
SHA-256 a1d10f32d92a52308ad704d968e4056334adce1b53091da56313dd1f47bd89d7.
Use the primary graph with the independently checked digest.
Here H=K-uM and M=S/2. This stage tests an all-spin lower
bound, a low-coupling interval of the gap and the excited
complement. Separate experiments will address tight individual
energies and adaptive basis retention.

## 1. Test of spectral floors

For c=|u| in {1/64,1/32,1/16} union {j/8, j=1..16}
and E in {9,12,13,15,16,18} seek a lower bound gamma on
H restricted to all K>=E. Use the direct baseline E-6c.
Keep all 6 times 19 rows including unsuccessful improvements.

Use states I with degree n<=20 and K>=E, in increasing
word order. The entire omitted complement in this restriction
has n>=22 and K>=33. It couples only to n>=18 in I.
It costs at least 33-6c. For gamma<=E<33-6c require
a strictly positive integer vector h on I with

 (K_i - gamma - p 1_{n_i>=18}) h_i
      > c sum_{j in I} |S_ij| h_j / 2,
 p = 36 c^2/(33-6c-gamma).

Use rational coordinates from K5c1 including the new-edge
denominators. Test every row exactly. This compares a
diagonal conjugate by weighted row sums after eliminating
the omitted space. The physical matrix is self-adjoint
for the metric R. Its eigenvalues are real even though the
rational coordinates are nonorthogonal in the Euclidean
metric. Both signs of u obey the same floor.

Find candidates using one niced CPU. On the finite subspace
use the symmetric matrix with entries -c|M| in orthonormal
coordinates, plus K and the negative boundary penalty.
Use its floating smallest eigenvalue at penalty evaluated
at E, then a correction with penalty evaluated at no higher
than min(E, first estimate), optionally repeat up to four
times. Search below the last estimate on a 1/64 lattice,
starting at least one grid increment below it. Try up to
eight consecutively lower candidates above the baseline.
Generate a positive vector from the shifted linear system
with source one in normalized coordinates. Convert back to
rational-basis coordinates and round after scaling by 10^12.
Use a fixed positive start for the eigenvalue iterations.
Stop at the first successful exact row test or record the
baseline. The floating step proposes witnesses, so the best
grid point and unique witness are not required. Keep each
accepted witness for two independent exact verifiers.
Report all missed predictions and any baseline rows.

For a failure control remove the parity or degree rule as
in K5c1, check that a zero witness entry is rejected and
check that the penalty is positive and restricted to exactly
degrees 18 and 20. Include an independent guard against
using energy 33 for the last *retained* shell. Test the
factor 1/2 by direct sector mass checks below. A failure
of a control or a disagreement between the two exact
readers blocks the use of the resulting rows.

## 2. Low-band comparison

Let P be vacuum plus all six normalized face states, Q=1-P.
The six face coordinates decompose into A (all ones), E
(1,1,-1,-1,0,0) and T (1,-1,0,0,0,0). Use squared
norms N=6,4,2 respectively. Below the K>=9 lower bound
the elimination of Q and the vacuum reduces to

 f_b(z)=6-z + 1_{b=A} 3u^2/(2z) - u^2 m_b(u,z),
 m_b=<x,(QHQ-z)^(-1)x>/N, x=QM w_b.

Take Omega equal to the greatest registered c whose
K>=9 lower bound is strictly greater than six, or 1/4 if
empty. A link-sign transformation taking every face to its
negative gives evenness of m_b in u. At z=6 form exactly

 d=(K_Q-6)^(-1), y_0=d x, y_{j+1}=d Q M Q y_j,
 m_j=<y_j,(K_Q-6)y_j>/N for j=0..4, W=<x,x>/N.

These five terms use total degree at most 24. At z=6 the
resolvent expansion has nonnegative even coefficients m_j.
The norm of d^(1/2) Q M Q d^(1/2) is at most 1/Omega
by the two sign bounds at Omega. For 0<=c<=r<Omega,

 m_b(c,6) <= m_0 + c^2 P_b(r),
 P_b(r)=m_1+r^2 m_2+r^4 m_3+r^6 m_4/(1-r^2/Omega^2).

Do not truncate the geometric remainder. Independently
verify m_0 and W by the free masses in order 9,12,13,16.
With g=4,-2,0 the adjacency eigenvalue and h=6,0,0 the
all-ones eigenvalue for A,E,T, these masses are
(4+g)/16,(h-g)/4,3(4+g)/16,1/4.

For r=j/100, j=1..200 with r<Omega define

 mAfree(t)=sum_E W_(A,E)/(E-t),
 eta=3/{2[6+r^2 max(0,1/4-mAfree(-r^2/4))]}.

Test beta=i/100000, i=0..2000 as a candidate coefficient
for a dimensionless gap lower bound 6+beta u^2 on the
whole interval |u|<=r. Put a=eta-beta. Require a>0,
6-a r^2>0 and all three strict inequalities

 a+delta/4-m_0
 + r^2 min(0, delta a/24 + a m_0^2/(W+a r^2 m_0) - P_b(r)) > 0,

where delta=1 on A and zero on E,T. This is the test at
z=6-a u^2. The resolvent monotonicity estimate can be
sharpened by Jensen on v/(1+a u^2 v). The vacuum root
obeys -E0>=eta u^2 from the free negative-z resolvent
and evenness. Report the largest successful i and the
adjacent failure per radius, with i=-1 on no success.
The predicates decrease with i on this grid. Use exact
fractions and cross-check every table with a different
model family's program. Check that deleting the positive
vacuum-pole term or incorrectly treating the opposite
faces as adjacent fails the small-coupling coefficient.

## 3. Predictions and scope

- At E=9 the strengthened floor exceeds six through c=1.
  Expect loss of this sufficient separation by c=2.
  Expect at least one improvement at every E tested.
- At small coupling, the predicted open-cube gap is
  6+(3/280)u^2+O(u^4), with second-order coefficients
  13/280 and 29/840 in E and T. It increases, whereas
  the large periodic even cube in K2 has coefficient
  -71/840. The lowest open excitation near zero should
  be the uniform singlet.
- Predict a positive certified coefficient throughout
  0<r<=1/4 and expect this particular sufficient test
  to fail by r=1. The second threshold includes r>=Omega,
  where no test is available and the reason is separation.
  Failure at one radius or table point says nothing about
  the actual sign there.
- No conclusion on a periodic physical-volume limit or
  a spatial continuum limit. The floors are also inputs
  for a separate, tighter open-cube spectral test.
