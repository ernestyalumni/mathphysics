# YM-R428c D2. Centered plaquettes and overlap moments on the full Wilson box

## Scope

Keep D at a068e134 and I at 8378044c unchanged. This follow-up
uses D's physical transfer and coefficientwise strand majorant.
Work only on the periodic four-dimensional SU(2) boxes of sides
(2,4,4,4) and (4,4,4,4). Isotropic b=m/1000, 0<=m<=750.
Retain every label and center sector in the argument. Use exact
integer or rational comparisons. The result, if successful, is
a finite strong-coupling estimate.

Before measurement record the predictions and algorithms. Compare
the exact moment coefficients with an independent model-family
implementation, and the cost and endpoint decisions with an
independently written reader. Freeze both implementations before
evaluating the test. Use one niced desktop CPU. The goal is a
stronger sufficient upper on the original full cost kappa.

## Fixed expressions

Use the notation of D. Let x=h(b), r=h(4b), y=h(3b),
u=r(4b)/6 where the last numerator means r times 4b.
The empty vector e has diagonal one. Remove (Ae)(Ae)*. This
leaves the nonempty covariance. Bound it by the Gram matrix of
features shifted only on fundamental spatial plaquettes, by their
single-plaquette expected value 2 a_1(b) times sqrt(d_k).
No shift on any other state. Test cost <= twice the squared
Hilbert-Schmidt norm bound for this shifted matrix.

For j=1..4 use c=y^j, z=xc,
 delta_j = [2 c/(1-z)^3 + 2 x ((1-z)^(-3)-1)] /
           [2-(1+z)/(1-z)^3].
Use V=1+3u+delta_4^2. Check positive denominators and V<=4.
These bound the conditional centered fundamental expectation after
integrating j of its links, and its centered second moment.

Split nonempty degree n=sum_e k_e at N=48. The exact nonbacktracking
determinant supplies the full positive total mass. Let F be the
mass at degrees 4..48, R the rest. The ordered remainder contribution
to the squared norm is 2 F R+R^2. The degree-four labels are 192
fundamental plaquettes and 48 axis windings. Other retained labels
have even degrees 6..48. LL at degree four uses

 x^8 [192 V^2 + 2304 V delta_3^2 + 34368 V delta_4^2
       + 48 c0 + 192 min(c0,16 r^8) + 528 min(c0,16 r^16)]

where c0=(1+3u^4)^2. The first three terms use identical,
one-link sharing and disjoint ordered square pairs. For disjoint
squares the estimate only uses one conditional square mean.

At fixed degrees n,m use integer coefficients from D (3), with
x^(n+m) stripped out. Sum only pairs of equal three-bit flux.
Record the total T and first two factorial moments L,J of
O=sum_e k_e l_e on each such pair family. Keep the neutral
portion separately. Include the same-edge contribution in J.
Use U0=T, U1=min(T,L), Ui=min(T,L/i,J/(i(i-1))) for i>=2.

For a nondecreasing cost c(i) paid at overlap i, summing against
the tails U yields T c(0)+sum_{i>=1} U_i [c(i)-c(i-1)].
Stop at the indicated finite cap on the argument of c.

- HH with both degrees >=6, and WH with n=4 in nonzero flux
  against m>=6. Take c(i)=r^(2 max(0,ceil((n+m-2i)/4))).
  Stop at (n+m)/2. Use the four-color construction and
  k_e+l_e<=2 k_e l_e on shared bonds. WH by subtraction of the
  neutral moments from all moments.
- PH with n=4 in neutral flux against m>=6. Take
  c(i)=V r^(2 ceil((m-i)/4))/4 for i<=m. At i<4 lower this
  further by taking the minimum with delta_(4-i)^2/4.
  Stop at m. For the first option integrate a color class of
  high-only links and bound the square factor by Cauchy-Schwarz.
  For the second, at least 4-i links of the square are outside
  the other support. Include the factor 1/4 because the
  square majorant coefficient is four.

Multiply each pair family's bound by x^(n+m). The final cost
estimate is twice LL+2PH+2WH+HH+2FR+R^2, with the factor two
applied to the whole sum. Prove monotonicity before using the
computed endpoint as a uniform interval. No monotonicity of the
physical cost is assumed.

## Decisions

Emit the degree masses for every even n from zero through 48,
and T,L,J and the corresponding neutral triple for every ordered
even degree pair 4..48. Match all integers exactly between readers.
For m in 0,100,300,395,450,500,523,545,550,575,600,610,620,630,
640,650,675,700,725,750 report the upward multiples of 10^-15 for
F,R,LL,2PH,2WH,HH,2FR+R^2,total cost. Find the largest m passing
each strict comparison 1/45 and 1/80. Compare the exact pass/fail
and directed values at both adjacent integers. Keep the saved
decisions, including failures. Require rejection of dropped
same-edge terms, a flux merge, removal of the two mixed directions
or of the infinite remainder, and a wrong coloring.

1. The new sufficient 1/45 endpoint is at least .600.
2. The 1/80 endpoint is at least .580.
3. The 1/45 test still fails at .675.
4. At .600 the HH contribution exceeds both LL and 2PH.
5. At .600 the ordered infinite remainder is below 10^-4.
6. At .545 the entire estimate is less than half of D1.

No adjustment to thresholds, moments or coefficients after the run.
An adjacent test failure is a property of the sufficient bound.
