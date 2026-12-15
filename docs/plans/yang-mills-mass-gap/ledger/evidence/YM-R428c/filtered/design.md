# YM-R428c C6. Adaptive rank thirteen and all omitted thermal weight

## Before reduction

Use the full transfer A of C5b at d10328f4, including its exact
all-spin spectral ordering test. Keep the operator convention
√D exp(sM) √D. No additional spin cap or quadrature. Compare the
uncorrected electric vector in each channel with the better of
that vector and the C5b first-order trial. Then compare an
ordinary power and a shifted Chebyshev polynomial at equal
degree j in each channel. This is an analytic error estimate for
applying the full operator. It does not materialize the filtered
states or measure a cost of the tensor implementation.

Use C2 t in .545,2.3898,4 and |s| in 0,.001,.01,.02,.03 for
all three t, plus .04,.05 for 2.3898 and .10 for .545.
Use q=2,4,6,8,12,16,32,64,256,1024,16384,1000000 and
j=0,1,2,3,4,6,8,10,12. Compare thresholds .001,10^-6,
10^-9 and 10^-12. Keep the full and vacuum losses separate.
Use only one niced desktop CPU with two implementations from
different model families. Check identical directed output,
independently archived C2 and C5b data, and preserve all
negative outcomes.

## Inputs and rounding

Take the C2 electric trace endpoints at K=9 for m=2,4,6,8,12,16
and x bounds from its trace records in units of 10^-24. Use the
C5b mode coefficients L,U at 10^-40. Check x+ exp(z)<1 using
z=24|s| and a rational exp upper P=C(z)+S(z) from the same
cosh and sinh upper convention as C3. Let y=s^2. For indexing use
d=4,2,0,-2 for vacuum, uniform loop, middle, last mode. Denote
  a_d=1+L_d y, b_d=1+U_d y, w_d=1+m2_d y/2.
The subleading spectrum in each channel in units of its own
electric leading value is bounded by k_4=(x+)^2 P in the
vacuum and k_d=x+ P otherwise. Define r4-=r4+=1 and
  r_d-=x- a_d/b_4, r_d+=min(x+ P,x+ b_d/a_4)
for the loops. Use multiplicities n_d=1,3,6,3.

Use exact nonnegative rationals except as specified. For powers
with exponent q (and q-m) of nonnegative numbers in [0,1],
use directed repeated squaring at 10^-40. Round the base first,
put the product at one, scan the exponent from least significant
bit, multiply when the bit is set and square the base for the
next bit. Round each multiplication or square outward in the
required direction. Other powers, in particular degree j, are
exact. Report losses outward in integer units of 10^-20 and
make all threshold tests before final reporting.

## Tail test

Write [Z-,Z+] for the C2 total at period m and
  B_m+=Z+ -1-12(x-)^m, B_m-=max(0,Z- -1-12(x+)^m).
The closed-support majorant is
  V(u)=sum_j h_j S(u)^j C(u)^(24-j)
using the exact closed histogram of C3. For the ordered
spectral tail past level thirteen, divided by vacuum^q, use
  T+=min_{m<=q} [ V(m|s|) B_m+ / a_4^m
                       times (k_4/a_4)^(q-m) ].
As a control replace V by P^m everywhere. For T- take
  B_q-/(P b_4)^q
if q is available in C2, otherwise zero. In this last formula
use the exact short power q. For A-=sum n_d(r_d-)^q and A+
defined with uppers, the best possible relative loss at rank
13 is between T-/(A+ + T-) and T+/(A- + T+). Report both and
the control upper. Justify concentration by min-max on the
complement of the electric subspace and a separate Schatten
estimate of its compressed trace. Do not assume survival of a
specific electric label at nonzero field.

## Filtering test

Let c=w_d for uncorrected and a_d for corrected. Use
  D=(b_d-c)/(c-k_d).
For degree j take R=(a_d/k_d)^j for power, or
R=T_j(2a_d/k_d-1) for first-kind Chebyshev. A one-step
relative Ritz deficit is bounded by
  e=min((b_d-c)/b_d, D/(R^2+D)).
Use delta_d=min(1,q e) for the propagated relative deficit.
Report delta_4, the weighted error W=sum n_d(r_d+)^q delta_d
divided by A- and clipped at one, and the full upper
  min(1,(T+ + W)/(A- + T+))
where W in the numerator is the raw, unnormalized sum.
Compare each upper to the four thresholds with <= and use a
bit mask ordered from loosest (bit zero) to strictest. Prove
that the uncorrected and corrected choices are orthogonal
across channels and the same embedding can be used at each
time. Use (3) of C5b without the Schur term for an upper
J=1+y(m2_4/2+p4) on the uncorrected vacuum's own Rayleigh
value. Report the *lower* bound 1-min(1,J/a_4)^q on its
loss at j=0.

Reject missing multiplicities, a wrong filter argument,
incorrect q dependence and a missing closed-surface term.
The first 13 levels need no further splitting for the trace
comparison. All decisions apply to this finite slice only.

## Predictions

1. At t=2.3898, s=.01, q=6 the optimal rank loss is above
   10^-7. The closed-support bound is at least three times
   tighter than the control. At q=12, below 10^-9 is possible.
2. At t=2.3898, s=.01 and q=1000000 the uncorrected vacuum
   loses over 90 percent without filtering. With corrected
   Chebyshev degree at most four the full loss upper is below
   10^-6. Degree at most six suffices for 10^-9.
3. At t=2.3898, s=.04 and q=64 the adaptive Chebyshev filter
   reaches 10^-9 at a strictly smaller tested degree than
   the ordinary power from the same corrected start.
4. At t=4, s=.02 the rank test at q=8 cannot certify 10^-6,
   but at q=64 corrected Chebyshev reaches it by degree six.
5. At s=0 both filter errors on the retained space vanish
   at every period. At fixed settings none of the corrected
   Chebyshev bounds is worse than the corresponding uncorrected
   power estimate.
6. For all three t at s=.01, increasing the period with
   no updates can lose the 10^-3 upper certificate for the
   bare vacuum after an earlier pass.
