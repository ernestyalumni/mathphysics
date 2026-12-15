# YM-R428c I. Boundary-link conditioning and eigenvalue ratios

## Design before the calculation

Keep H at 7f3a9214 fixed. Reuse its 969 directed rows and all three
cost budgets. No new boxes, couplings or Fourier coefficients. The
input consists of p, n, K and the first four integers h,u,v,z in
each row of H. Cross-check these against both H readers. Here
n=10000 beta. Use the exact rational A=u/Q, B=v/Q, C=z/Q with
Q=10^45 and the D_K, R, eta and b1 definitions of H. Use the same
rational all-face polynomial F. Withhold all full polynomial tests
if eta>=1. Write E=24 p^3 and t_m=A b1^m+R.

I1. Test a stronger absolute full cost error by integrating every
boundary link available after deleting a plaquette. Use
96 p^4 t_4 if p>=3 and 48 p^4(t_3+t_4) at p=2. In the latter
case half the short-box faces use the length-two direction.
Select the first K passing 1/360, 10^-6, 10^-10 independently.
Compare with the H2 choices.

I2. Test the proposed two-sided cube error for any ordered physical
transfer eigenvalue normalized by the full vacuum, including an
ordered eigenvalue inside a flux sector normalized by that same
vacuum. With r for the original ratio and s for its rational
network counterpart the proposed interval is
   max(0,s^3-9 E t_4) <= r^3 <= min(1,s^3+6 E t_4).
Require proof of the two separate derivative signs or uniform
bounds, including the rotated removal of one face repeated over
time and the physical gauge insertion on a temporal step.
Use the same scalar upper 2 E t_4 for log vacuum loss per step
via full trace at long time. Report spatial side 2p>=4 only.

For any s^3>=1/2, bound the error of -p log r relative to
-p log s in absolute units by
   G=3 p E t_4/(1/2-9 E t_4) if the denominator is positive.
Withhold otherwise. Select the first K for G<=10^-3,10^-6,10^-9.
The hypothesis s^3>=1/2 is a conditional threshold, not data.

I3. Electric cutoff only, no retained rounding. For a time period
of p, use q=3 for p=2 and q=4 for p>=3. Test the improved omitted
fraction of the full power trace above the retained electric rank
   U=p E A B^q
without eta gate. The vacuum relative bound per step is E A B^4
even when p=2 by the open three-step comparison. Select U<=10^-3,
10^-6 and 10^-9. No spatial polynomial is used in I3.

## Outputs and predictions

For every input print the cost, the subtracted and added cube errors,
G, U and the electric vacuum bound, all rounded up to multiples of
10^-24. The placeholder for a withheld upper is -1. Make choices
using the exact rational expressions. Require a second model family
to reduce independently, using the archived H input integers only.
Check the H2 comparison, all grids and all selections, and faults in
the period-two exponent, the signed cube endpoints and the factor p.

1. At p=6 beta=2.3898 the improved full cost test passes 1/360
   at K<=8 but fails at K=5.
2. At this fixture G<=10^-3 at K<=9 and G<=10^-6 at K<=11.
3. At p=2 beta=.545 the full cost passes 10^-6 at K<=4.
4. At p=64 beta=4 the improved full cost passes 1/360 at K<=13.
5. On each of the six R22 fixtures the new first cap at 1/360
   improves H2 by one or more.
6. At p=6 beta=2.3898 the electric-only U meets 10^-3 at K<=7
   and fails at K=5.

These test the sufficiency bounds only. No four-dimensional
partition function, trial eigenvector or measured gap is supplied
by the arithmetic. The derivation and code are separate checks.
