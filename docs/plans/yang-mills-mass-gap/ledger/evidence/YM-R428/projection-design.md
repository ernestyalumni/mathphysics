# YM-R428 second addendum. Spatial blocking and the missing trace

The HOTRG screen failed at all six couplings. Register the following separate
test before calculating the new projections. Use ell=3 only, the same
beta list, D=9,16, and L=2,4,8,16,32,64. This time apply only spatial
doubling. Keep every horizontal bond and compress the paired vertical
indices by the same real isometry at top and bottom. No time blocking.
The stride is one throughout. Take the full transfer spectrum at L=2
as a reference. Renormalize tensors, tracking their positive scale.

For finite leg dimension this construction gives C=V^* T_L V with V
isometric, even after many steps. Check the spin-truncated spatial kernel
f(t)=sum_{l=0}^3 (2l+1) i_l(beta) P_l(t) on [-1,1] at both endpoints and all
real stationary points. A nonnegative kernel implies positive T_L by the
real temporal-leg factorization. Regardless of that test T_L is self-adjoint.
By rotation of the periodic square tensor, the total mass Tr(T_L^2)
equals Tr(T_2^L), including the two parallel bonds. This gives an exact
denominator in the finite harmonic model in exact arithmetic. No bound
on omitted harmonics is asserted.

Output one JSON line per cell with keys b,D,L,log_total,log_scale,spec,asym,kmin.
spec holds all eigenvalues of the symmetrized C with a common positive scale
removed. Restore each by multiplying exp(log_scale). log_total is natural log
of Tr(T_2^L). asym is the relative Frobenius asymmetry of C. kmin is min f.
Require 72 unique finite cells. Abort interpretation if asym>1e-8, if
sum(r_i^2)>1+1e-9, or if min spec/max(abs(spec)) < -1e-8 when kmin>=0,
where r_i=abs(spec_i) exp(log_scale-log_total/2) in descending order.
At L=2 require missing fraction <=1e-9 in absolute value, no D dependence,
and odd gap agreement with the prior ell=3 L=2 data within 2e-8.
Independently compute the total log trace from the raw L=2 eigenvalues
at all widths and require absolute agreement within 1e-8.

Compute delta=max(0,1-sum r_i^2), retained ratio estimate log(r0/r1),
lower=max(0,log(r0/sqrt(r1^2+delta))), upper=log(sqrt(r0^2+delta)/r1),
and purity floor=sum r_i^4. These gap bounds use singular-value interlacing.
State them only for the magnitude gap of the finite spin-truncated model.
The algebraic bounds are exact but numerical values are floating-point
diagnostics without outward rounding. Never interpret them as 4D seed tests.
Predictions: S1 beta=.1 L=4 D=16, lower>0 and delta<.01.
S2 beta=2 L=32 D=16, lower=0 or delta>.1.
S3 beta=1.4 L=32 D=16, lower=0 or interval width>.05.
Report which widths retain a positive lower endpoint at each beta and D.
The change in blocking is a follow-up to observed failures, not an independent
replication of HOTRG or an adjustment to its screen.

