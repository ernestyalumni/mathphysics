# YM-R428c C5b. First ordered gap with a magnetic interaction and no spin cutoff

## Scope registered before evaluation

Use the fixed 24-link spatial side-two SU(2) graph, normalized
Wilson temporal coupling t>0 and real magnetic coupling s from
C3. Derive a gap of the full transfer for the first excitation
in any flux sector. Resolve transverse momentum separately.
Use C5a 6c64d601 fourth moments including the excess 3/16; no
fitting. Treat the analytic reduction as a paper claim pending
review. Use exactly one niced desktop CPU and independent
rational reductions from two model families. No new gauge
samples. No extrapolation of this graph to a physical aspect
ratio, an isotropic seed or the continuum.

Use all positive t=N/10000 from H at 7f3a9214, namely N in
3520,5450,6000,10000,20400,22700,23700,23898,24734,26000,
30000,40000,60000,80000. For |s|=i/100000 use
0,1,10,100,300,500,750,1000,1250,1500,1750,2000,2250,2500,
2750,3000,3250,3500,3750,4000,4250,4500,4750,5000,5250,5500,
5750,6000,7000,8000,9000,10000,12500,15000,17500,20000.
All decisions must hold on the indicated punctured interval.
Report the ratio and negative natural logarithm at the endpoint.

## Test

Write D for the physical electric convolution and M for the
sum of spatial half traces. Use A=√D exp(sM) √D, isospectral
away from zero to the physical transfer. Let x=a_1(t)^2 and
c=a_2(t). The electric levels 1 and x are the constant and the
twelve winding loops. All others must be proved <=x^2. Enforce
x exp(z)<1, z=24|s|. Otherwise return unresolved for the whole
fixture. If it holds, the full first excited level belongs to
a one-bit flux. In one such direction split the four leading
loops into transverse modes d=2,0,-2 with multiplicities
1,2,1. Use the all-face parity and a Schur complement on the
rest in each channel. The vacuum uses code d=4.

With l the electric eigenvalue and v its normalized leading
vector, set m2=<v,M^2 v>, m4=<v,M^4 v>. Use C5a's values.
Write p for a relative electric eigenvalue in Mv, w its norm
weight. For the vacuum use (p,w)=(x^2,6) and rho=x^2.
For mode d use (x^2,4),(x,1/2+d/4),(cx,3/2) and rho=x.
Put H=sum w p/(1-p), G=sum w p/(1-p)^2, F=rho/(1-rho).
Use subscripts -,+ for lower, upper values based on H's
h_r/10^45,(h_r+1)/10^45 for a_r. No spin truncation is needed.

For C,S use the rational upper bounds on cosh z and sinh z
from C3. Round every square root upward at 10^-55. Let
  E=F+ (C-1), O=F+ S,  B=sqrt(F+ m4)
  k=sqrt(H+),  j=B(S-z)/(24z),  b=B(C-1)/(24z), a=k+j.
Here F+ and H+ denote upper endpoints, not addition.
At z=0 take E=O=j=b=0 and the fourth-order term below zero.
For every endpoint passing x+(C+S)<1,
  L=max(m2/2,(m2/2+H- -2 k j)/(1+s^2 G+)),
  U=m2/2 + m4(C-1-z^2/2)/(576 z^2)
           + ((1-E)(a^2+b^2)+2Oab)/((1-E)^2-O^2).
Round L down and U up at 10^-40, including at zero. Prove that
each normalized channel top at every |s'|<=|s| lies between
1+L s'^2 and 1+U s'^2. The lower trial is the better of v and
the leading perturbative correction. The upper must account for
all parity couplings. All spectral ordering uses the full space.

Put f=max_d L_d and g=max_d U_d over the three loop modes.
With y=s^2 and V,W the respective lower,upper vacuum coefficients
the endpoint ratio has lower x-(1+y f)/(1+y W), upper
min(x+(C+S),x+(1+y g)/(1+y V)). Here x- and x+ are multiplicative
factors. Round both outward at 10^-30 before taking negative
logs. Use range reduction by exact powers of two followed by
atanh through the term of degree 71 and an explicit geometric
remainder. Bound atanh argument to 36 decimal places before the
series. Print ratio and log endpoints outward at 10^-20.

For all positive endpoints test strict f>W for a gap smaller
than its electric value on the punctured interval. Independently
test L_2>max(U_0,U_-2) for a threefold first excitation and
test L_0>U_-2 in addition for all three branches ordered. At zero
print all three strict flags as zero. Check the logarithmic ratio
curvature against
  1/4 + x/(1+x) + 3cx/(2(1-cx)).
Check that no accepted interval fails containment at zero or
branch ordering by the min-max guard. Reject changed winding
weights, a lost fourth moment excess, a missing magnetic
off-diagonal block and an unsafe guard. Archive inconclusive
larger endpoints. Never decide from a rounded display.

## Predictions

1. At t=2.3898 the full ordering guard passes through .05 but
   fails at .06. All three branch comparisons hold through .01.
2. The gap is strictly smaller than the electric gap through
   at least .02 at this t. At .01 its interval width is <2e-5.
3. At t=4 the guard passes through .03. The sign and unique
   transverse mode each hold through .005.
4. At t=8 the guard passes through .015, and at .001 the
   logarithmic gap interval width is <2e-6.
5. At t=.545 the guard passes at .15. At .02 the relative
   gap ratio sign is resolved.
6. Every positive t tested resolves all three comparisons
   through .001. The exact log ratio curvature is positive for
   every t>0, even off grid.
