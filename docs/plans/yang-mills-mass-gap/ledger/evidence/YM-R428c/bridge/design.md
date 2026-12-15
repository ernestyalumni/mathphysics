# YM-R428c C4. Conditional second moments for the full anisotropic trace

## Before reduction

Keep C3 fixed at 436213bd including its failed C3R-6 prediction.
Use all nine trace fixtures and all five doubling comparisons
from C3. Compare two refinements for the full trace only. No
change to the eight individual sector intervals. No new lattice
samples. Require exact agreement of two rational reductions from
different model families. One low-priority desktop core. Use H
and C3 two-reader inputs checked against their committed hashes.

Write q for period, t for the electric coupling and s for the
spatial coupling. For all q use absolute s=i/100000 with i in
0,1,3,10,20,30,40,50,75,100,200,300,500,750,1000,1250,1500,
2000,2500,3000,3500,4000,4500,5000,6000,7500,10000.
Retain the C3 grid as a subset. Use the C3D exact intervals
[L,U] for Z(0) and [K,J] for the coefficient of s^2.
Set a=K/U and b=J/L. For Y=s^2 the full response ratio has
lower 1+a Y+a^2 Y^2/6 by the fourth moment bound. Write
x=q|s|, mu=min(1,b/(12 q^2)). Use C3's R(x) from closed face
supports and S(x)=24(cosh(x)-1-x^2/2). Apply C3's rational
hyperbolic function upper convention, 10^-65 rounding, to
both. With the following two choices of g, use
  T=mu (g R(x)+(1-g) S(x))
and upper ratio 1+bY+T. Both estimates use a positive total
measure. The mu test takes g=1. The bridge test uses the
single-bond conditional upper g below.

## Link bridge

Set Q=10^45, r_i=min(1,(h_i+1)/Q) with H's floor h_i for
i=0..6 and A the H tail upper at cap five. d_i=i+1. Use
  delta=sum_{i=1..5} d_i^2 r_i^q + A r_6^(q-1).
For lags l=0..q/2 put m=q-l, and
  H_l=sum_{i=0..5,j=i+-1>=0} d_i d_j r_i^m r_j^l /8
        + A r_6^(m-1) r_5^l /4.
Use the multiplicities c_l of C3D, one at both ends and two
otherwise. Take g=min(1,sum_l c_l H_l/[q(1-delta)]) if
delta<1, otherwise g=1. Check the factor 1/8 by Haar
orthogonality, the power of the link trace in the denominator
and a two-time estimate at arbitrary endpoint twists. Bound the
moments of overlapping faces using a bond absent from one
of them. The mixed higher-order absolute moment is at most
g times the second-moment bound mu. Give an explicit proof.

## Uniform decisions

On the entire interval 0<=v<=1 set s'=s sqrt(v). The lower
response polynomial in v has coefficients (1,aY,a^2Y^2/6).
The upper polynomial has coefficients (1,bY,T) by the
nonnegative majorant of degrees >=4. Enclose the purity over
the interval by the electric purity bounds times bounds on
the ratio of the long response to the square of the short
one. For the lower take the lower long and upper short, for
the upper the upper long and lower short. Evaluate at v=1
for the point test. For the interval use degree-four Bernstein
coefficients in v on [0,1]. The minimum and maximum ratios
of corresponding numerator and denominator coefficients
enclose the ratio for all v. No adaptive subdivision. Clip
purity uppers at one. Repeat C3's tests against exp(-1/45)
and exp(-1/80) with exact 9th and 10th rational partial sums.

For every positive endpoint, determine the sign of the cost
change on the *punctured* interval by bounding
   (short(v)^2-long(v))/v.
Use the lower short and upper long for a positive test and
vice versa for negative. Require strict sign of all degree-three
Bernstein coefficients. Use +1 for positive cost change,
-1 negative and 0 for unresolved or zero endpoint. This is a
new test. Preserve the original C3 finding at i=10.

Print the upper mu and g, both remainder uppers, and point
and uniform purities rounded outward at 10^-20. Decide before
rounding. Reject omitted single-face terms, incorrect spin
multiplicity, omission of overlap suppression and a wrong sign
or degree in the uniform comparison. Preserve all failures.

1. At t=2.3898 and q=6, mu alone resolves a positive cost
   change through i=10 but not through i=100.
2. At that fixture the bridge resolves this sign through i=30.
3. At that fixture the bridge passes the uniform 1/80 test
   through s=.03 and gives a longer range than mu alone.
4. At t=2.3898 and q=4 the bridge excludes the 1/45 test
   through at least s=.03.
5. At t=4 and q=8 the bridge excludes the 1/80 test through
   at least s=.015.
6. At t=2.3898 and q=12 the one-link bound is below 0.1
   and at q=2 it falls back to one.

This comparison does not estimate a physical seed, a limit
of growing spatial sides or a common isotropic coupling.
