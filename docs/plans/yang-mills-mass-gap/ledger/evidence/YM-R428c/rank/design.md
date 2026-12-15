# YM-R428c E. A rank obstruction for the untruncated O(3) row

## Question and decision

Is the failure of the single-step squared-mass diagnostic at large
width intrinsic at this rank? Use the full isotropic nearest-neighbor
O(3) Boltzmann weight exp(beta x dot y) on the periodic ring with
probability area measure. Do not use any compressed GPU eigenvalues.
Consider beta 3/5, 6/5, 7/5, 3/2, 8/5, 2 and all widths
4,8,16,32,64,128,256,512. Test ranks D squared for D=32,64,96.
The bound is an upper bound on retained second trace for ANY such
compression, including two independent face maps of norm at most one.

Use the procedures below. Report each certified upper as the smallest
of the two formulas and one. Test strict retention below 1/2 and 1/10.
Report first tested widths meeting each threshold. Test both m=1,2,
K=3,4 individually. Also give the combined bound taking the best
upper. A failure to certify is inconclusive. At D=96 predict that
E1 beta=2 certifies <10% by width 64, E2 beta=7/5 certifies <50%
by width 128, E3 beta=3/5 still fails to certify <50% at width 64,
and E4 the m=2 K=4 bound on lambda_4 improves on the m=1 K=4 value
at beta=2. A strict ratio below one proves eventual failure at any
fixed rank through an exponentially decreasing upper bound.

## Procedures

Denote the positive symmetric transfer by T_L and its norm by lambda_L.
Use unnormalized exp(beta u) throughout. Even width L>=4 and rotation
give lambda_L <= lambda_4^(L/4), by comparing the Schatten L and 4
norms of T_p and taking p-th roots as p tends to infinity. The full
second trace is Tr T_2^L >= lambda_2^L. With q=lambda_4^up/(lambda_2^lo)^2
the first retained-fraction upper is D^2 q^(L/2). For a second use
Cauchy-Schwarz on the leading D^2 squared singular values, rotation
of the fourth trace and Tr T_4^2=Tr T_2^4<=lambda_2^2 Tr T_2^2.
The result is D q^(L/2-1) sqrt(Tr T_2^2)^up /lambda_2^lo.
Bound Tr T_2^2 by i0(2 beta)^2 i0(4 beta) via the four-edge doubled
cycle. Use the i0 series through power 48 and a geometric remaining
tail starting with the first omitted term.

Lower lambda_2 by the Rayleigh quotient of exp(beta x dot y).
The numerator is sum_l (2l+1) i_l(beta)^2 i_l(2 beta)^2, denominator
i0(2 beta). Keep l=0..8, at each use the positive series
i_l(b)=sum_j b^(l+2j)/[(2j)!! (2l+2j+1)!!] through j=24, and upper
bound the denominator as above.

Upper lambda_4 by the m-th root of the integral of m rows of four
spins with one aligned pinned row at the bottom, free at the top.
This is the Schur test on m steps with the square root of the
horizontal row weight. The integral is maximal at aligned boundary
by the positive power expansion and the spherical even-moment pairings.
On rotation, this is the fourth trace for a column of m=1 or 2 spins,
with m temporal links per column and on-site weight
w=e^(beta z1) or w=e^(beta z1 + beta x1 dot x2), respectively.

Replace each exponential by p(v)=sum_{n=0}^12 (beta v)^n/n!.
It is positive on [-1,1] and e^(beta v) <= (1+epsilon) p(v),
epsilon=(beta^13/13!)/(1-beta/14). There are 8m factors.
Let c_l=int_{-1}^1 p(v) P_l(v) dv/2 and C be convolution by p.
Use p also in the on-site weight W. C_K is its projection through
harmonic degree K=3,4. Evaluate exactly
R=Tr[( C_K^(tensor m) W )^4] (ordinary multiplication by W).
For m=1 use W=p(z_1), for m=2 W=p(z_1)p(x_1 dot x_2).
Resolve total azimuthal number. All integrals are rational in an
unnormalized harmonic basis. Compute
  a = p(1)^m max_{l>K} c_l c_0^(m-1),
  b = [p(1)^m - (sum_{l<=K}(2l+1)c_l)^m] c_0^m.
These bound operator norm and trace of
sqrt(W) [C^(tensor m)-C_K^(tensor m)] sqrt(W), which is positive.
By Schatten triangle take
  lambda4^up = [(1+epsilon)^(2m) (up4(R)+up4(a^3 b))]^(4/m).
Use upward rounding to 18 decimal places for square and fourth roots
by integer comparisons. Round the final reported retained fractions
upward and discarded fractions downward. No bisection on floating
point inputs. Include zero-coupling checks.

## Checks

Freeze a separate model-family computation of the rational column
traces or an independent reduction of all exact data before relying
on the inference. Compare all R values and decisions. Check the rank
and trace of the compressed operator: dimension (K+1)^(2m) and
trace [sum_{l<=K} (2l+1)c_l]^m c_0^m. Removing a magnetic partner,
omitting the temporal tail, or using a wrong rank must be detected by
independent replay. The proof concerns the usefulness of the global
one-step HS diagnostic, not the impossibility of estimating a gap by
other observables. No 4D consequence.
